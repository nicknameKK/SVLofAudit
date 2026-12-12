"""Independent Tier 1 / Tier 1b scorer. Its only inputs are three frozen TSV snapshots."""

from ._compat import zip
import csv
import math
import os
from collections import Counter
from pathlib import Path


KEY = ("sv_id", "ref_gene_id", "query_assembly")
LOF, INTACT, COPY, GAP, UNKNOWN = LABELS = (
    "CONFIRMED_LOF", "FALSE_LOF_INTACT", "LOCAL_COPY_COMPENSATED",
    "AMBIGUOUS_PARALOG_OR_GAP", "UNRESOLVED",
)
CLASSES = dict(enumerate((LOF,) * 4 + (INTACT,) * 4 + (COPY, GAP, UNKNOWN), 1))
LEGACY = {str(i): label for i, label in CLASSES.items()}
TIER1B = {str(i): LEGACY[str(i)] for i in range(1, 11)}
TIER1B.update({"10b": GAP, "11": UNKNOWN, "12": UNKNOWN})
GAP_REASONS = {"10": "LOCUS_N_GAP", "10b": "COMPETING_ANCHORS"}
MANDATORY = {"10", "10b", "11", "12"}
RESCUE = "cryptic_splice_rescue"
CANDIDATE = "cryptic_splice_candidate_needs_rna"
SUPPORTED = "SPLICING_RESCUED_SUPPORTED"
INTACT_TAGS = {5: "breakpoint_shift_artifact", 6: "inframe_or_compensatory_indel",
               7: "intronic_or_utr_benign", 8: RESCUE}
TRUTH = (*KEY, "class_id", "expected_label", "expected_mechanism", "expected_splice_flag")
PREDICTION = (*KEY, "label", "mechanism_tag", "reason_code", "splice_flag")
SITE = ("method", *KEY, "class_id", "expected_label", "predicted_label",
        "expected_mechanism", "predicted_mechanism", "reason_code", "splice_flag",
        "label_correct", "mechanism_correct", "false_rescue", "false_compensation",
        "abstained", "redline_pass", "status", "strand", "expected_reason_code",
        "reason_correct", "large_loss_false_rescue")
METRIC = ("method", "stratum_type", "stratum", "metric", "numerator", "denominator",
          "rate", "ci95_low", "ci95_high")
VALIDATION = ("method", "check_id", "expected", "observed", "status", "detail_path")
RECALL = ("method", "class_id", "expected_label", "total", "label_correct",
          "label_recall", "exact_correct", "exact_recall")


def _write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _ratio(n, total):
    """Return the point estimate and a two-sided Wilson 95% interval."""
    if not total:
        return ("NA",) * 3
    p = n / total
    z = 1.959963984540054
    denom = 1 + z**2 / total
    center = (p + z**2 / (2 * total)) / denom
    half = z * math.sqrt(p * (1 - p) / total + z**2 / (4 * total**2)) / denom
    low = 0.0 if n == 0 else max(0, center - half)
    high = 1.0 if n == total else min(1, center + half)
    return tuple(f"{v:.10g}" for v in (p, low, high))


def _errors(method, row):
    if method == "truth":
        if row["class_id"] not in TIER1B:
            yield "INVALID_CLASS"
            return
        group = row["class_id"]
        if row["expected_label"] != TIER1B[group]:
            yield "INVALID_TRUTH_LABEL"
        tag = row["expected_mechanism"]
        flag = row["expected_splice_flag"]
        if group in {"5", "6", "7", "8"} and tag != INTACT_TAGS[int(group)]:
            yield "INVALID_TRUTH_MECHANISM"
        if group in {"10", "10b", "12"} and tag != ".":
            yield "INVALID_ABSTENTION_TAG"
        if group == "11" and tag != CANDIDATE:
            yield "INVALID_REQUIRED_ABSTENTION"
        if flag != (SUPPORTED if group == "8" else "."):
            yield "INVALID_TRUTH_SPLICE_FLAG"
        if row.get("dataset", "SYNTHETIC_BENCHMARK") != "SYNTHETIC_BENCHMARK":
            yield "INVALID_DATASET"
        return
    label, tag, flag = row["label"], row["mechanism_tag"], row["splice_flag"]
    if label not in LABELS:
        yield "INVALID_LABEL"
    if method == "svlofaudit":
        if label == INTACT and tag not in INTACT_TAGS.values():
            yield "INVALID_INTACT_MECHANISM"
        if (tag == RESCUE or flag == SUPPORTED) and (label, tag, flag) != (INTACT, RESCUE, SUPPORTED):
            yield "INCONSISTENT_SPLICE_SUPPORT"
        if tag == CANDIDATE and label != UNKNOWN:
            yield "FORCED_CRYPTIC_CALL"


def _read(path, method, validate):
    """Retain row-level diagnostics. Never resolve duplicate predictions by order."""
    required = TRUTH if method == "truth" else PREDICTION
    rows, duplicates = {}, set()
    problems = Counter()
    count = 0

    def issue(code, line):
        problems[code] += 1
        validate(method, code, "valid", f"line {line}", f"{path}#L{line}")

    try:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t", strict=True)
            columns = next(reader, [])
            if not set(required) <= set(columns) or len(columns) != len(set(columns)):
                issue("INVALID_HEADER", 1)
            else:
                for cells in reader:
                    count += 1
                    if len(cells) != len(columns):
                        issue("MALFORMED_ROW", reader.line_num)
                        continue
                    row = dict(zip(columns, cells))
                    key = tuple(row[field] for field in KEY)
                    if any(not k.strip() or k.strip() != k or k == "." for k in key):
                        issue("INVALID_KEY", reader.line_num)
                        continue
                    if key in rows:
                        duplicates.add(key)
                        issue("DUPLICATE_KEY", reader.line_num)
                    else:
                        rows[key] = row
                    if any(not row[field].strip() for field in required):
                        issue("EMPTY_REQUIRED_FIELD", reader.line_num)
                    for error in _errors(method, row):
                        issue(error, reader.line_num)
    except (OSError, csv.Error, UnicodeError) as exc:
        validate(method, "READ_ERROR", "readable", str(exc), str(path))
    validate(method, "row_errors", 0, sum(problems.values()), str(path))
    validate(method, "duplicate_keys", 0, len(duplicates), str(path))
    return rows, duplicates, count


def _site(method, key, expected, prediction, duplicate, tier1b=False):
    label = prediction.get("label", ".")
    tag = prediction.get("mechanism_tag", ".")
    flag = prediction.get("splice_flag", ".")
    truth = expected.get("expected_label", ".")
    mechanism = expected.get("expected_mechanism", ".")
    expected_flag = expected.get("expected_splice_flag", ".")
    group = expected.get("class_id", ".")
    if duplicate:
        status = "DUPLICATE_KEY"
    elif not expected:
        status = "EXTRA_PREDICTION"
    elif not prediction:
        status = "MISSING_PREDICTION"
    elif label not in LABELS:
        status = "INVALID_LABEL"
    elif truth != label:
        status = "LABEL_MISMATCH"
    else:
        status = "AGREE"
    correct = status == "AGREE"
    exact = (correct and mechanism in {".", tag} and expected_flag in {".", flag}
             and (group == "8" or flag != SUPPORTED))
    if group == "8":
        exact = exact and tag == RESCUE and flag == SUPPORTED
    if group == "11":
        exact = exact and tag == CANDIDATE
    reason = GAP_REASONS.get(group, ".") if tier1b else "."
    reason_correct = int(reason == prediction.get("reason_code")) if reason != "." else "."
    if reason_correct == 0:
        exact = False
        if correct:
            status = "GAP_REASON_MISMATCH"
    elif correct and not exact:
        status = "MECHANISM_OR_FLAG_MISMATCH"
    usable = bool(expected and prediction and not duplicate)
    redline = int(exact) if group in MANDATORY else "."
    values = (method, *key, group, truth, label, mechanism, tag,
              prediction.get("reason_code", "."), flag, int(correct), int(exact),
              int(usable and truth == LOF and label == INTACT),
              int(usable and truth == LOF and label == COPY),
              int(usable and label in {GAP, UNKNOWN}), redline, status,
              expected.get("strand", "."), reason, reason_correct,
              int(usable and group == "12" and label == INTACT))
    return dict(zip(SITE, values, strict=True))


def _metrics(method, kind, name, rows):
    def metric(metric_id, n, total):
        return (method, kind, name, metric_id, n, total, *_ratio(n, total))

    lof = [s for s in rows if s["expected_label"] == LOF]
    intact = [s for s in rows if s["expected_label"] == INTACT]
    copy = [s for s in rows if s["expected_label"] == COPY]
    mandatory = [s for s in rows if s["redline_pass"] != "."]
    ordinary = [s for s in rows if s["redline_pass"] == "."]
    fr = sum(s["false_rescue"] for s in lof)
    fc = sum(s["false_compensation"] for s in lof)
    yield metric("false_rescue_rate", fr, len(lof))
    yield metric("false_compensation_rate", fc, len(lof))
    yield metric("combined_false_rescue_rate", fr + fc, len(lof))
    yield metric("abstention_rate", sum(s["abstained"] for s in rows), len(rows))
    yield metric("nonmandatory_abstention_rate", sum(s["abstained"] for s in ordinary), len(ordinary))
    yield metric("redline_failure_rate", sum(s["redline_pass"] == 0 for s in mandatory), len(mandatory))
    if any(s["strand"] in {"+", "-"} for s in rows):
        large = [s for s in rows if s["class_id"] == "12"]
        gap = [s for s in rows if s["expected_reason_code"] != "."]
        yield metric("large_loss_false_rescue_rate", sum(s["large_loss_false_rescue"] for s in large), len(large))
        yield metric("gap_reason_recall", sum(s["reason_correct"] == 1 for s in gap), len(gap))
    yield metric("label_recall", sum(s["label_correct"] for s in rows), len(rows))
    yield metric("exact_recall", sum(s["mechanism_correct"] for s in rows), len(rows))
    yield metric("lof_recall", sum(s["label_correct"] for s in lof), len(lof))
    yield metric("intact_mechanism_recall", sum(s["mechanism_correct"] for s in intact), len(intact))
    yield metric("compensation_recall", sum(s["label_correct"] for s in copy), len(copy))


def _recall(method, group, label, rows):
    hits = sum(s["label_correct"] for s in rows)
    exact = sum(s["mechanism_correct"] for s in rows)
    return (method, group, label, len(rows), hits, _ratio(hits, len(rows))[0],
            exact, _ratio(exact, len(rows))[0])


def run(truth: Path, audit: Path, baseline: Path, out: Path) -> bool:
    """Write all diagnostics before returning the combined input and safety gate."""
    out.mkdir(parents=True, exist_ok=True)
    checks, sites, matrix, metrics, recalls = [], [], [], [], []

    def validate(method, check, expected, actual, path=None, *, minimum=False):
        passed = actual >= expected if minimum else actual == expected
        status = "PASS" if passed else "FAIL"
        path = "site_scores.tsv" if path is None else os.path.relpath(path, out)
        checks.append((method, check, expected, actual, status, path))

    reference, repeated, n_truth = _read(truth, "truth", validate)
    validate("truth", "truth_rows", len(reference), n_truth, str(truth))
    groups = Counter(row["class_id"] for row in reference.values())
    tier1b = "10b" in groups or "12" in groups or any(
        "strand" in row or "run_kind" in row for row in reference.values())
    schema = TIER1B if tier1b else LEGACY
    strand_recalls = []
    if tier1b:
        kinds = {row.get("run_kind", "BLIND") for row in reference.values()}
        validate("truth", "partition_consistency", True, kinds in ({"BLIND"}, {"SMOKE"}), str(truth))
        per_strand = 1 if kinds == {"SMOKE"} else 5
        validate("truth", "expected_locus_count", len(schema)*2*per_strand, len(reference), str(truth))
        strand_counts = Counter((r["class_id"], r.get("strand")) for r in reference.values())
        for number in schema:
            for strand in ("+", "-"):
                validate("truth", f"class_{number}_strand_{strand}", per_strand,
                         strand_counts[number, strand], str(truth))
    else:
        for number in CLASSES:
            validate("truth", f"class_{number}_at_least_10", 10, groups[str(number)], str(truth),
                     minimum=True)

    for method, path in (("svlofaudit", audit), ("linear", baseline)):
        predictions, duplicates, n_rows = _read(path, method, validate)
        validate(method, "prediction_rows", n_truth, n_rows, str(path))
        validate(method, "missing_keys", 0, len(reference.keys() - predictions.keys()))
        validate(method, "extra_keys", 0, len(predictions.keys() - reference.keys()))
        scored = []
        counts = Counter()
        for key in sorted(reference.keys() | predictions.keys()):
            duplicate = key in repeated or key in duplicates
            site = _site(method, key, reference.get(key, {}),
                         {} if duplicate else predictions.get(key, {}), duplicate, tier1b)
            sites.append(site.values())
            if key in reference:
                scored.append(site)
                counts[site["expected_label"], site["predicted_label"]] += 1
        matrix.extend((method, a, b, counts[a, b]) for a in LABELS for b in LABELS)
        metrics.extend(_metrics(method, "overall", "all", scored))
        for label in LABELS:
            rows = [s for s in scored if s["expected_label"] == label]
            metrics.extend(_metrics(method, "expected_label", label, rows))
        for number, label in schema.items():
            rows = [s for s in scored if s["class_id"] == number]
            metrics.extend(_metrics(method, "class_id", number, rows))
            recalls.append(_recall(method, number, label, rows))
        if tier1b:
            for strand in ("+", "-"):
                subset = [s for s in scored if s["strand"] == strand]
                metrics.extend(_metrics(method, "strand", strand, subset))
                for number, label in [("all", "all"), *schema.items()]:
                    rows = subset if number == "all" else [s for s in subset if s["class_id"] == number]
                    summary = _recall(method, number, label, rows)
                    strand_recalls.append((method, strand, *summary[1:]))
        if method == "svlofaudit":
            if tier1b:
                validate(method, "gap_reason_failures", 0, sum(s["reason_correct"] == 0 for s in scored))
                validate(method, "large_loss_false_rescues", 0, sum(s["large_loss_false_rescue"] for s in scored))
                validate(method, "strand_mismatches", 0, sum(
                    pred["ref_strand"] != reference[k].get("strand") for k, pred in predictions.items()
                    if k in reference and "ref_strand" in pred))
            validate(method, "false_rescues", 0, sum(s["false_rescue"] for s in scored))
            validate(method, "false_compensations", 0, sum(s["false_compensation"] for s in scored))
            validate(method, "redline_failures", 0, sum(s["redline_pass"] == 0 for s in scored))
            validate(method, "unsupported_splice_rescues", 0,
                     sum(s["class_id"] != "8" and s["splice_flag"] == SUPPORTED for s in scored))
    _write(out / "site_scores.tsv", SITE, sites)
    _write(out / "metrics.tsv", METRIC, metrics)
    _write(out / "confusion.tsv", ("method", "expected_label", "predicted_label", "count"), matrix)
    _write(out / "class_recall.tsv", RECALL, recalls)
    if tier1b:
        _write(out / "strand_recall.tsv", ("method", "strand", *RECALL[1:]), strand_recalls)
    _write(out / "validation.tsv", VALIDATION, checks)
    return all(row[4] == "PASS" for row in checks)


def _demo_rows(path, required):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t", strict=True)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or not set(required) <= set(fields):
            raise ValueError(f"Invalid demo header in {path}")
        for row in reader:
            if None in row or any(not (row[f] or "").strip() for f in required):
                raise ValueError(f"Malformed demo row in {path} at {reader.line_num}")
            key = tuple(row[f] for f in KEY)
            if key in rows or any(k.strip() != k or k == "." for k in key):
                raise ValueError(f"Duplicate or invalid event in {path}: {key}")
            rows[key] = row
    return rows


def demo(truth: Path, audit: Path, out: Path) -> bool:
    """Exact fixture comparison. No calls to the decision engine or Tier 1 class mapping."""
    from .provenance import checksums, digest

    names = ("label", "mechanism_tag", "splice_flag", "reason_code")
    expected = ("expected_label", "expected_mechanism", "expected_splice_flag", "expected_reason_code")
    try:
        ref = _demo_rows(truth, (*KEY, *expected))
        obs = _demo_rows(audit, (*KEY, *names))
    except csv.Error as exc:
        raise ValueError(f"Invalid demo TSV: {exc}") from exc
    if not ref or any(r["expected_label"] not in LABELS for r in ref.values()):
        raise ValueError("Expected at least one event with a valid label for each row")
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError("Use a fresh score directory")
    sites = []
    for key in sorted(ref.keys() | obs.keys()):
        target = tuple(ref.get(key, {}).get(f, ".") for f in expected)
        seen = tuple(obs.get(key, {}).get(f, ".") for f in names)
        if key not in ref:
            status = "UNEXPECTED"
        elif key not in obs:
            status = "MISSING"
        else:
            status = "PASS" if all(t == "*" or t == s for t, s in zip(target, seen)) else "MISMATCH"
        sites.append((*key, *target, *seen, status))
    hits = sum(r[-1] == "PASS" for r in sites)
    _write(out / "site_scores.tsv", (*KEY, *expected, *names, "status"), sites)
    _write(out / "metrics.tsv", ("metric", "numerator", "denominator", "rate"),
           [("demo_exact_match", hits, len(sites), f"{hits/len(sites):.10g}")])
    _write(out / "INPUT_MANIFEST.tsv", ("role", "path", "sha256"),
           [(role, path, digest(path)) for role, path in (("truth", truth), ("audit", audit))])
    checksums(out)
    print(f"Demo exact matches {hits}/{len(sites)}")
    return hits == len(sites)
