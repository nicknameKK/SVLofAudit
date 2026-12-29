"""Map unique flanks to the entire target assembly and extract their inner span."""
from __future__ import annotations

import csv
from pathlib import Path
import subprocess

from .io import canonical, event_id

KEYS = ("sv_id", "ref_gene_id", "query_assembly")
ANCHOR_FIELDS = KEYS + tuple((
    "anchor_id side rank ref_contig ref_start0 ref_end0 query_contig query_start0 query_end0 "
    "strand mapq aligned_bp anchor_bp matches alignment_columns score secondary_score "
    "competitor_ratio secondary_truncated cigar raw_record_id anchor_start0 anchor_end0 "
    "chain_score chain_second_score chain_ratio status reason "
    "step_index offset_bp submitted attempted initial_reason final_step selected"
).split())
AMBIGUITY_FIELDS = ("window_id", "window_reason", "top_pair_agrees", "score_drop",
                    "emitted_hits", "configured_secondary_limit", "configured_competitor_ratio") + ANCHOR_FIELDS
_COMPLEMENT = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")


def _run(argv, stdout, stderr):
    args = [str(x) for x in argv]
    with stdout.open("w") as dst, stderr.open("w") as log:
        result = subprocess.run(args, stdin=subprocess.DEVNULL, stdout=dst, stderr=log)
    if result.returncode:
        raise RuntimeError(f"{args[0]} failed ({result.returncode}), see {stderr}")
    return dict(argv=args, returncode=result.returncode, stdout=str(stdout), stderr=str(stderr))


def _table(path, fields, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore", restval=".")
        writer.writeheader()
        writer.writerows(rows)


def _read_paf(path, anchors, queries):
    results = {name: [] for name in anchors}
    with path.open() as f:
        for line_no, line in enumerate(f, 1):
            cols = line.rstrip().split("\t")
            if len(cols) < 12:
                raise ValueError(f"{path}:{line_no}: incomplete PAF record")
            name, strand, chrom = cols[0], cols[4], cols[5]
            length, start, end = map(int, cols[1:4])
            target_len, a, b, matches, total, mapq = map(int, cols[6:12])
            if (name not in anchors or length != anchors[name]["anchor_bp"] or
                    not (0 <= start < end <= length and 0 <= a < b <= target_len) or
                    chrom not in queries or target_len != len(queries[chrom]) or
                    strand not in ("+", "-") or not 0 <= matches <= total or total < 1):
                raise ValueError(f"{path}:{line_no}: invalid anchor mapping")
            tags = {s[:2]: s[5:] for s in cols[12:]}
            results[name].append(dict(
                query_contig=chrom, query_start0=a, query_end0=b, strand=strand, mapq=mapq,
                anchor_start0=start, anchor_end0=end, aligned_bp=end-start,
                matches=matches, alignment_columns=total, score=int(tags["AS"]),
                chain_score=int(tags.get("s1", 0)), chain_second_score=int(tags.get("s2", 0)),
                cigar=tags["cg"], raw_record_id=f"anchors.paf:{line_no}",
            ))
    return results


def _evaluate(alignments, meta, cfg):
    """Flag both emitted competitors and strong competing chains suppressed in PAF."""
    settings = cfg["windows"]
    mapping = cfg["minimap2"]
    if not alignments:
        return "UNRESOLVED", "NO_ANCHOR_HIT", [dict(meta, rank=0)]
    # Keep every emitted hit for the cap and competition checks, including ties.
    hits = sorted(alignments, key=lambda h: (
        -h["score"], -h["mapq"], h["query_contig"], h["query_start0"], h["query_end0"],
        h["strand"], h["anchor_start0"], h["anchor_end0"], -h["chain_score"],
        -h["chain_second_score"], -h["matches"], h["alignment_columns"], h.get("cigar", ""),
        h.get("raw_record_id", "")))
    top = hits[0]
    ratio = hits[1]["score"]/top["score"] if len(hits) > 1 and top["score"] > 0 else None
    chain_ratio = top["chain_second_score"]/top["chain_score"] if top["chain_score"] > 0 else None
    truncated = len(hits) >= mapping["max_secondary"] + 1
    stats = dict(secondary_score=hits[1]["score"] if len(hits) > 1 else ".",
                 competitor_ratio=ratio if ratio is not None else ".",
                 chain_ratio=chain_ratio if chain_ratio is not None else ".",
                 secondary_truncated=int(truncated))
    rows = [dict(meta, rank=i, **h, **stats) for i, h in enumerate(hits, 1)]
    if truncated or any(v is not None and v >= mapping["competitor_score_ratio"]
                        for v in (ratio, chain_ratio)):
        return "AMBIGUOUS", "ANCHOR_HIT_LIMIT" if truncated else "COMPETING_ANCHORS", rows
    if top["mapq"] == 255 or top["mapq"] < settings["min_anchor_mapq"]:
        return "UNRESOLVED", "ANCHOR_MAPQ", rows
    if (top["aligned_bp"] < settings["min_anchor_coverage"] * meta["anchor_bp"] or
            top["matches"] < settings["min_anchor_identity"] * top["alignment_columns"]):
        return "UNRESOLVED", "WEAK_ANCHOR", rows
    clip = (meta["anchor_bp"] - top["anchor_end0"] if meta["side"] == "left"
            else top["anchor_start0"])
    # The unaligned tail simply becomes part of the extracted target span.
    # Independent exon and breakpoint placement must still succeed.
    if clip and not cfg.get("background", {}).get("allow_inner_clip_with_dna_reanchoring", False):
        return "UNRESOLVED", "CLIPPED_INNER_ANCHOR", rows
    return "OK", ".", rows


def _orient_pair(win, left, right, queries, limit):
    if left["query_contig"] != right["query_contig"] or left["strand"] != right["strand"]:
        return dict(win, status="UNRESOLVED", reason="DISCORDANT_ANCHORS")
    strand, chrom = left["strand"], left["query_contig"]
    first, last = (left, right) if strand == "+" else (right, left)
    a, b = first["query_end0"], last["query_start0"]
    if b <= a or b-a > limit:
        return dict(win, status="UNRESOLVED", reason="ANCHOR_ORDER" if b <= a else "WINDOW_TOO_LARGE")
    seq = queries[chrom][a:b]
    if strand == "-":
        seq = seq.translate(_COMPLEMENT)[::-1]
    return dict(win, query_contig=chrom, query_start0=a, query_end0=b, strand=strand,
                seq=seq.upper(), status="OK", reason=".")


def _offsets(opts):
    """The near-edge step still needs sequence on both sides of the event."""
    steps = opts.get("anchor_steps_bp", [opts.get("anchor_inner_offset_bp", 5000)])
    if not steps or any(type(n) is not int or n < 0 for n in steps):
        raise ValueError("Expected nonnegative integer anchor offsets")
    offsets = tuple(150 if n == 0 else n for n in steps)
    span = opts["anchor_length_bp"]
    if span <= 0 or min(offsets) < 100 or max(offsets)+span > opts["anchor_search_each_side_bp"]:
        raise ValueError("Anchor exceeds search range or leaves insufficient breakpoint context")
    if len(set(offsets)) != len(offsets):
        raise ValueError("Duplicate anchor step")
    return offsets


def _plan(locus, wid, offsets, span, size):
    # Coordinates are still on the forward reference, including for minus
    # transcripts. Place both anchors outside the whole CDS and SV union.
    start, end = locus["exons"][0][0], locus["exons"][-1][1]
    start = min(start, locus.get("ref_start0", start))
    end = max(end, locus.get("ref_end0", end))
    meta = {k: locus[k] for k in KEYS}
    for step, offset in enumerate(offsets, 1):
        a, b = start-offset, end+offset
        for side, lo, hi in (("left", a-span, a), ("right", b, b+span)):
            name = wid+side[0].upper()+("" if step == 1 else str(step))
            yield dict(meta, anchor_id=name, side=side, ref_contig=locus["ref_contig"],
                       ref_start0=lo, ref_end0=hi, anchor_bp=span, step_index=step,
                       offset_bp=offset, submitted=int(0 <= lo < hi <= size))


def _gap_context(window, queries, radius):
    """Exclude adjacent bases from projection but retain them for the N gate."""
    seq = queries[window["query_contig"]]
    a, b = window["query_start0"], window["query_end0"]
    left = seq[max(0, a-radius):a]
    right = seq[b:min(len(seq), b+radius)]
    if window["strand"] == "-":
        left, right = right.translate(_COMPLEMENT)[::-1], left.translate(_COMPLEMENT)[::-1]
    window.update(gap_left_seq=left.upper(), gap_right_seq=right.upper())


def _select(wid, plan, hits, queries, cfg):
    """Evaluate only requested sides, never looking past a competitive anchor.

    Minimap2 prefetches all physically available steps in one pass. A prefetched
    result becomes evidence only if reached in the fixed order. On failure keep
    the first reason unless a later test demonstrated ambiguity.
    """
    choices, initial, records = {}, {}, []
    ambiguous_step = None
    for meta in plan:
        side, name = meta["side"], meta["anchor_id"]
        mappings = hits.pop(name, ())
        # Both sides of a given round are evaluated before stopping.
        if ambiguous_step is not None and meta["step_index"] > ambiguous_step:
            skip = "PRIOR_AMBIGUITY"
        elif side in choices and choices[side]["status"] == "OK":
            skip = "SIDE_ALREADY_ANCHORED"
        else:
            skip = None
        if skip:
            status, reason, rows = "NOT_TRIED", skip, [dict(meta, rank=0)]
        elif not meta["submitted"]:
            status, reason, rows = "UNRESOLVED", "INSUFFICIENT_REFERENCE_FLANK", [dict(meta, rank=0)]
        else:
            status, reason, rows = _evaluate(mappings, meta, cfg)
        if status == "AMBIGUOUS":
            ambiguous_step = meta["step_index"]
        initial.setdefault(side, reason)
        for record in rows:
            record.update(status=status, reason=reason, attempted=int(skip is None),
                          initial_reason=initial[side])
        records.extend(rows)
        if side not in choices or status in ("OK", "AMBIGUOUS"):
            choices[side] = rows[0]

    left, right = choices["left"], choices["right"]
    window = dict(window_id=wid, ref_start0=left["ref_end0"], ref_end0=right["ref_start0"],
                  query_contig=".", query_start0=None, query_end0=None, strand=".", seq="",
                  left_anchor_id=left["anchor_id"], right_anchor_id=right["anchor_id"])
    failed = [r for r in (left, right) if r["status"] != "OK"]
    if failed:
        cause = min(failed, key=lambda r: r["status"] != "AMBIGUOUS")
        window.update(status=cause["status"], reason=cause["reason"])
    else:
        # Two passing anchors with discordant placement or an excessive span
        # remain unresolved. An alternate pair cannot override this conflict.
        window = _orient_pair(window, left, right, queries, cfg["windows"]["max_window_bp"])
        if window["status"] == "OK":
            _gap_context(window, queries, cfg["windows"].get("locus_gap_flank_bp", 2000))
    for record in records:
        chosen = choices[record["side"]]
        record["final_step"] = int(record["anchor_id"] == chosen["anchor_id"])
        record["selected"] = int(record is chosen and record["status"] == "OK")
    # Preserve first-hit readers while retaining the full ordered history.
    records.sort(key=lambda row: (-row["final_step"], row["step_index"], row["side"], row["rank"]))
    return window, records


def _ambiguity(window, rows, mapping):
    """Report both final flanks for ambiguous windows without changing their calls."""
    if window["status"] != "AMBIGUOUS":
        return
    final = [row for row in rows if row["final_step"]]
    best = {row["side"]: row for row in final if row["rank"] == 1}
    counts = {side: sum(1 for row in final if row["side"] == side and row["rank"] > 0)
              for side in ("left", "right")}
    agrees = "."
    if len(best) == 2:
        left, right = best["left"], best["right"]
        first, last = (left, right) if left["strand"] == "+" else (right, left)
        agrees = int(left["query_contig"] == right["query_contig"] and left["strand"] == right["strand"]
                      and first["query_end0"] < last["query_start0"])
    for row in final:
        side = row["side"]
        yield dict(row, window_id=window["window_id"], window_reason=window["reason"],
                   top_pair_agrees=agrees, emitted_hits=counts[side],
                   score_drop=best[side]["score"] - row["score"] if row["rank"] else ".",
                   configured_secondary_limit=mapping["max_secondary"],
                   configured_competitor_ratio=mapping["competitor_score_ratio"])


def run(loci: list[dict], refs: dict[str, str], queries: dict[str, str], query_path: Path,
        cfg: dict, out: Path, threads: int, *, run_aligner=None):
    """Map all potential flanks once and apply a sequential per-side policy."""
    run_aligner = _run if run_aligner is None else run_aligner
    opts, mm = cfg["windows"], cfg["minimap2"]
    offsets = _offsets(opts)
    span = opts["anchor_length_bp"]
    if not mm["secondary"] or mm["max_secondary"] < 1:
        raise ValueError("anchor competition cannot be observed with secondary alignments disabled")
    directory = out / "projections"
    directory.mkdir(parents=True, exist_ok=True)
    anchors, plans, windows, cmds = {}, {}, {}, []
    sequences = directory / "anchors.fa"
    with sequences.open("w") as f:
        for locus in canonical(loci):
            wid = event_id(locus, "W")
            key = locus.get("event", locus["sv_id"])
            if key in plans:
                raise ValueError("window IDs require unique internal event identifiers")
            ref = refs[locus["ref_contig"]]
            plan = list(_plan(locus, wid, offsets, span, len(ref)))
            plans[key] = wid, plan
            for meta in plan:
                if not meta["submitted"]:
                    continue
                name = meta["anchor_id"]
                anchors[name] = meta
                f.write(f">{name}\n{ref[meta['ref_start0']:meta['ref_end0']]}\n")
    hits = {}
    if anchors:
        raw = directory / "anchors.paf"
        argv = [mm.get("executable", "minimap2"), "-x", mm["preset"], "-c", "--secondary=yes", "--no-hash-name",
                "-N", mm["max_secondary"], "-t", max(1, threads), query_path, sequences]
        cmds.append(run_aligner(argv, raw, directory / "anchors.stderr"))
        hits = _read_paf(raw, anchors, queries)

    def records(ambiguity):
        with (directory / "windows.fa").open("w") as f:
            for key, (wid, plan) in plans.items():
                window, rows = _select(wid, plan, hits, queries, cfg)
                windows[key] = window
                if window["status"] == "OK":
                    f.write(f">{wid}\n{window['seq']}\n")
                ambiguity.writerows(_ambiguity(window, rows, mm))
                yield from rows

    evidence = out / "evidence"
    evidence.mkdir(exist_ok=True, parents=True)
    with (evidence / "anchor_ambiguity.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=AMBIGUITY_FIELDS, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore", restval=".")
        writer.writeheader()
        _table(evidence / "anchors.tsv", ANCHOR_FIELDS, records(writer))
    return windows, cmds
