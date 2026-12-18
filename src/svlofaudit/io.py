"""Normalized input and strand-aware transcript models. Input files are never indexed in place."""
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote
from ._compat import is_relative_to

# Sequence alleles from large deletions exceed Python's default 128 KiB field.
csv.field_size_limit(max(csv.field_size_limit(), 64 * 1024 * 1024))
KEY = ("sv_id", "ref_gene_id", "query_assembly")


def key(row):
    return {k: row[k] for k in KEY}


ID_POLICY = "sha256-json-utf8-96-v1"


def event_key(row):
    parts = tuple(row[k] for k in KEY)
    if any(not isinstance(x, str) or x.strip() in ("", ".") for x in parts):
        raise ValueError(f"Invalid event key: {parts!r}")
    return parts


def event_id(row, prefix="L"):
    # A JSON array preserves embedded separators and the original Unicode code points.
    msg = json.dumps(event_key(row), ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return prefix + hashlib.sha256(msg).hexdigest()[:24]


def canonical(rows):
    """Order by the original natural key. Never choose a colliding hash by position."""
    ordered = sorted(rows, key=event_key)
    identifiers = set()
    for row in ordered:
        token = event_id(row)
        if token in identifiers:
            raise ValueError(f"Duplicate event or event hash collision: {event_key(row)!r}")
        identifiers.add(token)
    return ordered


def seqhash(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def read_rows(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as fp:
        yield from csv.DictReader(fp, delimiter="\t", strict=True)


def write(path, rows, columns=()):
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    names = list(dict.fromkeys([*columns, *(k for r in rows for k in r)]))
    with path.open("x", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, names, restval=".", delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: "." if v is None or v == "" else int(v) if isinstance(v, bool) else
                        json.dumps(v, separators=(",", ":")) if isinstance(v, (list, dict, tuple)) else v
                        for k, v in r.items()})


def fasta(path):
    """Keep line fragments only for the contig currently being read."""
    records = {}
    name = None
    parts = []
    # Avoid allocating a full filesystem block per FASTA on shared storage.
    with path.open(buffering=256 * 1024) as fp:
        for lineno, s in enumerate(fp, 1):
            if s.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                    parts = []
                header = s[1:].split(None, 1)
                if not header:
                    raise ValueError(f"{path}:{lineno}: missing contig name")
                name = header[0]
                if name in records:
                    raise ValueError(f"Duplicate contig {name}")
            else:
                s = s.strip()
                if not s:
                    continue
                if name is None:
                    raise ValueError(f"{path}:{lineno}: sequence before FASTA header")
                parts.append(s.upper())
    if name is not None:
        records[name] = "".join(parts)
    if not records or not all(records.values()):
        raise ValueError(f"Missing sequence in {path}")
    return records


_COMPLEMENT = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")


def revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _flip(blocks, length):
    return [(length-b, length-a) for a, b in reversed(blocks)]


def orient(locus, ref, win, *, reverse_cache=None):
    """Return transcript-oriented copies, keeping absolute query bounds genomic.

    Input windows have already been oriented to the *reference chromosome*.
    Only the reference gene strand determines whether a second flip is needed.
    The original ref_strand and anchor IDs are kept for provenance.
    A run-local cache can share reverse contigs, never event-specific data.
    """
    loc, window = dict(locus), dict(win)
    if loc["ref_strand"] == "+":
        return loc, ref, window
    if loc["ref_strand"] != "-":
        raise ValueError("Missing reference strand")
    n = len(ref)
    for name in ("exons", "utr3"):
        loc[name] = _flip(loc.get(name, []), n)
    for row in (loc, window):
        if row.get("ref_start0") is not None and row.get("ref_end0") is not None:
            row["ref_start0"], row["ref_end0"] = n-row["ref_end0"], n-row["ref_start0"]
    for field in ("allele_ref","allele_alt"):
        if field in loc:
            loc[field] = revcomp(loc[field])
    if "gap_left_seq" in window:
        window["gap_left_seq"], window["gap_right_seq"] = (revcomp(window["gap_right_seq"]),
                                                          revcomp(window["gap_left_seq"]))
    if window.get("seq"):
        window["seq"] = revcomp(window["seq"])
    if window.get("strand") in ("+", "-"):
        window["strand"] = "-" if window["strand"] == "+" else "+"
    if reverse_cache is None:
        return loc, revcomp(ref), window
    chrom = loc["ref_contig"]
    if chrom not in reverse_cache or reverse_cache[chrom][0] is not ref:
        reverse_cache[chrom] = (ref, revcomp(ref))
    return loc, reverse_cache[chrom][1], window


def _partial(attrs):
    return (attrs.get("partial", "").lower() in {"true", "1", "yes"} or
            any("." in attrs.get(k, "").split(",") for k in ("start_range", "end_range")))


def _read_gff(path):
    parents, tx_strand = defaultdict(set), {}
    features = defaultdict(lambda: defaultdict(list))
    labels = {"cds": "CDS", "exon": "exon", "utr": "UTR", "three_prime_utr": "utr3",
              "3utr": "utr3", "3_prime_utr": "utr3", "three_prime_untranslated_region": "utr3"}
    with path.open(encoding="utf-8") as fp:
        for lineno, line in enumerate(fp, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            cells = line.rstrip("\r\n").split("\t")
            if len(cells) != 9:
                raise ValueError(f"Invalid GFF3 record on line {lineno}")
            chrom, _, feature, a, b, _, strand, phase, attributes = cells
            feature = feature.lower()
            if feature not in labels and feature not in {"transcript", "mrna"}:
                continue
            attrs = dict(kv.split("=", 1) for kv in attributes.split(";") if "=" in kv)
            ids = [unquote(s) for s in attrs.get("Parent", "").split(",") if s]
            if feature in ("transcript", "mrna"):
                tx = unquote(attrs["ID"])
                if (chrom, tx) in tx_strand and tx_strand[chrom, tx] != strand:
                    raise ValueError(f"Conflicting transcript strands: {tx}")
                tx_strand[chrom, tx] = strand
                if _partial(attrs):
                    features[chrom, tx]["_partial"] = True
                for gene in ids:
                    parents[chrom, gene].add(tx)
            else:
                for tx in ids:
                    features[chrom, tx][labels[feature]].append((int(a)-1, int(b), strand, phase))
                    if feature == "cds" and _partial(attrs):
                        features[chrom, tx]["_partial"] = True
    return parents, tx_strand, features


def _representatives(inputs, settings):
    if settings.get("policy", "representative_then_longest_cds") != "representative_then_longest_cds":
        raise ValueError("Unknown isoform selection policy")
    path = inputs/settings.get("representatives", "representatives.tsv")
    if not is_relative_to(path.resolve(), inputs.resolve()):
        raise ValueError("Representative list must be within the input directory")
    requested = {}
    if not path.is_file():
        if path.exists():
            raise ValueError(f"Expected a file: {path}")
        return requested
    with path.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp, delimiter="\t", strict=True)
        if not {"ref_gene_id", "ref_transcript_id"} <= set(reader.fieldnames or ()):
            raise ValueError(f"Invalid representative list header: {path}")
        for row in reader:
            gene, tx = row["ref_gene_id"], row["ref_transcript_id"]
            if any(not t or t.strip() != t or t == "." for t in (gene, tx)) or gene in requested:
                raise ValueError(f"Invalid or duplicate representative for gene {gene}")
            requested[gene] = tx
    return requested


# These columns are computed from the selected reference transcript only. Never
# import a claimed phase decision from an input candidate row.
PHASE_FIELDS = (
    "ref_phase_status", "ref_phase_original", "ref_phase_inferred", "ref_phase_reason",
    "ref_phase_offset", "ref_phase_clean_frames", "ref_phase_attempts", "ref_phase_input_blocks",
)


def phase_fields(row):
    return {name: row.get(name) for name in PHASE_FIELDS}


class ReferenceModelError(ValueError):
    """A local model failure. Keep this key as UNRESOLVED in batch runs."""

    def __init__(self, reason, detail):
        self.reason = reason
        super().__init__(detail)


def _phases(blocks, offset=0):
    """GFF3 phases on *original* CDS intervals in transcript order."""
    consumed = 0
    phases = []
    for a, b in blocks:
        phases.append(str((offset-consumed) % 3))
        consumed += b-a
    return phases


def _model(tx, tx_features, tx_strand, contig_size, *, check_phase=True):
    raw = sorted(tx_features.get("CDS", ()))
    if not raw:
        raise ValueError(f"No coding blocks: {tx}")
    strand = raw[0][2]
    if strand not in ("+", "-") or tx_strand not in (None, ".", strand):
        raise ValueError(f"Unresolved transcript strand: {tx}")
    if any(direction != strand or not 0 <= a < b <= contig_size for a, b, direction, _ in raw):
        raise ValueError(f"Invalid CDS coordinates or strand: {tx}")
    exons = [(a, b) for a, b, _, _ in raw]
    if any(a < prev for (_, prev), (a, _) in zip(exons, exons[1:])):
        raise ValueError(f"Overlapping coding blocks: {tx}")
    if check_phase:
        ordered = raw if strand == "+" else raw[::-1]
        if [r[3] for r in ordered] != _phases([r[:2] for r in ordered]):
            raise ValueError(f"Invalid CDS phase: {tx}")
        if sum(b-a for a, b in exons) % 3:
            raise ValueError(f"Incomplete coding blocks: {tx}")
    # Keep only exonic sequence past the stop in transcript order. All blocks
    # returned here are still on the original forward reference.
    for kind, source in (("utr3", "ANNOTATED_3UTR"), ("UTR", "ANNOTATED_UTR"),
                         ("exon", "INFERRED_FROM_EXONS")):
        segments = []
        for a, b, direction, _ in sorted(tx_features.get(kind, ())):
            if direction not in (strand, ".") or not 0 <= a < b <= contig_size:
                raise ValueError(f"Invalid UTR/exon coordinates or strand: {tx}")
            if strand == "+":
                a = max(a, exons[-1][1])
            else:
                b = min(b, exons[0][0])
            if b > a:
                if segments and a <= segments[-1][1]:
                    segments[-1] = (segments[-1][0], max(segments[-1][1], b))
                else:
                    segments.append((a, b))
        if segments:
            return strand, exons, segments, source
    return strand, exons, [], "UNANNOTATED"


def _frame_trial(cds, offset, first_bp):
    """Only the 5' overhang may be skipped. The original 3' end is fixed."""
    from .orf import translate
    dna = cds[offset:]
    pep = translate(dna)
    triplets = len(dna) % 3 == 0
    ends = triplets and pep.endswith("*")
    internal = pep.count("*") - int(ends)
    faults = []
    if first_bp <= offset:
        faults.append("LOSS_OF_FIRST_CDS")
    if not triplets:
        faults.append("NON_TRIPLET")
    if not dna.startswith("ATG"):
        faults.append("NO_ATG")
    if not ends:
        faults.append("NO_IN_FRAME_STOP")
    if internal:
        faults.append("INTERNAL_STOP")
    if set(cds) - set("ACGT"):
        faults.append("AMBIGUOUS_DNA")
    return dict(offset=offset, nt=len(dna), start=dna[:3], end=dna[-3:], internal_ptc=internal,
                clean=not faults, failures=faults)


def prepare_reference(row, ref, tx_features, tx_strand, cfg):
    """Verify one preselected transcript. Return peptide and annotate its working row.

    A complete model requires both coherent phase metadata and a clean translation.
    GFF3 phase bases within the chain complete split codons. They are never clipped
    from individual downstream blocks. Only the first 0, 1 or 2 bases can be
    excluded, and only from an in-memory copy of the first coding interval.
    """
    from .orf import join, reference
    policy = (cfg or {}).get("isoforms", {}).get("phase_policy", "strict")
    if policy not in ("strict", "strict_unique_clean_orf"):
        raise ValueError(f"Unknown phase policy: {policy}")
    tx = row["ref_transcript_id"]
    row.update(dict.fromkeys(PHASE_FIELDS))
    row["ref_phase_status"] = "REJECTED"
    try:
        strand, blocks, utr3, source = _model(tx, tx_features, tx_strand, len(ref), check_phase=False)
    except ValueError as err:
        row["ref_phase_reason"] = "INVALID_GEOMETRY"
        raise ReferenceModelError("INVALID_CDS_MODEL", str(err)) from err
    ordered = sorted(tx_features["CDS"], reverse=(strand == "-"))
    declared = [r[3] for r in ordered]
    original = [r[:2] for r in ordered]
    row.update(ref_strand=strand, ref_phase_original=",".join(declared),
               ref_phase_input_blocks=original)
    if tx_features.get("_partial"):
        row["ref_phase_reason"] = "EXPLICIT_PARTIAL"
        raise ReferenceModelError("PARTIAL_REFERENCE_MODEL", f"Explicit partial CDS: {tx}")
    if set(declared) - {"0", "1", "2", "."}:
        row["ref_phase_reason"] = "INVALID_PHASE_TOKEN"
        raise ReferenceModelError("INVALID_CDS_MODEL", f"Invalid phase value: {tx}")
    # Slicing before reverse complement also works on lazy, indexed chromosomes.
    cds = join(ref, blocks)
    if strand == "-":
        cds = revcomp(cds)
    phase_error = declared != _phases(original)
    first_bp = original[0][1] - original[0][0]
    first = _frame_trial(cds, 0, first_bp)
    offset = 0
    if phase_error or not first["clean"]:
        reason = []
        if phase_error:
            reason.append("MISSING_PHASE" if "." in declared else "INCONSISTENT_PHASE")
        reason.extend(first["failures"])
        row["ref_phase_reason"] = ",".join(reason)
        code = "INVALID_CDS_MODEL" if phase_error or len(cds) % 3 else "INCOMPLETE_REFERENCE_ORF"
        if policy == "strict":
            detail = "Invalid CDS phase or length" if code == "INVALID_CDS_MODEL" else "Invalid complete reference ORF"
            raise ReferenceModelError(code, f"{detail}: {tx}")
        trials = [first, _frame_trial(cds, 1, first_bp), _frame_trial(cds, 2, first_bp)]
        clean = [item["offset"] for item in trials if item["clean"]]
        row.update(ref_phase_attempts=trials, ref_phase_clean_frames=len(clean))
        if len(clean) != 1:
            if clean:
                code = "REF_PHASE_AMBIGUOUS"
            elif phase_error or len(cds) % 3:
                code = "REF_PHASE_NO_CLEAN_ORF"
            raise ReferenceModelError(code, f"{tx}: {len(clean)} complete reference frames")
        offset = clean[0]
        if offset:
            if strand == "+":
                blocks[0] = (blocks[0][0]+offset, blocks[0][1])
            else:
                blocks[-1] = (blocks[-1][0], blocks[-1][1]-offset)
        row["ref_phase_inferred"] = ",".join(_phases(original, offset))
        status = "REF_PHASE_REINFERRED"
    else:
        status = "ORIGINAL"
    row.update(exons=blocks, utr3=utr3, utr3_source=source, ref_phase_offset=offset,
               ref_phase_status=status)
    # Verify exactly the sequence that downstream code will translate.
    return reference(cds, [(offset, len(cds))])


def parse_alleles(row):
    """Normalized, padding-free DNA. A dash denotes an empty allele. No guessing partial input."""
    keys = ("allele_ref", "allele_alt")
    if not any(k in row for k in keys):
        return
    for field in keys:
        value = row.get(field)
        if not value or value != "-" and set(value.upper()) - set("ACGTN"):
            raise ValueError(f"Invalid normalized {field}")
        row[field] = "" if value == "-" else value.upper()


def load(inputs, cfg=None, *, rejected=None):
    """Optional list of rejected keys for batch callers that emit abstentions.

    With no rejection list, fail on an unusable model rather than dropping it.
    Malformed SV keys and invalid representative requests always remain errors.
    """
    inputs = Path(inputs)
    refs, queries = fasta(inputs/"reference.fa"), fasta(inputs/"query.fa")
    parents, strands, features = _read_gff(inputs/"reference.gff3")
    requested = _representatives(inputs, (cfg or {}).get("isoforms", {}))
    loci, seen = [], set()
    for row in canonical(read_rows(inputs/"candidates.tsv")):
        parse_alleles(row)
        unique = tuple(row[k] for k in KEY)
        if unique in seen or any(not k or k.strip() in ("", ".") for k in unique):
            raise ValueError(f"Invalid or duplicate key {unique}")
        seen.add(unique)
        chrom, gene = row["ref_contig"], row["ref_gene_id"]
        original = row.get("ref_transcript_id", ".")
        all_tx = parents.get((chrom, gene), set())
        # Compatibility for a CDS-only file without transcript features.
        if not all_tx and (chrom, original) not in strands and (chrom, original) in features:
            all_tx = {original}
        coding = {tx: sum(b-a for a, b, _, _ in features[chrom, tx].get("CDS", ())) for tx in all_tx}
        coding = {tx: size for tx, size in coding.items() if size > 0}
        a, b = int(row["ref_start0"]), int(row["ref_end0"])
        if not 0 <= a <= b <= len(refs[chrom]):
            raise ValueError(f"Out-of-bounds SV {unique}")
        row.update(dict.fromkeys(PHASE_FIELDS))
        row.update(input_ref_transcript_id=original, n_isoforms_in_gene=len(all_tx),
                   n_coding_isoforms=len(coding), ref_start0=a, ref_end0=b, event=event_id(row))
        if not coding:
            if rejected is None or gene in requested:
                raise ValueError(f"No coding transcript available for {unique}")
            rejected.append(dict(row, reason_code="NO_CODING_TRANSCRIPT", ref_phase_status="REJECTED",
                                 ref_phase_reason="NO_CODING_TRANSCRIPT"))
            continue
        if gene in requested:
            tx = requested[gene]
            if tx not in coding:
                raise ValueError(f"Representative {tx} is not a coding transcript of {gene}")
            policy = "USER_REPRESENTATIVE"
        else:
            tx = min(coding, key=lambda name: (-coding[name], name))
            policy = "LONGEST_CDS"
        row.update(ref_transcript_id=tx, isoform_selection_policy=policy)
        try:
            prepare_reference(row, refs[chrom], features[chrom, tx], strands.get((chrom, tx)), cfg)
        except ReferenceModelError as err:
            if rejected is None:
                raise
            rejected.append(dict(row, reason_code=err.reason))
        else:
            loci.append(row)
    if len({identity[2] for identity in seen}) != 1:
        raise ValueError("Supply a single query assembly and at least one locus per run")
    return loci, refs, queries


def nmd_metadata(locus, blocks, model, cfg):
    """Describe the annotated 3' tail and PTC-relative extension, without inferring decay.

    Inputs are in transcript orientation. The UTR is a reference proxy, not
    measured query RNA. Missing annotations never imply a zero-length tail.
    """
    utr = locus.get("utr3", ())
    ptc = model.get("first_ptc_codon0")
    terminal = bool(model.get("terminal_uncertain"))
    status = "TERMINAL_REVIEW" if terminal else model.get("nmd_status", "NOT_INFERRED")
    metadata = dict(utr3_source=locus.get("utr3_source", "UNANNOTATED"), utr3_nt=None,
                    utr3_intron_count=None, effective_utr3_nt=None, effective_utr3_intron_count=None,
                    utr3_length_band="UNKNOWN", terminal_uncertain=terminal, nmd_status=status)
    if not utr:
        return metadata
    length = sum(b-a for a, b in utr)
    introns = len(utr)-1 + int(utr[0][0] > locus["exons"][-1][1])
    effective, downstream = length, introns
    if ptc is not None:
        stop_end = 3*(int(ptc)+1)
        consumed = 0
        coding = [(a, b) for a, b in blocks if b > a]
        for a, b in coding[:-1]:
            consumed += b-a
            downstream += int(consumed >= stop_end)
        effective += max(0, sum(b-a for a, b in coding)-stop_end)
    elif not model.get("stop_ok", True):
        effective = downstream = None
    low, high = cfg.get("plant_nmd", {}).get("long_utr_review_nt", [300, 350])
    band = ("UNKNOWN" if effective is None else "LONG" if effective > high else
            "REVIEW" if effective >= low else "SHORT")
    metadata.update(utr3_nt=length, utr3_intron_count=introns, effective_utr3_nt=effective,
                    effective_utr3_intron_count=downstream, utr3_length_band=band)
    return metadata
