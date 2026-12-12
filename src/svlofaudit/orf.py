"""Single-event, nucleotide-level reconstruction for collinear Tier 1 windows.

The trusted inputs are reference CDS blocks, nucleotide sequences, and reported
breakpoints. Unmodelled differences fail closed. No edits are written to source.
"""
from ._compat import zip
from itertools import product
import re
from .io import seqhash

CODE = dict(zip(map("".join, product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR"
                "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG", strict=True))


def translate(cds):
    return "".join(CODE.get(cds[i:i+3], "X") for i in range(0, len(cds)-2, 3))


def join(seq, blocks):
    return "".join(seq[a:b] for a, b in blocks)


def reference(ref, blocks):
    protein = translate(join(ref, blocks))
    if not (protein.startswith("M") and protein.endswith("*") and
            "*" not in protein[:-1] and "X" not in protein and sum(b-a for a, b in blocks) % 3 == 0):
        raise ValueError("Invalid complete reference ORF")
    return protein[:-1]


def inspect(seq, blocks, ref_nt):
    cds = join(seq, blocks)
    pep = translate(cds)
    aligned = len(cds) % 3 == 0
    stop = aligned and pep.endswith("*")
    stops = [i for i, aa in enumerate(pep) if aa == "*" and (not stop or i < len(pep)-1)]
    terminal = bool(stops and (stops[0]*3 >= sum(b-a for a, b in blocks[:-1])))
    loss = max(0, ref_nt-len(cds)) / max(1, ref_nt-3)
    fields = dict(cds_nt=len(cds), net_delta_nt=len(cds)-ref_nt, loss_fraction=loss,
                  start_ok=cds.startswith("ATG"), stop_ok=stop, unresolved_frameshifts=int(not aligned),
                  internal_stop_count=len(stops), first_ptc_codon0=stops[0] if stops else None,
                  critical_exons_total=len(blocks), critical_exons_lost=sum(a == b for a, b in blocks),
                  terminal_uncertain=terminal, nmd_status="TERMINAL_REVIEW" if terminal else "NOT_INFERRED",
                  utr3_nt=None, utr3_intron_count=None, cds_sha256=seqhash(cds), peptide_sha256=seqhash(pep),
                  intact=bool("X" not in pep and not stops and cds.startswith("ATG") and stop
                              and all(a < b for a, b in blocks)))
    return fields, cds, pep


def global_interval(win, a, b):
    if win["strand"] == "+":
        return win["query_start0"]+a, win["query_start0"]+b
    return win["query_end0"]-b, win["query_end0"]-a


def gap_counts(seq, body, breaks, radius):
    """Union of body and breakpoint neighborhoods. Never double-count overlapping Ns."""
    ranges = [body, *((p-radius, p+radius) for p in breaks)]
    right = total = 0
    for a, b in sorted(ranges):
        a, b = max(0, a, right), min(len(seq), b)
        if b > a:
            total += seq.count("N", a, b)
            right = b
    return seq.count("N"), total


def overlaps(blocks, x, y):
    return any(x < b and y > a for a, b in blocks)


def effective_edit(ref, x, y, alt, blocks, limit):
    """Find right/left-equivalent deletion representations preserving coding and splice cores."""
    if alt or y <= x or not overlaps(blocks, x, y):
        return x, y, 0
    left = max(0, x-limit)
    right = min(len(ref), y+limit)
    deleted = ref[left:x]+ref[y:right]
    for distance in range(limit, 0, -1):
        for step in (distance, -distance):
            a, b = x+step, y+step
            if not left <= a < b <= right:
                continue
            if any(a < end+2 and b > start-2 for start, end in blocks):
                continue
            if ref[left:a]+ref[b:right] == deleted:
                return a, b, step
    return x, y, 0


def paired_distance(old, alt):
    """Require two observable opposing single-base edits, not just a net 3n change."""
    if len(old) != len(alt) or len(old) < 3 or old == alt:
        return None
    if old[:-1] == alt[1:] and old[0] != alt[0] and old[-1] != alt[-1]:
        return len(old)-1
    if old[1:] == alt[:-1] and old[0] != alt[0] and old[-1] != alt[-1]:
        return len(old)-1
    return None


def reconstruct(locus, win, ref, cfg):
    if "background" in cfg and len(ref) >= 2*cfg["background"]["boundary_bp"]:
        from .edits import transfer
        return transfer(locus, win, ref, cfg)
    # Exact-only path for very short models without two measurable contexts.
    seq, base = win["seq"], win["ref_start0"]
    blocks = locus["exons"]
    start, end = blocks[0][0], blocks[-1][1]
    delta = len(seq)-(win["ref_end0"]-base)
    x, y = locus["ref_start0"], locus["ref_end0"]
    a, b = x-base, y-base+delta
    lo, hi = start-base, end-base+delta
    body = (lo, hi)
    window_gap, locus_gap = gap_counts(seq, body, (a, b), cfg["windows"]["locus_gap_flank_bp"])
    state = dict(window_gap_bp=window_gap, locus_gap_bp=locus_gap, body=body, breaks=(a, b),
                 resolved=False, error="UNVERIFIED_EVENT_CONTEXT")
    if not (start <= x <= y <= end and 0 <= lo <= a <= b <= hi <= len(seq)):
        return state
    if seq[lo:a] != ref[start:x] or seq[b:hi] != ref[y:end]:
        return state
    alt, old = seq[a:b], ref[x:y]
    if old == alt or any(c not in "ACGT" for c in alt):
        return state
    # A disjoint secondary locus is assessed separately by copies.py.
    u, v, shift = effective_edit(ref, x, y, alt, blocks, cfg["orf"]["max_breakpoint_shift_bp"])
    offset = sum(max(0, min(x, j)-i) for i, j in blocks)
    edit = dict(cds_offset0=offset, ref_start0=x, ref_end0=y, effective_ref_start0=u, effective_ref_end0=v,
                ref_seq=old or ".", alt_seq=alt or ".", delta_nt=delta, shift_bp=shift,
                equivalent_allele=int(shift != 0), edit_type=locus["svtype"],
                distance_cds_nt=paired_distance(old, alt),
                microhomology_bp=abs(shift) if shift else None,
                **dict(zip(("query_start0", "query_end0"), global_interval(win, a, b))))
    inside = any(i <= u and v <= j and (v > u or i < u < j) for i, j in blocks)
    noncoding = any(j <= u and v <= k for (_, j), (k, _) in zip(blocks, blocks[1:]))
    if not (inside or noncoding):
        return dict(state, edit=edit, error="COMPLEX_BOUNDARY", context_verified=True)
    if u == v and any(u in exon for exon in blocks):
        return dict(state, edit=edit, error="INSERTION_AT_EXON_EDGE")
    mapped = []
    for i, j in blocks:
        if j <= u:
            mapped.append((i-base, j-base))
        elif i >= v:
            mapped.append((i-base+delta, j-base+delta))
        else:
            mapped.append((i-base, j-base+delta))
    if any(i > j for i, j in mapped):
        return state
    loss = any(i == j for i, j in mapped)
    distance = edit["distance_cds_nt"]
    is_paired = (distance is not None and distance <= cfg["orf"]["max_compensatory_distance_cds_nt"])
    inversion = (len(old) > 1 and old.translate(str.maketrans("ACGT", "TGCA"))[::-1] == alt)
    simple = not old or not alt
    mechanism = None
    if shift:
        mechanism = "breakpoint_shift_artifact"
    elif noncoding:
        mechanism = "intronic_or_utr_benign"
    elif not loss and not inversion and (simple or is_paired) and delta % 3 == 0:
        mechanism = "inframe_or_compensatory_indel"
    return dict(state, resolved=True, error=None, edit=edit, shift=shift, blocks=mapped,
                putative=mechanism, inversion=inversion, lost_exon=loss, coding=inside)


def explained_frameshifts(hit, state, cfg):
    """Match both miniprot frame operations to a verified opposing DNA edit pair.

    CIGAR F consumes only genomic bases. G consumes a partial genomic codon
    and one protein residue. Check positions in *reference* coding coordinates.
    """
    edit = state.get("edit", {})
    distance = edit.get("distance_cds_nt")
    if (hit.get("frameshifts") != 2 or distance is None or
            distance > cfg["orf"]["max_compensatory_distance_cds_nt"] or
            state.get("putative") != "inframe_or_compensatory_indel" or edit.get("delta_nt") != 0):
        return False
    ref_pos = 3*hit["target_start0"]
    operations = []
    for n, code in re.findall(r"([0-9]+)([A-Z])", hit["cigar"]):
        n = int(n)
        if code in ("M", "I"):
            ref_pos += 3*n
        elif code in ("U", "V"):
            ref_pos += 3
        elif code in ("F", "G"):
            operations.append((ref_pos, n if code == "F" else n-3))
            ref_pos += 3 if code == "G" else 0
        elif code not in ("D", "N"):
            return False
    if len(operations) != 2:
        return False
    (first, d1), (second, d2) = operations
    old, alt = edit["ref_seq"], edit["alt_seq"]
    expected = 1 if old[:-1] == alt[1:] else -1
    start = edit["cds_offset0"]
    return (d1 == expected and d2 == -expected and abs(first-start) <= 2
            and abs(second-start-distance) <= 2)
