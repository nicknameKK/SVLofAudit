"""A second, fail-closed measurement of the two terminal CDS boundaries.

Sequences are transcript-oriented. Each fit starts at the proposed boundary,
goes outwards and may leave distal *query* sequence unused. No translation,
projection, alternative ATG, RNA or annotation chooses a DNA coordinate.
"""
from collections import defaultdict
from itertools import groupby
from Bio import Align

FIELDS = ("edge old_query0 query_pos0 status coding_cigar external_cigar coding_gaps "
          "external_gaps coding_subs external_subs score best_positions "
          "ref_width_coding ref_width_external coding_delta paired").split()


def _aligner():
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 1, -2
    al.open_gap_score, al.extend_gap_score = -4, -1
    if hasattr(al, "open_right_insertion_score"):
        al.open_right_insertion_score = al.extend_right_insertion_score = 0
    else:
        al.target_right_open_gap_score = al.target_right_extend_gap_score = 0
    return al


def _seeds(text, flank, width, margin):
    """Two disjoint reference words per side, never truncate a repetitive list."""
    hits = defaultdict(set)
    for i in range(0, len(flank)-width+1, width//2):
        word = flank[i:i+width]
        j = text.find(word)
        n = 0
        while j >= 0:
            n += 1
            if n > 256:
                return set()
            for k in range(j-i-margin, j-i+margin+1):
                hits[k].add(i)
            j = text.find(word, j+1)
    return {k for k, votes in hits.items() if max(votes)-min(votes) >= width}


def _trace(al, ref, query, *, coding=False):
    # Test all tied optima for a conserved triplet without enumerating
    # exponentially many gap placements. Fixing three matches must cost
    # exactly zero relative to the unrestricted optimum at this same q.
    if (coding and ref[:3] == query[:3] and len(query)>3 and
            3*al.match_score+al.score(ref[3:],query[3:]) == al.score(ref,query)):
        path = [[0,0]]+(al.align(ref[3:],query[3:])[0].coordinates.T+3).tolist()
    else:
        path = al.align(ref, query)[0].coordinates.T.tolist()
    ops = []
    for (a, b), (i, j) in zip(path, path[1:]):
        if a == len(ref):
            break  # Free distal query overhang
        if i == a:
            ops.extend("I"*(j-b))
        elif j == b:
            ops.extend("D"*(i-a))
        else:
            ops.extend("=" if x == y else "X" for x,y in zip(ref[a:i], query[b:j]))
    runs = [(op, len(list(group))) for op, group in groupby(ops)]
    g = [n for op,n in runs if op in "DI"]
    return dict(cigar="".join(f"{n}{op}" for op,n in runs),
                gaps=sum(g), longest=max(g, default=0), subs=ops.count("X"),
                delta=ops.count("I")-ops.count("D"), exact=ops[:3]==["="]*3,
                clean=not set(query[:len(ref)+ops.count("I")-ops.count("D")])-set("ACGT"))


def fit(coding, outer, dna, start, cfg):
    """coding and outer both read away from the boundary. Return an interbase position."""
    policy = cfg["background"]
    limit = cfg["cds_edges"]["max_gap_bp"]
    margin = 2*limit
    width = policy["word_bp"]
    info = dict(ref_width_coding=len(coding), ref_width_external=len(outer))
    def veto(code):
        return None, dict(info, status=code)
    if min(len(coding), len(outer)) < 2*width or set(coding+outer)-set("ACGT"):
        return veto("SHORT_OR_UNCERTAIN_CONTEXT")
    sense = dna if start else dna[::-1]
    n = len(sense)
    candidates = _seeds(sense, coding, width, margin)
    candidates &= {n-j for j in _seeds(sense[::-1], outer, width, margin)}
    if not candidates or len(candidates) > 512:
        return veto("INSUFFICIENT_OR_REPETITIVE_SEEDS")
    def pieces(q):
        return sense[q:q+len(coding)+margin], sense[max(0,q-len(outer)-margin):q][::-1]
    al = _aligner()
    scores = {}
    for q in sorted(candidates):
        if not len(outer)-margin <= q <= n-len(coding)+margin:
            continue
        c, e = pieces(q)
        scores[q] = int(al.score(coding, c)+al.score(outer, e))
    if not scores:
        return veto("TRUNCATED_CONTEXT")
    top = max(scores.values())
    best = [q for q, score in scores.items() if score == top]
    info.update(score=top, best_positions=len(best))
    # Local interbase ties can be the same insertion assigned to either
    # flank. A separated competitor is never resolved using a start/stop.
    if top <= 0 or any(abs(q-best[0]) > margin and score >= .95*top
                       for q,score in scores.items()):
        return veto("COMPETING_ENDPOINTS")
    if best[-1]-best[0] > limit:
        return veto("AMBIGUOUS_BOUNDARY")
    matches = []
    for q in best:
        c,e = pieces(q)
        inner = _trace(al, coding, c, coding=True)
        if inner["exact"]:
            matches.append((q,inner,_trace(al, outer, e)))
    if len(matches) != 1:
        return veto("AMBIGUOUS_BOUNDARY" if matches else "HOMOLOGOUS_CODON_NOT_INTACT")
    q, inner, external = matches[0]
    info.update(coding_delta=inner["delta"])
    for side, fit, fragment, tolerance in (
        ("coding",inner,coding,policy["max_coding_mismatch"]),
        ("external",external,outer,policy["max_flank_mismatch"])):
        for k in ("cigar", "gaps", "subs"):
            info[side+"_"+k] = fit[k]
        if not fit["clean"] or fit["longest"] > limit or fit["gaps"] > margin:
            return veto("GAP_OR_UNCERTAIN_BASES")
        if fit["subs"]+fit["gaps"] > tolerance*len(fragment):
            return veto("EXCESS_EDIT_DISTANCE")
    return (q if start else n-q), dict(info, status="PLACED")


def recover(ref, win, blocks, x, y, old_pair, cfg):
    from .orf import global_interval
    n = cfg["background"]["boundary_bp"]
    a,b = blocks[0]
    c,d = blocks[-1]
    sides = []
    for start, at, old, low, high in (
            (True, a, old_pair[0], max(0,a-n), min(a+n,b)),
            (False,d, old_pair[1], max(c,d-n), min(len(ref),d+n))):
        if y < at:
            low = max(low, y)
        elif x > at:
            high = min(high, x)
        else:
            low = high = at  # Never reconstruct an endpoint cut by the SV.
        left, right = ref[low:at][::-1], ref[at:high]
        coding, outer = (right,left) if start else (left,right)
        codon = coding[:3] if start else coding[:3][::-1]
        if codon not in (("ATG",) if start else ("TAA","TAG","TGA")):
            q, info = None, dict(status="NO_INTACT_REFERENCE_TRIPLET")
        else:
            q, info = fit(coding, outer, win["seq"], start, cfg)
        if q is not None and old is not None and abs(q-old) > 2*cfg["cds_edges"]["max_gap_bp"]:
            q,info["status"] = None,"DISPLACED_LEGACY_ENDPOINT"
        def position(pos):
            return None if pos is None else global_interval(win,pos,pos)[0]
        info.update(edge="START" if start else "STOP",old_query0=position(old),query_pos0=position(q))
        sides.append((q,info))
    (lo, first), (hi, last) = sides
    paired = (None not in (lo,hi) and lo < hi and
              any(row["coding_gaps"] or row["external_gaps"] for _,row in sides))
    first["paired"] = last["paired"] = int(paired)
    return ((lo,hi) if paired else None), [first,last]


def terminal_triplet(expected, actual, trace, start):
    """Cross-check a single whole codon indel against the full terminal exon.

    Never change or trim the translated query. No tolerance for a residual
    frameshift, a missing opposite edge, or an indel crossing either end.
    """
    delta = len(actual)-len(expected)
    if abs(delta) != 3 or delta != trace["coding_delta"] or trace["coding_gaps"] != 3:
        return None
    if not start:
        expected,actual = expected[::-1],actual[::-1]
    short,long = (expected,actual) if delta > 0 else (actual,expected)
    if short[:3] != long[:3] or short[-6:] != long[-6:]:
        return None
    distances = [sum(a!=b for a,b in zip(short,long[:k]+long[k+3:]))
                 for k in range(3, min(50, len(short)-6)+1)]
    if not distances:
        return None
    return min(distances)
