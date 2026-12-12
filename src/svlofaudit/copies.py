"""Physical copy resolution. A protein best hit alone never rescues a locus."""

from .orf import global_interval


def competition(hits, cfg):
    if any(h["truncated"] for h in hits):
        return "PROJECTION_LIST_TRUNCATED"
    if len(hits) >= 2 and hits[1]["score"] >= cfg["protein"]["competing_projection_ratio"]*hits[0]["score"]:
        return "NEAR_TIED_PROJECTIONS"
    return None


def tandem(ref, exons, win, state, hits, cfg):
    """Require an exact DNA duplicate disjoint from a *sequenced* disrupted copy.

    An abrupt in-phase premature stop at the reported breakpoint and independent
    partial/full projections provide a narrow high-specificity Tier 1 witness.
    """
    seq = win["seq"]
    start, end = exons[0][0], exons[-1][1]
    gene = ref[start:end]
    lo, hi = state["body"]
    bp, _ = state["breaks"]
    matches = []
    pos = seq.find(gene)
    while pos != -1:
        matches.append(pos)
        pos = seq.find(gene, pos+1)
    if len(matches) > 1:
        return {"ambiguous": True}
    if not matches and len(hits) >= 2 and "background" in cfg:
        return _projected_tandem(ref, exons, win, state, hits, cfg)
    if not matches or matches[0] == lo:
        return None
    alt_start = matches[0]
    incomplete = {"ambiguous": False, "complete": False}
    if not (lo < bp < alt_start and seq[lo:bp] == gene[:bp-lo] and
            seq[bp:bp+3] in ("TAA", "TAG", "TGA") and alt_start+len(gene) <= hi):
        return incomplete
    bp_ref = start + bp-lo
    if not any(a < bp_ref < b for a, b in exons):
        return incomplete
    prefix_nt = sum(max(0, min(bp_ref, b)-a) for a, b in exons)
    if prefix_nt % 3 or prefix_nt >= sum(b-a for a, b in exons)-3:
        return incomplete
    p = cfg["protein"]
    intact = [h for h in hits if h["strand"] == "+" and h["start0"] >= alt_start and
              h["end0"] <= alt_start+len(gene) and h["coverage"] >= p["intact_min_ref_coverage"] and
              h["identity"] >= p["intact_min_identity"] and h["frameshifts"] == 0 and h["stop_codons"] == 0]
    partial = [h for h in hits if h["strand"] == "+" and h["start0"] < bp
               and h["end0"] <= alt_start and h["end0"] >= bp-15 and
               h["covered_ref_aa"] >= 0.9*(prefix_nt//3)]
    if len(intact) != 1 or len(partial) != 1:
        return incomplete
    return dict(ambiguous=False, complete=True, intact=intact[0], damaged=partial[0],
                full_blocks=[(alt_start+a-start, alt_start+b-start) for a, b in exons],
                fragment_end=bp+3, stop_codon0=prefix_nt//3, alt_start=alt_start)


def rows(win, hits, decision, state, tandem_result):
    pair = tandem_result and tandem_result.get("complete")
    for i, hit in enumerate(hits, 1):
        a, b = global_interval(win, hit["start0"], hit["end0"])
        impacted = bool(pair and hit == tandem_result["damaged"])
        substitute = bool(pair and hit == tandem_result["intact"])
        sole = len(hits) == 1
        damaged = impacted or (sole and decision["label"] == "CONFIRMED_LOF")
        intact = substitute or (sole and decision["label"] == "FALSE_LOF_INTACT")
        code = "DAMAGED" if damaged else "INTACT" if intact else "UNCLASSIFIED"
        yield dict(window_id=win["window_id"], copy_id=win["window_id"]+f".C{i}",
                   projection_id=hit["projection_id"], score=hit["score"], query_contig=win["query_contig"],
                   query_start0=a, query_end0=b, strand=win["strand"] if hit["strand"] == "+" else
                   ("-" if win["strand"] == "+" else "+"), damaged=int(damaged), intact=int(intact),
                   independent_boundaries=bool(pair), copy_status=code,
                   breakpoint_overlap=impacted if pair else any(hit["start0"] <= p <= hit["end0"] for p in state["breaks"]),
                   fragment_stop_codon0=tandem_result["stop_codon0"] if impacted else ".",
                   local_search_complete=bool((state["resolved"] and sole or pair) and not hit["truncated"]))


def _projected_tandem(ref, exons, win, state, hits, cfg):
    """Resolve a localized disrupted prefix against a distinct complete model.

    Independently place each exon and its surviving duplicate using coding
    endpoints, allowing substitutions and length changes between exons.
    """
    from .edits import differences, locate
    from .orf import join, translate
    policy, p = cfg["background"], cfg["protein"]
    seq, bp = win["seq"], state["breaks"][0]
    lo, hi = state["body"]
    unverified = dict(ambiguous=False, complete=False)
    if not (lo < bp < hi and seq[bp:bp+3] in ("TAA", "TAG", "TGA")):
        return unverified
    intact = [h for h in hits if h["strand"] == "+" and h["start0"] > bp and
              h["coverage"] >= p["intact_min_ref_coverage"] and h["identity"] >= p["intact_min_identity"]
              and h["frameshifts"] == 0 and h["stop_codons"] == 0]
    if len(intact) != 1:
        return unverified
    full = intact[0]
    start = hi-(exons[-1][1]-exons[0][0])
    sections, fragment = [], []
    x = state["edit"]["ref_start0"]
    for a, b in exons:
        width = b-a
        at = locate(ref, seq, a, "right", policy, expected=start+a-exons[0][0])
        if at is None or at <= bp or at+width > hi:
            return unverified
        if sections and at <= sections[-1][1]:
            return unverified
        if differences(ref[a:b], seq[at:at+width]) > width*policy["max_coding_mismatch"]:
            return unverified
        sections.append((at, at+width))
        if a < x:
            # A short retained piece can be localized using the breakpoint itself.
            kept = min(x, b)-a
            frag = (bp-kept if b >= x else
                    locate(ref, seq, a, "right", policy, expected=lo+a-exons[0][0]))
            if frag is None or frag < lo or frag+kept > bp or (fragment and frag <= fragment[-1][1]):
                return unverified
            if differences(ref[a:a+kept], seq[frag:frag+kept]) > kept*policy["max_coding_mismatch"]:
                return unverified
            fragment.append((frag,frag+kept))
    if not fragment or fragment[0][0] != lo or fragment[-1][1] != bp or sections[-1][1] != hi:
        return unverified
    if full["start0"] < sections[0][0]-3 or full["end0"] > hi+3:
        return unverified
    for (_, a), (b, _) in zip(fragment, fragment[1:]):
        if seq[a:a+2]+"-"+seq[b-2:b] not in cfg["splice"]["canonical_pairs"]:
            return unverified
    prefix = join(seq, fragment)
    if len(prefix) % 3 or "*" in translate(prefix) or not prefix.startswith("ATG"):
        return unverified
    prefix_aa = len(prefix)//3
    if prefix_aa >= sum(b-a for a,b in exons)//3-1:
        return unverified
    partial = [h for h in hits if h["strand"] == "+" and lo-3 <= h["start0"] < bp and
               bp-15 <= h["end0"] <= min(bp+15,sections[0][0]) and h["covered_ref_aa"] >= .9*prefix_aa]
    if len(partial) != 1:
        return unverified
    fragment[-1] = (fragment[-1][0], bp+3)
    return dict(ambiguous=False, complete=True, intact=full, damaged=partial[0],
                fragment_blocks=fragment, full_blocks=sections, fragment_end=bp+3,
                stop_codon0=prefix_aa, alt_start=sections[0][0])
