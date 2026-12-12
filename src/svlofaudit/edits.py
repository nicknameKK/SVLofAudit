"""Independent, local placement of DNA boundaries in transcript direction.

Use multiple exact words to propose an ungapped boundary offset and then
verify its whole context by mismatch fraction. Introns may absorb small indels.
The algorithm does not infer a CDS offset from the total size of the window.
"""
from collections import Counter


def locate(ref, seq, pos, side, settings, *, expected=None, multiple=False, exhaustive=False):
    """Locate an interbase coordinate using only sequence on the named side."""
    n = settings["boundary_bp"]
    left, right = ((max(0, pos-n), pos) if side == "left" else (pos, min(len(ref), pos+n)))
    width = settings["word_bp"]
    offsets = Counter()
    for i in range(left, right-width+1, width//2):
        word = ref[i:i+width]
        if "N" in word:
            continue
        start = 0
        # Preserve the legacy search bound unless the caller must prove
        # uniqueness. Saturation in that mode is a veto, never a best hit.
        for _ in range(4097 if exhaustive else 24):
            found = seq.find(word, start)
            if found < 0:
                break
            offsets[found-i] += 1
            if exhaustive and len(offsets) > 4096:
                return None
            start = found+1
    found = []
    for shift, votes in offsets.items():
        if left+shift < 0 or right+shift > len(seq) or votes < 2:
            continue
        # A short indel in the remote half of a flank need not destroy the
        # boundary. Require independent exact words on its retained side.
        intervals = [(left, right)]
        half = n//2
        if right-left >= n:
            intervals.append((pos-half, pos) if side == "left" else (pos, pos+half))
        for a, b in intervals:
            mismatches = sum(r != q for r, q in zip(ref[a:b], seq[a+shift:b+shift]))
            if mismatches <= settings["max_flank_mismatch"]*(b-a):
                found.append(pos+shift)
                break
    found = sorted(set(found))
    if multiple:
        return found
    if expected is not None:
        near = [i for i in found if abs(i-expected) <= settings["max_intron_delta_bp"]*4]
        if len(near) == 1:
            return near[0]
    return found[0] if len(found) == 1 else None


def differences(expected, observed):
    if len(expected) != len(observed):
        return None
    return sum(a != b for a, b in zip(expected, observed))


def _support(ref, seq, r, q, left, policy, direct):
    """Number of retained bases verified at this exact interbase offset."""
    width = policy["word_bp"]
    n = policy["boundary_bp"]
    available = min(r, q) if left else min(len(ref)-r, len(seq)-q)
    for size in (n, n//2, 2*width):
        if available < size or size < 2*width:
            continue
        source = ref[r-size:r] if left else ref[r:r+size]
        observed = seq[q-size:q] if left else seq[q:q+size]
        if set(source+observed)-set("ACGT"):
            continue
        # Recovery away from the preferred placement requires an exact
        # contiguous anchor adjacent to the junction on the displaced side.
        if source == observed or (direct and size >= n//2 and
                differences(source, observed) <= size*policy["max_flank_mismatch"]):
            return size
    return 0


def _placement(locus, win, ref, cfg, a, b):
    """Require one observed ALT bracketed by independently retained DNA.

    The VCF proposes a search string, never DNA to insert into the assembly.
    Test both the left-derived and right-derived placement, including a
    nearby exact ALT if a flank suffered a separate intronic length change.
    """
    seq = win["seq"]
    x, y = locus["ref_start0"], locus["ref_end0"]
    old, alt = locus.get("allele_ref"), locus.get("allele_alt")
    policy = cfg["background"]
    if locus.get("raw_ref_check")=="MISMATCH":
        return "MISMATCH", None, "ALLELE_RECONSTRUCTION_MISMATCH"
    if locus.get("alt_form")=="SYMBOLIC":
        return "UNVERIFIED", None, "SYMBOLIC_ALLELE_NEEDS_SEQUENCE"
    if (not isinstance(old, str) or not isinstance(alt, str) or
            set(old+alt)-set("ACGT") or old == alt or not 0 <= x <= y <= len(ref)):
        return "UNVERIFIED", None, "UNSUPPORTED_ALLELE"
    if ref[x:y] != old:
        return "MISMATCH", None, "ALLELE_RECONSTRUCTION_MISMATCH"
    left = locate(ref, seq, x, "left", policy, multiple=True, exhaustive=True)
    right = locate(ref, seq, y, "right", policy, multiple=True, exhaustive=True)
    if left is None or right is None:
        return "UNVERIFIED", None, "AMBIGUOUS_ALLELE_PLACEMENT"
    left, right = set(left), set(right)
    if not left or not right:
        return "UNVERIFIED", None, "UNPLACED_DNA_BOUNDARY"
    width = len(alt)
    limit = cfg["orf"]["max_breakpoint_shift_bp"]
    # Empty ALT carries no sequence evidence. The two independent flank
    # placements must meet exactly, without skipping a residual base.
    starts = (left | {q-width for q in right}) if width else left & right
    if width:
        for q in left:
            low, high = max(0, q-limit), min(len(seq), q+limit+width)
            pos = seq.find(alt, low, high)
            while pos >= 0:
                starts.add(pos)
                pos = seq.find(alt, pos+1, high)
    supported, residual = [], []
    for s in sorted(starts):
        t = s+width
        if not 0 <= s <= t <= len(seq) or seq[s:t] != alt:
            continue
        if (min(abs(s-i) for i in left) > limit or min(abs(t-j) for j in right) > limit):
            continue
        l = _support(ref, seq, x, s, True, policy, s in left)
        r = _support(ref, seq, y, t, False, policy, t in right)
        if l and r:
            supported.append((s, t, l, r))
        elif (width >= policy["boundary_bp"] and len(left)==len(right)==1 and
              seq.count(alt)==1 and (l or r)):
            # A long observed ALT may coexist with an immediately adjacent
            # change. Preserve its exact coordinates for independent rechecks,
            # but never certify the compound haplotype or infer its consequence.
            i, j = next(iter(left)), next(iter(right))
            deficit = width-(j-i)
            if 0 < deficit <= limit and j > i:
                if (s==i and l and not r) or (t==j and r and not l):
                    residual.append((s, t, l, r, deficit))
    if len(supported) > 1:
        return "UNVERIFIED", None, "AMBIGUOUS_ALLELE_PLACEMENT"
    if not supported and len(residual)==1:
        s,t,l,r,n = residual[0]
        return "MISMATCH", (s,t,l,r), f"ALT_EXACT_FLANK_DEFICIT_{n}"
    if not supported:
        if a is None or b is None or a > b:
            return "UNVERIFIED", None, "UNPLACED_DNA_BOUNDARY"
        return "MISMATCH", None, "ALLELE_RECONSTRUCTION_MISMATCH"
    s, t, l, r = supported[0]
    status = "EXACT" if (a, b) == (s, t) else "EQUIVALENT"
    evidence = "BOTH_FLANKS" if status == "EXACT" else "REANCHORED_BOTH_FLANKS"
    return status, (s, t, l, r), evidence


def _cross_feature(blocks, ref, x, y, alt, svtype, limit):
    """Detect physical loss of a terminal feature, never infer loss from clipping."""
    start, end = blocks[0][0], blocks[-1][1]
    if x >= end or y <= start or (x > start and y < end):
        return None
    if svtype == "INV":
        if x <= start and y >= end:  # The entire gene may remain intact in reverse.
            return None
        if alt != ref[x:y].translate(str.maketrans("ACGT", "TGCA"))[::-1]:
            return None
        if x <= start and start+3 <= min(y, blocks[0][1]):
            if alt[start-x:start-x+3] != "ATG":
                return "INVERTED_CDS_BOUNDARY"
        if max(x, blocks[-1][0]) <= end-3 and end <= y:
            if alt[end-x-3:end-x] not in ("TAA", "TGA", "TAG"):
                return "INVERTED_CDS_BOUNDARY"
        return None
    if svtype != "DEL" or alt:
        return None
    # A repeat can move a deletion entirely off an essential feature. Check
    # the extreme equivalent cuts rather than attributing a reported overlap.
    first = last = 0
    while first > -limit and x+first > 0 and ref[x+first-1] == ref[y+first-1]:
        first -= 1
    while last < limit and y+last < len(ref) and ref[x+last] == ref[y+last]:
        last += 1
    if limit and (first == -limit or last == limit):
        return None
    left, right = x+last, y+first  # Common deleted region across all equivalent cuts.
    if left <= start and end <= right:
        return "WHOLE_CDS"
    if left <= start and start+3 <= min(right, blocks[0][1]):
        return "START_CODON"
    if left <= blocks[-1][0] and end <= right:
        return "TERMINAL_EXON"
    if left <= end-3 and end <= right and blocks[-1][0] <= end-3:
        return "STOP_CODON"
    return None


def transfer(locus, win, ref, cfg, *, retry=False):
    """Place both breakpoints and reconstruct each complete exon independently."""
    from .orf import effective_edit, global_interval, paired_distance, gap_counts
    blocks, seq = locus["exons"], win["seq"]
    x, y = locus["ref_start0"], locus["ref_end0"]
    start, end = blocks[0][0], blocks[-1][1]
    policy = cfg["background"]
    prefix = -win["ref_start0"]
    suffix = len(seq)-win["ref_end0"]
    def place(at, left, offset):
        return locate(ref, seq, at, "left" if left else "right", policy, expected=at+offset)
    lo, hi = place(start, True, prefix), place(end, False, suffix)
    a, b = place(x, True, prefix), place(y, False, suffix)
    supplied = "allele_ref" in locus or "allele_alt" in locus
    status, match, detail = "NOT_PROVIDED", None, None
    if supplied:
        status, match, detail = _placement(locus, win, ref, cfg, a, b)
        if match:
            a, b, left_bp, right_bp = match
        # A retained endpoint is located from the coding side if the variant
        # lies outside it. A deleted endpoint is bounded by the actual junction.
        if y <= start:
            lo = place(start, False, suffix)
        elif x <= start:
            lo = a
        if x >= end:
            hi = place(end, True, prefix)
        elif end <= y:
            hi = b
    body = (lo if lo is not None else start+prefix, hi if hi is not None else end+suffix)
    breaks = (a if a is not None else x+prefix, b if b is not None else y+suffix)
    if supplied:
        def bounded(pair):
            return tuple(sorted(max(0, min(i, len(seq))) for i in pair))
        body, breaks = bounded(body), bounded(breaks)
    radius = cfg["windows"]["locus_gap_flank_bp"]
    wg, lg = gap_counts(seq, body, breaks, radius)
    state = dict(resolved=False, error="UNPLACED_DNA_BOUNDARY", window_gap_bp=wg,
                 locus_gap_bp=lg, breaks=breaks, body=body, allele_status=status)
    if supplied and not match:
        return dict(state, error=detail)
    if not supplied and (None in (lo, hi, a, b) or
                         not (0 <= lo <= a <= b <= hi <= len(seq) and start <= x <= y <= end)):
        return state
    alt, old = seq[a:b], ref[x:y]
    if alt == old or set(alt)-set("ACGT"):
        return dict(state, error="UNSUPPORTED_ALLELE")
    delta = len(alt)-len(old)
    u, v, shift = effective_edit(ref, x, y, alt, blocks, cfg["orf"]["max_breakpoint_shift_bp"])
    if status == "MISMATCH":
        u,v,shift = x,y,0
    if shift:
        # Equivalence on reference must also be witnessed by retained query DNA.
        retained = seq[a:a+shift] if shift > 0 else seq[a+shift:a]
        expected = ref[x:u] if shift > 0 else ref[v:y]
        if retained != expected:
            return dict(state, error="UNVERIFIED_MICROHOMOLOGY")
    distance = paired_distance(old, alt)
    edit = dict(ref_start0=x, ref_end0=y, effective_ref_start0=u, effective_ref_end0=v,
                ref_seq=old or ".", alt_seq=alt or ".", delta_nt=delta, shift_bp=shift,
                equivalent_allele=int(bool(shift)), edit_type=locus["svtype"], distance_cds_nt=distance,
                microhomology_bp=abs(shift) if shift else None,
                cds_offset0=sum(max(0, min(x, j)-i) for i, j in blocks),
                **dict(zip(("query_start0","query_end0"), global_interval(win, a, b))))
    state.update(edit=edit, error="COMPLEX_BOUNDARY")
    outside = supplied and (v <= start or u >= end)
    if supplied:
        if shift:
            status = state["allele_status"] = "EQUIVALENT"
        edit.update(allele_status=status, left_flank_bp=left_bp,
                    right_flank_bp=right_bp, placement_evidence=detail)
        if status == "MISMATCH":
            return dict(state,error="ALLELE_RECONSTRUCTION_MISMATCH")
        if shift and outside:
            if v <= start:
                lo = place(start, False, suffix)
            else:
                hi = place(end, True, prefix)
            if None not in (lo, hi) and lo <= hi:
                state["body"] = (lo, hi)
                state["locus_gap_bp"] = gap_counts(seq, (lo, hi), breaks, radius)[1]
        if None in (lo, hi) or not 0 <= lo <= hi <= len(seq):
            if not retry:
                return dict(state, error="UNPLACED_CDS_EDGE")
            from . import edges
            pair, trace = edges.recover(ref, win, blocks, min(x,u), max(y,v), (lo,hi), cfg)
            state["edge_retry"] = trace
            if pair is None:
                return dict(state, error="UNPLACED_CDS_EDGE")
            lo,hi = state["body"] = pair
            lg = state["locus_gap_bp"] = gap_counts(seq, pair, breaks, radius)[1]
        if outside:
            if (v <= start and b+shift > lo) or (u >= end and a+shift < hi):
                return dict(state, error="CDS_EDGE_CONFLICT")
        elif not lo <= a <= b <= hi:
            return dict(state, error="CDS_EDGE_CONFLICT")
        elif u <= start or v >= end:
            feature = _cross_feature(blocks, ref, u, v, alt, locus["svtype"],
                                     cfg["orf"]["max_breakpoint_shift_bp"])
            if feature and not shift and not lg:
                return dict(state, cross_loss=True, cross_feature=feature,
                            error="CROSS_CDS_DISRUPTION")
            if u < start or v > end or (u <= start and v >= end):
                return dict(state, error="UNSUPPORTED_CROSS_CDS_BOUNDARY")
    coding = any(i <= u and v <= j and (v > u or i < u < j) for i, j in blocks)
    intronic = outside or any(j <= u and v <= k for (_, j), (k, _) in zip(blocks, blocks[1:]))
    if not coding and not intronic:
        return dict(state, context_verified=True)
    if not outside and u == v and any(u in exon for exon in blocks):
        return dict(state, error="INSERTION_AT_EXON_EDGE")
    # Propagate neither intronic indels nor the focal event through other CDS
    # boundaries. Check coordinates against both exon length and actual DNA.
    mapped, subs, residuals = [], [], []
    for i, j in blocks:
        impacted = coding and i <= u and v <= j
        expected = ref[i:u]+alt+ref[v:j] if impacted else ref[i:j]
        if impacted:
            s, t = a-(u-i), b+(j-v)
        else:
            off = prefix if j <= u else suffix
            s, t = place(i, False, off), place(j, True, off)
            if "edge_retry" in state:
                if i == start:
                    s = lo
                if j == end:
                    t = hi
                # Never infer across extra coding DNA in a terminal exon.
                if ((i == start and t is None and trace[0]["coding_gaps"]) or
                        (j == end and s is None and trace[1]["coding_gaps"])):
                    return dict(state, error="CDS_PLACEMENT_CONFLICT")
            if s is None and t is not None:
                s = t-len(expected)
            if t is None and s is not None:
                t = s+len(expected)
        if s is None or t is None or not lo <= s <= t <= hi or (mapped and s <= mapped[-1][1]):
            return dict(state, error="CDS_PLACEMENT_CONFLICT")
        count = differences(expected, seq[s:t])
        if "edge_retry" in state and not impacted and (i == start or j == end):
            if count is None and len(blocks) > 1:
                count = edges.terminal_triplet(expected, seq[s:t], trace[0 if i == start else 1], i == start)
            elif ((i == start and trace[0]["coding_gaps"]) or (j == end and trace[1]["coding_gaps"])):
                return dict(state, error="UNEXPLAINED_CDS_CHANGE")
        if count is None or count > policy["max_coding_mismatch"]*len(expected):
            return dict(state, error="UNEXPLAINED_CDS_CHANGE")
        if mapped:
            j0 = blocks[len(mapped)-1][1]
            focal = delta if intronic and j0 <= u and v <= i else 0
            residue = (s-mapped[-1][1])-(i-j0)-focal
            if abs(residue) > policy["max_intron_delta_bp"]:
                return dict(state, error="EXCESS_INTRON_CHANGE")
            residuals.append(residue)
        mapped.append((s, t))
        subs.append(count)
    if mapped[0][0] != lo or mapped[-1][1] != hi:
        return dict(state, error="CDS_EDGE_CONFLICT")
    edit.update(background_cds_mismatches=sum(subs), intronic_residual_deltas=residuals)
    lost = any(i == j for i, j in mapped)
    rc = old.translate(str.maketrans("ACGT","TGCA"))[::-1]
    inv = len(old) > 1 and len(alt) == len(old) and differences(rc, alt) <= policy["max_coding_mismatch"]*len(old)
    tag = None
    if shift:
        tag = "breakpoint_shift_artifact"
    elif intronic:
        tag = "intronic_or_utr_benign"
    elif not lost and not inv and delta % 3 == 0 and (not old or not alt or
             (distance is not None and distance <= cfg["orf"]["max_compensatory_distance_cds_nt"])):
        tag = "inframe_or_compensatory_indel"
    return dict(state, resolved=True, error=None, blocks=mapped, putative=tag,
                inversion=inv, lost_exon=lost, coding=coding, shift=shift)
