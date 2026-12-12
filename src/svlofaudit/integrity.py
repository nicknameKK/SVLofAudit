"""Independent reciprocal coverage, breakpoint checks and terminal loss safeguards."""
from Bio import Align
from . import io, orf

VERIFIED = {"EXACT", "EQUIVALENT"}


def paired_coverage(ref, query, hit, cfg, *, with_identity=False):
    """Global aa alignment prevents unaligned insertions from disappearing from the denominator."""
    if not ref or not query or '*' in query or 'X' in query:
        return {}
    alg = Align.PairwiseAligner()
    alg.mode = "global"
    (alg.match_score, alg.mismatch_score, alg.open_gap_score,
     alg.extend_gap_score) = cfg["protein"]["global_aa_scores"]
    a = alg.align(ref, query)[0]
    paired = sum(int(b-a) for a,b in a.aligned[0])
    extra = {}
    if with_identity:
        matches = sum(sum(x == y for x,y in zip(ref[i:j],query[k:l]))
                      for (i,j),(k,l) in zip(*a.aligned))
        extra["paired_identity"] = matches/paired if paired else 0.
    return dict(**extra, ref_protein_coverage=min(hit["coverage"], paired/len(ref)),
                query_protein_coverage=paired/len(query), aa_paired=paired,
                query_aa=len(query), net_protein_change_fraction=(len(query)-len(ref))/len(ref))


def reject_length(tag, hit, model, cfg):
    p = cfg["protein"]
    refcov = model.get("ref_protein_coverage", hit["coverage"])
    qcov = model.get("query_protein_coverage")
    if qcov is None:
        if "cds_nt" in model:
            return "QUERY_COVERAGE_UNAVAILABLE"
        # Only legacy abstract policy calls lack a translated sequence and a length.
        qcov = refcov
    change = model.get("net_protein_change_fraction", -model["loss_fraction"])
    gate = {"inframe_or_compensatory_indel":"indel", "cryptic_splice_rescue":"cryptic", "de_novo_intron_splicing":"indel"}.get(tag,"intact")
    rc, qc = p[gate+"_min_ref_coverage"], p[gate+"_min_query_coverage"]
    if gate != 'intact' and refcov >= rc and (qcov < qc or change > p["max_net_change_fraction"]):
        return "LARGE_INFRAME_INSERTION_GRAYZONE"
    if (refcov < rc or qcov < qc or abs(change) > p["max_net_change_fraction"] or
            model["loss_fraction"] > p["max_inframe_loss_fraction"]):
        return "COVERAGE_GRAY" if refcov >= p["coverage_gray_low"] else "LOW_COVERAGE"
    return None


def finalize_state(state, win, locus, ref, cfg):
    """Count full neighborhoods even for a clipped inner flank. Verify on measured DNA."""
    left, right = win.get("gap_left_seq", ""), win.get("gap_right_seq", "")
    if left or right:
        offsets = [tuple(x+len(left) for x in state[k]) for k in ("body","breaks")]
        _,state["locus_gap_bp"] = orf.gap_counts(left+win["seq"]+right,*offsets,
                                                 cfg["windows"]["locus_gap_flank_bp"])
    if "allele_ref" not in locus and "allele_alt" not in locus:
        state["allele_status"]="NOT_PROVIDED"
        return
    x,y = locus["ref_start0"],locus["ref_end0"]
    old, alt = locus.get("allele_ref"), locus.get("allele_alt")
    if locus.get("raw_ref_check")=="MISMATCH":
        state["allele_status"]="MISMATCH"
        return
    if locus.get("alt_form")=="SYMBOLIC":
        state.update(allele_status="UNVERIFIED",error="SYMBOLIC_ALLELE_NEEDS_SEQUENCE")
        return
    status = state.get("allele_status","UNVERIFIED")
    if old is None or alt is None or ref[x:y] != old or old == alt or "N" in old+alt:
        status="MISMATCH"
    elif status in VERIFIED:
        a,b=state["breaks"]
        # For sequence-level equivalence, the two edited haplotypes must be identical.
        edit=state.get("edit",{})
        u,v=edit.get("ref_start0",x),edit.get("ref_end0",y)
        i,j=min(x,u),max(y,v)
        if (not edit or not 0 <= a <= b <= len(win["seq"]) or
            ref[i:x]+alt+ref[y:j] != ref[i:u]+win["seq"][a:b]+ref[v:j] or
            edit.get("delta_nt") != len(alt)-len(old)):
            status="MISMATCH"
    state["allele_status"]=status


def cross_evidence(state, win, locus, ref, hits, cfg):
    """Require measured DNA loss and localized missing/truncated protein, never low coverage alone."""
    if not state.get("cross_loss") or state.get("allele_status") not in VERIFIED:
        return "INSUFFICIENT_CROSS_BOUNDARY_EVIDENCE"
    seq=win["seq"]
    blocks=locus["exons"]
    span=ref[blocks[0][0]:blocks[-1][1]]
    if span in seq or io.revcomp(span) in seq:
        return "POSSIBLE_LOCAL_REPLACEMENT"
    if not hits:
        return None
    if len(hits)!=1 or hits[0]["truncated"]:
        return "CROSS_BOUNDARY_ADDITIONAL_HITS"
    h=hits[0]
    if h["coverage"] >= cfg["protein"]["cross_max_truncated_coverage"]:
        return "POSSIBLE_LOCAL_REPLACEMENT"
    if h["strand"]!="+" or h["identity"] < cfg["protein"]["intact_min_identity"]:
        return "CROSS_BOUNDARY_UNCERTAIN_FRAGMENT"
    a,b=state["body"]
    if h["start0"]>=b or h["end0"]<=a:
        return "OFF_LOCUS_PROJECTION"
    feature=state["cross_feature"]
    # An entire deleted gene with another local protein hit cannot be called unambiguously.
    if feature=="WHOLE_CDS":
        return "CROSS_BOUNDARY_ADDITIONAL_HITS"
    if feature=="START_CODON" and h["target_start0"]>0:
        return None
    if feature in {"TERMINAL_EXON","STOP_CODON"} and h["target_end0"]<h["ref_aa"]:
        return None
    if feature=="INVERTED_CDS_BOUNDARY":
        lost_start=locus["ref_start0"] <= blocks[0][0]
        if (lost_start and h["target_start0"]>0) or (not lost_start and h["target_end0"]<h["ref_aa"]):
            return None
    return "CROSS_BOUNDARY_PROJECTION_CONFLICT"
