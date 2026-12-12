"""Audit observed exon-internal gains on a single verified insertion, without motif scanning."""
from ._compat import zip
from . import orf, audit_splice, integrity, io

TAG = "de_novo_intron_splicing"
FIELDS = ("junction_id", "query_contig", "strand", "intron_start0", "intron_end0", "query_motif",
          "insert_start0", "insert_end0", "overlap_nt", "ref_block_index", "rna_status", "eligible_libraries",
          "full_length_molecules", "pre_cds_nt", "pre_stops", "pre_frameshift", "pre_cds_sha256",
          "post_cds_nt", "post_stops", "post_frameshift", "post_cds_sha256", "post_peptide_sha256",
          "post_ref_cov", "post_query_cov", "post_identity", "result", "selected")


def qualify(j, records, policy):
    units = {(r["source_type"],r["library_id"],r["molecule_set_id"],r["molecule_id"])
             for r in records if r["qualified"]}
    limits = dict(policy, min_short_intron_libraries=max(2,policy.get("min_de_novo_libraries",2)))
    return j["rna_status"] == "SUPPORTED" and audit_splice._common_support([units], limits)


def check(locus, win, state, sp, raw, hit, reference, rna, cfg):
    """Keep every overlapping observation. Only a single qualifying junction can change the call."""
    policy = cfg["splice"]
    trials = []
    if (not policy.get("de_novo_intron_splicing",False) or not rna.junctions or
            locus["svtype"] != "INS" or not state.get("coding") or not state.get("resolved")
            or state.get("allele_status") not in integrity.VERIFIED or state.get("lost_exon")
            or state.get("locus_gap_bp") or sp["status"] != "INTACT"
            or sp.get("short_intron_gate") not in ("NOT_REQUIRED",None)
            or not (raw["internal_stop_count"] or raw["unresolved_frameshifts"])):
        return trials, None
    edit = state["edit"]
    x,y = state["breaks"]
    cut = edit["effective_ref_start0"]
    if (cut != edit["effective_ref_end0"] or y-x != edit["delta_nt"] or y<=x or
            edit["edit_type"]!="INS" or edit["ref_seq"] not in ("",".") or
            win["seq"][x:y] != edit["alt_seq"]):
        return trials, None
    exons = locus["exons"]
    blocks = sp["exons"]
    strand = win["strand"]
    chrom = win["query_contig"]
    seq = win["seq"]
    ins = orf.global_interval(win,x,y)
    for i, ((a,b),(u,v)) in enumerate(zip(exons,blocks,strict=True)):
        if a < cut < b and u < x < y < v:
            break
    else:
        return trials, None
    refprotein = orf.reference(reference, exons)
    ref_nt = 3*(len(refprotein)+1)
    accepted=[]
    for left,right in rna.inside(chrom,*orf.global_interval(win,u,v)):
        if strand == "+":
            s,e = left-win["query_start0"],right-win["query_start0"]
        else:
            s,e = win["query_end0"]-right,win["query_end0"]-left
        overlap=min(e,y)-max(s,x)
        if overlap<=0:
            continue
        motif=audit_splice._motif(seq,s,e)
        jid=f"GAIN:{i+1}:{left}-{right}"
        j=dict(junction_index=i+1, junction_id=jid,query_contig=chrom,intron_start0=left,
               intron_end0=right,strand=strand,ref_motif=".",query_motif=motif,
               canonical_preserved=0,cryptic_candidate=0,in_frame=0,selected_junction=0,
               query_intron_bp=e-s,ref_intron_bp=None,intron_shortened_by_sv=0,
               min_ref_intron_bp=sp.get("min_ref_intron_bp"),min_query_intron_bp=sp.get("min_query_intron_bp"),
               short_intron_rule=".",short_intron_rna_status="NOT_REQUIRED",splice_flag=".")
        detail=audit_splice._support(j,rna,locus["query_assembly"],policy)
        sp["support"].extend(detail)
        t=dict(junction_id=jid,query_contig=chrom,strand=strand,intron_start0=left,intron_end0=right,
               query_motif=motif,insert_start0=ins[0],insert_end0=ins[1],overlap_nt=overlap,ref_block_index=i+1,
               rna_status=j["rna_status"],eligible_libraries=j["eligible_libraries"],
               full_length_molecules=j["unique_full_length_molecules"],selected=0,pre_cds_nt=raw["cds_nt"],
               pre_stops=raw["internal_stop_count"],pre_frameshift=raw["unresolved_frameshifts"],
               pre_cds_sha256=raw["cds_sha256"])
        trials.append(t)
        if not qualify(j,detail,policy):
            t["result"]="INSUFFICIENT_INDEPENDENT_RNA"
            continue
        if e-s < policy["min_spliceable_intron_bp"]:
            t["result"]="SHORTER_THAN_MINIMUM"
            continue
        if motif not in (set(policy["canonical_pairs"]) & {"GT-AG","GC-AG","AT-AC"}):
            t["result"]="NONCANONICAL"
            continue
        # The splice cannot create a replacement start or stop from a truncated terminal codon.
        if (i==0 and s-u<3) or (i==len(blocks)-1 and v-e<3):
            t["result"]="TERMINAL_OVERLAP"
            continue
        candidate=blocks[:i]+[(u,s),(e,v)]+blocks[i+1:]
        model,cds,peptide=orf.inspect(seq,candidate,ref_nt)
        t.update(post_cds_nt=len(cds), post_stops=model["internal_stop_count"],
                 post_frameshift=model["unresolved_frameshifts"],post_cds_sha256=model["cds_sha256"],
                 post_peptide_sha256=model["peptide_sha256"])
        if not model["intact"]:
            t["result"]="POST_SPLICE_ORF_FAILURE"
            continue
        model.update(integrity.paired_coverage(refprotein,peptide[:-1],hit,cfg,with_identity=True))
        rc,qc=model.get("ref_protein_coverage",0),model.get("query_protein_coverage",0)
        ident=model.get("paired_identity",0)
        t.update(post_ref_cov=rc,post_query_cov=qc,post_identity=ident)
        if (rc < max(.90,policy.get("min_de_novo_ref_coverage",.90))
            or qc < max(.90,policy.get("min_de_novo_query_coverage",.90))
            or integrity.reject_length(TAG,hit,model,cfg)):
            t["result"]="POST_SPLICE_COVERAGE_OR_LENGTH"
            continue
        if ident < cfg["protein"]["intact_min_identity"]:
            t["result"]="POST_SPLICE_IDENTITY"
            continue
        model.update(io.nmd_metadata(locus,candidate,model,cfg))
        model.update(identity_basis="RNA_RECONSTRUCTED_GLOBAL",identity_for_gate=ident,masked_codons=0)
        t["result"]="QUALIFIED"
        # Both query pieces retain the parent reference block ID. Where residual
        # inserted sequence is retained its length is not a reference coordinate.
        split_l=cut-max(0,x-s)
        split_r=cut+max(0,e-y)
        parent=exons[:i]+[(a,split_l),(split_r,b)]+exons[i+1:]
        accepted.append((t,j,model,cds,peptide,candidate,parent))
    if len(accepted)!=1:
        for t,*_ in accepted:
            t["result"]="MULTIPLE_SUPPORTED_GAIN_MODELS"
        return trials,None
    t,j,model,cds,peptide,candidate,parent=accepted[0]
    t.update(selected=1,result="RNA_AND_ORF_VERIFIED")
    j.update(selected_junction=1,in_frame=1)
    sp["junctions"].append(j)
    sp.update(status="SUPPORTED_GAIN",exons=candidate,
              min_query_intron_bp=min(v[0]-u[1] for u,v in zip(candidate,candidate[1:])))
    for j in sp["junctions"]:
        j["min_query_intron_bp"]=sp["min_query_intron_bp"]
    return trials,(model,cds,peptide,candidate,parent)
