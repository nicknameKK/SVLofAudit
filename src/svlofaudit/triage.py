"""Conservative decisions on measured evidence. Never consumes benchmark labels."""
from ._compat import zip
from collections import defaultdict
from . import edges, edits, isoform_review, orf, copies, audit_splice, io, integrity, intron_gain
from .io import KEY, key, write, seqhash

AUDIT_FIELDS = (
        "sv_id ref_gene_id query_assembly ref_contig ref_start0 ref_end0 svtype "
        "ref_transcript_id ref_strand isoform_selection_policy n_isoforms_in_gene "
        "n_coding_isoforms window_id copy_id projection_id orf_id label reason_code "
        "mechanism_tag splice_flag nmd_status protein_coverage protein_identity "
        "identity_for_gate identity_basis loss_fraction intact_copy_count projection_count "
        "window_gap_bp locus_gap_bp evidence_status ref_protein_coverage query_protein_coverage "
        "net_protein_change_fraction allele_status cross_feature "
        "min_ref_intron_bp min_query_intron_bp intron_shortened_by_sv short_intron_gate"
    ).split() + list(io.PHASE_FIELDS) + [isoform_review.FLAG]

LOF, INTACT, COPY, GAP, REVIEW = ("CONFIRMED_LOF", "FALSE_LOF_INTACT", "LOCAL_COPY_COMPENSATED",
                                  "AMBIGUOUS_PARALOG_OR_GAP", "UNRESOLVED")


def decide(label, reason, mechanism=".", flag="."):
    return dict(label=label, reason_code=reason, mechanism_tag=mechanism, splice_flag=flag)


def integrity_identity(state, hit, model, splice, reference_cds, reconstructed_cds, cfg):
    """Do not count amino acids encoded in the verified out-of-frame interval twice.

    This applies only to an independently localized reciprocal single-base pair
    with identical flanking reading frames, complete ORF and a full alignment.
    All unmasked substitutions still count against the original identity gate.
    """
    raw = hit["identity"]
    answer = {"identity_for_gate": raw, "identity_basis":"MINIPROT_PAIRED", "masked_codons":0}
    edit = state.get("edit", {})
    distance = edit.get("distance_cds_nt")
    if (cfg.get("background", {}).get("compensatory_identity") != "outside_verified_frame_pair" or
            state.get("putative") != "inframe_or_compensatory_indel" or not model["intact"] or
            splice != "INTACT" or distance is None or distance > cfg["orf"]["max_compensatory_distance_cds_nt"]
            or edit["delta_nt"] != 0 or len(reference_cds) != len(reconstructed_cds)
            or hit["target_start0"] != 0 or hit["target_end0"] != hit["ref_aa"]
            or hit["stop_codons"] or hit["frameshifts"] and not orf.explained_frameshifts(hit, state, cfg)):
        return answer
    pos = edit["cds_offset0"]
    end = pos+distance+1
    old, new = reference_cds[pos:end], reconstructed_cds[pos:end]
    if (old != edit["ref_seq"] or new != edit["alt_seq"] or orf.paired_distance(old, new) != distance):
        return answer
    start_aa, end_aa = pos//3, (end+2)//3
    ref, query = orf.translate(reference_cds)[:-1], orf.translate(reconstructed_cds)[:-1]
    retained = [(a,b) for i,(a,b) in enumerate(zip(ref,query)) if i < start_aa or i >= end_aa]
    if not retained or len(retained) < cfg["protein"]["indel_min_ref_coverage"]*len(ref):
        return answer
    return dict(identity_for_gate=sum(a == b for a,b in retained)/len(retained),
                identity_basis="OUTSIDE_VERIFIED_FRAME_PAIR", masked_codons=end_aa-start_aa)


def judge(state, hit, model, splice, pair, cfg):
    """Positive DNA disruption and failure to meet an intact cutoff are distinct."""
    p, sp = cfg["protein"], cfg["splice"]
    veto = state.get("short_intron_gate")
    if veto in (audit_splice.ULTRA,audit_splice.GRAY):
        return decide(REVIEW, veto, sp["unsupported_tag"] if splice == "CANDIDATE" else ".")
    if splice == "CANDIDATE":
        return decide(REVIEW, "INSUFFICIENT_INDEPENDENT_RNA", sp["unsupported_tag"])
    if splice == "CONFLICT" or model["terminal_uncertain"]:
        return decide(REVIEW, "SPLICE_CONFLICT" if splice == "CONFLICT" else "TERMINAL_NMD_UNCERTAINTY")
    if pair:
        if (model["intact"] and splice == "INTACT" and not integrity.reject_length(None, hit, model, cfg)
                and hit["identity"] >= p["intact_min_identity"]):
            return decide(COPY, "DAMAGED_AND_INDEPENDENT_INTACT_COPY")
        return decide(REVIEW, "COPY_EVIDENCE_CONFLICT")
    if state["lost_exon"]:
        return decide(LOF, "CRITICAL_CODING_EXON_DELETED")
    if splice == "DISRUPTED":
        return decide(LOF, "LOST_CANONICAL_JUNCTION_NO_INFRAME_ALTERNATIVE")
    if splice == "SUPPORTED" and not model["intact"]:
        return decide(REVIEW, "SUPPORTED_JUNCTION_ORF_CONFLICT")
    if model["unresolved_frameshifts"]:
        return decide(LOF, "UNCOMPENSATED_FRAMESHIFT")
    if model["internal_stop_count"]:
        return decide(LOF, "INVERSION_WITH_PTC" if state["inversion"] else "INTERNAL_PTC")
    if not (model["start_ok"] and model["stop_ok"]):
        return decide(LOF, "START_OR_STOP_DISRUPTED")
    if not model["intact"]:
        return decide(REVIEW, "INCOMPLETE_ORF_EVIDENCE")
    tag = "cryptic_splice_rescue" if splice == "SUPPORTED" else state["putative"]
    if tag is None:
        return decide(REVIEW, "NO_VERIFIED_RESCUE_MECHANISM")
    failure = integrity.reject_length(tag,hit,model,cfg)
    if failure:
        return decide(REVIEW, failure)
    if model.get("identity_for_gate", hit["identity"]) < p["intact_min_identity"]:
        return decide(REVIEW, "LOW_IDENTITY")
    if hit["stop_codons"] or (hit["frameshifts"] and not orf.explained_frameshifts(hit, state, cfg)):
        return decide(REVIEW, "PROJECTION_ORF_DISAGREEMENT")
    return decide(INTACT, "ORF_AND_MECHANISM_VERIFIED", tag,
                  sp["supported_flag"] if splice == "SUPPORTED" else ".")


def evaluate(locus, win, hits, ref, rna, cfg, data, sequences):
    k, wid, seq = key(locus), win["window_id"], win["seq"]
    exons = locus["exons"]
    negative = locus.get("ref_strand") == "-"
    def original(a, b):
        return (len(ref)-b, len(ref)-a) if negative else (a, b)
    p = cfg["protein"]
    ref_nt = sum(b-a for a, b in exons)
    state, model, pair, selected = {}, {}, None, None
    sp = {}
    window_meta = {name: val for name, val in win.items() if name not in ("seq","gap_left_seq","gap_right_seq")}
    window_meta.update(dna_sha256=seqhash(seq) if seq else None, dna_path=f"projections/{wid}.fa" if seq else None)
    window_meta["ref_start0"], window_meta["ref_end0"] = original(win["ref_start0"], win["ref_end0"])
    window_meta["ref_strand"] = locus["ref_strand"]
    if win["status"] == "OK":
        state = orf.reconstruct(locus, win, ref, cfg)
        integrity.finalize_state(state, win, locus, ref, cfg)
        if (cfg.get("cds_edges", {}).get("enabled") and
                state.get("error") == "UNPLACED_CDS_EDGE" and
                state.get("allele_status") in integrity.VERIFIED and
                state["locus_gap_bp"] == 0 and not copies.competition(hits,cfg)):
            revised = edits.transfer(locus, win, ref, cfg, retry=True)
            integrity.finalize_state(revised, win, locus, ref, cfg)
            if (revised["breaks"] != state["breaks"] or
                    revised["allele_status"] != state["allele_status"]):
                raise AssertionError("CDS endpoint retry changed the measured DNA allele")
            state = revised
            for record in state["edge_retry"]:
                data["edge_retry"].append(dict(k, **record))
        if "edit" in state:
            edit = dict(state["edit"])
            if negative:
                for prefix in ("ref_", "effective_ref_"):
                    edit[prefix+"start0"], edit[prefix+"end0"] = original(edit[prefix+"start0"], edit[prefix+"end0"])
                for field in ("ref_seq","alt_seq"):
                    edit[field] = io.revcomp(edit[field])
                edit["shift_bp"] *= -1
            data["edits"].append(dict(k, edit_id=wid+".E1", ref_strand=locus["ref_strand"], **edit))
        for prefix, region in (("body", state["body"]), ("event", state["breaks"])):
            a, b = orf.global_interval(win, *region)
            window_meta.update({prefix+"_start0": a, prefix+"_end0": b})
    gaps = {f: state.get(f) for f in ("window_gap_bp", "locus_gap_bp")}
    data["windows"].append({**k, **window_meta, **gaps})
    ambiguity = copies.competition(hits, cfg)
    if win["status"] != "OK":
        answer = decide(GAP if win["status"] == "AMBIGUOUS" else REVIEW, win["reason"])
    elif state["locus_gap_bp"] > cfg["windows"]["max_locus_gap_bp"]:
        answer = decide(GAP, "LOCUS_N_GAP")
    elif ambiguity:
        answer = decide(GAP, ambiguity)
    elif state.get("allele_status") == "MISMATCH":
        answer = decide(REVIEW, "ALLELE_RECONSTRUCTION_MISMATCH")
    elif state.get("allele_status") == "UNVERIFIED":
        answer = decide(REVIEW, state.get("error") or "ALLELE_UNVERIFIED")
    elif state.get("cross_loss"):
        failure = integrity.cross_evidence(state, win, locus, ref, hits, cfg)
        reason = "CROSS_CDS_BOUNDARY_INVERSION" if locus["svtype"]=="INV" else "CROSS_CDS_BOUNDARY_DELETION"
        answer = decide(REVIEW, failure) if failure else decide(LOF, reason)
        state["resolved"] = failure is None
    elif not state["resolved"] and not state.get("context_verified"): 
        answer = decide(REVIEW, state["error"])
    elif not hits:
        answer = decide(REVIEW, "NO_PROTEIN_PROJECTION")
    else:
        pair = copies.tandem(ref, exons, win, state, hits, cfg)
        if pair and pair["ambiguous"]:
            answer = decide(GAP, "MULTIPLE_INTACT_SEQUENCES")
        elif pair and not pair["complete"]:
            answer = decide(REVIEW, "UNVERIFIED_BREAKPOINT_FRAGMENT")
        elif not pair and not state["resolved"]:
            answer = decide(REVIEW, state["error"])
        elif len(hits) > (2 if pair else 1):
            answer = decide(REVIEW, "ADDITIONAL_LOCAL_HITS")
        elif hits[0]["strand"] != "+" or not (hits[0]["start0"] < state["body"][1]
                                               and hits[0]["end0"] > state["body"][0]):
            answer = decide(REVIEW, "OFF_LOCUS_PROJECTION")
        else:
            selected = pair["intact"] if pair else hits[0]
            mapped = pair["full_blocks"] if pair else state["blocks"]
            sp = audit_splice.check(ref, seq, exons, mapped, win["query_contig"],
                                    win["query_start0"] if win["strand"] == "+" else win["query_end0"],
                                    win["strand"], locus["query_assembly"], rna, cfg,
                                    edit=None if pair else state.get("edit"))
            state["short_intron_gate"] = sp["short_intron_gate"]
            blocks = sp["exons"]
            model, cds, peptide = orf.inspect(seq, blocks, ref_nt)
            model.update(io.nmd_metadata(locus, blocks, model, cfg))
            model.update(integrity_identity(state, selected, model, sp["status"], orf.join(ref, exons), cds, cfg))
            if model["intact"]:
                model.update(integrity.paired_coverage(orf.reference(ref, exons),peptide[:-1],selected,cfg))
            answer = judge(state, selected, model, sp["status"], pair, cfg)
            trace = dict(k, ref_transcript_id=locus["ref_transcript_id"], projection_id=selected["projection_id"],
                         copy_id=wid+".C"+str(selected["rank"]), orf_id=wid+".ORF")
            source_blocks = exons
            if not pair and answer["label"] in (LOF, REVIEW):
                trials, rescue = intron_gain.check(locus,win,state,sp,model,selected,ref,rna,cfg)
                data["intron_gain"].extend({**trace,**t} for t in trials)
                if rescue is not None:
                    sequences.append((wid+".PRE_SPLICE",cds,peptide))
                    model,cds,peptide,blocks,source_blocks = rescue
                    answer = decide(INTACT,"RNA_VERIFIED_INTRON_GAIN",intron_gain.TAG,
                                    cfg["splice"]["supported_flag"])
                elif any(t["result"]=="MULTIPLE_SUPPORTED_GAIN_MODELS" for t in trials):
                    answer = decide(REVIEW,"MULTIPLE_SUPPORTED_GAIN_MODELS")
            sequences.append((wid+".ORF", cds, peptide))
            data["orf"].append({**trace, **model, "splice_state": sp["status"],
                                "projection_frameshifts": selected["frameshifts"],
                                "projection_pair_explained": orf.explained_frameshifts(selected, state, cfg),
                                "opposing_dna_edits": state["edit"].get("distance_cds_nt") is not None,
                                "copy_role": "INTACT_SUBSTITUTE" if pair else "FOCAL"})
            if pair:
                # One continuous DNA prefix spans the affected breakpoint and terminates there.
                bp = state["breaks"][0]
                lo = state["body"][0]
                fragment_blocks = [(lo+i-exons[0][0], min(bp+3, lo+j-exons[0][0]))
                                   for i, j in exons if lo+i-exons[0][0] < bp]
                fragment_blocks = pair.get("fragment_blocks", fragment_blocks)
                fragment = orf.join(seq, fragment_blocks)
                product = orf.translate(fragment)
                ph = pair["damaged"]
                fid = wid+".FRAGMENT"
                sequences.append((fid, fragment, product))
                data["orf"].append(dict(k, ref_transcript_id=locus["ref_transcript_id"],
                    projection_id=ph["projection_id"], copy_id=wid+".C"+str(ph["rank"]), orf_id=fid,
                    cds_nt=len(fragment), net_delta_nt=len(fragment)-ref_nt, start_ok=fragment.startswith("ATG"),
                    stop_ok=False, first_ptc_codon0=pair["stop_codon0"], cds_sha256=seqhash(fragment),
                    peptide_sha256=seqhash(product), intact=False, copy_role="BREAKPOINT_FRAGMENT"))
            for j in sp["junctions"]:
                if j["rna_status"] == "SUPPORTED":
                    j["splice_flag"] = answer["splice_flag"]
                data["splice"].append({**trace, **j})
            for s in sp["support"]:
                data["rna_support"].append({**trace, **s})
            consumed = 0
            for n, ((i, j), (a, b)) in enumerate(zip(source_blocks, blocks, strict=True), 1):
                left, right = orf.global_interval(win, a, b)
                i, j = original(i, j)
                data["cds_blocks"].append(dict(trace, block_index=n, ref_strand=locus["ref_strand"], ref_start0=i, ref_end0=j,
                    query_contig=win["query_contig"], query_start0=left, query_end0=right,
                    strand=win["strand"], phase=(-consumed) % 3, critical_exon=1,
                    block_status="MISSING" if a == b else "RECONSTRUCTED", sequence_sha256=seqhash(seq[a:b])))
                consumed += b-a
    if state:
        data["copies"].extend({**k, **r} for r in copies.rows(win, hits, answer, state, pair))
    hit = selected or (hits[0] if hits else {})
    info = {n: locus[n] for n in ("ref_contig", "ref_start0", "ref_end0", "svtype", "ref_transcript_id",
              "ref_strand", "isoform_selection_policy", "n_isoforms_in_gene", "n_coding_isoforms")}
    info["ref_start0"], info["ref_end0"] = original(info["ref_start0"], info["ref_end0"])
    result = dict(k, **info, window_id=wid, copy_id=wid+".C"+str(hit["rank"]) if hit else ".",
                  projection_id=hit.get("projection_id"), orf_id=wid+".ORF" if model else ".",
                  **answer, nmd_status=model.get("nmd_status"), protein_coverage=hit.get("coverage"),
                  protein_identity=hit.get("identity"), identity_for_gate=model.get("identity_for_gate"),
                  ref_protein_coverage=model.get("ref_protein_coverage",hit.get("coverage")),
                  query_protein_coverage=model.get("query_protein_coverage"),
                  net_protein_change_fraction=model.get("net_protein_change_fraction"),
                  allele_status=state.get("allele_status","NO_WINDOW" if not state else "NOT_PROVIDED"),
                  cross_feature=state.get("cross_feature"),
                  min_ref_intron_bp=min((b[0]-a[1] for a,b in zip(exons,exons[1:])),default=None),
                  min_query_intron_bp=sp.get("min_query_intron_bp"),
                  intron_shortened_by_sv=sp.get("intron_shortened_by_sv"),
                  short_intron_gate=sp.get("short_intron_gate","NOT_ASSESSED"),
                  identity_basis=model.get("identity_basis"), loss_fraction=model.get("loss_fraction"),
                  intact_copy_count=1 if answer["label"] in (INTACT, COPY) else 0 if answer["label"] == LOF else None,
                  projection_count=len(hits), **gaps, evidence_status=win["status"] if not state else
                  "ASSESSED" if answer["label"] not in (GAP, REVIEW) else "ABSTAINED")
    result.update(io.phase_fields(locus))
    if locus.get("ref_phase_status") == "REF_PHASE_REINFERRED":
        result["evidence_status"] = "REF_PHASE_REINFERRED"
    data["decisions"].append(dict(k, window_id=wid, projection_id=result["projection_id"],
                             rule_id=answer["reason_code"], result=answer["label"], mechanism_tag=answer["mechanism_tag"],
                             splice_flag=answer["splice_flag"], **gaps))
    return result


def run(loci, windows, by_event, refs, rna, cfg, out, splice_only=False, rejected=(), query_gff=None, use_rna=False):
    evidence, sequences, calls = defaultdict(list), [], []
    for locus in loci:
        event = locus["event"]
        calls.append(evaluate(locus, windows[event], by_event[event], refs[event],
                              rna, cfg, evidence, sequences))
    for r in rejected:
        fields={k:r.get(k) for k in ("ref_contig","ref_start0","ref_end0","svtype","ref_transcript_id","ref_strand",
                "isoform_selection_policy","n_isoforms_in_gene","n_coding_isoforms")}
        calls.append(dict(key(r), **fields, **decide(REVIEW,r["reason_code"]), **io.phase_fields(r),
                          evidence_status="REFERENCE_REJECTED",projection_count=0))
        evidence["decisions"].append(dict(key(r),rule_id=r["reason_code"],result=REVIEW))
    calls.sort(key=io.event_key)
    alternatives = isoform_review.annotate(calls, evidence["cds_blocks"], rna, cfg, query_gff,
                                            use_rna=use_rna or bool(rna.junctions))
    write(out/"evidence"/"isoform_conflicts.tsv", alternatives, isoform_review.FIELDS)
    write(out/"evidence"/"edge_retry.tsv", evidence["edge_retry"], (*KEY,*edges.FIELDS))
    write(out/"evidence"/"intron_gain.tsv", evidence["intron_gain"], (*KEY,*intron_gain.FIELDS))
    for name in ("windows", "edits", "cds_blocks", "orf", "splice", "rna_support", "copies", "decisions"):
        write(out/"evidence"/(name+".tsv"), evidence[name], KEY)
    for i, name in enumerate(["reconstructed.cds.fa", "reconstructed.faa"], 1):
        with (out/"evidence"/name).open("x") as f:
            for row in sequences:
                f.write(f">{row[0]}\n{row[i]}\n")
    if not splice_only:
        write(out/"predictions"/"audit.tsv", calls, AUDIT_FIELDS)
    return calls
