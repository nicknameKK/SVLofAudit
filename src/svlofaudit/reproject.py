"""miniprot projection with complete emitted-hit provenance.

Coverage counts reference residues paired to genomic codons (M, U, V) divided
by protein length, excluding reference-only I and short codons G. Identity is
exact matches over paired residues. The independent gap-inclusive identity
and raw PAF numerator/denominator are also stored, in miniprot's nt units.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
from urllib.parse import unquote

from .extract_windows import KEYS, _run, _table

FIELDS = KEYS + tuple((
    "ref_transcript_id window_id projection_id copy_id query_contig query_start0 query_end0 "
    "strand rank score second_score competition_status competitor_ratio ref_aa covered_ref_aa "
    "matches_aa alignment_columns protein_coverage protein_identity cigar raw_record_id "
    "window_start0 window_end0 window_strand target_start0 target_end0 identity_gapped "
    "paf_match_nt paf_block_nt paf_as gff_score frameshifts stop_codons cds_local_json "
    "truncated reported_rank status"
).split())


def _paired(cigar, protein_span):
    ops = re.findall(r"([1-9][0-9]*)([MIDFGNUV])", cigar)
    if not ops or "".join(n + op for n, op in ops) != cigar:
        raise ValueError(f"invalid miniprot CIGAR: {cigar}")
    paired = sum(int(n) if op == "M" else int(op in "UV") for n, op in ops)
    missing = sum(int(n) for n, op in ops if op == "I") + sum(op == "G" for _, op in ops)
    if paired < 1 or paired + missing != protein_span:
        raise ValueError(f"CIGAR disagrees with protein span {protein_span}: {cigar}")
    return paired


def _parse(path, wid, protein_len, window_len):
    hits, pending, header = [], None, False
    with path.open() as f:
        for line_num, line in enumerate(f, 1):
            if line.rstrip()=="##gff-version 3":
                header=True
                continue
            if line.startswith("##PAF\t"):
                if pending:
                    raise ValueError(f"{path}:{line_num}: unpaired PAF")
                pending = line.rstrip().split("\t")[1:]
                if len(pending) < 12:
                    raise ValueError(f"{path}:{line_num}: truncated PAF")
                if pending[5] == "*":
                    pending = None
                continue
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip().split("\t")
            if len(row) != 9 or row[0] != wid:
                raise ValueError(f"{path}:{line_num}: unexpected GFF row")
            start, end = int(row[3])-1, int(row[4])
            if not 0 <= start < end <= window_len:
                raise ValueError(f"{path}:{line_num}: out-of-window GFF interval")
            attrs = dict(part.split("=", 1) for part in row[8].split(";") if "=" in part)
            if row[2] == "CDS":
                if not hits or attrs["Parent"] != hits[-1]["gff_id"]:
                    raise ValueError(f"{path}:{line_num}: orphan CDS")
                hits[-1]["cds"].append([start, end, int(row[7])])
                continue
            if row[2] != "mRNA":
                continue
            if not pending:
                raise ValueError(f"{path}:{line_num}: missing PAF for mRNA")
            paf, pending = pending, None
            plen, q0, q1 = map(int, paf[1:4])
            mlen, w0, w1, matches, block = map(int, paf[6:11])
            tags = {s[:2]: s[5:] for s in paf[12:]}
            if (plen != protein_len or not 0 <= q0 < q1 <= plen or
                    unquote(attrs["Target"]).split()[:3] != [paf[0], str(q0+1), str(q1)] or
                    mlen != window_len or paf[5] != wid or paf[4] != row[6] or
                    not start <= w0 < w1 <= end or block <= 0 or not 0 <= matches <= block):
                raise ValueError(f"{path}:{line_num}: inconsistent PAF and GFF")
            paired = _paired(tags["cg"], q1-q0)
            hits.append(dict(
                projection_id=wid+"."+attrs["ID"], gff_id=attrs["ID"],
                start0=start, end0=end, strand=row[6], score=float(row[5]),
                target_start0=q0, target_end0=q1, paf_as=int(tags["AS"]), gff_score=float(row[5]),
                reported_rank=int(attrs.get("Rank", len(hits)+1)), cigar=tags["cg"],
                ref_aa=plen, covered_ref_aa=paired, matches_aa=matches/3, alignment_columns=paired,
                paf_match_nt=matches, paf_block_nt=block, coverage=paired/plen,
                identity=min(1.0, matches/(3*paired)), identity_gapped=matches/block,
                frameshifts=int(tags["fs"]), stop_codons=int(tags["st"]), cds=[],
                raw_record_id=f"{path.name}:{line_num}",
            ))
    if not hits and not header:
        raise ValueError(f"{path}: missing miniprot GFF header on empty projection")
    if pending or any(not hit["cds"] for hit in hits):
        raise ValueError(f"{path}: incomplete miniprot output")
    hits.sort(key=lambda h: (-h["score"], h["reported_rank"], h["start0"]))
    return hits


def _argv(opts, threads, genome, peptide):
    return [opts["executable"], "--gff", "-t", str(threads),
            "-p", f"{opts['p']:.2f}", "-N", str(opts["max_secondary"]),
            "--outn", str(opts["outn"]), "--outs", f"{opts['outs']:.2f}",
            "--outc", str(opts["outc"]), "-G", str(opts["max_intron_bp"]),
            str(genome), str(peptide)]


def _report(locus, win, hits, threshold):
    base = {k: locus[k] for k in (*KEYS, "ref_transcript_id")}
    base.update(window_id=win["window_id"], query_contig=win["query_contig"])
    if not hits:
        yield dict(base, status="NO_HIT" if win["status"] == "OK" else "NO_WINDOW")
        return
    second = hits[1]["score"] if len(hits) > 1 else None
    ratio = second/hits[0]["score"] if second is not None and hits[0]["score"] > 0 else None
    competition = ("LIMIT" if hits[0]["truncated"] else "SINGLE" if second is None
                   else "NEAR_TIE" if ratio is not None and ratio >= threshold else "DISTINCT")
    for rank, hit in enumerate(hits, 1):
        if win["strand"] == "+":
            start, end = win["query_start0"]+hit["start0"], win["query_start0"]+hit["end0"]
            strand = hit["strand"]
        else:
            start, end = win["query_end0"]-hit["end0"], win["query_end0"]-hit["start0"]
            strand = "+" if hit["strand"] == "-" else "-"
        row = {**base, **hit}
        row.update(query_start0=start, query_end0=end, strand=strand, window_strand=hit["strand"],
                   window_start0=hit["start0"], window_end0=hit["end0"], rank=rank,
                   competition_status=competition, second_score=second if second is not None else ".",
                   competitor_ratio=ratio if ratio is not None else ".", protein_coverage=hit["coverage"],
                   protein_identity=hit["identity"], cds_local_json=json.dumps(hit["cds"], separators=(",", ":")),
                   truncated=int(hit["truncated"]), status="EMITTED")
        yield row


def run(loci: list[dict], windows: dict, proteins: dict[str, str], cfg: dict, out: Path, threads: int,
        *, run_aligner=None):
    """Project each protein against its own oriented target window without pooling loci."""
    run_aligner = _run if run_aligner is None else run_aligner
    opts = cfg["miniprot"]
    directory = out / "projections"
    directory.mkdir(parents=True, exist_ok=True)
    per_job = min(int(cfg["execution"]["threads_per_projection"]), int(threads))
    if per_job < 1:
        raise ValueError("invalid thread count")

    def project(locus):
        key = locus.get("event", locus["sv_id"])
        win = windows[key]
        if win["status"] != "OK":
            return [], None
        wid = win["window_id"]
        if not re.fullmatch(r"[A-Za-z0-9_-]+", wid):
            raise ValueError("invalid window ID")
        protein = proteins[key].rstrip("*")
        if not protein or "*" in protein:
            raise ValueError(f"{key}: invalid reference peptide")
        genome = directory / (wid+".fa")
        peptide = directory / (wid+".faa")
        raw = directory / (wid+".gff3")
        genome.write_text(f">{wid}\n{win['seq']}\n")
        peptide.write_text(f">P{wid}\n{protein}\n")
        cmd = run_aligner(_argv(opts, per_job, genome, peptide), raw, directory / (wid+".stderr"))
        hits = _parse(raw, wid, len(protein), len(win["seq"]))
        for rank, hit in enumerate(hits, 1):
            hit["rank"] = rank
            hit["truncated"] = len(hits) >= min(opts["outn"], opts["max_secondary"]+1)
        return hits, cmd

    by_event, commands, rows = {}, [], []
    with ThreadPoolExecutor(max_workers=threads//per_job) as pool:
        for locus, (hits, cmd) in zip(loci, pool.map(project, loci)):
            key = locus.get("event", locus["sv_id"])
            by_event[key] = hits
            if cmd is not None:
                commands.append(cmd)
            rows.extend(_report(locus, windows[key], hits, cfg["protein"]["competing_projection_ratio"]))
    _table(out / "evidence" / "projections.tsv", FIELDS, rows)
    return by_event, commands
