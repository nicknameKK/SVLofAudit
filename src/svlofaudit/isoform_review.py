"""Post-decision isoform comparisons. Nothing in this module participates in triage."""
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote
import gzip

from . import audit_splice, io

FLAG = "isoform_conflict_flag"
FIELDS = (*io.KEY, "orf_id", "query_contig", "strand", "cds_start0", "cds_end0",
          "chosen_introns", "source", "transcript_id", "other_introns", "extra_introns",
          "absent_introns", "library_ids", "support", "comparison")


def _transcripts(path, contigs):
    """Group CDS blocks by transcript ID, including GFF3 multiple Parent attributes."""
    grouped = defaultdict(set)
    op = gzip.open if Path(path).suffix in (".gz", ".bgz") else open
    with op(path, "rt", encoding="utf-8-sig") as fh:
        for n, line in enumerate(fh, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            row = line.rstrip("\r\n").split("\t")
            if len(row) != 9:
                raise ValueError(f"{path}:{n}: expected nine GFF3 columns")
            chrom, _, kind, begin, end, _, strand, _, text = row
            if kind != "CDS" or chrom not in contigs or strand not in ("+", "-"):
                continue
            attrs = dict(a.split("=", 1) for a in text.split(";") if "=" in a)
            u, v = int(begin)-1, int(end)
            if u < 0 or u >= v:
                raise ValueError(f"{path}:{n}: invalid CDS interval")
            for parent in attrs.get("Parent", "").split(","):
                if parent:
                    grouped[chrom, strand, unquote(parent)].add((u,v))
    if contigs and not grouped:
        raise ValueError("No stranded, parented query CDS on the reconstructed contigs")
    for (chrom, strand, tx), parts in sorted(grouped.items()):
        blocks = sorted(parts)
        if any(b>c for (_,b),(c,_) in zip(blocks, blocks[1:])):
            continue
        yield (chrom, strand, blocks[0][0], blocks[-1][1]), (tx, _introns(blocks))


def _introns(blocks):
    return frozenset((b,c) for (_,b),(c,_) in zip(blocks,blocks[1:]) if b<c)


def _sites(vals):
    return ",".join(f"{a}-{b}" for a,b in sorted(vals)) or "."


def annotate(calls, blocks, rna, cfg, query_gff=None, *, use_rna=False):
    """Apply only an informational field to existing decisions.

    Compare complete-CDS spans on the same strand. A different RNA junction inside
    that span reports competing local use, not proof of a phased full-length isoform.
    """
    records = []
    index = defaultdict(list)
    for r in blocks:
        index[io.event_key(r),r["orf_id"]].append(r)
    targets = {}
    for call in calls:
        call[FLAG] = "NOT_EVALUATED"
        if not use_rna and not query_gff:
            continue
        selected = index.get((io.event_key(call),call.get("orf_id")))
        call[FLAG] = "NO_RECONSTRUCTED_MODEL"
        if not selected or any(x["block_status"]!="RECONSTRUCTED" for x in selected):
            continue
        chroms = {(x["query_contig"],x["strand"]) for x in selected}
        parts = sorted((x["query_start0"],x["query_end0"]) for x in selected)
        if len(chroms)!=1 or any(a>=b for a,b in parts) or any(
                b>c for (_,b),(c,_) in zip(parts,parts[1:])):
            continue
        chrom, strand = next(iter(chroms))
        span = (chrom,strand,parts[0][0],parts[-1][1])
        targets.setdefault(span, []).append((call,_introns(parts)))
    annotations = defaultdict(list)
    if query_gff and targets:
        for span, pair in _transcripts(query_gff, {span[0] for span in targets}):
            if span in targets:
                annotations[span].append(pair)
    policy = cfg["splice"]
    for span, items in sorted(targets.items()):
        chrom,strand,start,end = span
        for call, chosen in items:
            base = dict(io.key(call), orf_id=call["orf_id"], query_contig=chrom, strand=strand,
                        cds_start0=start, cds_end0=end, chosen_introns=_sites(chosen))
            signals = []
            for tx, sites in annotations.get(span, ()):
                if sites == chosen:
                    continue
                signals.append("ANNOTATION")
                records.append(dict(base, source="ANNOTATION", transcript_id=tx,
                                    other_introns=_sites(sites), extra_introns=_sites(sites-chosen),
                                    absent_introns=_sites(chosen-sites), comparison="SAME_CDS_ENDPOINTS"))
            if use_rna:
                for a,b in rna.inside(chrom,start,end):
                    if (a,b) in chosen:
                        continue
                    site = _sites([(a,b)])
                    j = dict(junction_id=site, query_contig=chrom, strand=strand, intron_start0=a, intron_end0=b)
                    detail = audit_splice._support(j,rna,call["query_assembly"],policy)
                    units = {(x["source_type"],x["library_id"],x["molecule_set_id"],x["molecule_id"])
                             for x in detail if x["qualified"]}
                    if j["rna_status"]!="SUPPORTED" or not audit_splice._common_support([units],policy):
                        continue
                    evidence = sorted(f"{x['library_id']}:{x['unique_reads']}:{x['max_overhang_nt']}"
                                      for x in detail if x["qualified"])
                    signals.append("RNA")
                    records.append(dict(base,source="RNA",other_introns=site,extra_introns=site,
                                        library_ids=",".join(sorted({u[1] for u in units})),
                                        support=",".join(evidence),comparison="ALTERNATE_LOCAL_JUNCTION"))
            if signals:
                call[FLAG] = "ALTERNATIVE_" + "_AND_".join(sorted(set(signals)))
            elif use_rna or annotations.get(span):
                call[FLAG] = "NONE_DETECTED"
            else:
                call[FLAG] = "NO_COMPARABLE_ANNOTATION"
    return sorted(records,key=lambda r:(io.event_key(r),r["source"],r.get("transcript_id",""),r["other_introns"]))
