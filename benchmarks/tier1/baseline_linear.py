"""Reference-only overlap comparator for Tier 1, independent of SVLofAudit.

The two bases next to a zero-width insertion are queried for overlap. The
reported overlap length still counts only reference bases consumed by the SV.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote


KEY = ("sv_id", "ref_gene_id", "query_assembly")
COORD = ("ref_contig", "ref_start0", "ref_end0")
FIELDS = (*KEY, *COORD, "cds_overlap_bp", "splice_core_hit", "gene_body_hit",
          "linear_call", "label", "reason_code", "mechanism_tag", "splice_flag")


def models(path):
    """Index CDS by contig and transcript, and retain annotated gene bounds."""
    cds = defaultdict(set)
    bounds = {}
    with path.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GFF3 row {number}")
            chrom, _, feature, left, right, _, _, _, attributes = fields
            if feature not in {"CDS", "gene", "mRNA", "transcript"}:
                continue
            interval = int(left) - 1, int(right)
            if not 0 <= interval[0] < interval[1]:
                raise ValueError(f"Invalid interval at GFF3 row {number}")
            attrs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
            if feature == "CDS":
                for parent in attrs["Parent"].split(","):
                    cds[chrom, unquote(parent)].add(interval)
            elif "ID" in attrs:
                bounds[chrom, unquote(attrs["ID"])] = interval
    return {key: sorted(values) for key, values in cds.items()}, bounds


def classify(row, cds, bounds):
    chrom, tx = row["ref_contig"], row["ref_transcript_id"]
    blocks = cds.get((chrom, tx))
    unknown = (".", ".", ".", "UNKNOWN", "UNRESOLVED")
    if not blocks:
        return (*unknown, "NO_REFERENCE_CDS")
    try:
        left, right = int(row["ref_start0"]), int(row["ref_end0"])
    except (TypeError, ValueError):
        return (*unknown, "INVALID_COORDINATES")
    if not 0 <= left <= right:
        return (*unknown, "INVALID_COORDINATES")
    insertion = left == right
    start, end = (max(0, left - 1), right + 1) if insertion else (left, right)

    def hit(a, b):
        return start < b and end > a

    body = bounds.get((chrom, row["ref_gene_id"]), bounds.get((chrom, tx)))
    if body is None:
        body = blocks[0][0], blocks[-1][1]
    overlap = sum(max(0, min(right, b) - max(left, a)) for a, b in blocks)
    exon = any(hit(a, b) for a, b in blocks)
    core = False
    for (_, a), (b, _) in zip(blocks, blocks[1:]):
        if b < a:
            return (*unknown, "OVERLAPPING_REFERENCE_CDS")
        if b > a and (hit(a, min(a + 2, b)) or hit(max(a, b - 2), b)):
            core = True
    values = (overlap, int(core), int(hit(*body)))
    if exon or core:
        reason = "INSERTION_ADJACENT_CDS" if insertion else "CDS_OVERLAP"
        return (*values, "POSITIVE", "CONFIRMED_LOF", reason if exon else "SPLICE_CORE")
    if hit(*body):
        return (*values, "NEGATIVE", "FALSE_LOF_INTACT", "NONCODING_GENE_BODY")
    return (*values, "UNKNOWN", "UNRESOLVED", "OUTSIDE_GENE_BODY")


def run(inputs_dir: Path, output_tsv: Path):
    cds, bounds = models(inputs_dir / "reference.gff3")
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with (inputs_dir / "candidates.tsv").open(encoding="utf-8", newline="") as source, \
            output_tsv.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for row in csv.DictReader(source, delimiter="\t"):
            key = tuple(row[name] for name in KEY)
            if key in seen:
                raise ValueError(f"Tier 1 requires one linear candidate per key: {key!r}")
            seen.add(key)
            writer.writerow((*key, *(row[name] for name in COORD),
                             *classify(row, cds, bounds), ".", "."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs_dir", type=Path)
    parser.add_argument("output_tsv", type=Path)
    args = parser.parse_args()
    run(args.inputs_dir, args.output_tsv)
