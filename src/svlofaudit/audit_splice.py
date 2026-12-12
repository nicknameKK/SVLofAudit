"""Compare transferred splice boundaries with exact, stranded RNA observations.

Both DNA strings are supplied in transcript orientation. The query offset is
the genomic start of a forward window or the genomic end of a reverse window.
SUPPORTED denotes junction evidence only. The caller must verify the complete
coding sequence before setting any splice rescue flag.
"""

from __future__ import annotations

import csv
from bisect import bisect_left
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from ._compat import is_relative_to


@dataclass(frozen=True)
class Observation:
    source: str
    kind: str
    library: str
    molecule_set: str
    sample: str
    assembly: str
    subset: str
    contig: str
    start: int
    end: int
    strand: str
    specific: bool
    independent: bool
    unique: int = 0
    multi: int = 0
    overhang: int = 0
    molecule: str = ""
    full_length: bool = False
    file_key: tuple = ()


@dataclass
class RNA:
    junctions: dict = field(default_factory=lambda: defaultdict(list))

    _ordered: dict = field(default_factory=dict, repr=False)

    def inside(self, contig, start, end):
        """Observed junction coordinates entirely inside a genomic interval."""
        if not self._ordered and self.junctions:
            vals = defaultdict(list)
            for c, a, b in self.junctions:
                vals[c].append((a, b))
            self._ordered = {c:sorted(v) for c,v in vals.items()}
        coords = self._ordered.get(contig, [])
        for i in range(bisect_left(coords,(start,)),bisect_left(coords,(end,))):
            a, b = coords[i]
            if start < a < b < end:
                yield a, b

    def add(self, record):
        self._ordered.clear()
        if record.start < 0 or record.end <= record.start or record.strand not in {"+", "-", "."}:
            raise ValueError(f"Invalid RNA junction: {record.source}")
        self.junctions[record.contig, record.start, record.end].append(record)


def _manifest(path, fields):
    if not path.exists():
        return
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        names = reader.fieldnames or []
        if len(set(names)) != len(names) or not set(fields) <= set(names):
            raise ValueError(f"Invalid RNA manifest header: {path}")
        for row in reader:
            if None in row or any(not row[k] or row[k].strip() in {"", "."} for k in fields):
                raise ValueError(f"Invalid RNA metadata: {path}:{reader.line_num}")
            yield reader.line_num, row


def _metadata(row):
    return dict(library=row["library_id"], sample=row["sample_id"], assembly=row["query_assembly"],
                molecule_set=row.get("molecule_set_id", row["library_id"]),
                subset=row.get("subset", "."), specific=row.get("copy_specific", "1") == "1",
                independent=row.get("independent", "1") == "1")


def load_rna(inputs: Path, sj=None) -> RNA:
    """Index STAR SJ.out.tab (1-based closed) and optional Iso-Seq (0-based half-open).

    A STAR library must have one stable library_id across subsets and reruns.
    Aliases may share a molecule_set_id. Iso-Seq molecule IDs must be stable
    across all libraries from a sample. Missing manifests mean no evidence.
    """
    rna = RNA()
    shared = ("library_id", "sample_id", "query_assembly")
    manifest = Path(sj).resolve(strict=True) if sj else inputs / "rna.tsv"
    for _, row in _manifest(manifest, (*shared, "path")):
        relative = Path(row["path"])
        path = (manifest.parent / relative).resolve()
        if relative.is_absolute() or not is_relative_to(path, manifest.parent.resolve()):
            raise ValueError("RNA source must be a relative path inside the input directory")
        stat = path.stat()
        file_key = stat.st_dev, stat.st_ino
        with path.open(encoding="utf-8", newline="") as stream:
            for index, record in enumerate(csv.reader(stream, delimiter="\t"), 1):
                source = f"{relative.as_posix()}#L{index}"
                if len(record) != 9:
                    raise ValueError(f"Expected nine STAR fields: {source}")
                start, end, direction, motif, annotated, unique, multi, overhang = map(int, record[1:])
                if (direction not in {0, 1, 2} or motif not in range(7) or annotated not in {0, 1}
                        or min(unique, multi, overhang) < 0):
                    raise ValueError(f"Invalid STAR junction: {source}")
                rna.add(Observation(source, "STAR", **_metadata(row), contig=record[0],
                                    start=start - 1, end=end, strand=".+-"[direction],
                                    unique=unique, multi=multi, overhang=overhang, file_key=file_key))
    iso = (*shared, "contig", "intron_start0", "intron_end0", "strand", "molecule_id",
           "full_length", "copy_specific")
    for index, row in _manifest(inputs / "isoseq.tsv", iso):
        rna.add(Observation(f"isoseq.tsv#L{index}", "Iso-Seq", **_metadata(row),
                            contig=row["contig"], start=int(row["intron_start0"]),
                            end=int(row["intron_end0"]), strand=row["strand"],
                            molecule=row["molecule_id"], full_length=row["full_length"] == "1"))
    return rna


def _support(junction, rna, assembly, cfg):
    """Count complete evidence units without pooling subthreshold observations."""
    contig = junction["query_contig"]
    start, end = junction["intron_start0"], junction["intron_end0"]
    sample = cfg.get("sample_id", assembly)
    details = []
    libraries, sets, files, molecules = set(), set(), set(), set()
    # Keep one-base mismatches visible for diagnosing coordinate errors, but
    # never relax either boundary for the evidence count.
    keys = [(contig, start + d, end + a) for d, a in ((0, 0), (-1, 0), (1, 0), (0, -1), (0, 1))]
    records = (obs for key in keys for obs in rna.junctions.get(key, ()))
    for obs in records:
        star = obs.kind == "STAR"
        exact = (obs.start, obs.end) == (start, end)
        duplicate = ((obs.library in libraries or obs.molecule_set in sets or obs.file_key in files)
                     if star else obs.molecule in molecules)
        if obs.assembly != assembly:
            reason = "ASSEMBLY_MISMATCH"
        elif obs.sample != sample:
            reason = "SAMPLE_MISMATCH"
        elif obs.strand != junction["strand"]:
            reason = "STRAND_MISMATCH"
        elif not exact:
            reason = "BOUNDARY_MISMATCH"
        elif not obs.independent:
            reason = "NOT_INDEPENDENT"
        elif not obs.specific:
            reason = "NOT_COPY_SPECIFIC"
        elif star and obs.unique < max(3, cfg["min_star_unique_per_library"]):
            reason = "LOW_UNIQUE"
        elif star and obs.overhang < max(12, cfg["min_star_overhang_nt"]):
            reason = "SHORT_OVERHANG"
        elif not star and not obs.full_length:
            reason = "NOT_FULL_LENGTH"
        elif duplicate:
            reason = "REPEATED_LIBRARY" if star else "REPEATED_MOLECULE"
        else:
            reason = "."
            if star:
                libraries.add(obs.library)
                sets.add(obs.molecule_set)
                files.add(obs.file_key)
            else:
                molecules.add(obs.molecule)
        accepted = reason == "."
        details.append(dict(
            junction_id=junction["junction_id"], source_id=obs.source, library_id=obs.library,
            molecule_id=obs.molecule or ".",
            molecule_set_id=obs.molecule_set, sample_id=obs.sample, mapped_assembly=obs.assembly,
            subset=obs.subset, source_type=obs.kind, strand=obs.strand,
            exact_match=int(exact and obs.strand == junction["strand"] and obs.assembly == assembly),
            unique_reads=obs.unique if star else ".", multi_reads=obs.multi if star else ".",
            max_overhang_nt=obs.overhang if star else ".", dedup_fl_molecules="." if star else int(accepted),
            independent=int(obs.independent and not duplicate), copy_specific=int(obs.specific),
            qualified=int(accepted), exclusion_reason=reason))
    supported = (len(libraries) >= max(2, cfg.get("min_star_libraries",2)) or
                 len(molecules) >= max(2, cfg.get("min_isoseq_full_length_molecules",2)))
    state = "SUPPORTED" if supported else ("PARTIAL" if libraries or molecules else "NO_SUPPORT")
    junction.update(rna_status=state, eligible_libraries=len(libraries),
                    unique_full_length_molecules=len(molecules))
    return details


def _motif(seq, start, end):
    return seq[start:start + 2] + "-" + seq[end - 2:end] if end - start >= 4 else "."


def _alternatives(seq, left, right, reference, observed, allowed, limit):
    """Only adjust the damaged side(s). A shifted acceptor shortens the CDS."""
    damaged_d = reference[:2] != observed[:2]
    damaged_a = reference[-2:] != observed[-2:]
    offsets = [i for i in range(-limit, limit + 1) if i]
    for d in (offsets if damaged_d else (0,)):
        for a in (offsets if damaged_a else (0,)):
            start, end = left[1] + d, right[0] + a
            if (d - a) % 3 or not left[0] < start < end < right[1]:
                continue
            motif = _motif(seq, start, end)
            if motif in allowed:
                yield start, end, motif


def _motifs(ref: str, seq: str, ref_exons: list[tuple], query_exons: list[tuple],
          contig: str, offset: int, strand: str, assembly: str, rna: RNA, cfg: dict) -> dict:
    """Audit an ordered, one-to-one transfer of reference coding blocks."""
    cfg = cfg["splice"]
    allowed = set(cfg["canonical_pairs"]) & {"GT-AG", "GC-AG", "AT-AC"}
    limit = min(50, cfg["max_cryptic_offset_nt"])
    seq = seq.upper()
    result = dict(status="CONFLICT", exons=list(query_exons), junctions=[], support=[])
    if not ref_exons or len(ref_exons) != len(query_exons) or strand not in {"+", "-"}:
        return result
    if any(not 0 <= x < y <= len(ref) for x, y in ref_exons):
        return result
    if any(not 0 <= x <= y <= len(seq) for x, y in query_exons):
        return result
    if offset < (0 if strand == "+" else len(seq)):
        return result
    conflict = False
    lost = any(x == y for x, y in query_exons)
    damaged = 0
    candidates = []
    for i, (left, right) in enumerate(zip(query_exons, query_exons[1:])):
        donor, acceptor = left[1], right[0]
        reference = _motif(ref, ref_exons[i][1], ref_exons[i + 1][0]).upper()
        observed = _motif(seq, donor, acceptor)

        def record(start, end, motif, alternative):
            d, a = start - donor, end - acceptor
            first, last = ((offset + start, offset + end) if strand == "+" else
                           (offset - end, offset - start))
            row = dict(junction_index=i+1, junction_id=f"J{i + 1}:D{d:+d}:A{a:+d}", query_contig=contig,
                       intron_start0=first, intron_end0=last, strand=strand,
                       ref_motif=reference, query_motif=motif,
                       canonical_preserved=int(not alternative and reference in allowed and motif == reference),
                       cryptic_candidate=int(alternative), offset_nt=(d - a if d and a else d or a),
                       in_frame=1 if alternative or motif == reference else ".",
                       rna_status="NOT_TESTED", eligible_libraries=".",
                       unique_full_length_molecules=".", splice_flag=".")
            result["junctions"].append(row)
            return row

        if donor > acceptor:
            conflict = True
            continue
        raw = record(donor, acceptor, observed, False)
        if left[0] == donor or right[1] == acceptor:
            raw.update(rna_status="EXON_LOSS", canonical_preserved=0, in_frame=".")
            continue
        if reference not in allowed or set(observed) - set("ACGT-"):
            conflict = True
            continue
        if observed == reference:
            continue
        if observed in allowed:
            # Switching between canonical motif pairs is not proof of an intact junction.
            conflict = True
            continue
        damaged += 1
        for start, end, motif in _alternatives(seq, left, right, reference, observed, allowed, limit):
            row = record(start, end, motif, True)
            result["support"].extend(_support(row, rna, assembly, cfg))
            candidates.append((i, start, end, row["rna_status"]))

    supported = [item for item in candidates if item[3] == "SUPPORTED"]
    partial = any(item[3] == "PARTIAL" for item in candidates)
    if conflict or len(supported) > 1 or (supported and (partial or lost or damaged > 1)):
        return result
    if damaged > 1:
        # Independent junction counts cannot phase a chain of substitutions.
        if candidates:
            result["status"] = "CANDIDATE"
        return result
    if not candidates:
        result["status"] = "DISRUPTED" if damaged or lost else "INTACT"
        return result
    result["status"] = "SUPPORTED" if supported else "CANDIDATE"
    if supported or len(candidates) == 1:
        i, start, end, _ = (supported or candidates)[0]
        result["exons"][i] = (query_exons[i][0], start)
        result["exons"][i + 1] = (end, query_exons[i + 1][1])
    return result

ULTRA = "ULTRA_SHORT_INTRON_UNSPLICEABLE_NEEDS_RNA"
GRAY = "SHORTENED_INTRON_GRAYZONE_NEEDS_RNA"


def _common_support(units, cfg):
    """Shared independent libraries for every risky junction of the selected model.

    STAR supports exact junctions, not molecular phasing. For Iso-Seq require
    the same full-length molecules across the relevant junctions, in >=2 libraries.
    """
    if not units:
        return False
    shared = set.intersection(*units)
    minimum = max(2, cfg.get("min_short_intron_libraries", 2))
    for kind in ("STAR", "Iso-Seq"):
        identities = {(lib, pool) for k, lib, pool, _ in shared if k == kind}
        if kind == "Iso-Seq":
            molecules = {m for k, _, _, m in shared if k == kind}
            if len(molecules) < max(2, cfg.get("min_isoseq_full_length_molecules", 2)):
                continue
        required = max(minimum, cfg.get("min_star_libraries", 2)) if kind == "STAR" else minimum
        # Deduplicate both aliases of a molecule pool and reused library IDs.
        # A bipartite matching avoids accepting two labels for one unit.
        assigned = {}
        def match(lib, seen):
            for l, pool in sorted(identities):
                if l != lib or pool in seen or pool in ("", "."):
                    continue
                seen.add(pool)
                if pool not in assigned or match(assigned[pool], seen):
                    assigned[pool] = lib
                    return True
            return False
        for lib in sorted({l for l, _ in identities}):
            if match(lib, set()) and len(assigned) >= required:
                return True
    return False


def check(ref, seq, ref_exons, query_exons, contig, offset, strand, assembly, rna, cfg, *, edit=None):
    """Measure the selected chain, comparing each junction to its own reference intron."""
    result = _motifs(ref, seq, ref_exons, query_exons, contig, offset, strand, assembly, rna, cfg)
    policy = cfg["splice"]
    floor = policy.get("min_spliceable_intron_bp", 50)
    gray = policy.get("shortened_intron_grayzone_bp", 70)
    chosen = result["exons"]
    risk, kept, shortened = [], [], []
    # Keep alternate junctions in the table but exclude unselected ones from the gate.
    for j in result["junctions"]:
        i = j["junction_index"]-1
        x, y = ref_exons[i][1], ref_exons[i+1][0]
        start, end = chosen[i][1], chosen[i+1][0]
        q0,q1 = ((offset+start, offset+end) if strand=="+" else (offset-end,offset-start))
        selected = (j["intron_start0"],j["intron_end0"]) == (q0,q1)
        rbp = y-x
        qbp = j["intron_end0"]-j["intron_start0"]
        # A local decrease alone cannot attribute a change to an unrelated SV.
        overlaps = (edit is not None and edit.get("delta_nt",0)<0 and
                    edit.get("effective_ref_start0",edit.get("ref_start0",y)) < y and
                    edit.get("effective_ref_end0",edit.get("ref_end0",x)) > x)
        affected = qbp < rbp and overlaps
        rule = ULTRA if qbp < floor else GRAY if affected and rbp >= gray and qbp < gray else "."
        j.update(ref_intron_bp=rbp, query_intron_bp=qbp, selected_junction=int(selected),
                 intron_shortened_by_sv=int(affected), short_intron_rule=rule,
                 short_intron_rna_status="NOT_EVALUATED" if not selected else "NOT_REQUIRED")
        if not selected:
            continue
        kept.append(j)
        shortened.append(affected)
        if rule != ".":
            if j["rna_status"] == "NOT_TESTED":
                result["support"].extend(_support(j, rna, assembly, policy))
            risk.append(j)
    if risk:
        units=[]
        for j in kept:
            if j["short_intron_rule"] == "." and not j["cryptic_candidate"]:
                continue
            accepted = {(d["source_type"],d["library_id"],d["molecule_set_id"],d["molecule_id"])
                        for d in result["support"] if d["junction_id"]==j["junction_id"] and d["qualified"]}
            units.append(accepted)
        approved = _common_support(units, policy)
        for j in risk:
            j["short_intron_rna_status"] = "SUPPORTED" if approved else "NEEDS_RNA"
        result["short_intron_gate"] = ("RNA_SUPPORTED" if approved else
            ULTRA if any(j["short_intron_rule"] == ULTRA for j in risk) else GRAY)
    else:
        result["short_intron_gate"] = "NOT_REQUIRED"
    complete = len(kept)==len(ref_exons)-1 and len(chosen)==len(ref_exons)
    result["min_ref_intron_bp"] = min((b[0]-a[1] for a,b in zip(ref_exons,ref_exons[1:])), default=None)
    result["min_query_intron_bp"] = min((j["query_intron_bp"] for j in kept),default=None) if complete else None
    result["intron_shortened_by_sv"] = int(any(shortened)) if complete else None
    for j in result["junctions"]:
        j.update(min_ref_intron_bp=result["min_ref_intron_bp"],min_query_intron_bp=result["min_query_intron_bp"])
    return result
