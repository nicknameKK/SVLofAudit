"""Junction-only controls for Tier 1. ORF adjudication is a separate step."""

import tempfile
import unittest
from pathlib import Path

from svlofaudit.audit_splice import check, load_rna


CFG = {"splice": {"canonical_pairs": ["GT-AG", "GC-AG", "AT-AC"],
                  "max_cryptic_offset_nt": 50, "min_star_unique_per_library": 3,
                  "min_star_libraries": 2, "min_star_overhang_nt": 12,
                  "min_isoseq_full_length_molecules": 2}}
REF = "C" * 60 + "GT" + "C" * 116 + "AG" + "C" * 60
BLOCKS = [(0, 60), (180, 240)]


def donors(*positions):
    bases = list(REF)
    bases[60:62] = "CC"
    for pos in positions:
        bases[pos:pos + 2] = "GT"
    return "".join(bases)


class SpliceContract(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.files = 0
        (self.root / "rna.tsv").write_text(
            "library_id\tsample_id\tquery_assembly\tpath\tmolecule_set_id\tcopy_specific\n",
            encoding="utf-8")

    def star(self, lib, start=1054, end=1180, strand=1, reads=3, overhang=12,
             sample="Q", assembly="Q", pool=None, copy=1):
        self.files += 1
        path = self.root / f"lib{self.files}.SJ.out.tab"
        path.write_text(f"chr\t{start + 1}\t{end}\t{strand}\t{strand}\t0\t{reads}\t99\t{overhang}\n",
                        encoding="utf-8")
        with (self.root / "rna.tsv").open("a", encoding="utf-8") as stream:
            stream.write(f"{lib}\t{sample}\t{assembly}\t{path.name}\t{pool or lib}\t{copy}\n")

    def audit(self, seq, strand="+", blocks=BLOCKS):
        return check(REF, seq, BLOCKS, blocks, "chr", 1000 if strand == "+" else 1240,
                     strand, "Q", load_rna(self.root), CFG)

    def test_canonical_comparison_and_in_frame_limits(self):
        self.assertEqual(self.audit(REF)["status"], "INTACT")
        self.assertEqual(self.audit(donors(60, 54))["status"], "INTACT")
        self.assertEqual(self.audit(donors())["status"], "DISRUPTED")
        self.assertEqual(self.audit(donors(9, 55, 111))["status"], "DISRUPTED")
        self.assertEqual(self.audit(REF[:60] + "GC" + REF[62:])["status"], "CONFLICT")
        self.assertEqual(self.audit(REF[:60] + "NN" + REF[62:])["status"], "CONFLICT")
        self.assertEqual(self.audit(REF, blocks=[(0, 0), (180, 240)])["status"], "DISRUPTED")

    def test_candidates_without_support_remain_unresolved(self):
        single = self.audit(donors(54))
        self.assertEqual(single["status"], "CANDIDATE")
        self.assertEqual(single["exons"], [(0, 54), (180, 240)])
        self.assertEqual(single["junctions"][1]["offset_nt"], -6)
        self.assertEqual(single["junctions"][1]["eligible_libraries"], 0)
        multiple = self.audit(donors(54, 66))
        self.assertEqual(multiple["status"], "CANDIDATE")
        self.assertEqual(multiple["exons"], BLOCKS)
        self.assertEqual(len(multiple["junctions"]), 3)
        self.assertTrue(all(j["splice_flag"] == "." for j in multiple["junctions"]))

    def test_acceptor_both_directions(self):
        for delta in (-3, 3):
            seq = list(REF)
            seq[178:180] = "CC"
            seq[178 + delta:180 + delta] = "AG"
            result = self.audit("".join(seq))
            self.assertEqual(result["status"], "CANDIDATE")
            self.assertEqual(result["exons"], [(0, 60), (180 + delta, 240)])

    def test_two_libraries_and_conflicting_alternatives(self):
        self.star("L1")
        self.star("L2")
        result = self.audit(donors(54, 66))
        self.assertEqual(result["status"], "SUPPORTED")
        self.assertEqual(result["exons"], [(0, 54), (180, 240)])
        self.assertTrue(all(row["splice_flag"] == "." for row in result["junctions"]))
        self.star("L1", start=1066)
        self.star("L2", start=1066)
        self.assertEqual(self.audit(donors(54, 66))["status"], "CONFLICT")

    def test_partial_or_wrong_metadata_never_pool(self):
        self.star("L1")
        self.star("L1", reads=100)
        self.star("alias", pool="L1")
        self.star("L2", reads=2)
        self.star("L3", overhang=11)
        self.star("L4", sample="other")
        self.star("L5", assembly="other")
        self.star("L6", strand=2)
        self.star("L7", start=1055)
        self.star("L8", copy=0)
        result = self.audit(donors(54))
        self.assertEqual(result["status"], "CANDIDATE")
        self.assertEqual(result["junctions"][1]["eligible_libraries"], 1)
        self.assertEqual(sum(r["qualified"] for r in result["support"]), 1)
        self.assertTrue({"SAMPLE_MISMATCH", "ASSEMBLY_MISMATCH", "STRAND_MISMATCH", "REPEATED_LIBRARY",
                         "SHORT_OVERHANG", "LOW_UNIQUE", "NOT_COPY_SPECIFIC"}
                        <= {r["exclusion_reason"] for r in result["support"]})

    def test_reverse_window_uses_global_end(self):
        for library in ("L1", "L2"):
            self.star(library, 1060, 1186, 2)
        result = self.audit(donors(54), "-")
        self.assertEqual(result["status"], "SUPPORTED")
        row = result["junctions"][1]
        self.assertEqual((row["strand"], row["intron_start0"], row["intron_end0"]), ("-", 1060, 1186))

    def test_isoseq_unique_full_length_molecules(self):
        path = self.root / "isoseq.tsv"
        header = ("library_id\tsample_id\tquery_assembly\tcontig\tintron_start0\tintron_end0\t"
                  "strand\tmolecule_id\tfull_length\tcopy_specific\n")
        prefix = "L\tQ\tQ\tchr\t1054\t1180\t+\t"
        path.write_text(header + "".join(prefix + row + "\n" for row in (
            "M1\t1\t1", "M1\t1\t1", "M2\t0\t1", "M3\t1\t0")), encoding="utf-8")
        first = self.audit(donors(54))
        self.assertEqual(first["status"], "CANDIDATE")
        self.assertEqual(first["junctions"][1]["unique_full_length_molecules"], 1)
        with path.open("a", encoding="utf-8") as stream:
            stream.write(prefix + "M4\t1\t1\n")
        self.assertEqual(self.audit(donors(54))["status"], "SUPPORTED")
