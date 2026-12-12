"""Strict phase validation and unique rescue of malformed reference metadata."""
import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest import mock

from svlofaudit import io, orf


ENABLED = {"isoforms": {"phase_policy": "strict_unique_clean_orf"}}
STRICT = {"isoforms": {"phase_policy": "strict"}}


def model(prefix="", minus=False, phases=("0", "0"), coding="ATGAAATAA"):
    """Split the lysine codon after its first base in transcription order."""
    left = prefix + coding[:4]
    right = coding[4:]
    genome = "CGT" + left + "GTCTAG" + right + "GT"
    a = 3 + len(left)
    intervals = [(3, a), (a+6, a+6+len(right))]
    strand = "-" if minus else "+"
    if minus:
        genome = io.revcomp(genome)
        intervals = [(len(genome)-j, len(genome)-i) for i, j in intervals]
    feat = {"CDS": sorted((i, j, strand, p) for (i, j), p in zip(intervals, phases))}
    return dict(ref_transcript_id="t"), genome, feat, strand


class PhaseChecks(unittest.TestCase):
    def test_clean_model_retains_split_codons_without_reinference(self):
        for minus in (False, True):
            row, genome, feat, strand = model(minus=minus, phases=("0", "2"))
            self.assertEqual(io.prepare_reference(row, genome, feat, strand, ENABLED), "MK")
            self.assertEqual(row["ref_phase_status"], "ORIGINAL")
            self.assertEqual(row["ref_phase_original"], "0,2")
            self.assertIsNone(row["ref_phase_attempts"])
            self.assertIsNone(row["ref_phase_inferred"])

    def test_zero_or_missing_phases_recovered_on_both_strands(self):
        for minus in (False, True):
            for phases in (("0", "0"), (".", "."), ("0", "."), ("1", "2")):
                with self.subTest(minus=minus, phases=phases):
                    row, genome, feat, strand = model(minus=minus, phases=phases)
                    old = copy.deepcopy(feat)
                    self.assertEqual(io.prepare_reference(row, genome, feat, strand, ENABLED), "MK")
                    self.assertEqual(feat, old)
                    self.assertEqual(row["ref_phase_status"], "REF_PHASE_REINFERRED")
                    self.assertEqual(row["ref_phase_original"], ",".join(phases))
                    self.assertEqual(row["ref_phase_inferred"], "0,2")
                    self.assertEqual(row["ref_phase_clean_frames"], 1)
                    self.assertEqual(row["ref_phase_offset"], 0)
                    self.assertEqual([a["clean"] for a in row["ref_phase_attempts"]], [True, False, False])

    def test_offsets_adjust_only_transcript_five_prime_end(self):
        for minus in (False, True):
            for offset in (1, 2):
                with self.subTest(minus=minus, offset=offset):
                    row, genome, feat, strand = model(prefix="C"*offset, minus=minus)
                    self.assertEqual(io.prepare_reference(row, genome, feat, strand, ENABLED), "MK")
                    self.assertEqual(row["ref_phase_offset"], offset)
                    self.assertEqual(row["ref_phase_inferred"], f"{offset},2")
                    original = row["ref_phase_input_blocks"]
                    working = row["exons"][::-1] if minus else row["exons"]
                    self.assertEqual(working[1], original[1])
                    i, j = original[0]
                    self.assertEqual(working[0], (i, j-offset) if minus else (i+offset, j))
                    loc, ref, _ = io.orient(row, genome, {})
                    self.assertEqual(orf.join(ref, loc["exons"]), "ATGAAATAA")
                    self.assertEqual(orf.reference(ref, loc["exons"]), "MK")

    def test_disabled_policy_does_not_try_any_alternative(self):
        for cfg in (None, {}, STRICT):
            row, genome, feat, strand = model()
            with self.assertRaisesRegex(io.ReferenceModelError, "phase"):
                io.prepare_reference(row, genome, feat, strand, cfg)
            self.assertEqual(row["ref_phase_status"], "REJECTED")
            self.assertIsNone(row["ref_phase_attempts"])

    def test_no_downstream_atg_or_terminal_trimming(self):
        for coding in ("CCCATGAAATAA", "ATGAAATAAC", "ATGAAATAGCC", "ATGTAGTAA",
                       "ATGNAATAA", "ATGAATGAA", "GTGAAATAA"):
            with self.subTest(coding=coding):
                row, genome, feat, strand = model(coding=coding)
                with self.assertRaises(io.ReferenceModelError) as caught:
                    io.prepare_reference(row, genome, feat, strand, ENABLED)
                self.assertEqual(caught.exception.reason, "REF_PHASE_NO_CLEAN_ORF")
                self.assertEqual(row["ref_phase_clean_frames"], 0)
                self.assertEqual(row["ref_phase_status"], "REJECTED")
                self.assertIsNone(row["ref_phase_offset"])
                self.assertNotIn("exons", row)

    def test_valid_phases_with_ptc_still_abstain(self):
        row, genome, feat, strand = model(coding="ATGTAGTAA", phases=("0", "2"))
        with self.assertRaises(io.ReferenceModelError) as caught:
            io.prepare_reference(row, genome, feat, strand, ENABLED)
        self.assertEqual(caught.exception.reason, "INCOMPLETE_REFERENCE_ORF")
        self.assertEqual(row["ref_phase_clean_frames"], 0)
        self.assertEqual(row["ref_phase_attempts"][0]["internal_ptc"], 1)

    def test_multiple_clean_candidates_fail_closed(self):
        # At a fixed 3' end only one offset can satisfy length % 3 == 0.
        # Inject conflicting validator results to exercise the defensive branch.
        row, genome, feat, strand = model()
        with mock.patch.object(io, "_frame_trial", side_effect=lambda s, i, n:
                               dict(offset=i, clean=(i < 2), failures=[])):
            with self.assertRaises(io.ReferenceModelError) as caught:
                io.prepare_reference(row, genome, feat, strand, ENABLED)
        self.assertEqual(caught.exception.reason, "REF_PHASE_AMBIGUOUS")
        self.assertEqual(row["ref_phase_clean_frames"], 2)
        self.assertEqual(row["ref_phase_status"], "REJECTED")

    def test_invalid_geometry_partial_or_bad_phase_token_not_repaired(self):
        for block in ((-1, 7, "+", "0"), (3, 17, "+", "0"), (3, 7, "-", "0"),
                      (3, 7, "+", "X")):
            row, genome, feat, strand = model()
            feat["CDS"][0] = block
            with self.assertRaises(io.ReferenceModelError):
                io.prepare_reference(row, genome, feat, strand, ENABLED)
            self.assertIsNone(row["ref_phase_attempts"])
        self.assertFalse(io._frame_trial("CATGAAATAA", 1, 1)["clean"])

    def test_batch_preserves_unusable_reference_keys_and_isolation(self):
        with TemporaryDirectory() as td:
            root = Path(td)
            _, genome, feat, _ = model()
            for name in ("reference.fa", "query.fa"):
                (root/name).write_text(">chr\n"+genome+"\n")
            rows = []
            lines = []
            for number, attrs in enumerate((";partial=true", "", ";start_range=.,5"), 1):
                gene, tx = "g"+str(number), "t"+str(number)
                lines.append(f"chr\tx\tmRNA\t4\t18\t.\t+\t.\tID={tx};Parent={gene}{attrs}\n")
                for a, b, strand, phase in feat["CDS"]:
                    lines.append(f"chr\tx\tCDS\t{a+1}\t{b}\t.\t{strand}\t{phase}\tParent={tx}\n")
                rows.append(dict(sv_id="v", ref_gene_id=gene, query_assembly="q", ref_contig="chr",
                                 ref_start0=9, ref_end0=9, svtype="INS", ref_transcript_id=tx,
                                 ref_phase_status="INJECTED"))
            gff = root/"reference.gff3"
            gff.write_text("".join(lines))
            before = gff.read_bytes()
            io.write(root/"candidates.tsv", rows)
            bad = []
            good, _, _ = io.load(root, ENABLED, rejected=bad)
            self.assertEqual([r["event"] for r in good], [io.event_id(rows[1])])
            self.assertEqual(good[0]["ref_phase_status"], "REF_PHASE_REINFERRED")
            self.assertEqual([r["event"] for r in bad], [io.event_id(rows[0]), io.event_id(rows[2])])
            self.assertTrue(all(r["reason_code"] == "PARTIAL_REFERENCE_MODEL" for r in bad))
            self.assertEqual({r["ref_gene_id"] for r in bad+good}, {"g1", "g2", "g3"})
            self.assertEqual(gff.read_bytes(), before)
            with self.assertRaises(io.ReferenceModelError):
                io.load(root, ENABLED)
