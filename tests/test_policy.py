from pathlib import Path
import unittest
from svlofaudit import orf, config, copies, triage

CFG = config.read(Path(__file__).resolve().parents[1]/"config/defaults.toml")


class ConservativeCalls(unittest.TestCase):
    def call(self, tag, coverage, loss, status="INTACT", pair=False, **other):
        model = dict(intact=True, loss_fraction=loss, unresolved_frameshifts=0,
                     internal_stop_count=0, terminal_uncertain=False, start_ok=True, stop_ok=True)
        model.update(other)
        hit = dict(coverage=coverage, identity=.98, frameshifts=0, stop_codons=0)
        return triage.judge(dict(putative=tag, lost_exon=False, inversion=False), hit, model, status, pair, CFG)

    def test_tiered_limits(self):
        for t in ("intronic_or_utr_benign", "breakpoint_shift_artifact"):
            self.assertEqual(self.call(t, .98, 0)["label"], triage.INTACT)
            self.assertEqual(self.call(t, .979, 0)["label"], triage.REVIEW)
        self.assertEqual(self.call(".", .979, 0, pair=True)["label"], triage.REVIEW)
        for status in ("INTACT", "SUPPORTED"):
            for cov, loss, label in [(.90, .10, triage.INTACT), (.899, .10, triage.REVIEW),
                                      (.96, .101, triage.REVIEW), (.80, .20, triage.REVIEW),
                                      (.49, .50, triage.REVIEW)]:
                self.assertEqual(self.call("inframe_or_compensatory_indel", cov, loss, status)["label"], label)

    def test_candidate_never_rescued(self):
        result = self.call("intronic_or_utr_benign", 1, 0, "CANDIDATE")
        self.assertEqual((result["label"], result["mechanism_tag"]),
                         (triage.REVIEW, "cryptic_splice_candidate_needs_rna"))
        self.assertEqual(self.call(".", 1, 0, "SUPPORTED", intact=False)["label"], triage.REVIEW)

    def test_terminal_review(self):
        self.assertEqual(self.call(".", 1, 0, terminal_uncertain=True)["label"], triage.REVIEW)

    def test_overlap_union(self):
        seq = "N"+"A"*5000+"N"+"A"*4000
        self.assertEqual(orf.gap_counts(seq, (4999, 5500), (5000, 5003), 2000), (2, 1))
        self.assertEqual(orf.gap_counts(seq, (6000, 7000), (7900, 8000), 2000), (2, 0))

    def test_competition(self):
        for ratio, expected in [(.949, False), (.95, True), (1, True)]:
            hits = [dict(score=score, truncated=False) for score in (1, ratio)]
            self.assertEqual(bool(copies.competition(hits, CFG)), expected)
        self.assertTrue(copies.competition([dict(truncated=True)], CFG))

    def test_uncompensated_and_ptc(self):
        self.assertEqual(orf.translate("ATGTAGTGA"), "M**")
        for seq in ["ATGTGAAAATAA", "ATGAATAA"]:
            model, _, _ = orf.inspect(seq, [(0, len(seq))], 12)
            self.assertFalse(model["intact"])

    def test_coordinate_conversion(self):
        self.assertEqual(orf.global_interval(dict(strand="-", query_end0=5000), 80, 92), (4908, 4920))

    def test_compensating_events_require_positions_direction_and_spacing(self):
        hit = dict(frameshifts=2, target_start0=0, cigar="7M1F4M2G6M")
        state = dict(putative="inframe_or_compensatory_indel",
                     edit=dict(distance_cds_nt=12, delta_nt=0, cds_offset0=21,
                               ref_seq="ACCCGAACTTACA", alt_seq="TACCCGAACTTAC"))
        self.assertTrue(orf.explained_frameshifts(hit, state, CFG))
        for bad in ("7M2G4M1F6M", "3M1F4M2G10M", "7M1F4M1G6M", "7M1F1M2G9M"):
            self.assertFalse(orf.explained_frameshifts(dict(hit, cigar=bad), state, CFG))
        state["edit"]["distance_cds_nt"] = 33
        self.assertFalse(orf.explained_frameshifts(hit, state, CFG))

    def test_multiblock_copy_requires_confirmed_fragment(self):
        ref = "ATGAAAGTAGCCCTAA"
        seq = ref[:3]+"TAA"+"ACA"+ref
        blocks = [(0, 6), (10, 16)]
        win = dict(seq=seq, ref_start0=0, ref_end0=len(ref), strand="+", query_start0=0)
        locus = dict(exons=blocks, ref_start0=3, ref_end0=16, svtype="DUP")
        state = orf.reconstruct(locus, win, ref, CFG)
        self.assertTrue(state["context_verified"])
        self.assertFalse(state["resolved"])
        top = dict(start0=9, end0=len(seq), strand="+", coverage=1, identity=1,
                   frameshifts=0, stop_codons=0, covered_ref_aa=3)
        partial = dict(start0=0, end0=3, strand="+", covered_ref_aa=1)
        self.assertTrue(copies.tandem(ref, blocks, win, state, [top, partial], CFG)["complete"])
        self.assertFalse(copies.tandem(ref, blocks, win, state, [top], CFG)["complete"])
        bad = dict(win, seq=seq[:3]+"AAC"+seq[6:])
        self.assertFalse(copies.tandem(ref, blocks, bad, state, [top, partial], CFG)["complete"])
