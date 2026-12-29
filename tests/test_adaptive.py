"""Phase 2a.1 anchor policy controls using a mocked PAF, never a holdout."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from svlofaudit import extract_windows as aw


class AdaptiveAnchors(unittest.TestCase):
    def setUp(self):
        self.cfg = dict(
            windows=dict(anchor_length_bp=2000, anchor_search_each_side_bp=50000,
                         anchor_steps_bp=[5000, 150, 15000, 30000], max_window_bp=250000,
                         min_anchor_coverage=.90, min_anchor_identity=.90, min_anchor_mapq=30,
                         locus_gap_flank_bp=2000),
            minimap2=dict(preset="asm10", secondary=True, max_secondary=20,
                          competitor_score_ratio=.95),
        )
        self.locus = dict(sv_id="S1", ref_gene_id="G1", query_assembly="Q", event="E1",
                          ref_contig="ref", exons=[(40000, 40100), (40700, 41000)],
                          ref_start0=40050, ref_end0=40065)
        self.wid = aw.event_id(self.locus, "W")
        self.query = "A"*108000
        self.reference = "ACGT"*27000

    def hit(self, name, start, *, strand="+", score=1000, s2=0, mapq=60, matches=2000):
        return (f"{self.wid}{name}\t2000\t0\t2000\t{strand}\tq\t{len(self.query)}\t{start}\t"
                f"{start+2000}\t{matches}\t2000\t{mapq}\tAS:i:{score}\ts1:i:1000\ts2:i:{s2}"
                "\tcg:Z:2000M\n")

    def simulate(self, *alignments):
        def mock_run(argv, stdout, stderr):
            stdout.write_text("".join(alignments))
            return {"argv": argv, "returncode": 0}

        with TemporaryDirectory() as temp, patch.object(aw, "_run", side_effect=mock_run) as run:
            out = Path(temp)
            windows, commands = aw.run([self.locus], {"ref": self.reference}, {"q": self.query},
                                       out/"query.fa", self.cfg, out, 12)
            run.assert_called_once()
            self.assertEqual(len(commands), 1)
            self.assertIn("--no-hash-name", commands[0]["argv"])
            self.assertIn("--secondary=yes", commands[0]["argv"])
            with (out/"evidence"/"anchors.tsv").open() as stream:
                self.rows = list(csv.DictReader(stream, delimiter="\t"))
            self.assertTrue(all(r["anchor_id"].startswith(self.wid) for r in self.rows))
            with (out/"evidence"/"anchor_ambiguity.tsv").open() as stream:
                self.ambiguity = list(csv.DictReader(stream, delimiter="\t"))
            self.by_name = {r["anchor_id"][len(self.wid):]: r
                            for r in self.rows if r["rank"] in ("0", "1")}
            self.submitted = (out/"projections"/"anchors.fa").read_text()
            self.exported = (out/"projections"/"windows.fa").read_text()
            return windows["E1"]

    def test_passing_legacy_pair_ignores_unneeded_competition(self):
        win = self.simulate(self.hit("L", 33000), self.hit("R", 46000), self.hit("L2", 37850, s2=999))
        self.assertEqual((win["status"], win["ref_start0"], win["ref_end0"]), ("OK", 35000, 46000))
        self.assertEqual(len(win["seq"]), 11000)
        self.assertEqual(self.by_name["L2"]["status"], "NOT_TRIED")
        self.assertEqual(self.by_name["L2"]["attempted"], "0")
        self.assertEqual(sum(int(r["selected"]) for r in self.rows), 2)
        self.assertEqual(sum(int(r["attempted"]) for r in self.rows), 2)
        self.assertEqual(self.ambiguity, [])

    def test_weak_side_keeps_other_anchor_and_records_initial_failure(self):
        win = self.simulate(self.hit("L", 33000, matches=1799), self.hit("R", 46000),
                            self.hit("L2", 37850), self.hit("R2", 41150, s2=999))
        self.assertEqual((win["left_anchor_id"], win["right_anchor_id"]), (self.wid+"L2", self.wid+"R"))
        self.assertEqual((win["ref_start0"], win["ref_end0"]), (39850, 46000))
        self.assertEqual((win["query_start0"], win["query_end0"]), (39850, 46000))
        self.assertEqual(self.by_name["L2"]["initial_reason"], "WEAK_ANCHOR")
        self.assertEqual(self.by_name["L"]["reason"], "WEAK_ANCHOR")
        self.assertEqual(self.by_name["L2"]["selected"], "1")
        self.assertEqual(self.by_name["R2"]["attempted"], "0")
        self.assertEqual(self.by_name["L3"]["attempted"], "0")

    def test_independent_missing_and_mapq_fallback(self):
        win = self.simulate(self.hit("R", 46000, mapq=29), self.hit("L3", 23000), self.hit("R4", 71000))
        self.assertEqual(win["status"], "OK")
        self.assertEqual((win["ref_start0"], win["ref_end0"]), (25000, 71000))
        self.assertEqual(self.by_name["L3"]["initial_reason"], "NO_ANCHOR_HIT")
        self.assertEqual(self.by_name["R4"]["initial_reason"], "ANCHOR_MAPQ")
        self.assertEqual(self.by_name["L4"]["attempted"], "0")
        self.assertEqual(self.by_name["R3"]["reason"], "NO_ANCHOR_HIT")

    def test_competition_stops_initial_and_later_rounds(self):
        for name, following in (("L", "L2"), ("L2", "L3")):
            for cause, hits in (
                ("COMPETING_ANCHORS", [self.hit(name, 33000), self.hit(name, 80000, score=950)]),
                ("COMPETING_ANCHORS", [self.hit(name, 33000, s2=950, mapq=0)]),
                ("ANCHOR_HIT_LIMIT", [self.hit(name, 33000)]+[
                    self.hit(name, 1000*i, score=500) for i in range(20)]),
            ):
                with self.subTest(side=name, cause=cause, n=len(hits)):
                    win = self.simulate(*hits, self.hit("R", 46000), self.hit(following, 22000))
                    self.assertEqual((win["status"], win["reason"]), ("AMBIGUOUS", cause))
                    self.assertEqual(self.by_name[name]["final_step"], "1")
                    self.assertEqual(self.by_name[following]["attempted"], "0")
                    self.assertEqual(self.exported, "")
                    self.assertTrue(all(r["window_reason"] == cause for r in self.ambiguity))
                    left = [r for r in self.ambiguity if r["side"] == "left"]
                    self.assertEqual(len(left), len(hits))
                    self.assertEqual(left[0]["score_drop"], "0")
                    self.assertEqual(left[0]["emitted_hits"], str(len(hits)))
                    self.assertEqual(self.ambiguity[0]["top_pair_agrees"], "1")

    def test_sv_endpoints_extend_beyond_coding_span(self):
        self.locus.update(ref_start0=31000, ref_end0=62000, ref_strand="-")
        win = self.simulate(self.hit("L", 24000), self.hit("R", 67000))
        self.assertEqual((win["ref_start0"], win["ref_end0"]), (26000, 67000))
        self.assertEqual(self.by_name["L"]["ref_start0"], "24000")
        self.assertEqual(self.by_name["R"]["ref_end0"], "69000")
        self.assertEqual(self.by_name["L2"]["ref_end0"], "30850")
        self.assertEqual(self.by_name["R2"]["ref_start0"], "62150")

    def test_unavailable_reference_step_is_never_negative_indexed(self):
        self.locus.update(ref_start0=2400)
        win = self.simulate(self.hit("L2", 250), self.hit("R", 46000))
        self.assertEqual(win["ref_start0"], 2250)
        self.assertNotIn(f">{self.wid}L\n", self.submitted)
        self.assertIn(f">{self.wid}L2\n", self.submitted)
        self.assertEqual(self.by_name["L"]["submitted"], "0")
        self.assertEqual(self.by_name["L2"]["initial_reason"], "INSUFFICIENT_REFERENCE_FLANK")

    def test_reverse_gap_context_kept_outside_projected_sequence(self):
        self.wid = aw.event_id(self.locus, "W")
        self.query = "G"*2000+"T"*1300+"N"+"C"*1999
        win = self.simulate(self.hit("L2", 3300, strand="-"), self.hit("R2", 0, strand="-"))
        self.assertEqual(win["status"], "OK")
        self.assertEqual(win["seq"], "A"*1300)
        self.assertEqual(win["gap_left_seq"], "G"*1999+"N")
        self.assertEqual(win["gap_right_seq"], "C"*2000)
        self.assertEqual(self.exported, f">{self.wid}\n"+"A"*1300+"\n")

    def test_discordance_or_window_limit_never_retries_a_passing_side(self):
        win = self.simulate(self.hit("L", 33000), self.hit("R", 46000, strand="-"),
                            self.hit("R2", 41150))
        self.assertEqual(win["reason"], "DISCORDANT_ANCHORS")
        self.assertEqual(self.by_name["R2"]["attempted"], "0")
        self.cfg["windows"]["max_window_bp"] = 10000
        win = self.simulate(self.hit("L", 33000), self.hit("R", 46000), self.hit("R2", 41150))
        self.assertEqual(win["reason"], "WINDOW_TOO_LARGE")
        self.assertEqual(self.by_name["R2"]["attempted"], "0")

    def test_context_floor_and_exhaustion(self):
        self.cfg["windows"]["anchor_steps_bp"][1] = 0
        win = self.simulate()
        self.assertEqual((win["status"], win["reason"]), ("UNRESOLVED", "NO_ANCHOR_HIT"))
        self.assertEqual(self.by_name["L2"]["offset_bp"], "150")
        self.assertEqual(sum(int(r["attempted"]) for r in self.rows), 8)
        for steps in ([], [99], [5000, 49000], [0, 150]):
            with self.assertRaises(ValueError):
                aw._offsets(dict(self.cfg["windows"], anchor_steps_bp=steps))
