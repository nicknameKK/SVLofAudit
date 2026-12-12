"""Endpoint DNA tests use no expression or protein to choose a coordinate."""
from pathlib import Path
from random import Random
from unittest import TestCase
from svlofaudit import config, edges


class BoundaryTests(TestCase):
    def setUp(self):
        self.cfg = config.read(Path(__file__).resolve().parents[1]/"config"/"defaults.toml")
        rng = Random(314159)
        self.outer = "".join(rng.choices("ACGT",k=72))
        self.coding = "ATG"+"".join(rng.choices("ACGT",k=69))

    def locate(self, dna, start=True):
        return edges.fit(self.coding,self.outer,dna,start,self.cfg)

    def test_both_directions_1_to_5(self):
        for length in range(1,6):
            for change in (self.outer[:13]+"GATCA"[:length]+self.outer[13:],
                           self.outer[:13]+self.outer[13+length:]):
                seq = change[::-1]+self.coding
                with self.subTest(length=length,seq=seq):
                    self.assertEqual(self.locate(seq)[0],len(change))
                    self.assertEqual(self.locate(seq[::-1],False)[0],len(self.coding))

    def test_six_base_insertion_rejected(self):
        change = self.outer[:13]+"GTTCGA"+self.outer[13:]
        self.assertIsNone(self.locate(change[::-1]+self.coding)[0])

    def test_competing_interval(self):
        dna = self.outer[::-1]+self.coding
        self.assertIsNone(self.locate(dna+"T"*19+dna)[0])

    def test_no_decoy_in_place_of_lost_start(self):
        self.coding = "ATGCCCATG"+self.coding[9:]
        self.assertIsNone(self.locate(self.outer[::-1]+"TTG"+self.coding[3:])[0])

    def test_no_downstream_stop_search(self):
        self.coding = "AATCCCAAT"+self.coding[9:]
        self.assertIsNone(self.locate(("TAC"+self.coding[3:])[::-1]+self.outer,False)[0])

    def test_n_in_fragment(self):
        self.assertIsNone(self.locate(self.outer[::-1]+self.coding[:18]+"N"+self.coding[19:])[0])

    def test_inframe_whole_exon_cross_check(self):
        ref = self.coding
        for i in range(1,6):
            alt = ref[:18]+"ACGTT"[:i]+ref[18:]
            got = edges.terminal_triplet(ref,alt,dict(coding_delta=i,coding_gaps=i),True)
            self.assertEqual(got,0 if i == 3 else None)
        self.assertIsNone(edges.terminal_triplet(ref,alt,dict(coding_delta=3,coding_gaps=3),True))

    def test_different_indels_not_cancelled(self):
        q = self.coding[:13]+"ATT"+self.coding[13:]
        self.assertIsNone(edges.terminal_triplet(self.coding,q,dict(coding_delta=3,coding_gaps=5),True))

    def test_edge_cut_and_short_context_abstain(self):
        self.assertIsNone(edges.fit("ATG", self.outer, self.outer[::-1]+"ATG", True,self.cfg)[0])
        seq = self.outer[::-1]+self.coding+"CCCTAA"+self.outer
        win = dict(seq=seq,strand="-",query_end0=401)
        pair,rows = edges.recover(seq,win,[(72,150)],72,76,(None,150),self.cfg)
        self.assertIsNone(pair)
        self.assertEqual(rows[0]["status"],"NO_INTACT_REFERENCE_TRIPLET")
        self.assertEqual(rows[1]["old_query0"],251)

    def test_coding_context_unchanged_at_homopolymer_insertion(self):
        self.outer = "AAG"+self.outer[3:]
        seq = self.outer[::-1]+"A"+self.coding
        self.assertEqual(self.locate(seq)[0],73)

    def test_tandem_repeat_overlaps_triplet_traceback(self):
        # Reverse from a TAA, with a TCT expansion. The first optimal
        # traceback can open the insertion before the third matched base.
        coding = "AATTCTTCT"+self.coding[9:]
        query = coding[:6]+"TCT"+coding[6:]
        al = edges._aligner()
        trace = edges._trace(al,coding,query,coding=True)
        self.assertTrue(trace["exact"])
        self.assertEqual(trace["gaps"],3)
        self.assertEqual(trace["delta"],3)
        self.assertEqual(trace["subs"],0)
        self.assertEqual(edges.fit(coding,self.outer,query[::-1]+self.outer,False,self.cfg)[0],len(query))

    def test_triplet_constraint_must_not_reduce_score(self):
        ref = "ATGCTG"+self.coding[6:]
        query = "ATG"+ref
        al = edges._aligner()
        # Two optimal ATGs are not a unique terminal location.
        self.assertIsNone(edges.fit(ref,self.outer,self.outer[::-1]+query,True,self.cfg)[0])
        self.assertFalse(edges._trace(al,ref,"TTG"+ref[3:],coding=True)["exact"])
