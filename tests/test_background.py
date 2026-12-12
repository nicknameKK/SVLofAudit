"""Focused controls for local background variation, separate from Tier 1b."""
from pathlib import Path
import random
import unittest

from svlofaudit import config, edits, orf, triage

CFG = config.read(Path(__file__).resolve().parents[1]/"config/defaults.toml")


class Background(unittest.TestCase):
    def test_placement_in_repeat_requires_a_unique_context(self):
        settings = CFG["background"]
        rng = random.Random(150)
        source = "".join(rng.choices("ACGT", k=300))
        doubled = source+source
        self.assertIsNone(edits.locate(source, doubled, 130, "right", settings))
        self.assertEqual(edits.locate(source, doubled, 130, "right", settings, expected=431), 430)

    def test_site_specific_reanchoring_handles_intronic_length_differences(self):
        rng = random.Random(151)
        ref = "".join(rng.choices("ACGT", k=1600))
        seq = ref[:330]+"CCC"+ref[330:550]+ref[604:780]+ref[784:]
        win = dict(ref_start0=0,ref_end0=len(ref),seq=seq,strand="+",query_start0=0)
        loc = dict(ref_start0=550,ref_end0=604,svtype="DEL",exons=[(100,240),(450,690),(900,1150)])
        state = orf.reconstruct(loc, win, ref, CFG)
        self.assertTrue(state["resolved"])
        self.assertEqual(state["blocks"], [(100,240),(453,639),(845,1095)])
        self.assertEqual(state["edit"]["intronic_residual_deltas"],[3,-4])
        self.assertEqual(state["edit"]["delta_nt"],-54)

    def test_only_verified_opposing_edits_are_masked(self):
        old, new = "AACGGT", "CAACGG"
        ref = "ATG"+"GCC"*20+old+"GCC"*22+"TAA"
        query = ref[:63]+new+ref[69:]
        state = dict(putative="inframe_or_compensatory_indel", edit=dict(distance_cds_nt=5,
                     delta_nt=0, cds_offset0=63, ref_seq=old, alt_seq=new))
        hit = dict(identity=.94, target_start0=0, target_end0=45, ref_aa=45, stop_codons=0, frameshifts=0)
        def check(seq, **kwargs):
            return triage.integrity_identity(state, dict(hit, **kwargs), dict(intact=True), "INTACT",
                                              ref, seq, CFG)["identity_for_gate"]
        self.assertEqual(check(query),1)
        self.assertEqual(check(ref),.94)
        self.assertEqual(check(query,stop_codons=1),.94)
        self.assertEqual(check(query,target_end0=40),.94)
        self.assertLess(check(query[:3]+"AAA"*5+query[18:]),.95)
