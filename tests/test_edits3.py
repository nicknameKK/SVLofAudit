"""DNA-only controls for explicit, transcript-oriented VCF alleles."""
from pathlib import Path
import random
import unittest

from svlofaudit import config, edits, orf

CFG = config.read(Path(__file__).resolve().parents[1]/"config/defaults.toml")
CDS = [(240, 420), (720, 900), (1120, 1300)]


def dna(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def replace(s, i, bases):
    return s[:i]+bases+s[i+len(bases):]


class ObservedAlleles(unittest.TestCase):
    def setUp(self):
        self.ref = replace(replace(dna(1600, 315), 240, "ATG"), 1297, "TGA")
        self.alt = dna(384, 316)

    def audit(self, x, y, alt="", *, seq=None, kind=None, strand="+", explicit=True, **updates):
        if seq is None:
            seq = self.ref[:x]+alt+self.ref[y:]
        window = dict(seq=seq, ref_start0=0, ref_end0=len(self.ref), strand=strand,
                      query_start0=500, query_end0=500+len(seq))
        locus = dict(ref_start0=x, ref_end0=y, svtype=kind or ("INS" if x == y else "DEL"), exons=CDS)
        if explicit:
            locus.update(allele_ref=self.ref[x:y], allele_alt=alt)
        locus.update(updates)
        return edits.transfer(locus, window, self.ref, CFG)

    def test_observed_reverse_window_coordinates(self):
        state = self.audit(510, 510, self.alt, strand="-")
        self.assertTrue(state["resolved"])
        self.assertEqual(state["allele_status"], "EXACT")
        edit = state["edit"]
        self.assertEqual((edit["query_start0"], edit["query_end0"]), (1590, 1974))
        self.assertEqual((edit["delta_nt"], edit["alt_seq"]), (384, self.alt))
        self.assertEqual(state["putative"], "intronic_or_utr_benign")

    def test_long_exact_alt_overlaps_a_discordant_nearby_deletion(self):
        x = 510
        # Twelve unmatched adjacent bases can pass the 72 bp mismatch
        # screen, shortening the apparent interval without shortening ALT.
        self.ref = replace(self.ref, x, "A"*12)
        alt = self.alt+"G"+"C"*9+"AA"
        seq = self.ref[:x]+alt+self.ref[x+12:]
        state = self.audit(x,x,alt,seq=seq)
        self.assertFalse(state["resolved"])
        self.assertEqual(state["allele_status"], "MISMATCH")
        self.assertEqual(state["edit"]["delta_nt"],396)
        self.assertEqual(state["edit"]["placement_evidence"],"ALT_EXACT_FLANK_DEFICIT_12")
        self.assertEqual(state["breaks"],(x,x+396))
        self.assertEqual(state["error"], "ALLELE_RECONSTRUCTION_MISMATCH")

    def test_displaced_flank_requires_exact_retained_context(self):
        # A separate 12 nt repeat expansion after 20 retained intronic bases
        # moves the best longer right anchor to +396, not the focal ALT end.
        x = 510
        self.ref = replace(self.ref, x, "ACGT"*5)
        seq = self.ref[:x]+self.alt+"ACGT"*8+self.ref[x+20:]
        self.assertEqual(edits.locate(self.ref, seq, x, "right", CFG["background"]), x+396)
        state = self.audit(x, x, self.alt, seq=seq)
        self.assertTrue(state["resolved"])
        self.assertEqual(state["allele_status"], "EQUIVALENT")
        self.assertEqual(state["breaks"], (x, x+384))
        self.assertEqual(state["edit"]["delta_nt"], 384)
        self.assertEqual(state["edit"]["intronic_residual_deltas"], [12, 0])
        self.assertGreaterEqual(state["edit"]["right_flank_bp"], 20)

    def test_wrong_alt_extra_sequence_and_wrong_ref_fail_closed(self):
        wrong = self.alt[:-1]+("A" if self.alt[-1] != "A" else "G")
        for alt in (wrong, self.alt+"TTGAGTCCAGTC", "TTGAGTCCAGTC"+self.alt):
            seq = self.ref[:510]+alt+self.ref[510:]
            state = self.audit(510, 510, self.alt, seq=seq)
            self.assertFalse(state["resolved"])
            self.assertEqual(state["error"], "ALLELE_RECONSTRUCTION_MISMATCH")
            self.assertEqual(state["allele_status"], "MISMATCH")
            self.assertNotIn("edit", state)
        self.assertEqual(self.audit(150, 410, allele_ref="G")["allele_status"], "MISMATCH")

    def test_single_residual_base_is_not_an_empty_alt(self):
        query = self.ref[:150]+"A"+self.ref[460:]
        state = self.audit(150, 460, seq=query)
        self.assertEqual(state["allele_status"], "MISMATCH")
        self.assertFalse(state.get("cross_loss"))
        self.assertNotIn("edit", state)

    def test_two_placements_or_missing_flank_cannot_confirm(self):
        seq = self.ref[:150]+self.ref[460:]
        state = self.audit(150, 460, seq=seq+seq)
        self.assertEqual(state["error"], "AMBIGUOUS_ALLELE_PLACEMENT")
        for state in (state, self.audit(150, 460, seq=self.ref[460:]),
                      self.audit(150, 460, allele_alt="<DEL>")):
            self.assertFalse(state.get("cross_loss"))
            self.assertEqual(state["allele_status"], "UNVERIFIED")

    def test_cross_deletions_with_both_retained_flanks(self):
        for x, y, feature, body in (
                (160, 320, "START_CODON", (160, 1140)),
                (975, 1350, "TERMINAL_EXON", (240, 975)),
                (1250, 1390, "STOP_CODON", (240, 1250)),
                (140, 1420, "WHOLE_CDS", (140, 140))):
            with self.subTest(feature=feature):
                state = self.audit(x, y)
                self.assertTrue(state["cross_loss"])
                self.assertEqual(state["cross_feature"], feature)
                self.assertFalse(state["resolved"])  # no manufactured ORF
                self.assertEqual(state["body"], body)
                self.assertEqual(state["breaks"], (x, x))
                self.assertEqual(state["edit"]["delta_nt"], x-y)

    def test_cross_inversion_must_disrupt_one_boundary(self):
        self.ref = replace(self.ref, 267, "AAA")  # inverts to TTT at the start
        for x, y, lost in ((170, 340, True), (170, 1400, False)):
            alt = self.ref[x:y].translate(str.maketrans("ACGT", "TGCA"))[::-1]
            state = self.audit(x, y, alt, kind="INV")
            self.assertEqual(bool(state.get("cross_loss")), lost)
            self.assertFalse(state["resolved"])
        self.assertFalse(self.audit(170, 340, dna(170, 318), kind="INV").get("cross_loss"))

    def test_cross_junction_gap_prevents_loss(self):
        seq = replace(self.ref[:150]+self.ref[1410:], 40, "NN")
        state = self.audit(150, 1410, seq=seq)
        self.assertEqual((state["window_gap_bp"], state["locus_gap_bp"]), (2, 2))
        self.assertFalse(state.get("cross_loss"))

    def test_external_variant_needs_independent_full_cds(self):
        for x, y in ((100, 230), (1310, 1440)):
            state = self.audit(x, y)
            self.assertTrue(state["resolved"])
            self.assertEqual(state["putative"], "intronic_or_utr_benign")
            self.assertEqual(orf.join(self.ref[:x]+self.ref[y:], state["blocks"]),
                             orf.join(self.ref, CDS))
        query = self.ref[:100]+self.ref[230:760]+self.ref[805:]
        self.assertFalse(self.audit(100, 230, seq=query)["resolved"])

    def test_legacy_path_does_not_invent_vcf_evidence(self):
        state = self.audit(510, 510, self.alt, explicit=False)
        self.assertTrue(state["resolved"])
        self.assertEqual(state["allele_status"], "NOT_PROVIDED")
        self.assertNotIn("placement_evidence", state["edit"])
