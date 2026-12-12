"""Transcript orientation, model selection, splice orientation and 3' metadata."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from svlofaudit import io, orf, audit_splice


# First CDS has four bases. The second one must preserve its two phase bases.
REF = "ACGTAC" + "ATGA" + "GTACCCAG" + "AATAA" + "CCC" + "GTACCCAG" + "AAAAA" + "GACCTAGAT"
BLOCKS = [(6, 10), (18, 23)]
UTR = [(23, 26), (34, 39)]
CONFIG = {"isoforms": {"policy": "representative_then_longest_cds", "representatives": "representatives.tsv"},
          "splice": {"canonical_pairs": ["GT-AG", "GC-AG", "AT-AC"], "max_cryptic_offset_nt": 50},
          "plant_nmd": {"long_utr_review_nt": [300, 350]}}


def interval(a, b, minus):
    return (len(REF)-b, len(REF)-a) if minus else (a, b)


def fixture(root, minus=False, explicit=True, phase=2, tie=False):
    seq = io.revcomp(REF) if minus else REF
    for file in ("reference.fa", "query.fa"):
        (root/file).write_text(f">chr\n{seq}\n")
    strand = "-" if minus else "+"
    rows = []

    def add(feature, start, end, attributes, frame="."):
        a, b = interval(start, end, minus)
        rows.append((a, f"chr\tt\t{feature}\t{a+1}\t{b}\t.\t{strand}\t{frame}\t{attributes}\n"))

    add("gene", 6, 39, "ID=g")
    add("mRNA", 6, 39, "ID=z;Parent=g")
    add("mRNA", 6, 23, "ID=a;Parent=g")
    add("exon", 6, 10, "Parent=z")
    add("exon", 18, 26, "Parent=z")
    add("exon", 34, 39, "Parent=z")
    add("CDS", 6, 10, "Parent=z", 0)
    add("CDS", 18, 23, "Parent=z", phase)
    if tie:
        add("CDS", 6, 10, "Parent=a", 0)
        add("CDS", 18, 23, "Parent=a", 2)
    else:
        add("CDS", 6, 9, "Parent=a", 0)
        add("CDS", 20, 23, "Parent=a", 0)
    if explicit:
        for a, b in UTR:
            add("three_prime_UTR", a, b, "Parent=z")
    (root/"reference.gff3").write_text("##gff-version 3\n"+"".join(row for _, row in sorted(rows)))
    a, b = interval(11, 14, minus)
    (root/"candidates.tsv").write_text(
        "sv_id\tref_gene_id\tquery_assembly\tref_contig\tref_start0\tref_end0\tsvtype\tref_transcript_id\n"
        f"v\tg\tassembly\tchr\t{a}\t{b}\tDEL\ta\n")
    return seq


class TranscriptStrand(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def load(self, **options):
        seq = fixture(self.root, **options)
        loci, refs, _ = io.load(self.root, CONFIG)
        self.assertEqual(len(loci), 1)
        self.assertEqual(refs["chr"], seq)
        return loci[0], seq

    def test_negative_phase_translation_splice_and_breakpoints(self):
        for minus in (True, False):
            with self.subTest(minus=minus):
                raw, seq = self.load(minus=minus)
                self.assertEqual(raw["ref_strand"], "-" if minus else "+")
                self.assertEqual(raw["exons"], sorted(interval(a, b, minus) for a, b in BLOCKS))
                window = dict(seq=seq, ref_start0=0, ref_end0=len(seq), strand="+",
                              query_start0=0, query_end0=len(seq))
                oriented, ref, win = io.orient(raw, seq, window)
                self.assertEqual(window["seq"], seq)
                self.assertEqual(window["strand"], "+")
                self.assertEqual(oriented["exons"], BLOCKS)
                self.assertEqual(oriented["utr3"], UTR)
                self.assertEqual(ref, REF)
                self.assertEqual(win["seq"], REF)
                self.assertEqual(win["strand"], "-" if minus else "+")
                self.assertEqual((oriented["ref_start0"], oriented["ref_end0"]), (11, 14))
                self.assertEqual(orf.reference(ref, oriented["exons"]), "MK")
                splice = audit_splice.check(ref, win["seq"], BLOCKS, BLOCKS, "chr",
                                            len(seq) if minus else 0, win["strand"], "assembly",
                                            audit_splice.RNA(), CONFIG)
                self.assertEqual(splice["status"], "INTACT")
                row, = splice["junctions"]
                self.assertEqual(row["query_motif"], "GT-AG")
                self.assertEqual((row["intron_start0"], row["intron_end0"]), interval(10, 18, minus))
                self.assertEqual(row["strand"], "-" if minus else "+")

    def test_reverse_anchor_double_flip_and_insertions(self):
        raw, seq = self.load(minus=True)
        point = len(seq)-10
        raw.update(ref_start0=point, ref_end0=point)
        source = dict(seq=seq[2:30], ref_start0=2, ref_end0=30, strand="-",
                      query_start0=100, query_end0=128)
        loc, ref, win = io.orient(raw, seq, source)
        self.assertEqual((loc["ref_start0"], loc["ref_end0"]), (10, 10))
        self.assertEqual(win["strand"], "+")
        self.assertEqual((win["ref_start0"], win["ref_end0"]), (len(seq)-30, len(seq)-2))
        self.assertEqual(win["seq"], ref[len(seq)-30:len(seq)-2])
        self.assertEqual((win["query_start0"], win["query_end0"]), (100, 128))
        self.assertEqual((raw["ref_start0"], raw["ref_end0"]), (point, point))

    def test_negative_incorrect_phase_rejected(self):
        with self.assertRaisesRegex(ValueError, "phase"):
            self.load(minus=True, phase=1)

    def test_longest_and_representative_and_tie(self):
        raw, _ = self.load(minus=True)
        self.assertEqual(raw["ref_transcript_id"], "z")
        self.assertEqual(raw["input_ref_transcript_id"], "a")
        self.assertEqual(raw["isoform_selection_policy"], "LONGEST_CDS")
        self.assertEqual(raw["n_isoforms_in_gene"], 2)
        tied, _ = self.load(tie=True)
        self.assertEqual(tied["ref_transcript_id"], "a")
        (self.root/"representatives.tsv").write_text("ref_gene_id\tref_transcript_id\ng\ta\n")
        short, ref = self.load(minus=True)
        self.assertEqual(short["isoform_selection_policy"], "USER_REPRESENTATIVE")
        self.assertEqual(short["ref_transcript_id"], "a")
        selected, seq, _ = io.orient(short, ref, {})
        self.assertEqual(orf.reference(seq, selected["exons"]), "M")

    def test_unknown_representative_must_not_fall_back(self):
        (self.root/"representatives.tsv").write_text("ref_gene_id\tref_transcript_id\ng\tforeign\n")
        with self.assertRaisesRegex(ValueError, "Representative"):
            self.load()

    def test_utr3_annotation_and_inference_and_ptc_orientation(self):
        for minus in (False, True):
            for explicit in (False, True):
                raw, seq = self.load(minus=minus, explicit=explicit)
                loc, _, _ = io.orient(raw, seq, {})
                model = dict(first_ptc_codon0=0, terminal_uncertain=False, stop_ok=True)
                meta = io.nmd_metadata(loc, BLOCKS, model, CONFIG)
                self.assertEqual(meta["utr3_source"], "ANNOTATED_3UTR" if explicit else "INFERRED_FROM_EXONS")
                self.assertEqual((meta["utr3_nt"], meta["utr3_intron_count"]), (8, 1))
                self.assertEqual((meta["effective_utr3_nt"], meta["effective_utr3_intron_count"]), (14, 2))
                model.update(first_ptc_codon0=1, terminal_uncertain=True)
                meta = io.nmd_metadata(loc, BLOCKS, model, CONFIG)
                self.assertEqual(meta["effective_utr3_nt"], 11)
                self.assertEqual(meta["effective_utr3_intron_count"], 1)
                self.assertEqual(meta["nmd_status"], "TERMINAL_REVIEW")

    def test_missing_annotation_is_unknown(self):
        raw, _ = self.load()
        loc = dict(raw, utr3=[], utr3_source="UNANNOTATED")
        meta = io.nmd_metadata(loc, BLOCKS, dict(first_ptc_codon0=1, terminal_uncertain=True), CONFIG)
        self.assertIsNone(meta["utr3_nt"])
        self.assertIsNone(meta["effective_utr3_nt"])
        self.assertTrue(meta["terminal_uncertain"])
