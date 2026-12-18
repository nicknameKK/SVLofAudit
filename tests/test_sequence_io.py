"""FASTA record boundaries and reuse of transcript-oriented chromosomes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from svlofaudit import io


class SequenceIO(unittest.TestCase):
    def test_wrapped_fasta_keeps_order_and_last_record(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "genome.fa"
            path.write_bytes(b"\r\n>chr2 description\r\n acGT \r\n\r\nnn\r\n>chr1\tx\r\nrY")
            self.assertEqual(list(io.fasta(path).items()), [("chr2", "ACGTNN"), ("chr1", "RY")])

    def test_invalid_fasta_never_silently_overwrites_or_drops_contigs(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "genome.fa"
            for contents, reason in (
                ("", "Missing sequence"),
                (">a\n>b\nAC", "Missing sequence"),
                (">a\nAC\n>b\n\n>c\nGN", "Missing sequence"),
                (">a\nAC\n>b\n", "Missing sequence"),
                (">a x\nAC\n>a y\nGT", "Duplicate contig a"),
                ("AC\n>a\nGT", "sequence before FASTA header"),
                (">a\nAC\n>  \nGT", "missing contig name"),
            ):
                with self.subTest(contents=contents), self.assertRaisesRegex(ValueError, reason):
                    path.write_text(contents)
                    io.fasta(path)

    def test_cache_reuses_only_whole_negative_contigs(self):
        refs = {"a": "ACGTNNAAATGC", "b": "TTGCRYAGCATG"}
        inputs = []
        for i, (chrom, strand) in enumerate(("a-", "a+", "b-", "a-")):
            locus = dict(ref_contig=chrom, ref_strand=strand, exons=[(i, i+4)], utr3=[(9, 11)],
                         ref_start0=i, ref_end0=i+1, allele_ref="A", allele_alt="CG")
            window = dict(ref_start0=i, ref_end0=i+5, strand=strand, seq=refs[chrom][i:i+5],
                          gap_left_seq="AG", gap_right_seq="TT")
            inputs.append((locus, refs[chrom], window))
        expected = [io.orient(*args) for args in inputs]
        cache = {}
        with patch.object(io, "revcomp", wraps=io.revcomp) as reverse:
            actual = [io.orient(*args, reverse_cache=cache) for args in inputs]
        self.assertEqual(actual, expected)
        self.assertIs(actual[0][1], actual[3][1])
        whole = [c.args[0] for c in reverse.call_args_list if len(c.args[0]) == 12]
        self.assertEqual(whole, [refs["a"], refs["b"]])

        # Even if the same contig name is reused for a new reference, invalidate it.
        locus, _, window = inputs[0]
        self.assertEqual(io.orient(locus, refs["b"], window, reverse_cache=cache),
                         io.orient(locus, refs["b"], window))
