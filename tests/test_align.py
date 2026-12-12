"""Boundary and parser regressions. Executed only inside the LSF test job."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from svlofaudit.extract_windows import _evaluate, _orient_pair
from svlofaudit.reproject import _argv, _paired, _parse


class TestAnchors(unittest.TestCase):
    cfg = dict(windows=dict(min_anchor_coverage=.9, min_anchor_identity=.9, min_anchor_mapq=30),
               minimap2=dict(max_secondary=20, competitor_score_ratio=.95))
    meta = dict(side="left", anchor_bp=2000)
    hit = dict(query_contig="q", strand="+", query_start0=0, query_end0=2000,
               score=1000, mapq=60, aligned_bp=2000, anchor_end0=2000, anchor_start0=0,
               matches=2000, alignment_columns=2000, chain_score=1000, chain_second_score=0)

    def test_competition(self):
        def status(*hits):
            return _evaluate(hits, self.meta, self.cfg)[0]
        self.assertEqual(status(), "UNRESOLVED")
        self.assertEqual(status(self.hit), "OK")
        self.assertEqual(status(self.hit, dict(self.hit, score=950)), "AMBIGUOUS")
        self.assertEqual(status(dict(self.hit, chain_second_score=950)), "AMBIGUOUS")
        self.assertEqual(status(dict(self.hit, mapq=255)), "UNRESOLVED")
        self.assertEqual(status(dict(self.hit, anchor_end0=1999)), "UNRESOLVED")
        self.assertEqual(status(self.hit, *[dict(self.hit, score=450)]*20), "AMBIGUOUS")

    def test_reverse_orientation(self):
        left = dict(strand="-", query_contig="q", query_start0=7)
        right = dict(strand="-", query_contig="q", query_end0=3)
        win = _orient_pair({}, left, right, {"q":"TTTGTAGAAA"}, 100)
        self.assertEqual((win["query_start0"], win["query_end0"], win["seq"]), (3, 7, "CTAC"))


class TestMiniprot(unittest.TestCase):
    def test_explicit_filters(self):
        opts = dict(executable="miniprot", p=.30, max_secondary=10, outn=10,
                    outs=.30, outc=0.0, max_intron_bp=20000)
        args = _argv(opts, 1, "w.fa", "p.fa")
        for option, value in [("-p", "0.30"), ("-N", "10"), ("--outn", "10"),
                              ("--outs", "0.30"), ("--outc", "0.0")]:
            self.assertEqual(args.count(option), 1)
            self.assertEqual(args[args.index(option)+1], value)

    def test_indel_and_split_codons(self):
        self.assertEqual(_paired("100M20I180M", 300), 280)
        self.assertEqual(_paired("90M501U80M451V1G127M", 300), 299)
        self.assertEqual(_paired("90M2F90M10D120M", 300), 300)
        with self.assertRaises(ValueError):
            _paired("100M20I180M", 299)

    def test_secondary_and_gap_denominators(self):
        def record(i, at, score, cigar, paired, target_end):
            start, end = at+1, at+paired*3
            return (
                f"##PAF\tP\t300\t0\t{target_end}\t+\tW\t4000\t{at}\t{end}\t"
                f"{3*paired}\t{3*target_end}\t0\tAS:i:{score}\tfs:i:0\tst:i:0\tcg:Z:{cigar}\n"
                f"W\tminiprot\tmRNA\t{start}\t{end}\t{score}\t+\t.\tID=MP{i};Rank={i};Target=P 1 {target_end}\n"
                f"W\tminiprot\tCDS\t{start}\t{end}\t{score}\t+\t0\tParent=MP{i}\n"
            )
        text = record(1, 2000, 1000, "120M20I160M", 280, 300)
        text += record(2, 100, 550, "165M", 165, 165)
        with TemporaryDirectory() as d:
            path = Path(d) / "fixture.gff3"
            path.write_text(text)
            first, second = _parse(path, "W", 300, 4000)
            self.assertEqual(first["identity"], 1.0)
            self.assertAlmostEqual(first["identity_gapped"], 280/300)
            self.assertAlmostEqual(first["coverage"], 280/300)
            self.assertAlmostEqual(second["score"]/first["score"], .55)
            self.assertEqual(second["cds"], [[100, 595, 0]])
            path.write_text(text.replace("Target=P 1 300", "Target=P 1 299"))
            with self.assertRaises(ValueError):
                _parse(path, "W", 300, 4000)
