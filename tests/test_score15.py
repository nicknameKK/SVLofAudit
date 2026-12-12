"""Independent Tier 1b scorer contract on small tabular examples."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from svlofaudit import score


def read(file):
    with file.open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def write(file, rows):
    with file.open("x", encoding="utf-8", newline="") as fp:
        stream = csv.DictWriter(fp, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        stream.writeheader()
        stream.writerows(rows)


class BlindScorer(unittest.TestCase):
    def prepare(self, smoke=False):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root/"score"
        self.truth, self.audit, self.baseline = [], [], []
        classes = [(str(n), score.LOF) for n in range(1, 5)]
        classes.extend((str(n), score.INTACT) for n in range(5, 9))
        classes.extend([("9", score.COPY), ("10", score.GAP), ("10b", score.GAP),
                        ("11", score.UNKNOWN), ("12", score.UNKNOWN)])
        tags = {"5": "breakpoint_shift_artifact", "6": "inframe_or_compensatory_indel",
                "7": "intronic_or_utr_benign", "8": "cryptic_splice_rescue",
                "11": "cryptic_splice_candidate_needs_rna"}
        for group, label in classes:
            for idx in range(2 if smoke else 10):
                key = dict(sv_id=f"v{idx}", ref_gene_id="g"+group, query_assembly="asm")
                tag = tags.get(group, ".")
                flag = "SPLICING_RESCUED_SUPPORTED" if group == "8" else "."
                reason = {"10": "LOCUS_N_GAP", "10b": "COMPETING_ANCHORS"}.get(group, "CONTROL")
                strand = "+-"[idx % 2]
                self.truth.append(dict(**key, class_id=group, strand=strand, expected_label=label,
                                       expected_mechanism=tag, expected_splice_flag=flag,
                                       run_kind="SMOKE" if smoke else "BLIND"))
                self.audit.append(dict(**key, label=label, mechanism_tag=tag, reason_code=reason,
                                       splice_flag=flag, ref_strand=strand))
                self.baseline.append(dict(**key, label=score.LOF, mechanism_tag=".", reason_code="CDS",
                                          splice_flag="."))

    def evaluate(self):
        paths = [self.root/f"{name}.tsv" for name in ("truth", "audit", "baseline")]
        for path, data in zip(paths, (self.truth, self.audit, self.baseline)):
            write(path, data)
        result = score.run(*paths, self.out)
        self.metrics = {(row["stratum_type"], row["stratum"], row["metric"]): row
                        for row in read(self.out/"metrics.tsv") if row["method"] == "svlofaudit"}
        self.failures = {s["check_id"] for s in read(self.out/"validation.tsv") if s["status"] == "FAIL"}
        return result

    def test_strand_counts_and_denominators(self):
        self.prepare()
        self.assertTrue(self.evaluate())
        self.assertEqual(len(read(self.out/"site_scores.tsv")), 260)
        self.assertEqual(len(read(self.out/"class_recall.tsv")), 26)
        self.assertEqual(len(read(self.out/"confusion.tsv")), 50)
        table = read(self.out/"strand_recall.tsv")
        self.assertEqual(len(table), 56)
        for row in table:
            self.assertEqual(row["total"], "65" if row["class_id"] == "all" else "5")
        self.assertEqual(self.metrics["overall", "all", "redline_failure_rate"]["denominator"], "40")
        self.assertEqual(self.metrics["overall", "all", "nonmandatory_abstention_rate"]["denominator"], "90")
        self.assertEqual(self.metrics["strand", "-", "false_rescue_rate"]["denominator"], "20")
        self.assertEqual(self.metrics["strand", "+", "large_loss_false_rescue_rate"]["denominator"], "5")

    def test_smoke_contract(self):
        self.prepare(smoke=True)
        self.assertTrue(self.evaluate())
        self.assertEqual(self.metrics["strand", "-", "label_recall"]["denominator"], "13")

    def test_gap_reason_swap_and_large_loss(self):
        self.prepare()
        self.audit[100]["reason_code"] = "LOCUS_N_GAP"
        self.audit[120].update(label=score.INTACT, mechanism_tag="inframe_or_compensatory_indel")
        self.assertFalse(self.evaluate())
        self.assertEqual(self.failures, {"gap_reason_failures", "large_loss_false_rescues", "redline_failures"})
        self.assertEqual(self.metrics["class_id", "10b", "label_recall"]["rate"], "1")
        self.assertEqual(self.metrics["class_id", "10b", "exact_recall"]["rate"], "0.9")
        self.assertEqual(self.metrics["overall", "all", "large_loss_false_rescue_rate"]["numerator"], "1")
        self.assertEqual(self.metrics["overall", "all", "false_rescue_rate"]["numerator"], "0")

    def test_strand_and_partition_fail_closed(self):
        self.prepare()
        self.truth[0]["strand"] = "-"
        self.truth[5]["run_kind"] = "SMOKE"
        self.assertFalse(self.evaluate())
        self.assertTrue({"class_1_strand_+", "class_1_strand_-", "strand_mismatches",
                         "partition_consistency"} <= self.failures)
