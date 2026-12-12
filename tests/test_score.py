"""Tier 1 contract tests. Run through the Phase 1 LSF job."""

import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

from svlofaudit import score


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class ScoringContract(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.out = self.work / "score"
        self.truth, self.audit, self.linear = [], [], []
        labels = (["CONFIRMED_LOF"] * 4 + ["FALSE_LOF_INTACT"] * 4 +
                  ["LOCAL_COPY_COMPENSATED", "AMBIGUOUS_PARALOG_OR_GAP", "UNRESOLVED"])
        tags = {5: "breakpoint_shift_artifact", 6: "inframe_or_compensatory_indel",
                7: "intronic_or_utr_benign", 8: "cryptic_splice_rescue",
                11: "cryptic_splice_candidate_needs_rna"}
        for group, label in enumerate(labels, 1):
            for i in range(10):
                # The first two fields repeat. Only the whole key is unique.
                key = dict(sv_id=f"sv{i}", ref_gene_id="gene", query_assembly=f"assembly{group}")
                tag = tags.get(group, ".")
                flag = "SPLICING_RESCUED_SUPPORTED" if group == 8 else "."
                self.truth.append(dict(**key, class_id=group, expected_label=label,
                                       expected_mechanism=tag, expected_splice_flag=flag))
                self.audit.append(dict(**key, label=label, mechanism_tag=tag, reason_code="TEST",
                                       splice_flag=flag))
                self.linear.append(dict(**key, label="CONFIRMED_LOF", mechanism_tag=".",
                                        reason_code="CDS_OVERLAP", splice_flag="."))

    def evaluate(self):
        paths = [self.work / name for name in ("truth.tsv", "audit.tsv", "linear.tsv")]
        for path, data in zip(paths, (self.truth, self.audit, self.linear)):
            write(path, data)
        result = score.run(*paths, self.out)
        self.metrics = {(s["method"], s["stratum_type"], s["stratum"], s["metric"]): s
                        for s in read(self.out / "metrics.tsv")}
        self.failures = {s["check_id"] for s in read(self.out / "validation.tsv")
                         if s["status"] == "FAIL"}
        self.sites = read(self.out / "site_scores.tsv")
        return result

    def metric(self, name, method="svlofaudit"):
        return self.metrics[method, "overall", "all", name]

    def test_perfect_audit_does_not_require_baseline_accuracy(self):
        self.audit.reverse()
        self.assertTrue(self.evaluate())
        self.assertEqual(len(self.sites), 220)
        matrix = read(self.out / "confusion.tsv")
        self.assertEqual(len(matrix), 50)
        self.assertEqual(sum(int(s["count"]) for s in matrix), 220)
        recalls = read(self.out / "class_recall.tsv")
        self.assertEqual(len(recalls), 22)
        self.assertTrue(all(s["exact_correct"] == "10" for s in recalls if s["method"] == "svlofaudit"))
        self.assertEqual(self.metric("false_rescue_rate")["denominator"], "40")
        self.assertGreater(float(self.metric("false_rescue_rate")["ci95_high"]), 0)
        self.assertEqual(self.metric("abstention_rate")["numerator"], "20")
        self.assertEqual(self.metric("nonmandatory_abstention_rate")["denominator"], "90")
        self.assertEqual(self.metric("redline_failure_rate", "linear")["numerator"], "20")
        self.assertEqual(self.metrics["linear", "class_id", "9", "false_rescue_rate"]["rate"], "NA")

    def test_separate_false_rescue_and_compensation(self):
        self.audit[0].update(label="FALSE_LOF_INTACT", mechanism_tag="breakpoint_shift_artifact")
        self.audit[1].update(label="LOCAL_COPY_COMPENSATED")
        self.audit[2].update(label="UNRESOLVED")
        self.assertFalse(self.evaluate())
        self.assertEqual(self.failures, {"false_rescues", "false_compensations"})
        self.assertEqual(self.metric("false_rescue_rate")["numerator"], "1")
        self.assertEqual(self.metric("false_compensation_rate")["numerator"], "1")
        self.assertAlmostEqual(float(self.metric("combined_false_rescue_rate")["rate"]), 2 / 40)
        self.assertEqual(self.metric("lof_recall")["numerator"], "37")
        self.assertEqual(self.metric("nonmandatory_abstention_rate")["numerator"], "1")

    def test_required_abstentions_are_not_interchangeable(self):
        self.audit[90]["label"] = "UNRESOLVED"
        self.audit[100]["mechanism_tag"] = "."
        self.audit[101].update(label="FALSE_LOF_INTACT", mechanism_tag="cryptic_splice_rescue",
                               splice_flag="SPLICING_RESCUED_SUPPORTED")
        self.assertFalse(self.evaluate())
        self.assertIn("redline_failures", self.failures)
        self.assertIn("unsupported_splice_rescues", self.failures)
        self.assertEqual(self.metric("redline_failure_rate")["numerator"], "3")

    def test_exact_recall_checks_splice_flag_even_for_correct_label(self):
        self.audit[70]["splice_flag"] = "."
        self.assertFalse(self.evaluate())
        self.assertIn("INCONSISTENT_SPLICE_SUPPORT", self.failures)
        row = next(s for s in read(self.out / "class_recall.tsv")
                   if s["method"] == "svlofaudit" and s["class_id"] == "8")
        self.assertEqual((row["label_correct"], row["exact_correct"]), ("10", "9"))

    def test_reject_duplicate_missing_extra_blank_and_bad_labels_together(self):
        self.audit[0] = dict(self.audit[1])
        self.audit[2]["query_assembly"] = "extra"
        self.audit[3]["label"] = "INVALID"
        self.audit[4]["sv_id"] = "."
        self.linear.pop()
        self.assertFalse(self.evaluate())
        self.assertTrue({"DUPLICATE_KEY", "missing_keys", "extra_keys", "INVALID_LABEL",
                         "INVALID_KEY", "prediction_rows"} <= self.failures)
        self.assertTrue({"DUPLICATE_KEY", "EXTRA_PREDICTION", "INVALID_LABEL", "MISSING_PREDICTION"}
                        <= {s["status"] for s in self.sites})
        self.assertEqual(self.metric("abstention_rate")["numerator"], "20")
        self.assertEqual(self.metric("abstention_rate")["denominator"], "110")

    def test_reject_forged_or_incomplete_truth(self):
        self.truth[0] = dict(self.truth[10])
        self.truth[1]["expected_label"] = "FALSE_LOF_INTACT"
        self.truth[100]["expected_mechanism"] = "."
        self.assertFalse(self.evaluate())
        self.assertTrue({"class_1_at_least_10", "INVALID_TRUTH_LABEL", "DUPLICATE_KEY",
                         "INVALID_REQUIRED_ABSTENTION"} <= self.failures)


class LinearOverlap(unittest.TestCase):
    def test_reference_only_boundaries_and_zero_width_insertions(self):
        script = Path(__file__).resolve().parents[1] / "benchmarks/tier1/baseline_linear.py"
        spec = importlib.util.spec_from_file_location("linear_comparator", script)
        linear = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(linear)
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root / "reference.gff3").write_text(
                "##gff-version 3\n"
                "chr\t.\tgene\t1\t50\t.\t-\t.\tID=g\n"
                "chr\t.\tCDS\t31\t39\t.\t-\t0\tParent=t,u\n"
                "chr\t.\tCDS\t11\t19\t.\t-\t0\tParent=t\n",
                encoding="utf-8")
            pairs = [(9, 10), (10, 11), (19, 19), (20, 21), (21, 22), (28, 29),
                     (30, 30), (10, 39), (-1, 0), (50, 55)]
            write(root / "candidates.tsv", [
                dict(sv_id=i, ref_gene_id="g", query_assembly="q", ref_contig="chr",
                     ref_start0=a, ref_end0=b, svtype="INS" if a == b else "DEL", ref_transcript_id="t")
                for i, (a, b) in enumerate(pairs)])
            linear.run(root, root / "linear.tsv")
            result = read(root / "linear.tsv")
            self.assertEqual([r["linear_call"] for r in result],
                             ["NEGATIVE", "POSITIVE", "POSITIVE", "POSITIVE", "NEGATIVE",
                              "POSITIVE", "POSITIVE", "POSITIVE", "UNKNOWN", "UNKNOWN"])
            self.assertEqual(result[2]["cds_overlap_bp"], "0")
            self.assertEqual(result[3]["splice_core_hit"], "1")
            self.assertEqual(result[7]["cds_overlap_bp"], "18")
