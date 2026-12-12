"""Distribution contract, separate from the frozen scientific regression tests."""
import contextlib
from hashlib import sha256
from io import StringIO
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from svlofaudit import __version__, cli, config, doctor, score
from svlofaudit._compat import zip as checked_zip
from svlofaudit.provenance import digest

ROOT = Path(__file__).resolve().parents[1]


class Install(unittest.TestCase):
    def test_defaults_identical(self):
        self.assertEqual(config.DEFAULTS.read_bytes(), (ROOT / "config/defaults.toml").read_bytes())
        self.assertEqual(config.read()["release"]["schema_version"], "0.1.0a7")
        self.assertEqual(__version__, "0.1.0")

    def test_precedence_for_both_tools(self):
        for tool in ("minimap2", "miniprot"):
            var = "SVLOFAUDIT_" + tool.upper()
            with patch.dict(os.environ, {}, clear=True), patch("shutil.which", return_value=None):
                self.assertEqual(config.read()[tool]["executable"], tool)
                os.environ[var] = "via-env"
                self.assertEqual(config.read()[tool]["executable"], "via-env")
                cfg = config.read(**{tool + "_bin": "via-cli"})
                self.assertEqual(cfg[tool]["executable"], "via-cli")
                with self.assertRaises(ValueError):
                    config.read(**{tool + "_bin": ""})

    def test_probes_and_mismatch(self):
        cfg = config.read()
        args = doctor.probes(cfg)[1][1]
        for opt, value in (("-p", "0.30"), ("-N", "10"), ("--outn", "10"), ("--outs", "0.30")):
            self.assertEqual(args[args.index(opt) + 1], value)
        with patch("shutil.which", return_value="binary"), contextlib.redirect_stdout(StringIO()):
            for version, passed in (("0.18-r281", True), ("0.17-r1", False)):
                responses = [subprocess.CompletedProcess([], 0, version, "")
                             for version in ("2.31-r1302", version)]
                with patch("subprocess.run", side_effect=responses):
                    self.assertEqual(doctor.check(cfg), passed)

    def test_missing_executable_no_fallback(self):
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(StringIO()):
            self.assertEqual(cli.main(["doctor", "--miniprot-bin", str(Path(d)/"absent"),
                                       "--minimap2-bin", str(Path(d)/"absent")]), 2)

    def test_help(self):
        for args in ([], ["run"], ["triage"], ["extract-windows"], ["reproject"],
                     ["audit-splice"], ["score"], ["doctor"]):
            with self.assertRaises(SystemExit) as result, contextlib.redirect_stdout(StringIO()):
                cli.main(args + ["--help"])
            self.assertEqual(result.exception.code, 0)

    def test_strict_zip(self):
        self.assertEqual(list(checked_zip("abc", "xy")), [("a", "x"), ("b", "y")])
        self.assertEqual(list(checked_zip("a", "x", strict=True)), [("a", "x")])
        for a, b in (("ab", "x"), ("a", "xy")):
            with self.assertRaises(ValueError):
                list(checked_zip(a, b, strict=True))

    def test_streaming_hash(self):
        self.assertEqual(digest(config.DEFAULTS), sha256(config.DEFAULTS.read_bytes()).hexdigest())


class DemoScore(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.truth = self.root / "truth.tsv"
        self.audit = self.root / "audit.tsv"
        self.out = self.root / "score"
        self.truth.write_text("\t".join((*score.TRUTH[:3], *score.TRUTH[4:], "expected_reason_code")) +
                              "\nv\tg\tq\tUNRESOLVED\t.\t.\tCHECK\n")
        self.header = "\t".join(score.PREDICTION) + "\n"
        self.row = "v\tg\tq\tUNRESOLVED\t.\tCHECK\t.\n"

    def compare(self, rows):
        self.audit.write_text(self.header + rows)
        return score.demo(self.truth, self.audit, self.out)

    def test_exact(self):
        self.assertTrue(self.compare(self.row))
        self.assertTrue((self.out/"SHA256SUMS.txt").is_file())

    def test_reason_required(self):
        self.assertFalse(self.compare(self.row.replace("CHECK", "OTHER")))

    def test_duplicate(self):
        with self.assertRaises(ValueError):
            self.compare(self.row * 2)

    def test_missing(self):
        self.assertFalse(self.compare(""))

    def test_extra(self):
        self.assertFalse(self.compare(self.row + "x" + self.row))
