from argparse import Namespace
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from svlofaudit import cli, provenance
from svlofaudit.checkpoint import AlignmentCheckpoints


class CheckpointTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.target = self.root / "target.fa"
        self.query = self.root / "query.fa"
        self.target.write_text(">chr\nACGT\n", encoding="ascii")
        self.query.write_text(">q\nAC\n", encoding="ascii")
        self.stdout = self.root / "hit.paf"
        self.stderr = self.root / "err.log"
        self.cache = self.root / "cache"
        self.engines = [{"executable":"minimap2", "sha256":"build-1"}]

    def align(self, args, stdout, stderr):
        stdout.write_bytes(b"stable output\n")
        stderr.write_bytes(b"log\n")

    def test_reuses_verified_alignment_and_invalidates_changed_inputs(self):
        cache = AlignmentCheckpoints(self.cache, self.engines)
        args = ["minimap2", "-c", self.target, self.query]
        with patch("svlofaudit.checkpoint._run", side_effect=self.align) as run:
            self.assertFalse(cache.run(args, self.stdout, self.stderr)["reused_checkpoint"])
            self.assertTrue(cache.run(args, self.stdout, self.stderr)["reused_checkpoint"])
            self.assertEqual(run.call_count, 1)
            self.assertEqual(self.stdout.read_bytes(), b"stable output\n")
            self.query.write_text(">renamed\nAC\n", encoding="ascii")
            self.assertFalse(cache.run(args, self.stdout, self.stderr)["reused_checkpoint"])
            self.assertFalse(cache.run(["minimap2", "-c", "-t", "2", self.target, self.query],
                                       self.stdout, self.stderr)["reused_checkpoint"])
            newer = AlignmentCheckpoints(self.cache, [{"executable":"minimap2", "sha256":"build-2"}])
            self.assertFalse(newer.run(args, self.stdout, self.stderr)["reused_checkpoint"])
            self.assertEqual(run.call_count, 4)

    def test_failed_or_corrupt_checkpoint_is_not_reused(self):
        cache = AlignmentCheckpoints(self.cache, self.engines)
        args = ["minimap2", "-c", self.target, self.query]
        with patch("svlofaudit.checkpoint._run", side_effect=RuntimeError("interrupted")):
            with self.assertRaisesRegex(RuntimeError, "interrupted"):
                cache.run(args, self.stdout, self.stderr)
        self.assertEqual(list(self.cache.iterdir()), [])
        with patch("svlofaudit.checkpoint._run", side_effect=self.align):
            cache.run(args, self.stdout, self.stderr)
        next(self.cache.glob("*/stdout")).write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "checksum mismatch"):
            cache.run(args, self.stdout, self.stderr)

    def test_resume_uses_completed_alignment_and_publishes_once(self):
        out = self.root / "audit"
        args = Namespace(out=out, inputs=self.root / "inputs")
        attempts = []

        def pipeline(settings, checkpoint_dir):
            stage = settings.out
            stage.mkdir()
            local_query = stage / "query.fa"
            local_query.write_bytes(self.query.read_bytes())
            cache = AlignmentCheckpoints(checkpoint_dir, self.engines)
            command = cache.run(["minimap2", "-c", self.target, local_query],
                                stage / "hits.paf", stage / "align.stderr")
            attempts.append(command["reused_checkpoint"])
            if len(attempts) == 1:
                raise RuntimeError("stopped before triage")
            return {"status":"TRIAGED", "commands":[command]}

        with patch("svlofaudit.cli.pipeline", side_effect=pipeline), \
                patch("svlofaudit.checkpoint._run", side_effect=self.align) as aligner:
            with self.assertRaisesRegex(RuntimeError, "stopped"):
                cli.run_resumable(args)
            self.assertFalse(out.exists())
            cli.run_resumable(args)
            with self.assertRaises(FileExistsError):
                cli.run_resumable(args)
            self.assertEqual(attempts, [False, True])
            self.assertEqual(aligner.call_count, 1)
        params = json.loads((out / "PARAMETERS.json").read_text())
        self.assertEqual(params["alignments_reused"], 1)
        self.assertEqual(Path(params["commands"][0]["argv"][-1]), out / "query.fa")
        self.assertEqual(Path(params["commands"][0]["stdout"]), out / "hits.paf")
        self.assertIn(provenance.digest(out / "hits.paf"), (out / "SHA256SUMS.txt").read_text())

