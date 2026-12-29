"""Reuse completed alignments whose command, inputs and outputs still match."""
import hashlib
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .extract_windows import _run
from .provenance import digest


def _stamp(path):
    stat = Path(path).stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


class AlignmentCheckpoints:
    def __init__(self, root, engines):
        if root.is_symlink():
            raise ValueError("The alignment checkpoint directory must not be a symlink")
        root.mkdir(mode=0o700, exist_ok=True)
        self.root = root
        self.engines = {entry["executable"]: entry["sha256"] for entry in engines}

    def run(self, argv, stdout, stderr):
        # Both aligners take their target and query FASTAs as the last two arguments.
        # Include the FASTA headers in the hash because names can influence hits.
        args = [str(arg) for arg in argv]
        inputs = args[-2:]
        stamps = [_stamp(path) for path in inputs]
        fingerprint = [1, self.engines[args[0]], args[:-2], [digest(path) for path in inputs]]
        key = hashlib.sha256(json.dumps(fingerprint, separators=(",", ":")).encode()).hexdigest()
        entry = self.root / key
        reused = entry.exists()
        if reused:
            self._restore(entry, fingerprint, stdout, stderr)
        else:
            _run(args, stdout, stderr)
        if stamps != [_stamp(path) for path in inputs]:
            raise ValueError("Alignment inputs changed during execution")
        if not reused:
            self._save(entry, fingerprint, stdout, stderr)
        return dict(argv=args, returncode=0, stdout=str(stdout), stderr=str(stderr), reused_checkpoint=reused)

    def _restore(self, entry, fingerprint, stdout, stderr):
        if entry.is_symlink():
            raise ValueError(f"Invalid alignment checkpoint: {entry}")
        index = entry / "manifest.json"
        if index.is_symlink():
            raise ValueError(f"Invalid alignment checkpoint manifest: {entry}")
        manifest = json.loads(index.read_text(encoding="utf-8"))
        if manifest["fingerprint"] != fingerprint:
            raise ValueError(f"Alignment checkpoint input mismatch: {entry}")
        for name, output in (("stdout", stdout), ("stderr", stderr)):
            source = entry / name
            if source.is_symlink():
                raise ValueError(f"Invalid alignment checkpoint output: {source}")
            shutil.copyfile(source, output)
            if digest(output) != manifest[name]:
                raise ValueError(f"Alignment checkpoint checksum mismatch: {source}")

    def _save(self, entry, fingerprint, stdout, stderr):
        with TemporaryDirectory(prefix=".write-", dir=self.root) as tmp:
            stage = Path(tmp) / "entry"
            stage.mkdir()
            manifest = {"fingerprint": fingerprint}
            for name, output in (("stdout", stdout), ("stderr", stderr)):
                shutil.copyfile(output, stage / name)
                manifest[name] = digest(stage / name)
            (stage / "manifest.json").write_text(json.dumps(manifest, sort_keys=True) + "\n", encoding="utf-8")
            try:
                stage.rename(entry)
            except OSError:
                # Another invocation can finish the same deterministic alignment.
                # Keep its entry only after checking it, as on any other retry.
                if not entry.exists():
                    raise
                self._restore(entry, fingerprint, stdout, stderr)
