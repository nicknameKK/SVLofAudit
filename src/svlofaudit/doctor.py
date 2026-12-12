"""Offline preflight using the same executable paths and filters as the pipeline."""
import importlib
import platform
import shutil
import subprocess
import sys

from . import __version__
from .reproject import _argv


def probes(cfg):
    mp = cfg["miniprot"]
    # Drop only the two filenames. Probe every switch before --version.
    args = _argv(mp, 1, "", "")[1:-2]
    return [
        (cfg["minimap2"]["executable"], ["--no-hash-name", "--version"], "minimap2"),
        (mp["executable"], args + ["--version"], "miniprot"),
    ]


def check(cfg):
    print("component\tstatus\tversion_or_error\tpath_or_options")
    print(f"svlofaudit\tOK\t{__version__}\t{__file__}")
    ok = sys.version_info >= (3, 8)
    print("python", "OK" if ok else "FAIL", platform.python_version(), sys.executable, sep="\t")
    for module in ("Bio", "pysam"):
        try:
            obj = importlib.import_module(module)
            if module == "Bio":
                importlib.import_module("Bio.Align")
            print(module, "OK", obj.__version__, obj.__file__, sep="\t")
        except (ImportError, OSError, AttributeError) as exc:
            ok = False
            print(module, "FAIL", str(exc), ".", sep="\t")
    for path, args, name in probes(cfg):
        try:
            if not shutil.which(path):
                raise FileNotFoundError(f"No executable at {path}. Set --{name}-bin or SVLOFAUDIT_{name.upper()}")
            proc = subprocess.run([path, *args], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  text=True, timeout=20)
            version = proc.stdout.strip()
            if proc.returncode or not version or proc.stderr.strip() or "\n" in version:
                raise RuntimeError((proc.stderr or version).strip() or f"exit {proc.returncode}")
            if name == "miniprot" and version != cfg["miniprot"]["expected_version"]:
                raise RuntimeError(f"found {version}, expected {cfg['miniprot']['expected_version']}")
            if name == "minimap2" and not version[0].isdigit():
                raise RuntimeError(f"unexpected version string {version}")
            print(name, "OK", version, " ".join([path, *args]), sep="\t")
        except (OSError, RuntimeError, subprocess.TimeoutExpired) as exc:
            print(name, "FAIL", " ".join(str(exc).split())[:500], path, sep="\t")
            ok = False
    return ok
