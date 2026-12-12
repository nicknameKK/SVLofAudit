"""Run-scoped provenance. Never load truth or class annotations here."""
import datetime as dt
import hashlib
import json
import os
import socket
import subprocess
import sys
from pathlib import Path

from ._compat import is_relative_to
from .doctor import probes
from .io import write, read_rows, ID_POLICY


def digest(path):
    with Path(path).open("rb") as fp:
        h = hashlib.sha256()
        for chunk in iter(lambda: fp.read(1024 * 1024), b""):
            h.update(chunk)
        return h.hexdigest()


def checksums(out):
    files = sorted(p for p in out.rglob("*") if p.is_file() and p != out/"SHA256SUMS.txt")
    with (out/"SHA256SUMS.txt").open("x", encoding="utf-8", newline="") as stream:
        for path in files:
            stream.write(f"{digest(path)}  {path.relative_to(out).as_posix()}\n")


def timestamp():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def record(out, params, status):
    params.update(status=status, updated=timestamp())
    (out/"PARAMETERS.json").write_text(json.dumps(params, indent=2, sort_keys=True, default=str)+"\n")


def setup(inputs, config, cfg, out, threads, sj=None, query_gff=None):
    opts = cfg["miniprot"]
    paths = [inputs/n for n in ("reference.fa", "query.fa", "reference.gff3", "candidates.tsv",
                                 "isoseq.tsv", cfg.get("isoforms", {}).get("representatives","representatives.tsv")) if (inputs/n).is_file()]
    manifest = Path(sj).resolve(strict=True) if sj else inputs/"rna.tsv"
    if manifest.exists():
        paths.append(manifest)
        for r in read_rows(manifest):
            path = manifest.parent/r["path"]
            if not is_relative_to(path.resolve(), manifest.parent.resolve()):
                raise ValueError("RNA outside input root")
            paths.append(path)
    if query_gff is not None:
        paths.append(Path(query_gff).resolve(strict=True))
    paths.append(config)
    write(out/"INPUT_MANIFEST.tsv", [dict(role=f.name, path=f, bytes=f.stat().st_size,
        sha256=digest(f), source_id=f"S{i:03d}") for i, f in enumerate(dict.fromkeys(paths), 1)])
    params = dict(internal_id_policy=ID_POLICY, candidate_order="lexicographic_key",
                  isoform_review_only=str(query_gff) if query_gff else None,
                  engine_version=__import__("svlofaudit").__version__,
                  phase_policy=cfg["isoforms"].get("phase_policy","strict"), splice_policy=cfg["splice"],
                  sj_manifest=str(manifest) if manifest.exists() else None,
                  started=timestamp(), argv=sys.argv, job_id=os.environ.get("LSB_JOBID"),
                  queue=os.environ.get("LSB_QUEUE"), host=socket.gethostname(), cwd=Path.cwd(),
                  execution_prefix=sys.prefix, slots=os.environ.get("LSB_DJOB_NUMPROC"), threads=threads,
                  config_sha256=digest(config), config=cfg, miniprot_p=opts["p"],
                  miniprot_N=opts["max_secondary"], commands=[])
    record(out, params, "INITIALIZING")
    paths = [(sys.executable, ["--version"], "python"),
             (sys.executable, ["-c", "import pysam; print(pysam.__version__)"], "pysam"),
             *probes(cfg)]
    env = []
    for path, args, tool in paths:
        if not path:
            raise RuntimeError(f"Missing executable for {tool}")
        cmd = [path, *args]
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                              timeout=20, check=True)
        version = proc.stdout.strip().splitlines()[0]
        if tool == "miniprot" and version != opts["expected_version"]:
            raise RuntimeError(f"Unexpected miniprot version {version}")
        env.append(dict(tool=tool, executable=path, version=version, sha256=digest(path)))
        params["commands"].append(dict(argv=cmd, returncode=proc.returncode))
    write(out/"ENVIRONMENT.tsv", env)
    params.update(engines=env)
    record(out, params, "INITIALIZED")
    return params
