"""Audit the coding impact of candidate SVs at their focal syntenic loci."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from . import config, __version__
from ._compat import is_relative_to


def pipeline(args, checkpoint_dir=None):
    from . import io, orf, extract_windows, reproject, provenance, triage, audit_splice
    inputs, out = args.inputs, args.out
    cfg = settings(args)
    if not 1 <= args.threads <= cfg["execution"]["max_threads"]:
        raise ValueError("Thread count exceeds configuration")
    if is_relative_to(out.resolve(), inputs.resolve()):
        raise ValueError("Use an output directory outside your source inputs")
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError("Use a fresh results directory")
    params = provenance.setup(inputs, args.config, cfg, out, args.threads, sj=args.sj, query_gff=args.query_gff)
    runner = {}
    if checkpoint_dir is not None:
        from .checkpoint import AlignmentCheckpoints
        runner["run_aligner"] = AlignmentCheckpoints(checkpoint_dir, params["engines"]).run
        params["alignment_checkpoint_dir"] = str(checkpoint_dir)
    rejected = []
    loci, refs, queries = io.load(inputs, cfg, rejected=rejected)
    params.update(n_loci=len(loci)+len(rejected),n_rejected_references=len(rejected))

    io.write(out/"evidence"/"candidates.tsv",
             [{k:v for k,v in r.items() if k != "exons"} for r in loci+rejected])
    windows, calls = extract_windows.run(loci, refs, queries, inputs/"query.fa", cfg, out, args.threads,
                                         **runner) if loci else ({},[])
    del queries  # Windows already contain their sequence and gap context.
    params["commands"].extend(calls)
    provenance.record(out, params, "WINDOWS")
    print(f"Windows {sum(w['status']=='OK' for w in windows.values())}/{len(loci)}")
    if args.command == "extract-windows":
        io.write(out/"evidence"/"windows.tsv", [{**io.key(r), **{k:v for k,v in windows[r["event"]].items()
                  if k not in ("seq","gap_left_seq","gap_right_seq")}} for r in loci])
        return params
    oriented, normalized, proteins = [], {}, {}
    reverse_cache = {}
    for row in loci:
        event = row["event"]
        chrom = row["ref_contig"]
        model, dna, view = io.orient(row, refs[chrom], windows[event], reverse_cache=reverse_cache)
        oriented.append(model)
        normalized[event] = dna
        windows[event] = view
        proteins[event] = orf.reference(dna, model["exons"])
    del refs, reverse_cache  # Keep only the oriented contigs needed for triage.
    loci = oriented
    hits, calls = reproject.run(loci, windows, proteins, cfg, out, args.threads, **runner) if loci else ({},[])
    params["commands"].extend(calls)
    provenance.record(out, params, "PROJECTED")
    print(f"Projected {sum(bool(h) for h in hits.values())}/{len(loci)}")
    if args.command == "reproject":
        return params
    predictions = triage.run(loci, windows, hits, normalized, audit_splice.load_rna(inputs, sj=args.sj), cfg, out, rejected=rejected,
                             splice_only=args.command == "audit-splice", query_gff=args.query_gff,
                             use_rna=bool(args.sj or (inputs/"rna.tsv").is_file() or (inputs/"isoseq.tsv").is_file()))
    provenance.record(out, params, "SPLICE_AUDITED" if args.command == "audit-splice" else "TRIAGED")
    print(f"Audited {len(predictions)} unique events")
    return params


def run_resumable(args):
    from . import provenance
    out = args.out.resolve()
    inputs = args.inputs.resolve()
    checkpoint_dir = out.with_name(f".{out.name}.alignments")
    if is_relative_to(out, inputs) or is_relative_to(checkpoint_dir.resolve(), inputs):
        raise ValueError("Use an output directory outside your source inputs")
    if out.exists() or args.out.is_symlink():
        raise FileExistsError("Choose an unused output directory for a resumable run")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=f".{out.name}.running-", dir=out.parent) as work:
        staged = Path(work) / "result"
        staged_args = argparse.Namespace(**{**vars(args), "out": staged})
        params = pipeline(staged_args, checkpoint_dir=checkpoint_dir)
        for command in params["commands"]:
            for field in ("stdout", "stderr"):
                if field in command:
                    command[field] = str(out / Path(command[field]).relative_to(staged))
            command["argv"] = [str(out / Path(arg).relative_to(staged))
                               if is_relative_to(Path(arg), staged)
                               else arg for arg in command["argv"]]
        params["alignments_reused"] = sum(c.get("reused_checkpoint", False) for c in params["commands"])
        provenance.record(staged, params, params["status"])
        provenance.checksums(staged)
        if out.exists() or args.out.is_symlink():
            raise FileExistsError(f"Output directory already exists: {out}")
        staged.rename(out)
    print(f"Reused {params['alignments_reused']} completed alignments")


def settings(args):
    return config.read(args.config, miniprot_bin=args.miniprot_bin, minimap2_bin=args.minimap2_bin)


def tools(parser):
    parser.add_argument("--config", type=Path, default=config.DEFAULTS, help="TOML file (default: packaged settings)")
    for name in ("miniprot", "minimap2"):
        parser.add_argument(f"--{name}-bin", metavar="FILE",
                            help=f"Executable, overrides SVLOFAUDIT_{name.upper()} and PATH")


def main(argv=None):
    p = argparse.ArgumentParser(prog="svlofaudit", description=__doc__)
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = p.add_subparsers(dest="command", required=True)
    stages = {
        "run": "Run the full audit from candidates to predictions/audit.tsv",
        "extract-windows": "Anchor query windows and stop",
        "reproject": "Extract windows and project proteins",
        "audit-splice": "Run through splice and RNA evidence checks",
        "triage": "Run all stages (same as run)",
    }
    for command, description in stages.items():
        s = sub.add_parser(command, help=description, description=description)
        s.add_argument("--inputs", required=True, type=Path, help="Input directory with FASTAs, GFF3 and candidates.tsv")
        s.add_argument("--out", required=True, type=Path, help="Fresh result directory outside the inputs")
        s.add_argument("--resume", action="store_true",
                       help="Save and reuse completed alignments next to --out. Retry with the same arguments.")
        s.add_argument("--threads", type=int, default=1, help="Worker threads (default: 1, packaged maximum: 12)")
        s.add_argument("--query-gff", type=Path, help="Optional non-blocking post-triage isoform review")
        s.add_argument("--sj", type=Path, help="STAR manifest (relative library paths). Otherwise read inputs/rna.tsv if present")
        tools(s)
    tools(sub.add_parser("doctor", help="Check Python dependencies, aligner versions and required flags offline"))
    s = sub.add_parser("score", help="Independently score a Tier 1/1b benchmark or bundled demo")
    for name in ("truth", "audit", "out"):
        s.add_argument("--"+name, required=True, type=Path)
    choice = s.add_mutually_exclusive_group(required=True)
    choice.add_argument("--baseline", type=Path, help="Tier 1 or Tier 1b linear predictions")
    choice.add_argument("--demo", action="store_true", help="Compare a miniature fixture with its expected TSV")
    a = p.parse_args(argv)
    try:
        if a.command == "doctor":
            from .doctor import check
            return 0 if check(settings(a)) else 2
        if a.command == "score":
            from . import score
            if a.demo:
                return 0 if score.demo(a.truth, a.audit, a.out) else 2
            return 0 if score.run(a.truth, a.audit, a.baseline, a.out) else 2
        from .provenance import checksums
        if a.resume:
            run_resumable(a)
        else:
            pipeline(a)
            checksums(a.out)
        return 0
    except (ValueError, OSError, RuntimeError, KeyError) as exc:
        p.error(str(exc))
