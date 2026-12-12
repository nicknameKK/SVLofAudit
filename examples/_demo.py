"""Offline acceptance checks for the bundled synthetic examples (standard library)."""
import argparse
import csv
import hashlib
from html import escape
import json
from pathlib import Path
import shutil
import subprocess
import time


KEY = ("sv_id", "ref_gene_id", "query_assembly")
FIELDS = {
    "label": "expected_label", "mechanism_tag": "expected_mechanism",
    "splice_flag": "expected_splice_flag", "reason_code": "expected_reason_code",
}
# Exact genomic endpoints from the two independent, strand-specific templates.
ENDPOINTS = {"SV_P02": {"START": "10556", "STOP": "7996"},
             "SV_P03": {"START": "8001", "STOP": "10703"}}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", strict=True))


def key(row):
    return tuple(row[f] for f in KEY)


def indexed(path):
    rows = read(path)
    result = {key(r): r for r in rows}
    check(len(rows) == len(result) and rows, "Empty or duplicate events in " + str(path))
    return result


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for part in iter(lambda: fh.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def verify_sums(root):
    source = root / "SHA256SUMS.txt"
    lines = source.read_text(encoding="utf-8").splitlines()
    check(lines, "Empty checksum manifest in " + str(root))
    for line in lines:
        expected, name = line.split("  ", 1)
        target = (root / name).resolve()
        check(root.resolve() in target.parents, "Unexpected checksum path in " + str(source))
        check(expected == digest(target), "Checksum mismatch for " + name)


def review_event(case, expected, audit, links, mode):
    sv = case["sv_id"]
    kind = case["case"]
    check(all(audit[col] == expected[f] for col, f in FIELDS.items()), sv + " unexpected decision")
    check((audit["ref_transcript_id"], audit["isoform_selection_policy"], audit["n_isoforms_in_gene"],
           audit["ref_strand"]) == (case["selected_transcript"], case["selection_policy"],
                                    case["n_isoforms"], case["strand"]), sv + " isoform or strand")
    orfs = [r for r in links["orf"] if r["orf_id"] == audit["orf_id"]]
    check(len(orfs) == (0 if kind == "core_gap" else 1), sv + " ORF evidence")
    model = orfs[0] if orfs else {}
    if audit["label"] == "FALSE_LOF_INTACT":
        check(model["intact"] == "1" and model["internal_stop_count"] == "0"
              and model["unresolved_frameshifts"] == "0", sv + " incomplete ORF")
    if kind in ("frameshift", "edge_frameshift"):
        check(model["unresolved_frameshifts"] == "1", sv + " missing frameshift")
    if kind == "microhomology":
        check(links["edits"][0]["shift_bp"] == "10" and audit["allele_status"] == "EQUIVALENT",
              sv + " equivalent displacement")
    if kind == "intronic_TE":
        check(links["edits"][0]["delta_nt"] == "3416" and model["net_delta_nt"] == "0",
              sv + " intronic insertion")
    if kind == "core_gap":
        check(audit["locus_gap_bp"] == "64", sv + " core gap")
    if kind == "collapsed_intron":
        check((audit["min_ref_intron_bp"], audit["min_query_intron_bp"],
               audit["intron_shortened_by_sv"]) == ("2150", "9", "1"), sv + " collapsed intron")
    ends = {r["edge"]: r["query_pos0"] for r in links["edge_retry"] if r["paired"] == "1"}
    if sv in ENDPOINTS:
        check(ends == ENDPOINTS[sv], sv + " edge placement")
    support = [r for r in links["rna_support"] if r["qualified"] == "1"]
    libs = {r["library_id"] for r in support}
    want_rna = mode == "rna" and case["junction_start0"] != "."
    check(libs == ({"LibraryA", "LibraryB"} if want_rna else set()), sv + " library support")
    gains = [r for r in links["intron_gain"] if r["selected"] == "1"]
    if want_rna:
        check(len({r["molecule_set_id"] for r in support}) == 2 and
              all(int(r["unique_reads"]) >= 3 and int(r["max_overhang_nt"]) >= 12 for r in support),
              sv + " RNA evidence")
        junctions = [r for r in links["splice"] if r["selected_junction"] == "1"
                     and r["rna_status"] == "SUPPORTED"]
        check(any((r["intron_start0"], r["intron_end0"]) ==
                  (case["junction_start0"], case["junction_end0"]) for r in junctions), sv + " junction")
    if kind.endswith("_gain"):
        if want_rna:
            check(len(gains) == 1 and int(gains[0]["pre_stops"]) > 0 and
                  gains[0]["post_stops"] == "0" and gains[0]["post_frameshift"] == "0"
                  and min(float(gains[0][f]) for f in ("post_ref_cov", "post_query_cov")) >= 0.9,
                  sv + " intron gain evidence")
        else:
            check(not gains and int(model["internal_stop_count"]) > 0, sv + " sequence-only control")
    return dict(mode=mode, **{f: audit[f] for f in KEY}, case=kind, delta_nt=case["delta_nt"],
                **{f: audit[f] for f in ("label", "mechanism_tag", "reason_code", "splice_flag",
                    "ref_strand", "ref_transcript_id", "isoform_selection_policy", "n_isoforms_in_gene",
                    "ref_protein_coverage", "query_protein_coverage", "locus_gap_bp",
                    "min_ref_intron_bp", "min_query_intron_bp", "intron_shortened_by_sv")},
                start_edge0=ends.get("START", "."), stop_edge0=ends.get("STOP", "."),
                qualified_libraries=len(libs), internal_ptc=model.get("internal_stop_count", "."),
                pre_gain_ptc=gains[0]["pre_stops"] if gains else ".", acceptance="PASS")


def run_arm(cli, demo, out, mode, binary_options):
    folder = out / mode
    truth = demo / ("expected_" + mode + ".tsv")
    audit = folder / "predictions/audit.tsv"
    cmd = [cli, "run", "--inputs", str(demo / "inputs"), "--out", str(folder), "--threads", "1"]
    if mode == "rna":
        cmd.extend(["--sj", str(demo / "star/rna.tsv")])
    subprocess.run(cmd + binary_options, check=True)
    verify_sums(folder)
    meta = json.loads((folder / "PARAMETERS.json").read_text(encoding="utf-8"))
    check(meta["status"] == "TRIAGED", mode + " incomplete run")
    manifest = read(folder / "INPUT_MANIFEST.tsv")
    check(sum(Path(r["path"]).name == "SJ.out.tab" for r in manifest) == (2 if mode == "rna" else 0),
          mode + " unexpected STAR files")
    score = folder / "score"
    subprocess.run([cli, "score", "--demo", "--truth", str(truth), "--audit", str(audit),
                    "--out", str(score)], check=True)
    verify_sums(score)
    cases, observed, expected = indexed(demo / "cases.tsv"), indexed(audit), indexed(truth)
    check(cases.keys() == observed.keys() == expected.keys(), mode + " event mismatch")
    check(len(read(score / "site_scores.tsv")) == len(cases) and read(score / "metrics.tsv"),
          mode + " incomplete score outputs")
    tables = {}
    for name in ("orf", "edits", "splice", "rna_support", "intron_gain", "edge_retry"):
        tables[name] = read(folder / "evidence" / (name + ".tsv"))
    check(mode == "rna" or not tables["rna_support"], "RNA in sequence-only results")
    rows = []
    for k, case in cases.items():
        links = {n: [r for r in tab if key(r) == k] for n, tab in tables.items()}
        rows.append(review_event(case, expected[k], observed[k], links, mode))
    return rows


def report(out, rows, n_events):
    rows.sort(key=lambda r: (key(r), r["mode"] != "sequence"))
    with (out / "REVIEW.tsv").open("x", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    shown = ("sv_id", "mode", "case", "ref_strand", "label", "reason_code", "mechanism_tag",
             "qualified_libraries", "internal_ptc")
    with (out / "REVIEW.html").open("x", encoding="utf-8") as fh:
        fh.write("""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>SVLofAudit · demo review</title>
<style>
body{background:#f6f8f7;color:#19353d;font:15px/1.5 system-ui,sans-serif;margin:3%}
small{color:#116b5e;letter-spacing:.1em;font-weight:700}h1{margin:.3em 0}
div{overflow:auto;border-radius:8px;border:1px solid #d5e2df}
table{width:100%;border-collapse:collapse;font-size:13px;text-align:left;background:white}
th,td{padding:10px;border-bottom:1px solid #e2e9e7}th{background:#153b42;color:white}
td{max-width:21em;overflow-wrap:anywhere}a{color:#076359}tr:hover{background:#edf6f5}
td:first-child{white-space:nowrap;font-weight:600}p{max-width:90ch}
</style><body><small>SVLOFAUDIT / SYNTHETIC_BENCHMARK</small>
<h1>Offline model review</h1>""")
        fh.write(f"<p>{n_events} synthetic events · {len(rows)} model rows · all expected calls verified.</p>")
        fh.write("<p>Sequence and RNA rows use the same DNA. STAR junctions are simulated. "
                 "Labels describe the focal coding model only. A dot denotes missing evidence.</p>")
        fh.write('<p><a href="REVIEW.tsv">Full review table</a>')
        for mode in sorted({r["mode"] for r in rows}):
            fh.write(f' · {mode} <a href="{mode}/predictions/audit.tsv">audit</a> / '
                     f'<a href="{mode}/score/site_scores.tsv">scores</a>')
        fh.write("</p><div><table><thead><tr>")
        for name in shown:
            fh.write("<th scope=\"col\">" + escape(name.replace("_", " ")) + "</th>")
        fh.write("</tr></thead><tbody>")
        for row in rows:
            fh.write("<tr>" + "".join("<td>" + escape(str(row[c])) + "</td>" for c in shown) + "</tr>")
        fh.write("</tbody></table></div></body></html>\n")
    files = sorted(p for p in out.rglob("*") if p.is_file())
    with (out / "SHA256SUMS.txt").open("x", encoding="utf-8", newline="\n") as fh:
        for path in files:
            fh.write(f"{digest(path)}  {path.relative_to(out).as_posix()}\n")


def main(demo):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New results directory")
    parser.add_argument("--mode", choices=("both", "sequence", "rna"), default="both")
    parser.add_argument("--minimap2-bin")
    parser.add_argument("--miniprot-bin")
    args = parser.parse_args()
    cli = shutil.which("svlofaudit")
    if not cli:
        parser.error("Install svlofaudit and put its console script on PATH.")
    out = args.out.expanduser().resolve()
    if out.exists() or demo in out.parents:
        parser.error("Choose a new output directory outside this example.")
    binaries = []
    for name in ("minimap2", "miniprot"):
        value = getattr(args, name + "_bin")
        if value:
            binaries.extend(["--" + name + "-bin", value])
    modes = ("sequence", "rna") if args.mode == "both" else (args.mode,)
    started = time.monotonic()
    out.mkdir(parents=True)
    rows = []
    for mode in modes:
        rows.extend(run_arm(cli, demo, out, mode, binaries))
    n_events = len({key(r) for r in rows})
    report(out, rows, n_events)
    print(f"PASS {demo.name}: {n_events} events, {len(rows)} model rows, "
          f"{time.monotonic() - started:.2f} s")
    print(out / "REVIEW.html")
