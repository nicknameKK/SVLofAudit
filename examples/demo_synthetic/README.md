# Synthetic mechanism checks

From the repository root, with the installed console script, minimap2 and miniprot on PATH, run

```sh
python examples/demo_synthetic/run_demo.py --out synthetic-results
```

Choose an output directory that does not exist. Keep the shared `examples/_demo.py` beside the two demonstration folders. No network or external data is needed. To run only one arm, append `--mode sequence` or `--mode rna`. Explicit aligner paths are accepted through `--minimap2-bin` and `--miniprot-bin`.

All sequences and STAR records are simulated. The same seven four-exon loci are audited twice. The RNA arm alone supplies `--sj examples/demo_synthetic/star/rna.tsv`. The two synthetic libraries have 3 and 5 unique reads with overhangs of 12 and 18 nt per recorded junction.

| Event | Sequence-only expectation | With the bundled RNA |
|---|---|---|
| SV_S01 | A 52 bp coding deletion shifts the reading frame | Unchanged |
| SV_S02 | A 10 bp equivalent breakpoint shift preserves the CDS | Unchanged |
| SV_S03 | A 3,416 bp intronic TE-like insertion preserves the CDS | Unchanged |
| SV_S04 | A 64 bp core gap forces ambiguity | Unchanged |
| SV_S05 | A candidate cryptic splice remains unresolved | No matching junction in either library, still unresolved |
| SV_S06 | A 78 bp insertion adds stops in the last exon, triggering terminal uncertainty | Supported intron gain removes the insertion and restores the ORF |
| SV_S07 | A 90 bp insertion adds early internal stops | Supported intron gain restores the ORF |

S06 and S07 illustrate why sequence-only calls can differ. Neither may be rescued without matching RNA. S06 is unresolved because of its terminal stop context. S07 retains the focal coding loss call in the sequence arm. These outcomes concern coding models. They do not establish a phenotype.

The runner calls `svlofaudit run` and `svlofaudit score --demo` for each arm. The inputs are isolated from `expected_sequence.tsv`, `expected_rna.tsv` and `cases.tsv`. Open `synthetic-results/REVIEW.html` offline or inspect the 14 model rows in `REVIEW.tsv`. Each arm stores `predictions/audit.tsv`, `evidence/`, `score/`, parameters, the input manifest and checksums. The top-level `SHA256SUMS.txt` covers the combined result.

## 中文速览

默认在同一组模拟 DNA 上分别运行纯序列和双文库模式，共 7 个事件、14 行预测。仅运行纯序列时加 `--mode sequence`。重点比较 S06 与 S07，前者因末端提前终止而弃权，后者保留焦点编码丧失判定。两者只有在接头获双库支持且剪接后读框通过核验时才判为完整。S05 缺少匹配接头，两次均应弃权。运行成功后可离线打开 `REVIEW.html`。
