# Miniature plant-like audit

Run from the repository root after installing SVLofAudit, minimap2 and miniprot.

```sh
python examples/demo_plant_mini/run_demo.py --out plant-results
```

Use a fresh output directory. The runner shares `examples/_demo.py` with the other demonstration. All DNA, annotations and junctions are simulated. The run has no download step. It uses one thread per arm.

## What to inspect

| Event | Input feature | Audit evidence |
|---|---|---|
| SV_P01 | A negative-strand intron shrinks from 2,150 to 9 bp with GT–AG retained | `UNRESOLVED` in both modes because no library supports that intron |
| SV_P02 | Negative strand, two transcripts, 51 bp in-frame deletion | Longest CDS selects Gene_P02.1. Paired edge positions are 10556 and 7996 in transcript order |
| SV_P03 | Positive strand, two transcripts, 52 bp deletion | `representatives.tsv` selects Gene_P03.1. Paired edge positions are 8001 and 10703. The frameshift remains |
| SV_P04 | Damaged donor and nearby alternative site | A candidate without RNA becomes a supported cryptic splice in the RNA arm |
| SV_P05 | Negative-strand 78 bp coding insertion | Two junction records support a new intron and restoration of the ORF |

P02 and P03 have a background 1 bp insertion two bases before the start and 2 bp deletions one and nineteen bases past the stop. Offsets follow the transcript strand. Both candidate rows name the shorter .2 transcript. The selected .1 model and the selection policy are checked explicitly.

## Inputs and outputs

* `inputs/` contains reference and query FASTA, reference GFF3, the candidate list and the representative transcript list. Candidate and audit coordinates are zero-based and half-open. GFF3 and STAR use one-based closed intervals. A dash in an allele column denotes the empty allele.
* `star/rna.tsv` points to two local synthetic STAR tables. Only the RNA arm passes it to the CLI via `--sj`. Append `--mode sequence` to omit RNA entirely or `--mode rna` to run just that arm. Explicit aligner paths are accepted via `--minimap2-bin` and `--miniprot-bin`.
* `cases.tsv` describes the design. Each arm invokes `svlofaudit score --demo` using its separate `expected_sequence.tsv` or `expected_rna.tsv`. Failed checks stop the run with a nonzero exit status.
* Open `plant-results/REVIEW.html` offline. The default `REVIEW.tsv` has ten model rows for five events. Within `sequence/` and `rna/`, inspect `predictions/audit.tsv`, `evidence/edge_retry.tsv`, `evidence/splice.tsv`, `evidence/intron_gain.tsv` and `score/site_scores.tsv`. The top-level `SHA256SUMS.txt` covers the combined result.

## 中文速览

这套演示完全使用模拟序列。P01 保留规范剪接基序，但内含子仅剩 9 bp，两个模式均需弃权。P02 和 P03 在起止端附近加入小 indel，分别检查最长 CDS 和显式代表转录本两种策略。P04 展示替代剪接，P05 展示负链新内含子化。默认执行两种模式，可用 `--mode sequence` 跳过 RNA。打开输出目录的 `REVIEW.html` 可对照查看 5 个事件的 10 行预测。
