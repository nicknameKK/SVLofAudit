<div align="center">

<img src="docs/assets/banner.png" alt="SVLofAudit — Sequence-Level Verification of SV-Induced Loss-of-Function" width="100%" />

# SVLofAudit

**When a pangenome pipeline flags a structural variant as "gene-breaking", did it actually disrupt the gene?**

[![Version](https://img.shields.io/badge/version-0.1.0-2563eb.svg)](CHANGELOG.md)
[![Python](https://img.shields.io/badge/python-3.8%E2%80%933.12-3776ab.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/platform-Linux-111827.svg)](#installation)
[![License: MIT](https://img.shields.io/badge/license-MIT-16a34a.svg)](LICENSE)
[![Read-Only](https://img.shields.io/badge/mode-read--only%20verification-0d9488.svg)](#how-it-works)

[简体中文](README_zh.md) · [Why SVLofAudit?](#why-svlofaudit) · [Quick Start](#quick-start) · [Reading Results](#reading-your-results) · [Benchmarks](#benchmarks-at-a-glance) · [Changelog](CHANGELOG.md)

</div>

---

## Why SVLofAudit?

In plant and other repeat-rich eukaryotic pangenomes, routine annotation workflows (`bedtools`, `SnpEff`, `Ensembl VEP`) intersect structural variant (SV) coordinates against a **static reference GFF3**. That coordinate shortcut works well for clean point mutations, but frequently misclassifies structural variation:

- **Breakpoint shifts:** Microhomology pushes a VCF coordinate into a coding exon, while the actual query assembly leaves the CDS completely intact.
- **Hidden coding preservation:** Nearby indels restore the reading frame, a transposable element sits harmlessly inside an intron, or RNA splicing excises an exonic insertion via an alternative splice site or *de novo* intron.
- **Paralog and assembly-gap uncertainty:** In paleopolyploid genomes, duplicated loci or assembly `N`-gaps make orthologous assignment uncertain—yet coordinate-based tools still emit a confident `HIGH impact` call.
- **Ectopic homologs:** Whole-genome annotation lift-over tools (`Liftoff`) can transfer an intact gene model onto another chromosome even when the original syntenic copy was deleted.

**SVLofAudit** is a lightweight, **read-only** CLI tool that verifies nominated SV–gene hits directly on the **query assembly sequence** at the orthologous syntenic locus. It leaves your input assemblies and GFF3 files untouched, records exact sequence/splice evidence for every call, and explicitly marks uncertain loci as uncalled rather than forcing a guess.

> [!IMPORTANT]
> **Locus-level scope:** Every classification describes the reference coding model at the **orthologous syntenic locus**. `CONFIRMED_LOF` means the coding model at that locus is lost or disrupted—an intact paralog or translocated copy may still exist elsewhere in the genome. Likewise, an intact ORF alone does not establish transcription, protein activity, or phenotype.

---

## How It Works

[![SVLofAudit anchors the locus, projects the protein, and checks sequence and splicing to assign one of five outcomes.](docs/assets/workflow.svg)](docs/assets/workflow.svg)

Each unique `(sv_id, ref_gene_id, query_assembly)` receives **one classification**, detailed per-locus evidence tables, and an offline `REVIEW.html` report:

| Classification (`label`) | Biological meaning |
| :--- | :--- |
| 🔴 **`CONFIRMED_LOF`** | The reference coding model is lost or disrupted at the orthologous syntenic locus, with no intact local copy. |
| 🟢 **`FALSE_LOF_INTACT`** | The coding model remains intact at this locus. `mechanism_tag` specifies the mechanism (breakpoint shift, in-frame/compensatory indel, benign intronic/UTR SV, cryptic splice rescue, or *de novo* intron splicing). |
| 🔵 **`LOCAL_COPY_COMPENSATED`** | The SV disrupts one copy at the breakpoint, while a distinct intact coding copy is retained in the same local window. |
| 🟡 **`AMBIGUOUS_PARALOG_OR_GAP`** | **Uncalled:** competing paralogous mappings, ambiguous copy assignment, or an assembly `N`-gap in the core locus prevents reliable placement. |
| ⚪ **`UNRESOLVED`** | **Uncalled:** missing, conflicting, or borderline evidence (for example, a sequence-only cryptic splice candidate without RNA-seq support, or an SV-shortened `<50 bp` intron). |

> [!TIP]
> **RNA evidence requirement:** Splicing-based rescues (`cryptic_splice_rescue` and `de_novo_intron_splicing`) **never** rely on DNA sequence motifs alone. Both require independent transcript evidence (default: ≥2 independent STAR libraries with ≥3 uniquely mapped junction reads and ≥12 nt max overhang, or ≥2 full-length Iso-Seq reads).

---

## Installation

Requires **Linux**, **Python 3.8–3.12**, [minimap2 2.31-r1302](https://github.com/lh3/minimap2/releases/tag/v2.31), and [miniprot 0.18-r281](https://github.com/lh3/miniprot/releases/tag/v0.18).

```bash
conda create -n svlofaudit -c conda-forge -c bioconda python=3.11 pip minimap2=2.31 miniprot=0.18
conda activate svlofaudit
python -m pip install .
svlofaudit doctor
```

If `minimap2` and `miniprot` are already installed, run `python -m pip install .` inside a clean Python environment and provide binary paths via `PATH`, environment variables (`SVLOFAUDIT_MINIMAP2`, `SVLOFAUDIT_MINIPROT`), or CLI flags (`--minimap2-bin`, `--miniprot-bin`).

<details>
<summary><strong>Technical notes: binary lookup, stage commands & why <code>-p 0.30 --outs 0.30</code> is explicit</strong></summary>

- **Binary lookup order:** explicit CLI option → `SVLOFAUDIT_MINIMAP2` / `SVLOFAUDIT_MINIPROT` → `PATH`. An invalid explicit path fails immediately without falling back. `svlofaudit doctor` checks for `miniprot 0.18-r281`.
- **Stage commands.** Use `svlofaudit run` or `triage` for a full audit. Use `extract-windows`, `reproject`, or `audit-splice` to stop after an intermediate stage.
- **Resume an interrupted run.** Include `--resume` on the first invocation. If interrupted, repeat the same command with the same `--out`. Completed minimap2 and miniprot alignments are cached in `.<output-name>.alignments` next to the output. The CLI verifies their command, inputs and checksums before reuse. It rebuilds the reports and publishes the output directory on completion. Keep the checkpoint directory until the audit is complete.
- **Why `-p 0.30 -N 10 --outn 10 --outs 0.30 --outc 0`?** In [miniprot v0.18](https://github.com/lh3/miniprot/blob/v0.18/main.c), `-p` (runtime default `0.70`) and `--outs` (`0.99`) filter secondary alignments at two separate steps. Lowering both to `0.30` retains damaged fragments alongside intact local copies for downstream inspection—it does not relax intact-ORF criteria.
- **Order invariance:** Passing `--no-hash-name` to `minimap2` with deterministic key-derived sequence IDs eliminates sensitivity to input row ordering.
- **Memory note:** The CLI loads the supplied reference and query FASTAs into memory. Avoid pre-trimming the query assembly into isolated sub-windows, which can mask competing genome-wide anchors.

</details>

---

## Quick Start

Both self-contained simulated demos finish in **under 4 seconds**, running sequence-only and RNA-assisted modes side by side and generating an interactive `REVIEW.html`:

```bash
python examples/demo_synthetic/run_demo.py --out demo-synthetic
python examples/demo_plant_mini/run_demo.py --out demo-plant
```

| Demo | Events | Highlighted scenarios in `REVIEW.html` |
| :--- | ---: | :--- |
| [Synthetic mechanisms](examples/demo_synthetic/) | 7 | Frameshift LoF, breakpoint shift, intronic TE, *de novo* intron splicing, unconfirmed splice without RNA (`SV_S05`), core `N`-gap |
| [Miniature plant loci](examples/demo_plant_mini/) | 5 | Ultra-short intron cutoff, endpoint indels, multi-isoform selection, minus strand; compare `SV_P04` (cryptic splice) and `SV_P05` (78 bp *de novo* intron) transitioning from `UNRESOLVED`/`CONFIRMED_LOF` → `FALSE_LOF_INTACT` with RNA junctions |

Running the CLI directly:

```bash
# 1. Sequence-only mode
svlofaudit run --inputs examples/demo_synthetic/inputs --out audit-seq --threads 1

# 2. RNA-assisted mode
svlofaudit run --inputs examples/demo_synthetic/inputs --out audit-rna --threads 1 \
  --sj examples/demo_synthetic/star/rna.tsv

# 3. Fixture reproducibility check (verifies expected demo calls; does not measure real accuracy)
svlofaudit score --demo --truth examples/demo_synthetic/expected_rna.tsv \
  --audit audit-rna/predictions/audit.tsv --out score-rna
```

---

## Reading Your Results

Start with **`predictions/audit.tsv`** (or open **`REVIEW.html`** from the demos). The evidence tables under `evidence/` contain the records behind each call.

| Question | Fields & evidence files |
| :--- | :--- |
| **Why did a locus get this call?** | `label`, `mechanism_tag`, `reason_code`, `evidence_status`, `allele_status`, `evidence/decisions.tsv` |
| **Is the syntenic locus uniquely anchored?** | `locus_gap_bp` (projected gene body plus ±2 kb around breakpoints) vs. descriptive `window_gap_bp`, `evidence/windows.tsv`, `evidence/edge_retry.tsv` |
| **Which flanks competed?** | `evidence/anchor_ambiguity.tsv` lists the emitted hits for each side's final evaluated anchor in ambiguous windows. It reports the score drop from each side’s top hit, chain scores, and whether the two top hits share a contig, strand and valid order. A dot indicates an unassessable pair. |
| **Is the translated coding sequence intact?** | `ref_protein_coverage`, `query_protein_coverage` (checked bidirectionally so large in-frame insertions cannot pass unnoticed), `protein_identity`, `evidence/cds_blocks.tsv`, `evidence/orf.tsv`, `evidence/copies.tsv` |
| **Do splice junctions support the model?** | `splice_flag`, `isoform_conflict_flag` (non-blocking annotation for competing isoforms), `evidence/splice.tsv`, `evidence/intron_gain.tsv`, `evidence/rna_support.tsv` |

<details>
<summary><strong>Input format specification & default cutoffs (click to expand)</strong></summary>

### Required inputs (one query assembly per run)

| File | Specification |
| :--- | :--- |
| `reference.fa` | Reference FASTA matching SV coordinates and GFF3. |
| `query.fa` | Target assembly FASTA (keep contig names and strand orientation consistent across all query-side evidence). |
| `reference.gff3` | 1-based inclusive GFF3 with gene → transcript → CDS hierarchy, strand, and phase. If raw CDS phase fails validation, `strict_unique_clean_orf` tests offsets 0/1/2 and accepts only a *unique* start-to-stop, zero-internal-stop ORF (`REF_PHASE_REINFERRED`), without modifying the source GFF3. |
| `candidates.tsv` | Tab-separated normalized SV–gene pairs (**0-based half-open** reference intervals; forward-strand alleles even for minus-strand genes; `-` for empty allele; verify raw VCF REF before trimming; symbolic ALTs cannot verify exact sequence identity). |
| `representatives.tsv` *(optional)* | Two columns (`ref_gene_id`, `ref_transcript_id`). Defaults to the longest CDS isoform (tie-broken by transcript ID). |

Recommended `candidates.tsv` header:

```text
sv_id	ref_gene_id	query_assembly	ref_contig	ref_start0	ref_end0	svtype	ref_transcript_id	allele_ref	allele_alt	raw_ref_check	alt_form
```

### RNA splice junction inputs & preventing circular evaluation

- **Sequence-only mode:** omit `--sj` **and** ensure neither `rna.tsv` nor `isoseq.tsv` is present in the input directory (both are loaded automatically if found).
- **STAR manifest (`--sj` / `rna.tsv`):** columns `library_id`, `sample_id`, `query_assembly`, `path` (relative path to unmodified 9-column STAR `SJ.out.tab`, 1-based inclusive). Use stable `library_id`, shared `molecule_set_id` for aliases, and `independent=0` / `copy_specific=0` where needed.
- **Iso-Seq manifest (`isoseq.tsv`):** `library_id`, `sample_id`, `query_assembly`, `contig`, `intron_start0`, `intron_end0`, `strand`, `molecule_id`, `full_length`, `copy_specific` (0-based half-open).
- **Independent validation:** Keep evaluation RNA libraries and query annotations (`--query-gff`) out of inference until predictions are frozen.

### Default filtering thresholds (`config/defaults.toml`)

- **Bidirectional protein coverage:** ≥0.98 for strict intact classes; ≥0.90 for in-frame/compensatory indels and RNA-supported splice rescues (always requiring an intact frame and zero internal stop codons).
- **Syntenic uniqueness:** competing anchor score ratio ≥0.95 triggers `AMBIGUOUS_PARALOG_OR_GAP`.
- **Assembly gaps:** any `N` within `locus_gap_bp` blocks an intact call.
- **Minimum spliceable intron length:** query introns `<50 bp`, or introns shortened by the SV from ≥70 bp into `50–69 bp`, require independent RNA junction support (unchanged native 60 bp introns are unaffected).
- **STAR junction support:** ≥2 independent libraries, each with ≥3 uniquely mapped reads and ≥12 nt max overhang (subthreshold counts are never pooled).
- **Reproducibility records:** Retain `INPUT_MANIFEST.tsv`, `PARAMETERS.json`, `ENVIRONMENT.tsv`, `evidence/`, and `SHA256SUMS.txt` alongside `predictions/audit.tsv`.

</details>

---

## Comparison with Related Tools

| Tool | Primary purpose | What SVLofAudit adds for a candidate SV–gene overlap |
| :--- | :--- | :--- |
| [bedtools intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html) | Genomic interval overlap | Tests whether the overlap persists after query allele and CDS reconstruction |
| [SnpEff](https://pcingola.github.io/SnpEff/snpeff/introduction/) / [VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) | Reference-based variant consequence prediction | Verifies whether a predicted `HIGH`-impact lesion persists in the query assembly |
| [LOFTEE](https://github.com/konradjk/loftee) | Human-centric VEP LoF filtering | Evaluates query DNA, protein projection, splice junctions, and local copies in non-model genomes |
| [Liftoff](https://github.com/agshumate/Liftoff) / [LiftOn](https://github.com/Kuanhao-Chao/LiftOn) | Whole-genome annotation lift-over | Separates coding loss at the orthologous locus from intact homologs elsewhere in the genome |
| [GrAnnoT](https://dataverse.ird.fr/dataset.xhtml?persistentId=doi%3A10.23708%2FTW3KYV) | Pangenome graph annotation transfer | Classifies individual SV–gene hits on any assembly pair without building a graph |
| **BrassiTrace** | Verifying apparent gene absence (PAV) | Complementary workflow focused on SV-associated coding disruption |

*(In the frozen evaluation below, `bedtools 2.30.0`, `SnpEff 5.1`, and `Liftoff 1.6.3` were benchmarked directly on the same event sets.)*

---

## Benchmarks at a Glance

Release **`v0.1.0`** uses the exact same classification logic and thresholds as the frozen **`0.1.0a7`** evaluation (verified with **0 byte differences across 1,655 real output rows** and **650/650 unit tests passing on Python 3.8–3.12**).

Evaluated across **three plant genera/species** totaling **16,171 distinct candidate SV–gene events** (`SnpEff 5.1 HIGH ∪ bedtools 2.30.0`):

| Plant Cohort | Mode | Events | 🔴 Confirmed LoF | 🟢 Intact | 🔵 Local Copy | 🟡 Ambiguous | ⚪ Unresolved | Uncalled (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Radish** (NAU-RG → 25 assemblies) | seq | 11,597 | 2,719 | 145 | 0 | 3,449 | 5,284 | 75.30% |
| **Chinese cabbage** (PCA/TUE → Chiifu) | seq | 4,034 | 1,370 | 18 | 0 | 980 | 1,666 | 65.59% |
| **Chinese cabbage** (PCA/TUE → Chiifu) | Root RNA | 4,034 | 1,369 | 20 | 0 | 980 | 1,665 | 65.57% |
| ***Arabidopsis*** (Ler → Col-0, zero-tuning) | seq | 540 | 65 | 42 | 0 | 21 | 412 | 80.19% |
| ***Arabidopsis*** (Ler → Col-0, zero-tuning) | Root RNA | 540 | 65 | 44 | 0 | 21 | 410 | 79.81% |

### Representative Cases Replicated in Held-Out RNA-seq

- ***Arabidopsis* `AT5G17640` → `AT5G17920.1/.2` (*de novo* intron splicing):** A 98 bp exonic insertion introduced 3 premature stop codons, yet Root RNA spliced out a 98 bp *de novo* intron (overlapping 95 bp of the insertion), restoring all **765 aa**—with **10/10** coding junctions independently replicated in held-out Shoot libraries.
- ***Arabidopsis* `AT5G24570` → `AT5G24690.1` (cryptic splice rescue):** A 135 bp deletion shifted a minus-strand donor by 3 nt; Root RNA resolved an uncalled locus into an intact **521 aa** model, with **7/7** junctions replicated in Shoot.
- **Chinese cabbage `PCA A07p19750.1` (*de novo* intron splicing):** Excising a 78 bp exonic insertion removed 3 premature stops and restored **258/258 aa** identically to reference, with **3/3** junctions confirmed in Shoot.
- **Cross-genus junction support:** Across the 44 intact calls in the zero-tuning *Arabidopsis* Root run, **155 / 168** distinct coding junctions matched TAIR10 and passed both held-out Shoot libraries (`27/44` matched an entire annotated CDS exactly).

<details>
<summary><strong>Full Phase 4 breakdown: missed rescues, competing isoforms & Liftoff comparison</strong></summary>

- **Radish (25 assemblies, 143,823 SVs, 4,393 genes):** Among 145 intact calls, 20 lacked both a valid `Liftoff` ORF and an exact external annotation match (independence of external annotations is unverified). No real event received `LOCAL_COPY_COMPENSATED`.
- **Chinese cabbage (`CRA008542`, 2 Root input vs. 2 Shoot holdout; first 750,000 reads/pairs per library):** Post-hoc evaluation on previously examined assemblies. `A07p21810.1` (second Root rescue) lacked Shoot replication; `PCA A01p06820.1` and `TUE A03p37260.1` remain likely missed rescues under strict Root read-depth cutoffs.
- ***Arabidopsis* (`Ler GCA_001651475.1` → `Col-0 TAIR10`, `GSE262197` 2 Root vs. 2 Shoot):** Parameters were frozen prior to testing on this genus; 41 reference preparation exceptions stayed `UNRESOLVED`.
  - **Likely missed rescue (`AT4G31720` → `AT4G27585.1`):** The predicted 89 bp intron had zero reads, whereas an alternative 250 bp intron preserved the reading frame with 8/8 dual-Shoot junctions; frozen SVLofAudit retained `CONFIRMED_LOF`.
  - **Three intact calls with competing Shoot-supported isoforms (flagged for manual review; alternative isoforms alone do not prove misclassification):**
    - `AT1G72540` (93 → 79 bp alternative, Shoot unique reads `559 / 509`, upstream start in `AT1G77930.1/.2`)
    - `AT3G01640` (321 → 382 bp alternative, Shoot unique reads `179 / 164`, different terminal boundary in `AT3G02420.2`)
    - `AT5G48160` (88 → 365 bp alternative, Shoot unique reads `10 / 4`, upstream start in `AT5G49390.1`)
- **Coverage trade-off vs. `Liftoff`:** On 11 *Arabidopsis* events with a uniquely assessable nearest coding junction, `Liftoff` matched 10 vs. 5 each for `SVLofAudit` seq/Root (1 differing junction, 5 without comparable output). Across 37 same-endpoint complete models supported at all junctions by both Shoot libraries, exact CDS matches were **28** (`Liftoff`), **14** (`SVLofAudit` seq), and **16** (`SVLofAudit` Root). `SVLofAudit` prioritizes conservative orthologous-locus precision over transfer recall.
- **Frozen archive:** `SVLofAudit_0.1.0a7_Phase4.tgz` (`PHASE4_REPORT.md`, `METRICS.tsv`, `MODEL_ROWS.tsv`, `BOUNDARIES.tsv`, `SHA256SUMS.txt`) and `docs/RELEASE_CHECKLIST_v0.1.0.md`.

</details>

---

## Limitations & Citation

> [!CAUTION]
> **The real-data false-intact rate (misclassifying true LoF as intact) is unknown.** Synthetic benchmarks achieved `0/40` errors across two regression panels, but those numbers **cannot** be extrapolated to real genomes because no independently verified denominator of true losses exists yet. Short-read splice junctions cannot confirm full-length single-molecule transcripts, tissue/depth affect sensitivity, and STAR's `--alignIntronMin 20` makes absent junctions below 20 bp uninformative.

Please cite the software version used via [CITATION.cff](CITATION.cff), together with `minimap2`, `miniprot`, and your assemblies/RNA-seq datasets. Distributed under the [MIT License](LICENSE).
