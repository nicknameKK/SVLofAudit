# Changelog

Versions are listed from newest to oldest. Benchmark counts below identify the version that generated the calls.

## Unreleased

### 2026-12-30

- Add `--resume` to retain completed minimap2 and miniprot alignments across interrupted runs. Retry with the same output path. The command, executable, FASTA inputs and alignment output checksums determine whether a result can be reused.
- Export both final flanks for ambiguous anchor placements in `evidence/anchor_ambiguity.tsv`, including emitted ranks, score drops, chain scores, hit counts and agreement between the two top placements.
- Replayed 11,597 sequence-only SV–gene–assembly records across 25 radish assemblies. The audit files from the manuscript runner were byte-identical to the frozen files. Four incomplete-reference records use a manuscript-runner-specific reason code. The previous and current public CLI outputs matched in those four batches. A separate 575-record interruption test reused 400 completed alignments and reproduced the frozen audit.

### 2026-12-18

- Reuse the reverse complement of each reference contig within a run. Each event still gets its own oriented window, alleles and transcript coordinates.
- Assemble FASTA records one at a time and release the query assembly after extracting windows. Missing contig names and sequence before the first header now produce an input error with the file and line number.

All 133 unit tests passed on Linux. Both bundled demos passed in sequence-only and RNA modes. The plant mini demo produced the same `REVIEW.tsv` as the previous implementation.

## 0.1.0

- Packaged the CLI for installation outside the development cluster. Added `svlofaudit doctor`, bundled default settings, explicit aligner paths and two runnable examples.
- Added English and Chinese documentation, demo scoring, citation metadata and the MIT license.
- **The scientific decision logic is equivalent to the frozen 0.1.0a7 evaluation baseline.** The thresholds and five outcome labels are unchanged. Phase 4 numbers belong to 0.1.0a7. The release does not reclassify discordant cases using held-out RNA or annotation.
- Retained the known limits of the frozen model, including the likely missed rescue at Ler AT4G31720 and alternative splice evidence at Ler AT1G72540, AT3G01640 and AT5G48160.

## 0.1.0a7

- Added a second attempt to locate both CDS ends after `UNPLACED_CDS_EDGE`. Short background indels up to 5 bp can be aligned on either side. Equivalent alignments at one position no longer depend on which tied path the aligner returns first.
- Preserved homologous codon, allele, anchor competition and locus gap checks. Added the endpoint trace and Class 16 regression cases.
- Froze the Phase 4 evaluation on 25 radish assemblies, PCA and TUE against Chiifu V3.1, and Ler against Col-0. Repeated modes use the same event keys.

## 0.1.0a6

- Replaced row-dependent sequence names with stable identifiers from the first 96 bits of SHA-256 over the event key. Canonicalized anchor ordering and enabled minimap2 `--no-hash-name`.
- Added permutation checks and a non-blocking isoform conflict flag. Distinguished loss at the focal locus from a valid homologous model elsewhere.

## 0.1.0a5

- Added RNA-supported `de_novo_intron_splicing` for insertions inside coding exons. Kept separate evidence for a new intron and a replacement splice site.
- Added `strict_unique_clean_orf` for reference phase problems. Reconsider the three initial offsets only after the annotated model fails. Require one complete, unambiguous ORF and record `REF_PHASE_REINFERRED`.
- Added Classes 14 and 15 and separated Root inference from post-freeze Shoot evaluation.

## 0.1.0a4

- Added conservative RNA review for query introns shorter than 50 bp and for introns shortened by an SV from at least 70 bp to 50–69 bp. Unchanged native introns in the latter range are exempt.
- Added paired intron lengths, shortening evidence and Class 13 tests. Established separate RNA validation and multi-assembly comparison workflows.

## 0.1.0a3

- Added bidirectional protein coverage and an explicit large-insertion uncertainty code. Extended DNA reconstruction across CDS boundaries.
- Added multiple flank distances while retaining the 0.95 competing-anchor threshold. Checked normalized alleles against the assembly and kept sequence-equivalent breakpoint shifts distinct from unexplained differences.

## 0.1.0a2

- Added negative-strand handling, representative transcript selection, small background-variant tolerance and explicit competing-paralog checks.
- Added the 130-event Tier 1b challenge, including both strands, ambiguous paralogs and large in-frame deletions. Began real-assembly pilot comparisons.

## 0.1.0a1

- Introduced the read-only window, protein projection, coding, splice, copy and triage workflow, with one result per SV, reference gene and query assembly.
- Set both miniprot score filters to 0.30, separated window and locus gaps, and applied mechanism-specific protein coverage thresholds.
- Added the independent scorer, 110-event Tier 1 synthetic regression set and per-event evidence with parameter, input and checksum records.
