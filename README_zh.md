<div align="center">

<img src="docs/assets/banner.png" alt="SVLofAudit — 泛基因组 SV 致功能丧失（pLoF）的序列级复核工具" width="100%" />

# SVLofAudit

**泛基因组里被标成「高影响 / 移码失活」的结构变异，真的破坏了基因的编码框吗？**

[![Version](https://img.shields.io/badge/version-0.1.0-2563eb.svg)](CHANGELOG.md)
[![Python](https://img.shields.io/badge/python-3.8%E2%80%933.12-3776ab.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/platform-Linux-111827.svg)](#安装)
[![License: MIT](https://img.shields.io/badge/license-MIT-16a34a.svg)](LICENSE)
[![Read-Only](https://img.shields.io/badge/mode-%E5%8F%AA%E8%AF%BB%E5%BA%8F%E5%88%97%E5%A4%8D%E6%A0%B8-0d9488.svg)](#工作原理)

[English](README.md) · [为什么需要它](#为什么需要-svlofaudit) · [快速开始](#快速开始) · [看懂结果](#如何看懂结果) · [实测亮点](#真实植物泛基因组实测一览) · [更新日志](CHANGELOG.md)

</div>

---

## 为什么需要 SVLofAudit？

在植物及其他高重复真核生物泛基因组中，常规注释流程（`bedtools`、`SnpEff`、`Ensembl VEP`）通常直接把结构变异（SV）坐标与**静态参考 GFF3** 取交集，只要覆盖到外显子或剪接位点就标注为 `HIGH impact / pLoF`。但在真实多组装数据中，这种纯坐标推断常常造成假阳性：

- **微同源断点偏移**：重复序列或微同源导致 VCF 坐标落入编码区边界，但目标组装里的真实 CDS 序列完好无损。
- **被忽略的读框保持与剪接补偿**：邻近多个 indel 互补恢复读框、良性转座子（TE）插在内含子内部，甚至 RNA 剪接通过隐蔽剪接位点或**新内含子化（*de novo* intron splicing）**把外显子内的插入干净切除。
- **旁系拷贝与组装缺口干扰**：古多倍体基因组中存在高相似旁系拷贝或组装 `N`-gap 时，单靠坐标重叠仍会强行给出“高影响”判定，掩盖定位不确定性。
- **异位同源拷贝混淆**：全基因组注释迁移工具（如 `Liftoff`）即便在另一条染色体上找到了完整同源基因，也不能代表原共线位点上的基因没有丢失。

**SVLofAudit** 是一款轻量、**只读**的命令行复核工具。它针对候选 SV–基因位点，直接提取目标组装的**原位共线区段序列**重做蛋白投影与结构核验，绝不改动你的原始基因组和 GFF3；证据充分时给出明确分型，证据不足或定位歧义时如实保留为未判定。

> [!IMPORTANT]
> **结论适用范围：** 所有判定都针对参考基因模型在**原位共线性位点**的完整性。`CONFIRMED_LOF` 表示该原位编码模型受损或丢失，但基因组其他位置仍可能保留完整同源拷贝；同理，读框（ORF）完整本身也不能直接证明表达、蛋白活性或表型。

---

## 工作原理

```mermaid
flowchart LR
    A["候选 SV–基因重叠<br/>(SnpEff / bedtools)"] --> B["1. 共线区段锚定<br/>minimap2 (--no-hash-name)"]
    B --> C["2. 局部蛋白投影<br/>miniprot (-p 0.30 --outs 0.30)"]
    C --> D["3. 序列与剪接核验<br/>等位 · ORF · 内含子 · 拷贝 · 可选 RNA"]
    D --> E1["🔴 CONFIRMED_LOF"]
    D --> E2["🟢 FALSE_LOF_INTACT"]
    D --> E3["🔵 LOCAL_COPY_COMPENSATED"]
    D --> E4["🟡 AMBIGUOUS_PARALOG_OR_GAP"]
    D --> E5["⚪ UNRESOLVED"]
```

每个唯一的 `(sv_id, ref_gene_id, query_assembly)` 都会获得**一个主判定**、配套的逐位点证据表，以及可直接双击浏览的离线网页 `REVIEW.html`：

| 主判定（`label`） | 生物学含义 |
| :--- | :--- |
| 🔴 **`CONFIRMED_LOF`** | 原位共线位点的参考编码模型确实丢失或发生读框破坏，且局部没有完整替代拷贝。 |
| 🟢 **`FALSE_LOF_INTACT`** | 编码模型在原位保持完整，属于假阳性 pLoF。具体原因见 `mechanism_tag`（断点偏移、框内/互补 indel、良性内含子/UTR 变异、隐蔽剪接补偿或新内含子化）。 |
| 🔵 **`LOCAL_COPY_COMPENSATED`** | 断点处虽存在受损拷贝，但同一局部窗口内保留了一份独立、完整的编码拷贝。 |
| 🟡 **`AMBIGUOUS_PARALOG_OR_GAP`** | **保留未判定：** 存在高相似旁系拷贝竞争定位，或位点核心区含组装 `N`-gap，无法可靠确定原位对应关系。 |
| ⚪ **`UNRESOLVED`** | **保留未判定：** 证据缺失、相互冲突或落在灰区（例如仅凭序列检测到候选隐蔽剪接位点但缺 RNA-seq 证据，或出现 `<50 bp` 极短内含子）。 |

> [!TIP]
> **剪接补偿必须具备独立 RNA 证据：** 隐蔽剪接补偿（`cryptic_splice_rescue`）与插入诱导的新内含子化（`de_novo_intron_splicing`）**绝不**仅凭 DNA 剪接基序放行，必须有独立转录组证据支持（默认至少 2 个独立 STAR 文库，每库 ≥3 条唯一比对 junction reads 且最大 overhang ≥12 nt；或至少 2 条全长 Iso-Seq reads）。

---

## 安装

适用于 **Linux** 与 **Python 3.8–3.12**，依赖 [minimap2 2.31-r1302](https://github.com/lh3/minimap2/releases/tag/v2.31) 与 [miniprot 0.18-r281](https://github.com/lh3/miniprot/releases/tag/v0.18)。

```bash
conda create -n svlofaudit -c conda-forge -c bioconda python=3.11 pip minimap2=2.31 miniprot=0.18
conda activate svlofaudit
python -m pip install .
svlofaudit doctor
```

如果系统已装好 `minimap2` 和 `miniprot`，可在独立 Python 环境中运行 `python -m pip install .`，再通过 `PATH`、环境变量（`SVLOFAUDIT_MINIMAP2`、`SVLOFAUDIT_MINIPROT`）或命令行参数（`--minimap2-bin`、`--miniprot-bin`）指定二进制路径。

<details>
<summary><strong>进阶说明：工具查找顺序、分阶段命令与为何显式传入 <code>-p 0.30 --outs 0.30</code></strong></summary>

- **工具查找优先级：** CLI 显式参数 → 环境变量 `SVLOFAUDIT_MINIMAP2` / `SVLOFAUDIT_MINIPROT` → 系统 `PATH`。显式指定路径无效时直接报错而不静默回退；`svlofaudit doctor` 会校验 `miniprot 0.18-r281`。
- **分步子命令：** `svlofaudit run`（及 `triage`）串行跑完四个阶段；也可以用 `extract-windows`、`reproject`、`audit-splice` 在中间阶段停止。每次运行请使用全新的输出目录。
- **为什么显式传入 `-p 0.30 -N 10 --outn 10 --outs 0.30 --outc 0`？** 在 [miniprot v0.18 源码](https://github.com/lh3/miniprot/blob/v0.18/main.c)中，`-p`（运行时默认 `0.70`）和 `--outs`（默认 `0.99`）会分两步过滤次级比对，任一过高都可能滤掉与完整拷贝共存的低分破损片段。两者设为 `0.30` 仅用于保留候选投影供下游核验，不会降低完整编码模型的判定标准。
- **输入顺序无关性：** 通过 `minimap2 --no-hash-name` 与基于事件主键生成的确定性序列 ID，消除结果对输入行顺序的敏感性。
- **内存提示：** 公开 CLI 会将参考与目标 FASTA 载入内存；请勿将目标基因组预先裁成孤立小片段，否则可能漏掉全基因组范围的旁系竞争锚点。

</details>

---

## 快速开始

两套自包含模拟示例均可在 **4 秒内** 跑完，自动对比「纯序列模式」与「RNA 辅助模式」并生成离线审阅网页 `REVIEW.html`：

```bash
python examples/demo_synthetic/run_demo.py --out demo-synthetic
python examples/demo_plant_mini/run_demo.py --out demo-plant
```

| 示例 | 事件数 | 打开 `REVIEW.html` 重点查看 |
| :--- | ---: | :--- |
| [合成机制示例](examples/demo_synthetic/) | 7 | 移码 LOF、断点偏移、内含子 TE、新内含子化、无 RNA 证据保留未决（`SV_S05`）、核心区 `N`-gap |
| [微型植物位点示例](examples/demo_plant_mini/) | 5 | 超短内含子过滤、端点小 indel、多转录本选择、负链基因；重点对照 `SV_P04`（隐蔽剪接）与 `SV_P05`（78 bp 新内含子）在加入 RNA 剪接链后如何由 `UNRESOLVED` / `CONFIRMED_LOF` 转为 `FALSE_LOF_INTACT` |

也可以直接调用 CLI 运行并核对示例评分：

```bash
# 1. 纯序列复核
svlofaudit run --inputs examples/demo_synthetic/inputs --out audit-seq --threads 1

# 2. 加入 RNA 剪接链复核
svlofaudit run --inputs examples/demo_synthetic/inputs --out audit-rna --threads 1 \
  --sj examples/demo_synthetic/star/rna.tsv

# 3. 示例复现性核验（仅检验预设案例能否复现，不代表真实生物学准确率）
svlofaudit score --demo --truth examples/demo_synthetic/expected_rna.tsv \
  --audit audit-rna/predictions/audit.tsv --out score-rna
```

---

## 如何看懂结果

从 **`predictions/audit.tsv`**（或示例生成的 **`REVIEW.html`**）入手，每一项判定都可以沿 `evidence/` 目录追溯到底层证据：

| 你最关心的问题 | 对应列与证据表 |
| :--- | :--- |
| **为什么给出这个判定？** | `label`、`mechanism_tag`、`reason_code`、`evidence_status`、`allele_status`、`evidence/decisions.tsv` |
| **原位定位是否唯一、有无缺口？** | `locus_gap_bp`（投影基因本体及断点两侧 ±2 kb 核心区）与信息列 `window_gap_bp`、`evidence/windows.tsv`、`evidence/edge_retry.tsv` |
| **翻译出的蛋白是否真的完整？** | `ref_protein_coverage` 与 `query_protein_coverage`（双向覆盖度校验，避免大段框内插入漏检）、`protein_identity`、`evidence/cds_blocks.tsv`、`evidence/orf.tsv`、`evidence/copies.tsv` |
| **剪接位点与 RNA 支不支持？** | `splice_flag`、`isoform_conflict_flag`（存在竞争异构体时的非阻断提示）、`evidence/splice.tsv`、`evidence/intron_gain.tsv`、`evidence/rna_support.tsv` |

<details>
<summary><strong>输入文件规范 & 默认过滤阈值（点击展开）</strong></summary>

### 输入文件要求（每次运行对应一套目标组装）

| 文件 | 格式与注意事项 |
| :--- | :--- |
| `reference.fa` | 与 SV 坐标和参考注释版本一致的参考基因组 FASTA。 |
| `query.fa` | 目标组装 FASTA（所有目标侧证据须保持一致的染色体名称与方向）。 |
| `reference.gff3` | 1 起点闭区间 GFF3，含基因/转录本/CDS 层级、链方向与 phase。若原 phase 校验失败，`strict_unique_clean_orf` 仅在 0/1/2 三种偏移中恰好存在**唯一**含起始、终止且无内部终止密码子的完整 ORF 时自动恢复（标注 `REF_PHASE_REINFERRED`），不改动原 GFF3。 |
| `candidates.tsv` | 制表符分隔的规范化候选表（**0 起点半开区间**；负链基因也按参考正向填写等位序列；空等位填 `-`；去除填充碱基前须核对原始 VCF REF；无碱基序列的符号型 ALT 无法验证精确序列一致）。 |
| `representatives.tsv` *(可选)* | 两列 `ref_gene_id`、`ref_transcript_id`；未提供时默认选 CDS 最长转录本（ID 升序打破平局）。 |

推荐表头：

```text
sv_id	ref_gene_id	query_assembly	ref_contig	ref_start0	ref_end0	svtype	ref_transcript_id	allele_ref	allele_alt	raw_ref_check	alt_form
```

### RNA 剪接链输入与避免循环验证

- **纯序列模式：** 不要传 `--sj`，同时确保输入目录中**没有** `rna.tsv` 和 `isoseq.tsv`（程序发现它们会自动载入）。
- **STAR 清单（`--sj` / `rna.tsv`）：** 含 `library_id`、`sample_id`、`query_assembly`、`path`（相对路径指向原始九列 STAR `SJ.out.tab`，1 起点闭区间）；重复运行沿用稳定 `library_id`，共享测序文库使用相同 `molecule_set_id`，非独立或非拷贝特异证据标 `independent=0` / `copy_specific=0`。
- **Iso-Seq 清单（`isoseq.tsv`）：** 含 `library_id`、`sample_id`、`query_assembly`、`contig`、`intron_start0`、`intron_end0`、`strand`、`molecule_id`、`full_length`、`copy_specific`（0 起点半开区间）。
- **独立验证原则：** 用于评测的留出 RNA 文库与目标注释（`--query-gff`）须与预测输入严格隔离，待预测结果冻结后再评分。

### 核心默认阈值（`config/defaults.toml`）

- **双向蛋白覆盖度：** 严格完整类默认 ≥0.98；框内/互补 indel 及两种 RNA 剪接补偿默认 ≥0.90（同时要求读框完整且无内部提前终止密码子）。
- **共线定位唯一性：** 竞争锚点次优/最优得分比 ≥0.95 时判为 `AMBIGUOUS_PARALOG_OR_GAP`。
- **核心区组装缺口：** `locus_gap_bp > 0` 时不放行完整判定。
- **最短可剪接内含子限制：** 目标内含子 `<50 bp`，或被 SV 从 ≥70 bp 压缩至 `50–69 bp` 时，必须具备独立 RNA 剪接链支持（未受 SV 缩短的原生 60 bp 内含子不受影响）。
- **STAR 剪接链阈值：** ≥2 个独立文库、每库 ≥3 条唯一比对 reads、最大 overhang ≥12 nt，不跨库合并未达标计数。
- **复现文件保留：** 分享结果时建议保留 `INPUT_MANIFEST.tsv`、`PARAMETERS.json`、`ENVIRONMENT.tsv`、`evidence/` 与 `SHA256SUMS.txt`。

</details>

---

## 与常见生信工具的区别

| 工具 | 主要用途 | 针对候选 SV–基因重叠，SVLofAudit 补充核验什么 |
| :--- | :--- | :--- |
| [bedtools intersect](https://bedtools.readthedocs.io/en/latest/content/tools/intersect.html) | 基因组区间重叠计算 | 重建目标等位序列与 CDS 后，该重叠是否真的破坏了编码框？ |
| [SnpEff](https://pcingola.github.io/SnpEff/snpeff/introduction/) / [VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) | 基于参考注释预测变异效应 | 参考上预测的 `HIGH impact` 损伤，在目标组装 DNA 里是否依然成立？ |
| [LOFTEE](https://github.com/konradjk/loftee) | VEP 生态的人类 LoF 过滤 | 直接在非模式物种目标组装上核验序列、蛋白投影、剪接与局部拷贝 |
| [Liftoff](https://github.com/agshumate/Liftoff) / [LiftOn](https://github.com/Kuanhao-Chao/LiftOn) | 全基因组注释迁移 | 区分**原位共线基因丢失**与基因组其他位置的异位同源拷贝 |
| [GrAnnoT](https://dataverse.ird.fr/dataset.xhtml?persistentId=doi%3A10.23708%2FTW3KYV) | 泛基因组图注释迁移 | 无需建图，直接对任意组装对的候选 SV–基因事件做逐位点复核 |
| **BrassiTrace** | 核查泛基因组表观基因缺失（PAV） | 姊妹工具：从「基因缺失核查」延伸至「SV 致假 LOF 复核」 |

*(下方的 Phase 4 实测直接以 `bedtools 2.30.0`、`SnpEff 5.1` 和 `Liftoff 1.6.3` 作为同分母对照工具。)*

---

## 真实植物泛基因组实测一览

正式发行版 **`v0.1.0`** 与 Phase 4 冻结评测版 **`0.1.0a7`** 判定逻辑与阈值完全一致（已在 **Python 3.8–3.12 全通过 650/650 项单测**，并在 **1,655 行真实复核表上验证 0 字节差异**）。

覆盖 **三个植物属/物种**、合计 **16,171 个独立候选 SV–基因事件**（取 `SnpEff 5.1 HIGH ∪ bedtools 2.30.0` 统一候选集）：

| 实测队列 | 模式 | 候选数 | 🔴 确认失活 | 🟢 编码完整 | 🔵 局部补偿 | 🟡 定位歧义 | ⚪ 未决 | 未判定比例 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **萝卜**（NAU-RG → 25 套组装） | seq | 11,597 | 2,719 | 145 | 0 | 3,449 | 5,284 | 75.30% |
| **白菜**（PCA/TUE → Chiifu） | seq | 4,034 | 1,370 | 18 | 0 | 980 | 1,666 | 65.59% |
| **白菜**（PCA/TUE → Chiifu） | Root RNA | 4,034 | 1,369 | 20 | 0 | 980 | 1,665 | 65.57% |
| **拟南芥**（Ler → Col-0，零调参） | seq | 540 | 65 | 42 | 0 | 21 | 412 | 80.19% |
| **拟南芥**（Ler → Col-0，零调参） | Root RNA | 540 | 65 | 44 | 0 | 21 | 410 | 79.81% |

### 独立留出 RNA-seq 复现的代表案例

- **拟南芥 `AT5G17640` → `AT5G17920.1/.2`（新内含子化）：** 98 bp 外显子插入带来 3 个提前终止密码子，但 Root RNA 在插入区切出一段 98 bp 新内含子（与插入重叠 95 bp），完整恢复 **765 aa**；留出的两份 Shoot 文库独立复现了全部 **10/10** 个编码剪接连接（junctions）。
- **拟南芥 `AT5G24570` → `AT5G24690.1`（隐蔽剪接补偿）：** 负链 135 bp 缺失伴随供体位点偏移 3 nt，加入 Root RNA 后将原未决位点复核为完整 **521 aa** 模型，Shoot 双库复现全部 **7/7** 个剪接连接。
- **白菜 `PCA A07p19750.1`（新内含子化）：** 剪除 78 bp 外显子插入后 3 个提前终止消失，**258/258 aa** 与参考蛋白完全一致，Shoot 双库复现全部 **3/3** 个剪接连接。
- **跨属剪接连接一致率：** 在未做任何参数调整的拟南芥 Root 队列中，44 个完整判定包含的 168 个编码剪接连接里，有 **155 个**同时匹配 TAIR10 并通过双 Shoot 文库复现（整条 CDS 精确匹配注释为 `27/44`）。

<details>
<summary><strong>展开查看 Phase 4 完整细节：未检出案例、竞争异构体与 Liftoff 覆盖对比</strong></summary>

- **萝卜（25 套组装，143,823 条 SV，4,393 个基因）：** 145 个完整判定中有 20 个同时缺少 `Liftoff` 有效 ORF 与外部注释精确匹配（外部注释的生成独立性尚未确认）；三个队列中均未观察到 `LOCAL_COPY_COMPENSATED`。
- **白菜（`CRA008542` 2 份 Root 输入 vs 2 份 Shoot 留出，每库前 750,000 reads）：** 对既往研究材料的事后复核；另一例 Root 检出的 `A07p21810.1` 未在 Shoot 复现，`PCA A01p06820.1` 与 `TUE A03p37260.1` 仍为受 Root 深度阈值限制未检出的补偿候选。
- **拟南芥（`Ler GCA_001651475.1` → `Col-0 TAIR10`，`GSE262197` 2 份 Root vs 2 份 Shoot）：** 转入拟南芥属前参数已冻结；540 例中含 41 例参考准备异常均保留未决。
  - **未检出的剪接补偿候选（`AT4G31720` → `AT4G27585.1`）：** 预测的 89 bp 内含子四库均无 reads 支持，而替代的 250 bp 内含子维持完整读框且 8/8 个剪接连接获 Shoot 双库支持；冻结版维持 `CONFIRMED_LOF`。
  - **三例存在竞争剪接路径的完整判定（已单列复核；可变剪接异构体共存本身不足以证明误判）：**
    - `AT1G72540`（93 → 79 bp 替代内含子，Shoot 唯一 reads `559 / 509`，`AT1G77930.1/.2` 使用更上游起始密码子）
    - `AT3G01640`（321 → 382 bp 替代内含子，Shoot 唯一 reads `179 / 164`，`AT3G02420.2` 末端边界不同）
    - `AT5G48160`（88 → 365 bp 替代内含子，Shoot 唯一 reads `10 / 4`，`AT5G49390.1` 使用更上游起始密码子）
- **与 `Liftoff` 的召回对比：** 在拟南芥 11 个最近编码剪接连接可唯一评价的事件中，`Liftoff` 精确匹配 10 个，SVLofAudit 纯序列和 Root 各匹配 5 个（1 个剪接连接不同、5 个无可比输出）；在 37 个同端点、全剪接连接获双 Shoot 支持的完整模型中，整条 CDS 精确匹配数为 **28**（`Liftoff`）、**14**（纯序列）与 **16**（Root）。SVLofAudit 优先守住原位精确度并保留未判定，而非追求最大迁移覆盖率。
- **证据归档：** `SVLofAudit_0.1.0a7_Phase4.tgz`（含 `PHASE4_REPORT.md`、`METRICS.tsv`、`MODEL_ROWS.tsv`、`BOUNDARIES.tsv`、`SHA256SUMS.txt`）与仓库内的 `docs/RELEASE_CHECKLIST_v0.1.0.md`。

</details>

---

## 局限说明与引用

> [!CAUTION]
> **真实数据的假完整误判率（把真实失活误判为完整）目前无法准确估计。** 两套合成基准虽均取得 `0/40` 误判，但真实基因组缺乏独立验证的真失活阴性分母，不能将合成成绩直接外推。此外，短读长剪接连接不能证明单条全长转录本，组织表达和测序深度会影响检出，STAR 的 `--alignIntronMin 20` 也使 `<20 bp` 无 reads 记录不具备否定意义。

使用 SVLofAudit 时请按 [CITATION.cff](CITATION.cff) 引用对应的软件版本，并分别引用 `minimap2`、`miniprot` 及原始组装与转录组数据来源。本项目基于 [MIT 许可证](LICENSE) 开源。
