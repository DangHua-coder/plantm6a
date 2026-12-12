# PlantM6A 全功能参考 — Pipeline Document

## A. Analysis Overview

### Scientific question

PlantM6A 用于回答植物转录组中 m6A 位点的数量、序列 motif、转录本区域分布、样本间差异、跨物种保守性、metagene 分布及外显子连接处堆积模式等问题。本文件梳理当前 `0.1.0` 代码中全部 15 个 CLI 子命令及其衔接关系。

### Biological background

m6A 是植物 RNA 中重要的内部修饰，常呈现序列 motif、3′ UTR/CDS 区域偏好和条件特异性变化。PlantM6A 接收 BED 格式位点，并结合基因组 FASTA、GTF/GFF 或 BED12 注释完成单样本、批量、差异和跨物种分析。工具同时提供转录本尺度的 metagene 与 exon-junction-exon（EJC）分析。当前番茄 SL3.0 数据已验证 `stats`、motif、位点注释、metagene 与 EJC 流程。完整测试集当前为 45/45 通过。

### Expected output

- 单样本 exon/A/m6A 基础统计，以及 5′ UTR、CDS、3′ UTR 位点数和双分母百分比。
- 多物种或多样本批量统计矩阵。
- RAC/GAT/Others 或 16 种中心 A 三核苷酸 motif 统计。
- 包含区域、motif、基因、转录本、链和 ratio 的逐位点注释表。
- WT/对照与 mutant/处理之间的差异 m6A 位点、区域、基因、GO 输入和图形。
- CDS 翻译、OrthoFinder 同源关系提取、成对保守 m6A 检测及跨物种汇总。
- 保守 m6A 物种关系 chord 图。
- mRNA/ncRNA metagene 分箱表和 PDF/PNG/SVG 曲线。
- internal/last exon junction 周围的 m6A level、coverage、density、likelihood 表及 SVG 图。

### CLI 功能总览

| 模块 | 子命令 | 核心用途 |
|---|---|---|
| 基础统计 | `stats` | 单样本 exon/A/m6A 与 5′ UTR/CDS/3′ UTR 分布 |
| 基础统计 | `batch` | YAML 驱动的多样本/多物种统计 |
| motif | `motif` | 简单或完整中心 A 3-mer motif 统计 |
| 位点注释 | `annotate-sites` | 每个位点的区域、motif、基因、链和 ratio 注释 |
| 保守性准备 | `translate-cds` | CDS FASTA 翻译为蛋白 FASTA |
| 保守性准备 | `extract-orthologs` | 从 OrthoFinder 结果提取成对基因表 |
| 保守性 | `conserve-pair` | 两物种同源转录本间保守 m6A 检测 |
| 保守性 | `summarize-conservation` | 汇总多个物种对的保守位点 |
| 可视化 | `plot-chord` | 绘制跨物种保守 m6A chord 图 |
| metagene | `metagene-bin` | 将 BED6 位点映射到 BED12 标准化区域 bins |
| metagene | `metagene-plot` | 绘制 mRNA/ncRNA metagene 曲线 |
| EJC | `ejc-triplet` | 单物种 exon-junction-exon 位点堆积分布 |
| EJC | `ejc-batch` | 批量运行 EJC 分析 |
| EJC | `ejc-plot` | 绘制 EJC level/likelihood SVG 图 |
| 差异分析 | `diff-m6a` | 两条件 BED6 ratio 的差异 m6A 分析 |

## B. Input & Output Specification

### Inputs

| Name | Type | Format | Source | Notes |
|---|---|---|---|---|
| Genome | 参考基因组 | FASTA/FASTA.gz | Ensembl、物种数据库或本地参考 | motif/统计/保守性使用；motif 需要可由 `pysam` 索引 |
| Gene annotation | 基因结构注释 | GTF/GFF3，可 gzip | 与 genome 同版本 | exon 和 CDS 用于 UTR/CDS/转录本建模；染色体名称必须匹配 BED |
| Transcript annotation | 转录本结构 | BED12 | 由 GTF/GFF 转换 | `metagene-*`、`ejc-*` 使用；thickStart/thickEnd 表示 CDS |
| m6A sites | 位点/比例 | BED-like/BED6 | Cam-seq 等上游流程 | 至少 3 列；通常第 5 列为 ratio/score，第 6 列为链 |
| Batch config | 样本配置 | YAML | 用户配置 | 顶层 `species`；每项含 `name/genome/annotation/bed` |
| CDS sequences | 编码序列 | FASTA/FASTA.gz | 注释数据库或提取流程 | `translate-cds` 可识别 header 中 `CDS=start-end` |
| Orthogroups | OrthoFinder 分群 | `Orthogroups.tsv` | OrthoFinder | 用于识别物种和 inparalog 关系 |
| Orthologues directory | 成对同源结果 | 目录中的 `*__v__*.tsv` | OrthoFinder | `extract-orthologs` 递归读取 |
| Pairwise ortholog table | 成对基因关系 | TSV | `extract-orthologs` | `conserve-pair` 使用；含 `OG_ID`、两物种基因和 `type` |
| Conserved-site directory | 保守位点集合 | `*_conserved_m6A.tsv` | 多次 `conserve-pair` | `summarize-conservation` 输入 |
| Region-bin table | metagene bins | 无表头 TSV | `metagene-bin` | 区域、bin 坐标、一个或多个样本值 |
| EJC result pair | junction 统计 | 两个 TSV-like `.txt` | `ejc-triplet` | internal 与 last junction 各一个文件 |
| WT and mutant sites | 两条件 m6A | BED6 | 同物种、同坐标版本 | `diff-m6a` 以 `(chrom,start,strand)` 精确匹配；第 5 列为 ratio |

### Outputs

| File / Directory | Format | Produced by step | Description |
|---|---|---|---|
| `stats.tsv` | key-value TSV | Step 1 | exon/A/m6A、区域数量和百分比 |
| `m6A_batch_summary.tsv` | TSV | Step 2 | 多样本全部统计指标 |
| `motif.tsv` | key-value TSV | Step 3 | motif 数量与百分比 |
| `annotated_sites.tsv` | TSV | Step 4 | 每个位点的区域、motif、基因和 ratio |
| `proteins.fa` | FASTA | Step 5 | 翻译后的蛋白序列 |
| `<A>_vs_<B>.tsv` | TSV | Step 6 | 物种对同源/旁系同源基因 |
| `summary_statistics.tsv` | TSV | Step 6 | 同源关系提取汇总 |
| `*_conserved_m6A.tsv` | TSV | Step 7 | 成对保守 m6A 位点及比对信息 |
| conservation summary directory | 多个 TSV | Step 8 | pair、region、OG 等跨物种汇总 |
| `<prefix>.pdf/.svg` | 图形 | Step 9 | 跨物种 chord 图 |
| `metagene_bins.tsv` | 无表头 TSV | Step 10 | 8 类区域的标准化 bins |
| metagene plot directory | PDF/PNG/SVG | Step 11 | mRNA 与 ncRNA metagene 曲线 |
| `*_internal_junctions.txt` | TSV-like | Step 12 | internal junction 周围指标 |
| `*_last_junctions.txt` | TSV-like | Step 12 | last junction 周围指标 |
| EJC batch directory/summary | 目录 + TSV | Step 13 | 多物种 EJC 结果和状态 |
| EJC figures | 5 个 SVG | Step 14 | level、likelihood、combined 和比较图 |
| differential directory | TSV + TXT + figures | Step 15 | 差异位点、区域、基因、GO 输入和图形 |

### Directory structure

```text
plantm6a_project/
├── data/
│   ├── genome/                 # FASTA + GTF/GFF（只读）
│   ├── bed12/                  # transcript BED12（只读）
│   ├── m6a/                    # BED6 位点/ratio（只读）
│   └── orthofinder/            # Orthogroups/Orthologues
├── config/
│   └── species.yaml
├── results/
│   ├── stats/
│   ├── annotation/
│   ├── differential/
│   ├── conservation/
│   ├── metagene/
│   ├── ejc/
│   └── report/
├── logs/
└── envs/
```

## C. Step-by-step Pipeline

### Step 1. 运行单样本综合统计（`stats`）

- **Purpose:** 统计 exon 碱基/A/m6A 密度，并给出 5′ UTR、CDS、3′ UTR 的位点数与双分母百分比。
- **Tools / scripts:** PlantM6A 0.1.0；`plantm6a.analysis.statistics.analyze`。

```bash
plantm6a stats --genome genome.fa --gtf annotation.gtf \
  --bed sites.bed6 --output stats.tsv
```

- **Key parameters:**

  | Parameter | Value | Explanation |
  |---|---|---|
  | `--genome` | required | FASTA；用于 exon 碱基和 A 数量 |
  | `--gtf` | required | 名称为 `gtf`，实际按后缀支持 GTF/GFF |
  | `--bed` | required | m6A BED；exon overlap 使用 BED start，区域分类使用 midpoint |
  | `--output` | optional | 两列 `metric/value` TSV |

- **Input → Output:** `genome.fa + annotation.gtf + sites.bed6` → `stats.tsv`。
- **区域统计语义:** 每个位点按 BED 链匹配、区域优先级 `CDS > 5′ UTR > 3′ UTR > noncoding > intron > intergenic` 选择一个最佳转录本。`*_percentage_of_transcript_regions` 的分母是 `5utr+cds+3utr`；`*_percentage_of_all_sites` 的分母包含全部有效 BED 位点。
- **QC checks:** `5utr+cds+3utr=transcript_region_m6A_sites`；三者第一个百分比总和应为 100%；`exon_m6A_sites` 可高于三类区域总和，因为 noncoding exon 也属于 exon。

### Step 2. 批量汇总样本或物种（`batch`）

- **Purpose:** 对多个条目调用 Step 1 并生成统一矩阵。
- **Tools / scripts:** `plantm6a.analysis.batch.batch_analyze`。

```bash
plantm6a batch --config species.yaml --output m6A_batch_summary.tsv
```

- **Key parameters:**

  | Parameter | Value | Explanation |
  |---|---|---|
  | `--config` | required | 顶层为 `species`，每项含 `name/genome/annotation/bed` |
  | `--output` | optional | 不提供时在当前目录生成时间戳文件 |

- **Input → Output:** `species.yaml` → 每个样本一行的 TSV。
- **QC checks:** 检查日志中的 skipped 条目；相对路径按当前工作目录解释，而非 YAML 所在目录。

### Step 3. 统计中心 A motif（`motif`）

- **Purpose:** 描述 exon 内 m6A 附近的序列偏好。
- **Tools / scripts:** `pysam`；`plantm6a.analysis.motif.analyze_motifs`。

```bash
plantm6a motif --genome genome.fa --annotation annotation.gtf \
  --bed sites.bed6 --mode simple --output motif.tsv
```

- **Key parameters:**

  | Parameter | Default | Explanation |
  |---|---:|---|
  | `--mode` | `simple` | `simple`: RAC/GAT/Others；`complete`: 16 种 NAN 3-mer |
  | BED strand | column 6 | 优先决定转录本方向；缺失时使用注释链 |

- **Input → Output:** FASTA + GTF/GFF + BED → key-value motif TSV。
- **QC checks:** `in_exon + not_in_exon = total_sites`；simple 分类百分比应约为 100%；中心碱基不是 A 的上下文不能作为有效 motif。

### Step 4. 生成逐位点注释（`annotate-sites`）

- **Purpose:** 为每个 BED 位点添加区域、motif、基因、转录本、链、ratio 和状态。
- **Tools / scripts:** `plantm6a.analysis.site_annotation.annotate_m6a_sites`、`pysam`。

```bash
plantm6a annotate-sites --genome genome.fa --annotation annotation.gtf \
  --bed sites.bed6 --output annotated_sites.tsv \
  --fmt auto --overlap-policy best --motif-window 2
```

- **Key parameters:**

  | Parameter | Default | Explanation |
  |---|---:|---|
  | `--fmt` | `auto` | `gtf/gff` 或按后缀推断 |
  | `--overlap-policy` | `best` | `best` 每个位点一行；`all` 输出全部重叠转录本 |
  | `--motif-window` | `2` | 位点两侧各 2 bp，形成 5 bp context |

- **Input → Output:** FASTA + GTF/GFF + BED → 逐位点 TSV。
- **QC checks:** `best` 模式的输出行数应等于有效 BED 行数；检查 `annotation_status` 中 intergenic、intron、noncoding、motif_failed 的比例。

### Step 5. 翻译 CDS（`translate-cds`）

- **Purpose:** 为 OrthoFinder 或其他同源分析准备蛋白序列。
- **Tools / scripts:** 内置 codon table；`translate_cds`。

```bash
plantm6a translate-cds --input cds.fa --output proteins.fa
```

- **Key parameters:** 若 header 含 `CDS=start-end`，先按 1-based inclusive 范围切片；frame 固定为 0；遇首个 stop 截断；未知 codon 写为 `X`。
- **Input → Output:** CDS FASTA/FASTA.gz → 蛋白 FASTA。
- **QC checks:** 非空蛋白比例、内部 `X` 比例、长度是否约为 CDS/3。

### Step 6. 提取成对同源基因（`extract-orthologs`）

- **Purpose:** 将 OrthoFinder 结果转换为每个物种对可直接用于保守性分析的 TSV。
- **Tools / scripts:** `extract_pairwise_orthologs`；上游 OrthoFinder **[MISSING: version]**。

```bash
plantm6a extract-orthologs --orthogroups Orthogroups.tsv \
  --orthologues-dir Orthologues --output-dir ortholog_pairs
```

- **Key parameters:** 直接 ortholog 优先；一对多关系做笛卡尔展开；orthogroup 内跨物种组合标为 `inparalog_og`；按基因对去重。
- **Input → Output:** OrthoFinder 文件 → `<A>_vs_<B>.tsv` + `summary_statistics.tsv`。
- **QC checks:** 每个目标物种对应有文件；检查 ortholog 与 inparalog 数量及异常大 orthogroup。

### Step 7. 检测成对保守 m6A（`conserve-pair`）

- **Purpose:** 在同源转录本局部序列比对中识别位置对应的 m6A。
- **Tools / scripts:** parasail Smith–Waterman；`samtools faidx`；`analyze_species_pair`。

```bash
plantm6a conserve-pair --sp-a Ara --sp-b Rice \
  --genome-a ara.fa --genome-b rice.fa \
  --annot-a ara.gtf --annot-b rice.gtf \
  --m6a-a ara.bed6 --m6a-b rice.bed6 \
  --ortholog-file Ara_vs_Rice.tsv --output Ara_vs_Rice_conserved_m6A.tsv
```

- **Key parameters:**

  | Parameter | Default | Explanation |
  |---|---:|---|
  | `--fmt-a/--fmt-b` | `gtf` | 各物种注释格式 |
  | `--include-inparalogs` | false | 默认只用 `type=ortholog` |
  | alignment | match 2, mismatch -1, gap open -2, extend -1 | 局部核苷酸比对 |
  | column tolerance | 1 | 比对列距离 ≤1 判作候选保守 |

- **Input → Output:** 两物种 genome/annotation/BED + ortholog TSV → 保守位点 TSV。
- **QC checks:** FASTA 必须可被 `samtools faidx` 提取；检查无模型、无 m6A、保守位点数量及 source base 验证状态。

### Step 8. 汇总保守性（`summarize-conservation`）

- **Purpose:** 汇总多个物种对的保守位点、区域组合和多物种 OG。
- **Tools / scripts:** `summarize_conserved_m6a`。

```bash
plantm6a summarize-conservation --conserved-dir conserved_pairs \
  --output-dir conservation_summary
```

- **Input → Output:** `*_conserved_m6A.tsv` → `pair_summary.tsv`、`region_distribution.tsv`、`pair_region_breakdown.tsv`、`multi_species_conserved_OGs.tsv`。
- **QC checks:** **[REVIEW: 当前 summarizer 按旧列序号读取 alignment columns，而当前 conserve-pair writer 在这些位置写 base/motif/mapping_status；直接衔接可能在将碱基字符转为整数时失败。需改为按表头列名读取并补充端到端测试。]** 在修复前不要把 Step 8 的结果视为已验证。

### Step 9. 绘制保守性 chord 图（`plot-chord`）

- **Purpose:** 展示物种对之间保守 m6A 数量和参与度。
- **Tools / scripts:** matplotlib；`plot_chord`。

```bash
plantm6a plot-chord --input pair_region_breakdown.tsv \
  --output figures/conserved_m6A_chord --min-sites 100
```

- **Key parameters:** `--min-sites=100` 过滤低数量物种对；固定 12 物种顺序与颜色；chord 宽度使用 `log1p(count)` 分配。
- **Input → Output:** pair-region breakdown → PDF + SVG。
- **QC checks:** 图中物种对总数应与过滤后的 TSV 一致。**[MISSING: plot-chord 直接自动化测试]**。

### Step 10. 生成 metagene bins（`metagene-bin`）

- **Purpose:** 将位点投射到方向一致、长度标准化的转录本功能区域。
- **Tools / scripts:** bedtools/intersectBed、awk、`run_region2bin`。

```bash
plantm6a metagene-bin --input sites.bed6 --annotation transcripts.bed12 \
  --output metagene_bins.tsv --strand --loc --bin 100
```

- **Key parameters:**

  | Parameter | Default | Explanation |
  |---|---:|---|
  | `--strand` | false | 建议有可靠链信息时启用 |
  | `--len-scale` | false | 按平均区域长度缩放横轴 |
  | `--loc` | false | 使用位点数而非 BED column 5 值 |
  | `--pct` | false | 除以输入位点总行数 |
  | `--rpm` | false | 乘以 `1e6/peak_sum`；与 `--loc/--pct` 互斥 |
  | `--bin` | `100` | 每类区域 bins 数 |
  | `--bin-numbers` | unset | 输出指定 bin 详情；必须同时给 `--bin-output` |

- **Input → Output:** BED6 + BED12 → 8 类区域 × bin 数的无表头 TSV。
- **QC checks:** 100 bins 时应为 800 行；区域依次为 UTR5/CDS/UTR3、exonFirst/exonInternal/exonLast、mRNAIntron/ncRNAIntron。

### Step 11. 绘制 metagene（`metagene-plot`）

- **Purpose:** 将分箱数据绘制为 mRNA 和 ncRNA 密度曲线。
- **Tools / scripts:** scipy Gaussian KDE/Savitzky–Golay、matplotlib；`plot_metagene`。

```bash
plantm6a metagene-plot --input metagene_bins.tsv --output-dir metagene_plots \
  --labels sampleA --line-method smooth --smooth-window 31 --adjust 0.5
```

- **Key parameters:** `--line-method {smooth,raw}` 默认 smooth；`--smooth-window=31`；`--adjust=0.5` 控制 KDE bandwidth。
- **Input → Output:** region-bin TSV → PDF/PNG/SVG。
- **QC checks:** **[REVIEW: 不要将普通 `--pct` 输出直接用于当前绘图器。绘图器会将 bin 值 round 成整数再展开，通常小于 0.5 的比例会全部变成 0，出现 `Not enough data` 和平线。需要绘图时推荐 `metagene-bin --loc` 且不加 `--pct`。]** 当前绘图只使用前 600 行，不显示 intron 两段。

### Step 12. 分析单物种 EJC triplets（`ejc-triplet`）

- **Purpose:** 比较 internal junction 和最后一个 junction 附近的 m6A 堆积。
- **Tools / scripts:** `ExonJunctionTripletAnalyzer`。

```bash
plantm6a ejc-triplet --annotation transcripts.bed12 --m6a sites.bed6 \
  --output ejc/sample --window 10 --upstream 500 --downstream 500
```

- **Key parameters:** `--window=10` bp；`--upstream/--downstream=500`。
- **Input → Output:** BED12 + BED6 → internal/last junction 两个结果文件。
- **QC checks:** 输出包含 `m6a_level/coverage/m6a_density/m6a_likelihood`；负链方向应反转；bin 使用 floor。
- **接口说明:** `smooth_zero` 已从 CLI 和 API 中移除；平滑只属于 Step 14 绘图。
- **限制:** **[REVIEW: 当前 upstream/downstream 参数被保存但没有实际用于限制计算范围，因此改变它们目前不会改变核心结果。]**

### Step 13. 批量运行 EJC（`ejc-batch`）

- **Purpose:** 对多个物种批量执行 Step 12 并记录成功/缺失状态。
- **Tools / scripts:** `run_ejc_batch`。

```bash
plantm6a ejc-batch --bed12-dir bed12 --bed6-dir m6a \
  --output-dir ejc_batch --map-file species_map.tsv \
  --window 50 --summary ejc_summary.tsv
```

- **Key parameters:** `--map-file` 三列 `species/bed12/bed6`；不提供时使用内置 12 物种映射；`--species` 可选子集；`--strict` 遇缺失文件即失败，否则记录并跳过。
- **Input → Output:** BED12/BED6 目录 → 每物种两个 junction 文件 + 可选 summary。
- **QC checks:** 检查 `status`、junction 数和 single-exon skip 数。

### Step 14. 绘制 EJC 图（`ejc-plot`）

- **Purpose:** 可视化 internal/last junction 的 level、likelihood、置信区间与比较曲线。
- **Tools / scripts:** matplotlib、scipy；`plot_ejc_triplet`。

```bash
plantm6a ejc-plot --internal sample_internal_junctions.txt \
  --last sample_last_junctions.txt --species-name Tomato \
  --output-dir ejc_plots --x-limit 1000 \
  --line-method smooth --smooth-window 21
```

- **Key parameters:** `--x-limit=1000`；`--line-method {smooth,raw}=smooth`；`--smooth-window=21`。
- **Input → Output:** 两个 junction 文件 → 5 个 SVG。
- **QC checks:** raw 与 smooth 曲线方向应一致；过大的 window 会被缩到合法奇数；likelihood/CI 被限制到 `[0,1]`。

### Step 15. 分析差异 m6A（`diff-m6a`）

- **Purpose:** 比较同物种两条件中共享、gain/loss、hyper/hypo 位点及基因层变化。
- **Tools / scripts:** pandas、matplotlib/seaborn；`run_differential_m6a`。

```bash
plantm6a diff-m6a --wt wt.bed6 --mut mutant.bed6 \
  --annotation annotation.gtf --output results/wt_vs_mut \
  --wt-name WT --mut-name Mutant \
  --ratio-threshold 0.1 --fc-threshold 1.5
```

- **Key parameters:**

  | Parameter | Default | Explanation |
  |---|---:|---|
  | exact key | chrom/start/strand | 共享位点的精确匹配键 |
  | `--ratio-threshold` | `0.1` | hyper/hypo 需同时满足绝对差值 |
  | `--fc-threshold` | `1.5` | ratio fold-change 阈值 |
  | pseudocount | `0.01` | log2FC 计算 |
  | `--no-plots` | false | 跳过图形生成 |

- **Input → Output:** WT BED6 + mutant BED6 + annotation → 位点、区域、基因、summary、GO gene lists、figures。
- **QC checks:** 输入必须来自同一基因组版本；确认 BED 第 5 列确实是 ratio；检查 shared/gained/lost 总数与输入集合关系；无生物学重复时结果是描述性阈值分类，不是显著性检验。

## D. Reproducibility Notes

### Software versions

```text
OS: Linux 5.14.0-503.14.1.el9_5.x86_64
Python: 3.13.13
PlantM6A: 0.1.0
numpy: 2.5.0
pandas: 3.0.3
PyYAML: 6.0.3
pysam: 0.24.0
parasail: 1.3.4
matplotlib: 3.11.0
scipy: 1.18.0
seaborn: 0.13.2
scikit-learn: 1.9.0
pytest: 9.1.1
bedtools: 2.31.1
samtools: 1.21
OrthoFinder: [MISSING: version]
```

### Reference / annotation versions

- 番茄已验证参考：SL3.0，`GCA_000188115.3`。
- 番茄注释：`SL3.0.release57.gtf`。
- 番茄 BED12：`SL3.0.release57.bed12`。
- 用户授权默认目录：
  - FASTA/GTF/GFF：`/share/home/danghua_auto/pre_analysis/genome/genome`
  - BED12：`/share/home/danghua_auto/pre_analysis/genome/bed12_file`
- 其他物种必须记录 genome build、annotation release 及 BED chromosome naming。

### Random seeds

- 当前 15 个 CLI 主流程不依赖随机抽样，未暴露 seed 参数。
- motif 模块包含聚类/降维内部 API，但 CLI `motif` 不调用这些路径。若以后暴露 PCA/t-SNE/K-means 等功能，需添加 **[MISSING: random seed for clustering/t-SNE]**。

### Critical assumptions

- BED、FASTA、GTF/GFF/BED12 使用完全一致的染色体命名和坐标版本。
- BED 坐标为 0-based half-open；GTF/GFF 为 1-based inclusive。
- BED 第 5 列在 motif-independent metagene 默认模式和 `diff-m6a` 中应为数值 score/ratio。
- BED 第 6 列的 `+/-` 表示转录本方向；缺失时部分模块会依赖注释链或 fallback。
- GTF/GFF 中 exon 和 CDS 足以构建目标转录本；保守性分析的 ortholog gene ID 能映射到 transcript models。
- `diff-m6a` 是阈值分类，不建模生物学重复或测序方差。

## E. Common Pitfalls & Validation

### Possible errors and detection

- **参考版本或染色体名称不一致。** 检测：大量 intergenic、0 exon overlap、FASTA fetch 失败或 BED12 intersect 为空。
- **把 `metagene-bin --loc --pct` 输出直接绘图。** 检测：`Not enough data for label`，曲线贴近 0；原因是比例值被 round 为 0。绘图用 `--loc` 且不加 `--pct`。
- **将 `annotate-sites --overlap-policy all` 的行数当作独立位点数。** 检测：输出行数大于 BED 行数。统计百分比应使用 `stats` 的 best assignment。
- **`summarize-conservation` 与当前 `conserve-pair` 列布局不兼容。** 检测：`ValueError: invalid literal for int()`，通常尝试将 `A/C/G/T` 解析为 alignment column。应先修复为表头驱动解析。
- **EJC 中误用已删除的 `--smooth-zero`。** 检测：CLI 报 `unrecognized arguments`。当前平滑参数仅在 `ejc-plot`。
- **误以为 EJC `--upstream/--downstream` 已限制计算窗口。** 检测：更改参数后输出完全相同；当前实现尚未应用该范围。
- **`diff-m6a` 两文件使用不同过滤阈值或不同坐标版本。** 检测：异常高的 `wt_only/mut_only`，shared 极低。
- **批量 YAML 使用相对路径但从其他目录执行。** 检测：文件被报告缺失；路径当前相对于 shell 工作目录。
- **缺少外部工具。** 检测：metagene 报 `intersectBed` 不存在；保守性提取报 `samtools` 不存在。

### Sanity-check plots or statistics

- `stats`: 三类区域的 transcript-region 百分比和为 100%；全部位点百分比和等于 `transcript_region_site_percentage`。
- `motif`: RAC/GAT/Others 百分比和约为 100%；正负链数量与有效 motif 总数一致。
- `annotate-sites`: 按 region/status 计数，并核对 best 模式行数。
- `metagene`: raw 与 smooth 同时检查；确认 3′ UTR 峰不是过度平滑产生；检查每区域 100 bins 均有数值。
- `EJC`: 检查 junction 0 左右 coverage 对称性、level/likelihood 尺度和 internal/last 数量。
- `diff-m6a`: 画 WT-mutant shared scatter、log2FC 分布和区域组成；检查阈值附近分类稳定性。
- `conservation`: 抽查转录本方向、比对列、source base 和 motif；端到端验证 summarize 后再解释跨物种图。
- 自动化测试基线：`python -m pytest -q`，当前期望 `45 passed`。

## F. Reusable Template

### F1. Conceptual Template (Prose)

首先用 genome、annotation 和 BED 对单个样本进行基础数量、区域和 motif 描述，并通过逐位点表检查注释质量。多个样本可批量汇总，同物种两条件可按一致坐标和 ratio 阈值进行差异分类。转录本级位置模式通过 BED12 标准化分箱或 EJC 邻域统计完成。跨物种分析先准备蛋白/同源关系，再将各物种 m6A 映射到转录本并通过局部序列比对识别保守位点。所有绘图均应以经过计数和坐标一致性验证的表格为输入。

### F2. Executable Skeleton

```bash
#!/usr/bin/env bash
set -euo pipefail

PLANTM6A=${PLANTM6A:-plantm6a}
GENOME=${GENOME:?}
ANNOTATION=${ANNOTATION:?}
BED12=${BED12:?}
BED=${BED:?}
OUT=${OUT:-results}
LABEL=${LABEL:-sample}

mkdir -p "$OUT"/{stats,annotation,metagene,ejc}

$PLANTM6A stats \
  --genome "$GENOME" --gtf "$ANNOTATION" --bed "$BED" \
  --output "$OUT/stats/${LABEL}.tsv"

$PLANTM6A motif \
  --genome "$GENOME" --annotation "$ANNOTATION" --bed "$BED" \
  --mode simple --output "$OUT/stats/${LABEL}.motif.tsv"

$PLANTM6A annotate-sites \
  --genome "$GENOME" --annotation "$ANNOTATION" --bed "$BED" \
  --output "$OUT/annotation/${LABEL}.sites.tsv" --overlap-policy best

$PLANTM6A metagene-bin \
  --input "$BED" --annotation "$BED12" \
  --output "$OUT/metagene/${LABEL}.bins.tsv" --strand --loc --bin 100

$PLANTM6A metagene-plot \
  --input "$OUT/metagene/${LABEL}.bins.tsv" \
  --output-dir "$OUT/metagene/plots" --labels "$LABEL" \
  --line-method smooth --smooth-window 31

$PLANTM6A ejc-triplet \
  --annotation "$BED12" --m6a "$BED" --output "$OUT/ejc/$LABEL"

$PLANTM6A ejc-plot \
  --internal "$OUT/ejc/${LABEL}_internal_junctions.txt" \
  --last "$OUT/ejc/${LABEL}_last_junctions.txt" \
  --species-name "$LABEL" --output-dir "$OUT/ejc/plots"
```

### F3. Editable Parameter Table

| Parameter | Default in this analysis | What to change it for | Notes |
|---|---|---|---|
| Genome/annotation | tomato SL3.0/release57 | 每个物种或版本 | FASTA/GTF/BED12 必须同版本 |
| BED ratio threshold | 上游已过滤 | 不同实验灵敏度 | PlantM6A 多数命令不重新过滤 BED |
| `motif --mode` | `simple` | 需要完整 3-mer 谱时用 `complete` | complete 共 16 类 NAN |
| overlap policy | `best` | 研究 isoform 多重重叠时用 `all` | `all` 不适合直接做独立位点百分比 |
| motif window | 2 bp/side | 更长 sequence context | motif 仍以中心 3-mer 分类 |
| metagene bins | 100 | 更平滑或更细分辨率 | 当前 plot 假设每区 100 bins，改变后需复核 |
| metagene aggregation | `--loc` | 需按 ratio 加权时去掉 `--loc` | 绘图不要配合普通 `--pct` |
| metagene smoothing | smooth, window 31 | raw 检查或信号较窄 | window 必须能转换为合法奇数 |
| EJC window | single 10; batch 50 bp | 按期望局部尺度 | 影响 bin 宽度 |
| EJC plot smoothing | smooth, window 21 | raw 检查 | `smooth_zero` 已删除 |
| EJC x-limit | 1000 bp | 更局部/更宽视野 | 只影响绘图筛选 |
| diff ratio threshold | 0.1 | 按 assay 技术噪声 | 与 fold-change 同时满足 |
| diff fold change | 1.5 | 更严格或更宽松分类 | 无显著性 p 值 |
| conservation inparalogs | false | 包含基因家族扩张 | 可能显著增加候选配对 |
| chord min sites | 100 | 样本量较小的物种对 | 只影响显示，不改变保守性计算 |
| Threads/memory | **[MISSING: configurable resource flags]** | 大基因组/大 BED | 当前 CLI 基本为单进程 |

## G. Lab Notebook Summary

- PlantM6A 当前提供 15 个 CLI 子命令，覆盖统计、motif、位点注释、差异、保守性、metagene 和 EJC。
- `stats` 已整合 5′ UTR/CDS/3′ UTR 数量及两个百分比分母，并沿用到 `batch`。
- 区域百分比使用每个位点一个 best transcript assignment，避免重叠转录本重复计数。
- 番茄 SL3.0 验证得到 5′ UTR 2,266、CDS 27,591、3′ UTR 62,081 个位点。
- metagene 绘图已确认应使用 `--loc` 而不加 `--pct`；否则比例值被取整后可形成假平线。
- EJC 的 `smooth_zero` 已有意移除；`metagene-plot` 和 `ejc-plot` 使用 `line_method/smooth_window`。
- 完整 PlantM6A 自动化测试当前为 45/45 通过。
- 当前最重要的未解决兼容问题是 `conserve-pair` 输出列与 `summarize-conservation` 的旧索引解析不一致。
- EJC `upstream/downstream` 当前尚未真正限制计算范围，需要后续实现或从接口中澄清。
- 本文档对应代码路径 `/share/home/danghua_auto/pre_analysis/m6a_toolkit/plantm6a`，版本 0.1.0。
