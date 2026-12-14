# PlantM6A

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25176183.svg)](https://doi.org/10.5281/zenodo.25176183)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Version](https://img.shields.io/badge/version-1.0.0-blue.svg)](CHANGELOG.md)

**PlantM6A** is a Python toolkit for RNA modification analysis in plant and comparative multi-species studies. It covers the complete analysis workflow from raw modification site files to statistics, motif characterization, metagene profiling, exon-junction enrichment, differential analysis, and cross-species conservation. Although originally developed for m6A, all analysis modules accept any RNA base modification that can be represented as a BED file.

> Version 1.0.0 — stable release. Cite with DOI: [10.5281/zenodo.25176183](https://doi.org/10.5281/zenodo.25176183)

---

## Table of Contents

1. [Background and Principles](#background-and-principles)
2. [Module Overview](#module-overview)
3. [Installation](#installation)
4. [Quick Start](#quick-start)
5. [Input File Formats](#input-file-formats)
6. [Command Reference](#command-reference)
   - [convert](#convert--format-conversion)
   - [stats](#stats--single-sample-statistics)
   - [batch](#batch--multi-species-batch-statistics)
   - [motif](#motif--sequence-motif-analysis)
   - [annotate-sites](#annotate-sites--per-site-annotation)
   - [metagene-bin / metagene-plot](#metagene-bin--metagene-plot--metagene-profile)
   - [ejc-triplet / ejc-batch / ejc-plot](#ejc-triplet--ejc-batch--ejc-plot--exon-junction-complex-enrichment)
   - [diff-m6a](#diff-m6a--differential-modification-analysis)
   - [translate-cds / extract-orthologs](#translate-cds--extract-orthologs--orthology-preparation)
   - [conserve-pair / summarize-conservation](#conserve-pair--summarize-conservation--conserved-modification-sites)
   - [orthology run/prepare/validate/plot-tree](#orthology-subcommands--integrated-orthology-workflow)
   - [plot-chord](#plot-chord--chord-diagram)
7. [Python API](#python-api)
8. [Output Files Reference](#output-files-reference)
9. [Repository Layout](#repository-layout)
10. [External Dependencies](#external-dependencies)
11. [Citation](#citation)
12. [License](#license)

---

## Background and Principles

### What is m6A?

N⁶-methyladenosine (m6A) is the most abundant internal modification in eukaryotic mRNA. A methyl group is added to the N6 position of adenosine by a writer complex (METTL3/METTL14 in mammals; MTA/MTB in plants), removed by erasers (FTO, ALKBH5; AtALKBH9/10 in plants), and recognized by reader proteins that influence splicing, translation efficiency, mRNA stability, and stress responses.

In plants, m6A is essential for development: loss-of-function writer mutants show severe growth defects in Arabidopsis, rice, tomato, and other species. m6A sites cluster around stop codons and long 3′ UTRs, and show a consensus **RRACH** motif (R = A/G, H = A/C/U), though plant m6A is enriched for **AAAC** and **GAAC** contexts.

### Supported modification types

PlantM6A is not limited to m6A. Any RNA base modification detectable by sequencing can be analyzed, including m5C, pseudouridine (Ψ), ac4C, and others. Use `--mod-type <label>` on any command to record the modification type in output headers and summaries. The analysis logic is modification-agnostic; the only requirement is a BED file of modification sites.

### Supported RNA classes

By default, PlantM6A annotates sites against protein-coding mRNA features (5′ UTR, CDS, 3′ UTR). It also supports:

- **lncRNA**: transcripts annotated as `lncRNA`, `lnc_RNA`, or non-protein-coding biotypes are labelled `lncrna_exon` in annotation output and tracked separately in region statistics.
- **Other ncRNAs**: `tRNA`, `rRNA`, `snoRNA`, `miRNA` feature types in GFF3 are parsed and their sites labelled `noncoding`.
- **Introns and intergenic regions**: sites that do not overlap any annotated exon are labelled `intron` or `intergenic`.

### How modification sites are detected

PlantM6A accepts site files from any upstream workflow. Use `plantm6a convert` to normalize tool-specific output formats into a standard BED6 file before passing them to analysis commands.

---

## Module Overview

```
PlantM6A Analysis Modules
├── convert         → Normalize tool outputs (CAMseq, MACS2, exomePeak2, m6Anet, pileup) → BED6
├── stats           → Exon A content, modification/A rate, 5'UTR/CDS/3'UTR/lncRNA distribution
├── batch           → Run stats across a YAML species/sample manifest
├── motif           → Trinucleotide context (RAC/GAT/Others or all 16 3-mers)
├── annotate-sites  → Per-site table: region, motif, gene, biotype, strand, score
├── metagene-bin    → Map sites to 5'UTR/CDS/3'UTR bins (BED12-based)
├── metagene-plot   → Draw smoothed metagene profile SVG/PDF
├── ejc-triplet     → Modification enrichment around exon-junction-exon triplets
├── ejc-batch       → Batch EJC triplet analysis across species
├── ejc-plot        → Visualize EJC triplet results
├── diff-m6a        → Differential modification: gained/lost/hyper/hypo sites, GO lists
├── translate-cds   → Translate CDS FASTA → protein FASTA (for OrthoFinder)
├── extract-orthologs → Parse OrthoFinder output → pairwise ortholog TSVs
├── conserve-pair   → Conserved sites for one species pair
├── summarize-conservation → Aggregate conserved-site results
├── orthology       → Integrated proteome preparation + OrthoFinder + conservation
└── plot-chord      → Circos-style chord diagram of conservation summary
```

---

## Installation

### Requirements

- Python ≥ 3.8
- Core dependencies (auto-installed): `numpy`, `pandas`, `pyyaml`, `matplotlib`, `scipy`, `seaborn`, `pysam`, `intervaltree`
- For conservation analysis: `parasail` (optional; Biopython can be used as fallback)
- For metagene/EJC analysis: `bedtools` on `PATH`
- For the integrated orthology workflow: `gffread` and `OrthoFinder` on `PATH`

### Install from source (recommended)

```bash
git clone https://github.com/DangHua-coder/plantm6a.git
cd plantm6a

# Standard install (includes stats, batch, motif, diff-m6a, metagene, EJC, visualization)
pip install -e .

# Add conservation analysis support (requires parasail for fast sequence alignment)
pip install -e ".[conservation]"

# Full install (all features including scikit-learn for motif clustering)
pip install -e ".[full]"
```

### Install optional extras

```bash
pip install -e ".[conservation]"   # parasail for conserve-pair
pip install -e ".[dev]"            # pytest + coverage for development
```

**Note:** Starting from version 0.1.0, most analysis modules are included in the base install. Only conservation (parasail) and advanced motif clustering (scikit-learn) remain optional.

### Verify installation

```bash
plantm6a --help
python -c "import plantm6a; from plantm6a.analysis import analyze; print('OK')"
```

---

## Quick Start

```bash
# 0. Convert tool output to standard BED6 (skip if you already have BED6)
plantm6a convert \
  --format camseq \
  --input report_sites/filtered/genome.tsv.gz \
  --output sites.bed6 \
  --min-coverage 10 --min-ratio 0.05 --max-pval 0.05

# 1. Per-sample statistics (exon A content, modification rate, regional distribution)
plantm6a stats \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output stats.tsv

# 2. Annotate every site with region/motif/gene
plantm6a annotate-sites \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output sites_annotated.tsv

# 3. Metagene profile (requires BED12 and bedtools)
plantm6a metagene-bin \
  --bed sites.bed6 \
  --annotation transcripts.bed12 \
  --output metagene_bins.tsv \
  --strand --loc --bin 100
plantm6a metagene-plot \
  --input metagene_bins.tsv \
  --output-dir metagene_figures \
  --labels "Sample1"

# 4. EJC triplet enrichment
plantm6a ejc-triplet \
  --annotation transcripts.bed12 \
  --bed sites.bed6 \
  --output results/ejc_prefix \
  --window 50
plantm6a ejc-plot \
  --internal results/ejc_prefix_internal_junctions.txt \
  --last results/ejc_prefix_last_junctions.txt \
  --species-name Arabidopsis \
  --output-dir results/ejc_figures

# 5. Differential modification between WT and mutant
plantm6a diff-m6a \
  --wt wt_sites.bed6 \
  --mut mut_sites.bed6 \
  --annotation annotation.gtf \
  --output results/wt_vs_mut \
  --wt-name WT --mut-name muttl3
```

---

## Input File Formats

### Standard BED6 (accepted by all analysis commands)

```
chrom  start(0-based)  end  name  score  strand
Chr1   1000            1001 site1 0.72   +
Chr1   4523            4524 site2 0.45   -
```

Column 5 (`score`) meaning depends on the upstream method:
- Single-base methods (miCLIP, CAMseq, GLORI, Nanopore): modification ratio (0–1)
- Peak-based methods (MeRIP-seq / MACS2): signal intensity (fold enrichment or −log₁₀p)

PlantM6A auto-detects the input type: if more than half of the BED intervals are wider than 1 bp, the file is treated as peak data and peak centres are used as representative positions. See [diff-m6a](#diff-m6a--differential-modification-analysis) for how peak vs. single-base mode affects differential analysis.

### Other accepted formats

| Format | Description |
|--------|-------------|
| **GTF / GFF3** | Gene annotation. Both formats accepted; auto-detected by extension. Gzip-compressed (`.gz`) files are supported. |
| **FASTA** | Genome sequence. Index with `samtools faidx genome.fa` before running `motif` or `annotate-sites`. |
| **BED12** | Transcript-level annotation for metagene and EJC analysis. Convert from GTF with `gtfToGenePred` + `genePredToBed` or `bedtools`. |
| **YAML config** | Batch species manifest. See `examples/species_config.example.yaml`. |
| **Orthology manifest** | Multi-species workflow manifest. See `examples/orthology_manifest.example.yaml`. |

### Batch YAML example

```yaml
species:
  - name: arabidopsis
    genome: /data/TAIR10.fa
    annotation: /data/TAIR10.gtf
    bed: /data/Col_m6a.bed6
  - name: rice
    genome: /data/IRGSP-1.0.fa
    annotation: /data/IRGSP-1.0.gtf
    bed: /data/Nip_m6a.bed6
```

---

## Command Reference

### `convert` — Format conversion

Converts the native output of common RNA modification tools into a standard BED6 file. All downstream PlantM6A commands accept the resulting BED6 without further conversion.

#### Supported source formats

| `--format` value | Source tool | Input file |
|-----------------|-------------|-----------|
| `camseq` | m6A-CAMseq / trichromat `filter_sites` | `report_sites/filtered/*.tsv(.gz)` |
| `macs2-narrowpeak` | MACS2 narrowPeak | `*.narrowPeak(.gz)` |
| `macs2-broadpeak` | MACS2 broadPeak | `*.broadPeak(.gz)` |
| `exomepeak2` | exomePeak2 | result TSV (with header) |
| `m6anet` | m6Anet | genomic BED or native transcript-space TSV |
| `pileup` | GLORI, MAZTER-seq, custom pileup | tab-separated pileup TSV |

#### CAMseq

The m6A-CAMseq pipeline (based on [trichromat](https://github.com/y9c/trichromat)) produces `report_sites/filtered/{reftype}.tsv.gz` files. Columns: `chrom pos motif Depth_<sample> Uncon_<sample> Ratio_<sample> Bg_<sample> pval_<sample>` (one set per sample). Position is 1-based; `convert` outputs 0-based BED.

```bash
plantm6a convert \
  --format camseq \
  --input report_sites/filtered/genome.tsv.gz \
  --output sites.bed6 \
  --min-coverage 10 \
  --min-ratio 0.05 \
  --max-pval 0.05 \
  --sample sample1          # omit to aggregate all samples
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--min-coverage` | 10 | Minimum read depth (Depth column) |
| `--min-ratio` | 0.05 | Minimum modification ratio |
| `--max-pval` | 0.05 | Maximum binomial p-value |
| `--sample` | — | Use one specific sample; default takes the per-row max across all samples |

Score column in output BED = mean modification ratio across selected samples.

#### MACS2 narrowPeak

```bash
plantm6a convert \
  --format macs2-narrowpeak \
  --input peaks.narrowPeak \
  --output peaks.bed6
```

When the summit offset column (col 10) is present and valid, the summit position is used as the representative point, producing a 1 bp BED interval. Otherwise, the full peak interval is kept. Score = `signalValue` (fold enrichment) by default; use `--use-int-score` for the MACS2 integer score (0–1000).

#### MACS2 broadPeak

```bash
plantm6a convert \
  --format macs2-broadpeak \
  --input peaks.broadPeak \
  --output peaks.bed6
```

Broad peaks have no summit column; the full interval is kept. Score = `signalValue`.

#### exomePeak2

```bash
plantm6a convert \
  --format exomepeak2 \
  --input exomepeak2_results.tsv \
  --output peaks.bed6 \
  --min-padj 0.05 \
  --score-col log2FC
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--min-padj` | 0.05 | Adjusted p-value cutoff |
| `--score-col` | `log2FC` | Column to use as BED score: `log2FC`, `score`, or `pvalue` |

Coordinates are converted from 1-based (exomePeak2) to 0-based BED.

#### m6Anet

```bash
plantm6a convert \
  --format m6anet \
  --input m6anet_site_proba.tsv \
  --output sites.bed6 \
  --min-prob 0.5
```

Accepts both genomic BED output and the native transcript-space TSV (`transcript_id / transcript_position / n_reads / probability_modified`). For the native format, `transcript_id` is used as the chromosome name and `transcript_position` as the coordinate; use the genomic BED output for genome-level analysis.

#### Generic pileup (GLORI, MAZTER-seq, custom)

```bash
plantm6a convert \
  --format pileup \
  --input glori_output.tsv \
  --output sites.bed6 \
  --min-coverage 20 \
  --min-ratio 0.1 \
  --has-header \
  --pos-base 1
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--min-coverage` | 10 | Minimum coverage |
| `--min-ratio` | 0.05 | Minimum modification ratio |
| `--has-header` | off | Input has a header row |
| `--pos-base` | 1 | Coordinate base of the position column (0 or 1) |

Default column layout: `chrom(0) pos(1) strand(2) coverage(3) mod_count(4)`. Ratio = mod_count / coverage unless a ratio column is present at index 5.

#### Common arguments (all formats)

| Argument | Default | Description |
|----------|---------|-------------|
| `--mod-type` | `m6A` | Modification type label written to the output file header |

---

### `stats` — Single-sample statistics

**Principle.** Counts adenosine bases across all merged, non-overlapping exon regions of the genome, then counts how many BED sites fall within those exons. The ratio (exon sites / exon A count) gives the **modification/A rate** — a normalized abundance measure that removes differences in exon A content between species and genome sizes. The module also partitions sites into 5′ UTR, CDS, 3′ UTR, and lncRNA exon regions.

```bash
plantm6a stats \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output stats.tsv \
  --mod-type m6A
```

| Argument | Required | Description |
|----------|----------|-------------|
| `--genome` | ✓ | Genome FASTA |
| `--annotation` / `--gtf` | ✓ | Annotation GTF or GFF3 |
| `--bed` | ✓ | Modification sites BED6 |
| `--output` | — | Key-value TSV output (printed to stdout if omitted) |
| `--mod-type` | — | Modification type label (default: `m6A`) |

**Key output metrics:**

| Metric | Meaning |
|--------|---------|
| `exon_bases` | Total merged exon length (bp) |
| `exon_A_count` | Adenosine count in merged exons |
| `A_percentage` | A% in exons |
| `total_m6A_sites` | All BED sites |
| `exon_m6A_sites` | Sites overlapping exons |
| `m6A_per_1000A` | Normalized modification abundance |
| `5utr_m6A_sites` | Sites in 5′ UTR |
| `cds_m6A_sites` | Sites in CDS |
| `3utr_m6A_sites` | Sites in 3′ UTR |
| `lncrna_exon_sites` | Sites in lncRNA exons |
| `lncrna_exon_percentage` | lncRNA exon share of all sites |
| `transcript_region_site_percentage` | mRNA-region sites as % of all sites |

---

### `batch` — Multi-species batch statistics

Runs `stats` for every entry in a YAML config and writes one merged summary TSV. Useful for comparing modification abundance and regional distribution across species in a single table.

```bash
plantm6a batch \
  --config examples/species_config.example.yaml \
  --output batch_summary.tsv
```

---

### `motif` — Sequence motif analysis

**Principle.** m6A occurs preferentially within **RRACH** consensus motifs (R = A/G, H = A/C/U). PlantM6A extracts the trinucleotide context (±1 base around the modified A) for every BED site using `pysam`-based FASTA access, then classifies each into:

- **RAC** (R[A]C) — the core RRACH subset
- **GAT** (G[A]T) — an additional common plant motif
- **Others** — all remaining trinucleotides

`--mode complete` reports all 16 centered-A 3-mers (XAY where X, Y ∈ {A,C,G,T}).

```bash
plantm6a motif \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --mode simple \
  --output motifs.tsv \
  --mod-type m6A
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--mode` | `simple` | `simple` = RAC/GAT/Others; `complete` = all 16 3-mers |
| `--mod-type` | `m6A` | Modification type label |

Requires: `pysam`, indexed FASTA (`samtools faidx genome.fa`).

---

### `annotate-sites` — Per-site annotation

Produces one row per BED site with region label, motif, gene assignment, gene biotype, strand, and score. The gene assignment resolves transcript overlaps using a scoring scheme that prefers coding over non-coding annotations.

```bash
plantm6a annotate-sites \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output sites_annotated.tsv \
  --overlap-policy best \
  --mod-type m6A
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--fmt` | auto | Annotation format: `auto`, `gtf`, `gff` |
| `--overlap-policy` | best | `best` = one transcript per site; `all` = all overlapping transcripts |
| `--motif-window` | 2 | Bases each side of site for sequence context (2 → 5 bp context) |
| `--mod-type` | `m6A` | Modification type label |

**Output columns:** `site_index`, `chrom`, `start`, `end`, `position`, `bed_name`, `ratio`, `bed_strand`, `assigned_strand`, `motif`, `motif_type`, `sequence_context`, `region`, `gene_biotype`, `gene_id`, `gene_name`, `transcript_id`, `transcript_position`, `overlap_count`, `annotation_status`

**Region labels:**

| Label | Meaning |
|-------|---------|
| `5utr` | 5′ UTR of a protein-coding transcript |
| `cds` | Coding sequence |
| `3utr` | 3′ UTR |
| `lncrna_exon` | Exon of a lncRNA / non-coding transcript with a known biotype |
| `noncoding` | Exon of a transcript with no CDS and no recognized biotype |
| `intron` | Within a transcript but not in any exon |
| `intergenic` | Outside all annotated transcripts |

Region priority (when a site overlaps multiple transcripts): `cds` > `5utr` > `3utr` > `lncrna_exon` > `noncoding` > `intron` > `intergenic`.

---

### `metagene-bin` / `metagene-plot` — Metagene profile

**Principle.** The metagene plot shows the distribution of modification sites across the normalized mRNA body. Each transcript is divided into three regions (5′ UTR, CDS, 3′ UTR), each subdivided into equal bins. Sites are assigned to bins via `bedtools intersect` and aggregated. The resulting profile reveals characteristic enrichment patterns, most notably the **stop-codon peak** near the CDS/3′ UTR boundary that is a hallmark of m6A in both plants and animals.

`metagene-bin` uses a BED12 annotation and BED6 site file and writes a region-bin table. `metagene-plot` reads that table and renders an SVG/PDF profile.

```bash
# Step 1: bin sites
plantm6a metagene-bin \
  --bed sites.bed6 \
  --annotation transcripts.bed12 \
  --output metagene_bins.tsv \
  --strand \
  --loc \
  --bin 100

# Step 2: plot profile
plantm6a metagene-plot \
  --input metagene_bins.tsv \
  --output-dir figures/ \
  --labels "Arabidopsis WT"
```

| `metagene-bin` argument | Default | Description |
|------------------------|---------|-------------|
| `--bed` / `--input` | — | Modification sites BED6 |
| `--annotation` | — | BED12 transcript annotation |
| `--strand` | off | Strand-specific bedtools intersection |
| `--loc` | off | Count site locations (recommended); mutually exclusive with `--rpm` |
| `--pct` | off | Normalize bins as percentage of all sites |
| `--rpm` | off | Reads-per-million normalization |
| `--bin` | 100 | Bins per region (5′ UTR, CDS, 3′ UTR each get this many bins) |
| `--len-scale` | off | Scale region widths by average region length |

| `metagene-plot` argument | Default | Description |
|--------------------------|---------|-------------|
| `--labels` | — | Comma-separated sample labels (one per data column) |
| `--adjust` | 0.5 | KDE bandwidth adjustment |
| `--line-method` | smooth | `smooth` = Savitzky-Golay smoothed; `raw` = unsmoothed |
| `--smooth-window` | 31 | Smoothing window size (must be odd) |

Requires: `bedtools` on PATH, `matplotlib`, `scipy`.

---

### `ejc-triplet` / `ejc-batch` / `ejc-plot` — Exon-Junction Complex enrichment

**Principle.** The Exon Junction Complex (EJC) is deposited ~20–24 nt upstream of exon-exon junctions during splicing. EJC components influence mRNA export, translation, and nonsense-mediated decay. This module tests whether modification sites are enriched in the vicinity of exon-exon junctions, specifically examining **exon-junction-exon triplets**:

- **Internal junctions**: junctions between non-terminal exons
- **Last junctions**: the junction between the penultimate and final exon

For each junction, the analysis computes the modification likelihood (site count normalized by A content) at each position within a window, and compares level (raw count) and likelihood profiles at ±window distance from the junction.

```bash
# Single species
plantm6a ejc-triplet \
  --annotation transcripts.bed12 \
  --bed sites.bed6 \
  --output results/arabidopsis_ejc \
  --window 50 \
  --upstream 500 \
  --downstream 500

# Multiple species (default species map built-in for 12 species)
plantm6a ejc-batch \
  --bed12-dir /data/bed12_files \
  --bed6-dir /data/m6a_files \
  --output-dir results/ejc_batch \
  --window 50 \
  --summary results/ejc_summary.tsv

# Visualize
plantm6a ejc-plot \
  --internal results/arabidopsis_ejc_internal_junctions.txt \
  --last results/arabidopsis_ejc_last_junctions.txt \
  --species-name Arabidopsis \
  --output-dir figures/ejc \
  --x-limit 1000
```

**Note:** `--bed` and `--m6a` / `-m` are accepted as aliases for the modification site file.

**Built-in species map** (used by `ejc-batch` without `--map-file`): human, arabidopsis, rice, maize, soybean, tomato, tobacco, potato, cucumber, marchantia, chlamydomonas, fly.

Custom map file format (`--map-file`):
```
species_name    annotation.bed12    sites.bed6
arabidopsis     TAIR10.bed12        Col_m6a.bed6
rice            IRGSP.bed12         Nip_m6a.bed6
```

**EJC output files** (per species):
- `*_internal_junctions.txt` — per-position level/likelihood for internal junctions
- `*_last_junctions.txt` — same for last junctions

**EJC plot outputs** (SVG per species):
- `junction_m6a_level.svg`, `junction_m6a_likelihood.svg`, `junction_combined.svg`
- `level_comparison.svg`, `likelihood_comparison.svg`

---

### `diff-m6a` — Differential modification analysis

**Principle.** Identifies modification sites that change between two conditions (e.g., wild-type vs. writer-complex mutant).

**Single-base mode** (default for single-base BED): sites are matched by exact genomic position (`chrom`, `start`, `strand`). Each matched position is classified using both a fold-change threshold and a ratio-difference threshold.

**Peak mode** (auto-detected when BED intervals are wider than 1 bp): peaks are matched by interval overlap rather than exact position. Only the fold-change threshold is applied to signal scores; the ratio threshold is ignored because peak scores are not modification ratios.

| Status | Definition |
|--------|-----------|
| `shared` | Site/peak present in both conditions, below both thresholds |
| `hyper_in_mut` | Signal significantly higher in mutant/treatment |
| `hypo_in_mut` | Signal significantly lower in mutant/treatment |
| `mut_only` | Site/peak present only in mutant/treatment |
| `wt_only` | Site/peak present only in WT/control |

Gene-level summarization aggregates site statuses per gene. GO input files list gene IDs for each category, ready for enrichment analysis.

```bash
plantm6a diff-m6a \
  --wt wt_sites.bed6 \
  --mut mut_sites.bed6 \
  --annotation annotation.gtf \
  --output results/wt_vs_mut \
  --wt-name WT \
  --mut-name muttl3 \
  --ratio-threshold 0.1 \
  --fc-threshold 1.5 \
  --mod-type m6A
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--ratio-threshold` | 0.1 | Minimum ratio difference for hyper/hypo (single-base mode only; ignored for peak input) |
| `--fc-threshold` | 1.5 | Minimum fold-change for hyper/hypo classification |
| `--no-plots` | off | Skip figure generation |
| `--mod-type` | `m6A` | Modification type label |

**Output files** (all under `--output` directory):

| File | Contents |
|------|---------|
| `diff_m6a_all.tsv` | All positions: chrom, pos, strand, wt_ratio, mut_ratio, diff, log2fc, status, region, gene_id |
| `diff_m6a_by_region.tsv` | Site counts grouped by region × status |
| `diff_m6a_by_gene.tsv` | Per-gene site-status breakdown |
| `diff_m6a_summary.tsv` | Overall counts per status |
| `go_input/gained_genes.txt` | Gene IDs with `mut_only` sites |
| `go_input/lost_genes.txt` | Gene IDs with `wt_only` sites |
| `go_input/hyper_genes.txt` | Gene IDs with `hyper_in_mut` sites |
| `go_input/hypo_genes.txt` | Gene IDs with `hypo_in_mut` sites |
| `figures/` | Distribution plots, scatter plots, regional bar charts |

Requires: `matplotlib`, `scipy`, `seaborn`, `intervaltree`.

---

### `translate-cds` / `extract-orthologs` — Orthology preparation

**Principle.** Cross-species conservation analysis requires a 1-to-1 or 1-to-many ortholog map. OrthoFinder infers orthogroups from protein sequences by all-vs-all DIAMOND/BLAST comparison followed by graph clustering. PlantM6A provides two helper commands:

- `translate-cds`: translates CDS FASTA records to protein FASTA for OrthoFinder input
- `extract-orthologs`: parses OrthoFinder's `Orthogroups.tsv` and `Orthologues/` directory into one pairwise TSV per species pair

```bash
# Translate CDS to protein
plantm6a translate-cds \
  --input species_A.cds.fa \
  --output species_A.protein.fa

# Extract pairwise ortholog tables (after running OrthoFinder externally)
plantm6a extract-orthologs \
  --orthogroups orthofinder_out/Results_*/Orthogroups/Orthogroups.tsv \
  --orthologues-dir orthofinder_out/Results_*/Orthologues \
  --output-dir pairwise_tables/
```

---

### `conserve-pair` / `summarize-conservation` — Conserved modification sites

**Principle.** A modification site is "conserved" between species A and B when:
1. Both species have a modification site
2. The sites reside in orthologous genes (from OrthoFinder)
3. The positions correspond — assessed by pairwise sequence alignment of the two transcript sequences using Smith-Waterman (parasail) or Needleman-Wunsch (Biopython)

The alignment maps the genomic coordinate of each site in species A to the equivalent transcript position in species B, then checks whether species B carries a site within a tolerance window (`TOLERANCE = 1` nt by default). This positional conservation criterion is stricter than simply requiring orthologous genes to both have modification.

```bash
# One species pair
plantm6a conserve-pair \
  --sp-a arabidopsis \
  --sp-b rice \
  --genome-a arabidopsis.fa --genome-b rice.fa \
  --annot-a arabidopsis.gtf --annot-b rice.gtf \
  --m6a-a arabidopsis_m6a.bed --m6a-b rice_m6a.bed \
  --ortholog-file pairwise_tables/arabidopsis_vs_rice.tsv \
  --output conserved/arabidopsis_vs_rice_conserved_m6A.tsv

# Aggregate all pairs
plantm6a summarize-conservation \
  --conserved-dir conserved/ \
  --output-dir summary/
```

**conserve-pair output columns:** `og_id`, `gene_a`, `gene_b`, `chrom_a`, `pos_a`, `strand_a`, `chrom_b`, `pos_b`, `strand_b`, `region_a`, `region_b`, `ratio_a`, `ratio_b`, `alignment_identity`, `conservation_type`

**summarize-conservation outputs:**

| File | Contents |
|------|---------|
| `pair_counts.tsv` | Total conserved sites per species pair |
| `pair_region_breakdown.tsv` | Conserved sites by species pair × region |
| `site_summary.tsv` | Per-site conservation flags across all pairs |

Requires: `parasail` (or Biopython), `samtools` for FASTA extraction.

---

### `orthology` subcommands — Integrated orthology workflow

The integrated workflow automates all steps from raw genome/annotation files to pairwise ortholog tables (and optionally to conserved sites) in one command.

**Workflow stages:**
1. **prepare** — Run `gffread` to extract CDS FASTA, translate to protein, pick the longest valid isoform per gene, write `preparation/` per species
2. **run** (OrthoFinder) — Execute OrthoFinder, validate outputs, extract pairwise tables
3. **conservation** (optional) — Run `conserve-pair` for all manifest-defined species pairs
4. **validate** — QC check on proteome content, sequence IDs, and OrthoFinder artifacts

```bash
# Full integrated run
plantm6a orthology run \
  --manifest examples/orthology_manifest.example.yaml \
  --output-dir results/orthology \
  --threads 16 \
  --analysis-threads 16

# Stepwise (resumable)
plantm6a orthology prepare \
  --manifest examples/orthology_manifest.example.yaml \
  --output-dir results/orthology
plantm6a orthology validate \
  --manifest examples/orthology_manifest.example.yaml \
  --output-dir results/orthology

# Plot species tree from OrthoFinder Newick
plantm6a orthology plot-tree \
  --input results/orthology/species_tree/species_tree.nwk \
  --output-dir results/orthology/species_tree
```

**Manifest YAML fields:**

```yaml
species:
  - name: arabidopsis          # unique label
    genome: /data/TAIR10.fa
    annotation: /data/TAIR10.gtf
    bed: /data/Col_m6a.bed6    # optional; needed for conservation
    canonical_species: arabidopsis   # samples sharing a species merge into one proteome
  - name: rice_rep1
    canonical_species: rice
    genome: /data/IRGSP.fa
    annotation: /data/IRGSP.gtf
    bed: /data/Nip_m6a.bed6

conservation_pairs:            # optional; pairs to analyze for conserved sites
  - [arabidopsis, rice]
  - [arabidopsis, maize]
```

Requires: `gffread`, `orthofinder` on PATH.

---

### `plot-chord` — Chord diagram

Plots a Circos-style chord diagram showing the number of conserved modification sites between species pairs, colored by transcript region (5′ UTR, CDS, 3′ UTR).

```bash
plantm6a plot-chord \
  --input summary/pair_region_breakdown.tsv \
  --output figures/conserved_chord \
  --min-sites 100
```

Requires: `matplotlib`, `scipy`.

---

## Python API

All commands are available as importable Python functions:

```python
# Statistics
from plantm6a.analysis import analyze

result = analyze(
    genome_file="genome.fa",
    annotation_file="annotation.gtf",
    bed_file="sites.bed6",
    verbose=False,
)
print(result["m6A_per_1000A"])
print(result["5utr_m6A_sites"], result["cds_m6A_sites"], result["3utr_m6A_sites"])
print(result["lncrna_exon_sites"])   # lncRNA exon sites

# Format conversion
from plantm6a.analysis.convert import convert_camseq, convert_macs2_narrowpeak

convert_camseq(
    input_path="report_sites/filtered/genome.tsv.gz",
    output_path="sites.bed6",
    min_depth=10,
    min_ratio=0.05,
    max_pval=0.05,
    mod_type="m6A",
)

convert_macs2_narrowpeak(
    input_path="peaks.narrowPeak",
    output_path="peaks.bed6",
    use_signal=True,       # score = signalValue (fold enrichment)
    mod_type="m6A",
)

# Motif analysis
from plantm6a.analysis import analyze_motifs

motifs = analyze_motifs(
    genome_path="genome.fa",
    annotation_path="annotation.gtf",
    bed_path="sites.bed6",
    mode="complete",   # or "simple"
    verbose=False,
)
print(motifs["GAT_count"], motifs["RAC_count"])

# Per-site annotation
from plantm6a.analysis import annotate_m6a_sites

rows = annotate_m6a_sites(
    genome_path="genome.fa",
    annotation_path="annotation.gtf",
    bed_path="sites.bed6",
    output_path="sites_annotated.tsv",
    verbose=False,
)
for row in rows[:5]:
    print(row["region"], row["gene_biotype"], row["motif"], row["ratio"])

# Differential modification
from plantm6a.analysis.differential import run_differential_m6a

run_differential_m6a(
    wt_bed="wt_sites.bed6",
    mut_bed="mut_sites.bed6",
    annotation="annotation.gtf",
    output_dir="results/wt_vs_mut",
    wt_name="WT",
    mut_name="mut",
    ratio_threshold=0.1,
    fold_change_threshold=1.5,
    make_plots=True,
)
# Works identically with peak BED files — mode is auto-detected

# EJC triplet analysis
from plantm6a.analysis.ejc import run_ejc_triplet, plot_ejc_triplet

run_ejc_triplet(
    annotation_bed12="transcripts.bed12",
    m6a_bed6="sites.bed6",
    output_prefix="results/ejc",
    window_size=50,
)
plot_ejc_triplet(
    internal_file="results/ejc_internal_junctions.txt",
    last_file="results/ejc_last_junctions.txt",
    species_name="Arabidopsis",
    output_dir="figures/",
)

# Conservation: one species pair
from plantm6a.analysis.conservation import analyze_species_pair

analyze_species_pair(
    spA="arabidopsis", spB="rice",
    genome_A="arabidopsis.fa", genome_B="rice.fa",
    annot_A="arabidopsis.gtf", annot_B="rice.gtf",
    m6a_A_file="arabidopsis_m6a.bed", m6a_B_file="rice_m6a.bed",
    ortholog_file="pairwise_tables/arabidopsis_vs_rice.tsv",
    output_file="conserved/arabidopsis_vs_rice_conserved_m6A.tsv",
)
```

---

## Output Files Reference

| Command | File | Description |
|---------|------|-------------|
| `convert` | `*.bed6` | Standard BED6 with header comment recording source format and mod type |
| `stats` | `*.tsv` | Key-value table of all statistics metrics |
| `batch` | `*.tsv` | One row per species, all metrics as columns |
| `motif` | `*.tsv` | Motif counts and percentages |
| `annotate-sites` | `*.tsv` | Per-site annotation table (20 columns including `gene_biotype`) |
| `metagene-bin` | `*_bins.tsv` | Region × bin matrix |
| `metagene-plot` | `*.svg`, `*.pdf` | Metagene profile figures |
| `ejc-triplet` | `*_internal_junctions.txt`, `*_last_junctions.txt` | Per-position level/likelihood table |
| `ejc-plot` | `*.svg` × 5 | Junction enrichment figures |
| `diff-m6a` | `diff_m6a_all.tsv`, `by_region.tsv`, `by_gene.tsv`, `summary.tsv`, `go_input/`, `figures/` | Full differential analysis outputs |
| `conserve-pair` | `*_conserved_m6A.tsv` | Per-conserved-site table with alignment info |
| `summarize-conservation` | `pair_counts.tsv`, `pair_region_breakdown.tsv`, `site_summary.tsv` | Aggregated conservation results |
| `orthology run` | `preparation/`, `orthofinder/`, `pairwise/`, `species_tree/`, `status.json`, `qc/` | Full orthology workflow outputs |

---

## Repository Layout

```
plantm6a/
├── plantm6a/                 Python package
│   ├── cli.py                Command-line entry points
│   ├── analysis/
│   │   ├── convert.py        Format conversion (CAMseq, MACS2, exomePeak2, m6Anet, pileup)
│   │   ├── statistics.py     Exon A content and modification/A rate
│   │   ├── batch.py          Batch statistics
│   │   ├── motif.py          Trinucleotide motif analysis
│   │   ├── site_annotation.py Per-site region/gene/biotype annotation
│   │   ├── metagene.py       Metagene binning and plotting
│   │   ├── ejc.py            Exon-junction triplet analysis
│   │   ├── differential.py   Differential modification analysis (single-base + peak)
│   │   ├── conservation/     Conserved site analysis modules
│   │   └── orthology/        OrthoFinder workflow automation
│   ├── utils/
│   │   └── sequence_utils.py Sequence handling helpers
│   └── visualization/        Visualization helpers
├── examples/                 Example configs
├── scripts/                  Auxiliary workflow scripts
│   ├── extract_longest_transcripts.py
│   └── run_orthofinder.sh
├── tests/                    Pytest test suite
├── pyproject.toml            Modern packaging config (PEP 517)
├── setup.py                  Fallback for older pip
├── requirements.txt          Full optional dependencies
└── LICENSE                   MIT
```

---

## External Dependencies

| Tool | Used by | Install |
|------|---------|---------|
| `samtools` | `motif`, `annotate-sites`, `conserve-pair` | `conda install -c bioconda samtools` |
| `bedtools` | `metagene-bin`, `ejc-triplet` | `conda install -c bioconda bedtools` |
| `gffread` | `orthology prepare` | `conda install -c bioconda gffread` |
| `OrthoFinder` | `orthology run` | `conda install -c bioconda orthofinder` |

---

## Validation

Run the test suite:

```bash
python -m pytest -q
```

Recommended smoke checks:

```bash
plantm6a --help
python -c "import plantm6a; from plantm6a.analysis import analyze; print('OK')"
```

---

## Citation

If you use PlantM6A in a publication, please cite:

> DangHua. (2026). PlantM6A: a toolkit for plant RNA modification analysis (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25176183

**BibTeX:**
```bibtex
@software{plantm6a_2026,
  author    = {DangHua},
  title     = {PlantM6A: a toolkit for plant RNA modification analysis},
  version   = {1.0.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25176183},
  url       = {https://doi.org/10.5281/zenodo.25176183}
}
```

---

## License

MIT License. See [`LICENSE`](LICENSE) for details.
