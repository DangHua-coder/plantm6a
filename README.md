# PlantM6A

**PlantM6A** is a Python toolkit for N⁶-methyladenosine (m6A) RNA modification analysis in plant and comparative multi-species studies. It covers the complete analysis workflow from raw m6A site files to statistics, motif characterization, metagene profiling, exon-junction enrichment, differential analysis, and cross-species conservation.

> Development status: alpha. Core APIs are stable for production use; interface details may still change before the 1.0 release.

---

## Table of Contents

1. [Background and Principles](#background-and-principles)
2. [Module Overview](#module-overview)
3. [Installation](#installation)
4. [Quick Start](#quick-start)
5. [Input File Formats](#input-file-formats)
6. [Command Reference](#command-reference)
   - [stats](#stats--single-sample-statistics)
   - [batch](#batch--multi-species-batch-statistics)
   - [motif](#motif--sequence-motif-analysis)
   - [annotate-sites](#annotate-sites--per-site-annotation)
   - [metagene-bin / metagene-plot](#metagene-bin--metagene-plot--metagene-profile)
   - [ejc-triplet / ejc-batch / ejc-plot](#ejc-triplet--ejc-batch--ejc-plot--exon-junction-complex-enrichment)
   - [diff-m6a](#diff-m6a--differential-m6a-analysis)
   - [translate-cds / extract-orthologs](#translate-cds--extract-orthologs--orthology-preparation)
   - [conserve-pair / summarize-conservation](#conserve-pair--summarize-conservation--conserved-m6a-sites)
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

### How m6A sites are detected (MeRIP-seq / m6A-seq)

PlantM6A works with m6A site files produced by antibody-based methods (MeRIP-seq, m6A-RIP-seq) or base-resolution methods (miCLIP, m6A-REF-seq, DART-seq). These methods enrich m6A-containing RNA fragments and call peaks relative to input controls. The resulting BED files typically encode:

- genomic coordinates of each m6A site (0-based start, 1-based end in BED convention)
- strand information
- a methylation ratio (IP signal / (IP + input) or similar) in column 5

PlantM6A expects these files in **BED6** format: `chrom start end name ratio strand`.

---

## Module Overview

```
PlantM6A Analysis Modules
├── stats           → Exon A content, m6A/A rate, 5'UTR/CDS/3'UTR distribution
├── batch           → Run stats across a YAML species/sample manifest
├── motif           → Trinucleotide context (RAC/GAT/Others or all 16 3-mers)
├── annotate-sites  → Per-site table: region, motif, gene, strand, ratio
├── metagene-bin    → Map sites to 5'UTR/CDS/3'UTR bins (BED12-based)
├── metagene-plot   → Draw smoothed metagene profile SVG/PDF
├── ejc-triplet     → m6A enrichment around exon-junction-exon triplets
├── ejc-batch       → Batch EJC triplet analysis across species
├── ejc-plot        → Visualize EJC triplet results
├── diff-m6a        → Differential m6A: gained/lost/hyper/hypo sites, GO lists
├── translate-cds   → Translate CDS FASTA → protein FASTA (for OrthoFinder)
├── extract-orthologs → Parse OrthoFinder output → pairwise ortholog TSVs
├── conserve-pair   → Conserved m6A sites for one species pair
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
# 1. Per-sample statistics (exon A content, m6A rate, regional distribution)
plantm6a stats \
  --genome genome.fa \
  --gtf annotation.gtf \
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
  --input sites.bed6 \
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
  --m6a sites.bed6 \
  --output results/ejc_prefix \
  --window 50
plantm6a ejc-plot \
  --internal results/ejc_prefix_internal_junctions.txt \
  --last results/ejc_prefix_last_junctions.txt \
  --species-name Arabidopsis \
  --output-dir results/ejc_figures

# 5. Differential m6A between WT and mutant
plantm6a diff-m6a \
  --wt wt_sites.bed6 \
  --mut mut_sites.bed6 \
  --annotation annotation.gtf \
  --output results/wt_vs_mut \
  --wt-name WT --mut-name muttl3
```

---

## Input File Formats

| Format | Description |
|--------|-------------|
| **BED6** | m6A sites: `chrom start end name ratio strand`. Column 5 (ratio) = methylation ratio (0–1). Strand in column 6. |
| **GTF / GFF3** | Gene annotation. Both formats accepted; auto-detected by extension. Gzip-compressed (`.gz`) files are supported. |
| **FASTA** | Genome sequence. Index with `samtools faidx genome.fa` for motif commands. |
| **BED12** | Transcript-level annotation for metagene and EJC analysis. Convert from GTF with `bedtools genePred` or `gtfToGenePred` + `genePredToBed`. |
| **YAML config** | Batch species manifest. See `examples/species_config.example.yaml`. |
| **Orthology manifest** | Multi-species workflow manifest. See `examples/orthology_manifest.example.yaml`. |

### BED6 example

```
Chr1    1000    1001    site_1  0.72    +
Chr1    4523    4524    site_2  0.45    -
Chr2    8810    8811    site_3  0.91    +
```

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

### `stats` — Single-sample statistics

**Principle.** Counts adenosine bases across all merged, non-overlapping exon regions of the genome, then counts how many m6A BED sites fall within those exons. The ratio (exon m6A sites / exon A count) gives the **m6A/A rate** — a normalized abundance measure that removes differences in exon A content between species and genome sizes. The module also calls `annotate-sites` internally to partition m6A sites into 5′ UTR, CDS, and 3′ UTR regions.

```bash
plantm6a stats \
  --genome genome.fa \
  --gtf annotation.gtf \
  --bed sites.bed6 \
  --output stats.tsv
```

| Argument | Required | Description |
|----------|----------|-------------|
| `--genome` | ✓ | Genome FASTA |
| `--gtf` | ✓ | Annotation GTF or GFF3 |
| `--bed` | ✓ | m6A sites BED6 |
| `--output` | — | Key-value TSV output (printed to stdout if omitted) |

**Key output metrics:**

| Metric | Meaning |
|--------|---------|
| `exon_bases` | Total merged exon length (bp) |
| `exon_A_count` | Adenosine count in merged exons |
| `A_percentage` | A% in exons |
| `total_m6A_sites` | All BED sites |
| `exon_m6A_sites` | Sites overlapping exons |
| `m6A_per_1000A` | Normalized m6A abundance (primary rate) |
| `5utr_m6A_sites` | Sites in 5′ UTR |
| `cds_m6A_sites` | Sites in CDS |
| `3utr_m6A_sites` | Sites in 3′ UTR |
| `3utr_percentage_of_transcript_regions` | 3′ UTR share of transcript-region sites |

---

### `batch` — Multi-species batch statistics

Runs `stats` for every entry in a YAML config and writes one merged summary TSV. Useful for comparing m6A abundance and regional distribution across species in a single table.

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
  --output motifs.tsv
```

Requires: `pysam`, indexed FASTA (`samtools faidx genome.fa`).

---

### `annotate-sites` — Per-site annotation

Produces one row per m6A BED site with region label, motif, gene assignment, strand, and ratio. The gene assignment resolves transcript overlaps using a scoring scheme that prefers coding over non-coding annotations.

```bash
plantm6a annotate-sites \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output sites_annotated.tsv \
  --overlap-policy best
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--fmt` | auto | Annotation format: `auto`, `gtf`, `gff` |
| `--overlap-policy` | best | `best` = one transcript per site; `all` = all overlapping transcripts |
| `--motif-window` | 2 | Bases each side of site for sequence context (2 → 5 bp context) |

**Output columns:** `site_index`, `chrom`, `start`, `end`, `position`, `bed_name`, `ratio`, `bed_strand`, `assigned_strand`, `motif`, `motif_type`, `sequence_context`, `region`, `gene_id`, `gene_name`, `transcript_id`, `transcript_position`, `overlap_count`, `annotation_status`

Region labels: `5utr`, `cds`, `3utr`, `intron`, `noncoding`, `intergenic`

---

### `metagene-bin` / `metagene-plot` — Metagene profile

**Principle.** The metagene plot shows the distribution of m6A sites across the normalized mRNA body. Each transcript is divided into three regions (5′ UTR, CDS, 3′ UTR), each subdivided into equal bins. Sites are assigned to bins via `bedtools intersect` and aggregated. The resulting profile reveals characteristic enrichment patterns, most notably the **stop-codon peak** near the CDS/3′ UTR boundary that is a hallmark of m6A in both plants and animals.

`metagene-bin` uses a BED12 annotation and BED6 m6A file and writes a region-bin table. `metagene-plot` reads that table and renders an SVG/PDF profile.

```bash
# Step 1: bin sites
plantm6a metagene-bin \
  --input sites.bed6 \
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

**Principle.** The Exon Junction Complex (EJC) is deposited ~20–24 nt upstream of exon-exon junctions during splicing. EJC components influence mRNA export, translation, and nonsense-mediated decay. This module tests whether m6A is enriched in the vicinity of exon-exon junctions, specifically examining **exon-junction-exon triplets**:

- **Internal junctions**: junctions between non-terminal exons
- **Last junctions**: the junction between the penultimate and final exon

For each junction, the analysis computes the m6A likelihood (m6A site count normalized by A content) at each position within a window, and compares level (raw m6A count) and likelihood profiles at ±window distance from the junction. The expected result for EJC-associated m6A is an elevated m6A signal in the region 20–50 nt upstream of junctions.

```bash
# Single species
plantm6a ejc-triplet \
  --annotation transcripts.bed12 \
  --m6a sites.bed6 \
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

**Built-in species map** (used by `ejc-batch` without `--map-file`): human, arabidopsis, rice, maize, soybean, tomato, tobacco, potato, cucumber, marchantia, chlamydomonas, fly.

Custom map file format (`--map-file`):
```
species_name    annotation.bed12    sites.bed6
arabidopsis     TAIR10.bed12        Col_m6a.bed6
rice            IRGSP.bed12         Nip_m6a.bed6
```

**EJC output files** (per species):
- `*_internal_junctions.txt` — per-position m6A level/likelihood for internal junctions
- `*_last_junctions.txt` — same for last junctions

**EJC plot outputs** (SVG per species):
- `junction_m6a_level.svg` — raw m6A count profile
- `junction_m6a_likelihood.svg` — A-normalized m6A likelihood
- `junction_combined.svg` — combined view
- `level_comparison.svg` — internal vs last junction level comparison
- `likelihood_comparison.svg` — internal vs last junction likelihood comparison

---

### `diff-m6a` — Differential m6A analysis

**Principle.** Identifies m6A sites that change between two conditions (e.g., wild-type vs. writer-complex mutant). Sites are matched by exact genomic position (`chrom`, BED `start`, strand). Each matched position is classified as:

| Status | Definition |
|--------|-----------|
| `shared` | Site present in both conditions |
| `hyper` | Shared; ratio increases by ≥ `fc_threshold`-fold AND ratio difference ≥ `ratio_threshold` |
| `hypo` | Shared; ratio decreases by ≥ `fc_threshold`-fold AND ratio difference ≥ `ratio_threshold` |
| `mut_only` | Site present only in mutant/treatment |
| `wt_only` | Site present only in WT/control |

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
  --fc-threshold 1.5
```

| Argument | Default | Description |
|----------|---------|-------------|
| `--ratio-threshold` | 0.1 | Minimum ratio difference for hyper/hypo classification |
| `--fc-threshold` | 1.5 | Minimum fold-change for hyper/hypo classification |
| `--no-plots` | off | Skip figure generation |

**Output files** (all under `--output` directory):

| File | Contents |
|------|---------|
| `diff_m6a_all.tsv` | All positions: chrom, start, strand, wt_ratio, mut_ratio, status, region, gene_id |
| `diff_m6a_by_region.tsv` | Site counts grouped by region × status |
| `diff_m6a_by_gene.tsv` | Per-gene site-status breakdown |
| `diff_m6a_summary.tsv` | Overall counts per status |
| `go_input/gained_genes.txt` | Gene IDs with `mut_only` sites |
| `go_input/lost_genes.txt` | Gene IDs with `wt_only` sites |
| `go_input/hyper_genes.txt` | Gene IDs with hyper sites |
| `go_input/hypo_genes.txt` | Gene IDs with hypo sites |
| `figures/` | Distribution plots, scatter plots, regional bar charts |

Requires: `matplotlib`, `scipy`, `seaborn`, `intervaltree`.

---

### `translate-cds` / `extract-orthologs` — Orthology preparation

**Principle.** Cross-species conservation analysis requires a 1-to-1 or 1-to-many ortholog map. OrthoFinder infers orthogroups from protein sequences by all-vs-all BLAST/DIAMOND comparison followed by graph clustering. PlantM6A provides two helper commands:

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

### `conserve-pair` / `summarize-conservation` — Conserved m6A sites

**Principle.** An m6A site is "conserved" between species A and B when:
1. Both species have an m6A site
2. The sites reside in orthologous genes (from OrthoFinder)
3. The positions correspond — assessed by pairwise sequence alignment of the two transcript sequences using Smith-Waterman (parasail) or Needleman-Wunsch (Biopython)

The alignment maps the genomic coordinate of each m6A site in species A to the equivalent transcript position in species B, then checks whether species B carries a site within a tolerance window (`TOLERANCE = 1` nt by default). This positional conservation criterion is stricter than simply requiring orthologous genes to have m6A.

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

The integrated workflow automates all steps from raw genome/annotation files to pairwise ortholog tables (and optionally to conserved m6A sites) in one command.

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

conservation_pairs:            # optional; pairs to analyze for conserved m6A
  - [arabidopsis, rice]
  - [arabidopsis, maize]
```

Requires: `gffread`, `orthofinder` on PATH.

---

### `plot-chord` — Chord diagram

Plots a Circos-style chord diagram showing the number of conserved m6A sites between species pairs, colored by transcript region (5′ UTR, CDS, 3′ UTR).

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
    print(row["region"], row["motif"], row["ratio"])

# Differential m6A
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
| `stats` | `*.tsv` | Key-value table of all statistics metrics |
| `batch` | `*.tsv` | One row per species, all metrics as columns |
| `motif` | `*.tsv` | Motif counts and percentages |
| `annotate-sites` | `*.tsv` | Per-site annotation table (19 columns) |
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
│   │   ├── statistics.py     Exon A content and m6A/A rate
│   │   ├── batch.py          Batch statistics
│   │   ├── motif.py          Trinucleotide motif analysis
│   │   ├── site_annotation.py Per-site region/gene annotation
│   │   ├── metagene.py       Metagene binning and plotting
│   │   ├── ejc.py            Exon-junction triplet analysis
│   │   ├── differential.py   Differential m6A analysis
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

If you use PlantM6A in a publication, please cite the associated paper or repository release. Citation information will be added here before the first stable release.

---

## License

MIT License. See [`LICENSE`](LICENSE) for details.
