# PlantM6A Standalone Scripts

Each script is fully self-contained: all required logic is copied inline from the plantm6a package.
No `pip install plantm6a` needed. Run with `python pm6a_xxx.py --help`.

---

## Scripts

| Script | Description | Key dependencies |
|--------|-------------|-----------------|
| `pm6a_convert.py` | Convert tool outputs (CAMseq, MACS2, exomePeak2, m6Anet, pileup) to standard BED6 | stdlib only |
| `pm6a_stats.py` | Per-sample statistics: exon A content, modification/A rate, regional distribution | stdlib only |
| `pm6a_motif.py` | Sequence motif analysis around modification sites (RAC/GAT/Others or all 16 3-mers) | pysam, numpy |
| `pm6a_annotate.py` | Per-site annotation with region, motif, gene, biotype, strand, score | pysam |
| `pm6a_metagene.py` | Metagene profile binning (`bin`) and plotting (`plot`) | numpy, pandas, matplotlib, scipy; bedtools |
| `pm6a_ejc.py` | Exon-junction-exon triplet enrichment (`triplet`, `batch`, `plot`) | numpy, pandas, matplotlib, scipy |
| `pm6a_diff.py` | Differential modification analysis between two conditions | numpy, pandas, matplotlib, seaborn; intervaltree (optional) |
| `pm6a_batch.py` | Batch multi-species/sample statistics from a YAML config | pyyaml, pandas |
| `pm6a_conserve.py` | Cross-species conserved site analysis (`pair`, `summarize`) | parasail or biopython; samtools |

---

## Dependency summary

```
Script             Python packages                     External tools
─────────────────  ──────────────────────────────────  ────────────────────
pm6a_convert       (none)                              (none)
pm6a_stats         (none)                              (none)
pm6a_motif         pysam numpy                         (none, pysam reads FASTA directly)
pm6a_annotate      pysam                               (none)
pm6a_metagene      numpy pandas matplotlib scipy       bedtools (intersectBed on PATH)
pm6a_ejc           numpy pandas matplotlib scipy       (none)
pm6a_diff          numpy pandas matplotlib seaborn     (none)
                   intervaltree (optional)
pm6a_batch         pyyaml pandas                       (none)
pm6a_conserve      parasail or biopython               samtools (faidx on PATH)
```

Install all Python dependencies at once:
```bash
pip install pysam numpy pandas matplotlib scipy seaborn pyyaml intervaltree parasail
```

---

## Usage examples

### Convert tool output to BED6
```bash
# CAMseq (trichromat filter_sites output)
python pm6a_convert.py \
  --format camseq \
  --input report_sites/filtered/genome.tsv.gz \
  --output sites.bed6 \
  --min-coverage 10 --min-ratio 0.05 --max-pval 0.05

# MACS2 narrowPeak
python pm6a_convert.py \
  --format macs2-narrowpeak \
  --input peaks.narrowPeak \
  --output peaks.bed6

# Generic pileup (GLORI, MAZTER-seq, custom)
python pm6a_convert.py \
  --format pileup \
  --input pileup.tsv \
  --output sites.bed6 \
  --min-coverage 20 --min-ratio 0.05 --has-header
```

### Statistics
```bash
python pm6a_stats.py \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output stats.tsv \
  --mod-type m6A
```

### Motif analysis
```bash
python pm6a_motif.py \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --mode simple \
  --output motifs.tsv
```

### Per-site annotation
```bash
python pm6a_annotate.py \
  --genome genome.fa \
  --annotation annotation.gtf \
  --bed sites.bed6 \
  --output sites_annotated.tsv
```

### Metagene profile
```bash
# Step 1: bin sites
python pm6a_metagene.py bin \
  --bed sites.bed6 \
  --annotation transcripts.bed12 \
  --output metagene_bins.tsv \
  --strand --loc --bin 100

# Step 2: plot
python pm6a_metagene.py plot \
  --input metagene_bins.tsv \
  --output-dir figures/ \
  --labels "Sample1"
```

### EJC triplet enrichment
```bash
# Single species
python pm6a_ejc.py triplet \
  --annotation transcripts.bed12 \
  --bed sites.bed6 \
  --output results/ejc_prefix \
  --window 50

# Plot
python pm6a_ejc.py plot \
  --internal results/ejc_prefix_internal_junctions.txt \
  --last results/ejc_prefix_last_junctions.txt \
  --species-name Arabidopsis \
  --output-dir figures/ejc
```

### Differential modification
```bash
python pm6a_diff.py \
  --wt wt_sites.bed6 \
  --mut mut_sites.bed6 \
  --annotation annotation.gtf \
  --output results/wt_vs_mut \
  --wt-name WT \
  --mut-name muttl3 \
  --fc-threshold 1.5

# Peak BED is auto-detected; ratio-threshold is ignored for peak input
```

### Batch statistics
```bash
python pm6a_batch.py \
  --config species_config.yaml \
  --output batch_summary.tsv
```

YAML format:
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

### Conservation analysis
```bash
# One species pair
python pm6a_conserve.py pair \
  --sp-a arabidopsis --sp-b rice \
  --genome-a arabidopsis.fa --genome-b rice.fa \
  --annot-a arabidopsis.gtf --annot-b rice.gtf \
  --m6a-a arabidopsis_m6a.bed --m6a-b rice_m6a.bed \
  --ortholog-file arabidopsis_vs_rice_orthologs.tsv \
  --output arabidopsis_vs_rice_conserved_m6A.tsv

# Summarize multiple pairs
python pm6a_conserve.py summarize \
  --conserved-dir conserved/ \
  --output-dir summary/
```

---

## Input BED6 format

```
chrom  start(0-based)  end  name  score  strand
Chr1   1000            1001 site1 0.72   +
Chr1   4523            4524 site2 0.45   -
```

For peak data (interval width > 1 bp), pm6a_diff.py automatically switches to overlap-based matching.

---

## Output columns (pm6a_annotate.py)

`site_index`, `chrom`, `start`, `end`, `position`, `bed_name`, `ratio`,
`bed_strand`, `assigned_strand`, `motif`, `motif_type`, `sequence_context`,
`region`, `gene_biotype`, `gene_id`, `gene_name`, `transcript_id`,
`transcript_position`, `overlap_count`, `annotation_status`

Region labels: `cds`, `5utr`, `3utr`, `lncrna_exon`, `noncoding`, `intron`, `intergenic`
