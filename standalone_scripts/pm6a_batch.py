#!/usr/bin/env python3
"""
pm6a_batch.py — Batch multi-species/sample RNA modification statistics

USAGE
    python pm6a_batch.py --config species_config.yaml --output batch_summary.tsv

INPUTS
    --config   YAML file listing species/samples with genome, annotation, bed paths

OUTPUTS
    TSV with one row per species/sample and all statistics metrics as columns

PYTHON DEPENDENCIES
    pyyaml>=5.4, pandas>=1.3

EXTERNAL TOOL DEPENDENCIES
    none

NOTES
    YAML format:
      species:
        - name: arabidopsis
          genome: /path/to/genome.fa
          annotation: /path/to/annotation.gtf
          bed: /path/to/sites.bed6
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import os
import sys
import gzip
from collections import defaultdict, Counter
from pathlib import Path
from datetime import datetime


def merge_overlapping_intervals(intervals):
    if not intervals:
        return []
    sorted_intervals = sorted(intervals, key=lambda x: x[0])
    merged = []
    current_start, current_end = sorted_intervals[0]
    for start, end in sorted_intervals[1:]:
        if start <= current_end:
            current_end = max(current_end, end)
        else:
            merged.append((current_start, current_end))
            current_start, current_end = start, end
    merged.append((current_start, current_end))
    return merged


def _parse_exons(annot_file):
    exons_by_chr = defaultdict(list)
    opener = gzip.open if str(annot_file).endswith('.gz') else open
    is_gff = str(annot_file).lower().endswith(('.gff', '.gff3', '.gff.gz', '.gff3.gz'))
    with opener(str(annot_file), 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            feat = fields[2]
            if is_gff:
                if feat not in ('exon', 'CDS', 'mRNA'):
                    continue
            else:
                if feat != 'exon':
                    continue
            exons_by_chr[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    for chrom in exons_by_chr:
        exons_by_chr[chrom] = merge_overlapping_intervals(exons_by_chr[chrom])
    return exons_by_chr


def _read_fasta(fasta_file):
    sequences = {}
    current_chr = None
    current_seq = []
    opener = gzip.open if str(fasta_file).endswith('.gz') else open
    with opener(str(fasta_file), 'rt') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if current_chr:
                    sequences[current_chr] = ''.join(current_seq)
                current_chr = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line.upper())
        if current_chr:
            sequences[current_chr] = ''.join(current_seq)
    return sequences


def _count_A_in_exons(genome_seq, exons_by_chr):
    total_A = total_bases = 0
    for chrom, exons in exons_by_chr.items():
        if chrom not in genome_seq:
            continue
        for start, end in exons:
            seq = genome_seq[chrom][start:min(end, len(genome_seq[chrom]))]
            total_A += seq.count('A')
            total_bases += len(seq)
    return total_A, total_bases


def _count_bed_in_exons(bed_file, exons_by_chr):
    total_sites = exon_sites = 0
    opener = gzip.open if str(bed_file).endswith('.gz') else open
    with opener(str(bed_file), 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            line = line.strip()
            if not line:
                continue
            total_sites += 1
            fields = line.split('\t')
            if len(fields) < 3:
                continue
            chrom = fields[0]
            pos = int(fields[1])
            if chrom in exons_by_chr:
                for start, end in exons_by_chr[chrom]:
                    if start <= pos < end:
                        exon_sites += 1
                        break
    return total_sites, exon_sites


class _TranscriptModel:
    __slots__ = ['tid', 'chrom', 'strand', 'exons', 'cds_intervals', 'gene_id', 'gene_name', 'gene_biotype']

    def __init__(self, tid, chrom, strand, gene_id=None, gene_name=None, gene_biotype=None):
        self.tid = tid; self.chrom = chrom; self.strand = strand
        self.exons = []; self.cds_intervals = []
        self.gene_id = gene_id or tid; self.gene_name = gene_name or self.gene_id
        self.gene_biotype = gene_biotype or ""

    def finalize(self):
        self.exons = sorted(set(self.exons), key=lambda x: x[0])
        self.cds_intervals = sorted(set(self.cds_intervals), key=lambda x: x[0])

    @property
    def tx_start(self): return self.exons[0][0] if self.exons else None

    @property
    def tx_end(self): return self.exons[-1][1] if self.exons else None


def _parse_attrs_gtf(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok: continue
        if ' ' in tok: k, v = tok.split(' ', 1); parsed[k] = v.strip().strip('"')
        elif '=' in tok: k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed


def _parse_attrs_gff(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok or '=' not in tok: continue
        k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed


def _parse_annotation_for_regions(annot_path):
    is_gff = annot_path.lower().endswith(('.gff', '.gff3'))
    models = {}; t2g = {}; t2biotype = {}
    with open(annot_path) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip(): continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9: continue
            feat = parts[2]
            if feat not in ('exon', 'CDS', 'mRNA', 'transcript', 'lnc_RNA', 'ncRNA'): continue
            chrom = parts[0]; start = int(parts[3]) - 1; end = int(parts[4]); strand = parts[6]
            attr = _parse_attrs_gff(parts[8]) if is_gff else _parse_attrs_gtf(parts[8])
            if is_gff:
                if feat in ('mRNA', 'transcript', 'lnc_RNA', 'ncRNA'):
                    tid = attr.get('ID') or attr.get('transcript_id')
                    gid = attr.get('Parent') or attr.get('gene_id') or tid
                    bt = attr.get('biotype') or attr.get('gene_biotype') or (feat if feat != 'mRNA' else '') or ''
                    if tid: t2g[tid] = gid; t2biotype[tid] = bt
                    continue
                parent = attr.get('Parent', '').split(',')[0]
                tid = attr.get('transcript_id') or parent or attr.get('ID')
                gid = attr.get('gene_id') or t2g.get(tid) or tid
                bt = attr.get('biotype') or t2biotype.get(tid) or ''
            else:
                tid = attr.get('transcript_id')
                gid = attr.get('gene_id') or tid
                bt = attr.get('gene_biotype') or attr.get('gene_type') or ''
            if feat not in ('exon', 'CDS') or not tid: continue
            if tid not in models:
                models[tid] = _TranscriptModel(tid, chrom, strand, gid, None, bt)
            if feat == 'exon': models[tid].exons.append((start, end))
            elif feat == 'CDS': models[tid].cds_intervals.append((start, end))
    for m in models.values(): m.finalize()
    return {tid: m for tid, m in models.items() if m.exons}


def _build_bidx(models, bin_size=100000):
    idx = defaultdict(lambda: defaultdict(list))
    for tid, m in models.items():
        if m.tx_start is None: continue
        for b in range(m.tx_start // bin_size, m.tx_end // bin_size + 1):
            idx[m.chrom][b].append((m.tx_start, m.tx_end, tid))
    return idx


def _classify_region(pos, model):
    if not any(s <= pos < e for s, e in model.exons): return 'intron'
    if not model.cds_intervals:
        bt = getattr(model, 'gene_biotype', '') or ''
        return 'lncrna_exon' if (bt and 'protein_coding' not in bt and 'mRNA' not in bt) else 'noncoding'
    cs = model.cds_intervals[0][0]; ce = model.cds_intervals[-1][1]
    if any(s <= pos < e for s, e in model.cds_intervals): return 'cds'
    if model.strand == '+': return '5utr' if pos < cs else '3utr'
    return '5utr' if pos >= ce else '3utr'


def _annotate_site_region(chrom, pos, models, bidx, bin_size=100000):
    priority = {'cds': 0, '5utr': 1, '3utr': 2, 'lncrna_exon': 3, 'noncoding': 4, 'intron': 5, 'intergenic': 6}
    best_region = 'intergenic'; best_pri = 6
    for s, e, tid in bidx.get(chrom, {}).get(pos // bin_size, []):
        if s <= pos < e:
            r = _classify_region(pos, models[tid])
            if priority.get(r, 99) < best_pri:
                best_pri = priority.get(r, 99); best_region = r
    return best_region


def _summarize_regions(annot_path, bed_path):
    models = _parse_annotation_for_regions(annot_path)
    bidx = _build_bidx(models)
    region_counts = Counter()
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#') or line.startswith('track') or not line.strip(): continue
            parts = line.split('\t')
            if len(parts) < 3: continue
            chrom = parts[0]; pos = (int(parts[1]) + int(parts[2])) // 2
            region_counts[_annotate_site_region(chrom, pos, models, bidx)] += 1
    total = sum(region_counts.values())
    tx = sum(region_counts[r] for r in ('5utr', 'cds', '3utr'))
    lnc = region_counts.get('lncrna_exon', 0)
    summary = {'transcript_region_m6A_sites': tx, 'transcript_region_site_percentage': tx / total * 100 if total else 0,
                'lncrna_exon_sites': lnc, 'lncrna_exon_percentage': lnc / total * 100 if total else 0}
    for r in ('5utr', 'cds', '3utr'):
        c = region_counts[r]
        summary[f'{r}_m6A_sites'] = c
        summary[f'{r}_percentage_of_transcript_regions'] = c / tx * 100 if tx else 0
        summary[f'{r}_percentage_of_all_sites'] = c / total * 100 if total else 0
    return summary


def _analyze_one(genome_file, annotation_file, bed_file, verbose=False):
    exons_by_chr = _parse_exons(annotation_file)
    genome_seq = _read_fasta(genome_file)
    total_A, total_bases = _count_A_in_exons(genome_seq, exons_by_chr)
    total_sites, exon_sites = _count_bed_in_exons(bed_file, exons_by_chr)
    region_summary = _summarize_regions(str(annotation_file), str(bed_file))
    return {
        'exon_bases': total_bases, 'exon_A_count': total_A,
        'A_percentage': total_A / total_bases * 100 if total_bases else 0,
        'total_m6A_sites': total_sites, 'exon_m6A_sites': exon_sites,
        'non_exon_sites': total_sites - exon_sites,
        'exon_site_percentage': exon_sites / total_sites * 100 if total_sites else 0,
        'modification_rate': exon_sites / total_A * 100 if total_A else 0,
        'm6A_per_1000A': exon_sites / total_A * 1000 if total_A else 0,
        'm6A_per_1MA': exon_sites / total_A * 1e6 if total_A else 0,
        **region_summary,
    }


def batch_analyze(config_file, output_file=None):
    import yaml
    import pandas as pd

    print("=" * 70)
    print("Batch RNA modification analysis")
    print(f"Config: {config_file}")

    with open(config_file, 'r') as f:
        config = yaml.safe_load(f)
    species_list = config['species']
    print(f"Species/samples: {len(species_list)}")

    all_results = []
    for i, species in enumerate(species_list, 1):
        name = species['name']
        genome = os.path.expanduser(species['genome'])
        annotation = os.path.expanduser(species['annotation'])
        bed = os.path.expanduser(species['bed'])

        print(f"\n[{i}/{len(species_list)}] {name}")
        missing = [(genome, 'genome'), (annotation, 'annotation'), (bed, 'bed')]
        missing_files = [(p, t) for p, t in missing if not os.path.exists(p)]
        if missing_files:
            print(f"  Warning: missing {', '.join(t for _, t in missing_files)}, skipping")
            continue

        try:
            results = _analyze_one(genome, annotation, bed)
            results.update({'species': name, 'genome_file': os.path.basename(genome),
                             'annotation_file': os.path.basename(annotation), 'bed_file': os.path.basename(bed)})
            all_results.append(results)
            print(f"  Done: m6A/A={results['m6A_per_1000A']:.2f}/1000A  "
                  f"5UTR/CDS/3UTR={results['5utr_m6A_sites']}/{results['cds_m6A_sites']}/{results['3utr_m6A_sites']}")
        except Exception as e:
            print(f"  Error: {e}")

    if not all_results:
        print("No species analyzed successfully.")
        return

    df = pd.DataFrame(all_results)
    column_order = ['species', 'exon_bases', 'exon_A_count', 'A_percentage',
                    'total_m6A_sites', 'exon_m6A_sites', 'non_exon_sites', 'exon_site_percentage',
                    'modification_rate', 'm6A_per_1000A', 'm6A_per_1MA',
                    '5utr_m6A_sites', 'cds_m6A_sites', '3utr_m6A_sites',
                    'transcript_region_m6A_sites', 'transcript_region_site_percentage',
                    'lncrna_exon_sites', 'lncrna_exon_percentage',
                    '5utr_percentage_of_transcript_regions', 'cds_percentage_of_transcript_regions',
                    '3utr_percentage_of_transcript_regions',
                    'genome_file', 'annotation_file', 'bed_file']
    df = df[[c for c in column_order if c in df.columns]]

    if output_file is None:
        output_file = f'm6A_batch_summary_{datetime.now().strftime("%Y%m%d_%H%M%S")}.tsv'

    df.to_csv(output_file, sep='\t', index=False, float_format='%.4f')
    print(f"\nSummary saved: {output_file}")
    print(f"\n{df[['species', 'exon_m6A_sites', 'm6A_per_1000A']].to_string(index=False)}")
    return df
# ── END COPIED CODE ──────────────────────────────────────────


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Batch multi-species modification statistics")
    p.add_argument("--config", required=True, help="YAML config file with species list")
    p.add_argument("--output", help="Output summary TSV (default: auto-named)")
    args = p.parse_args()
    batch_analyze(args.config, args.output)
