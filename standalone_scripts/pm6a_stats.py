#!/usr/bin/env python3
"""
pm6a_stats.py — Single-sample RNA modification statistics (exon A content, modification rate, regional distribution)

USAGE
    python pm6a_stats.py --genome genome.fa --annotation annotation.gtf --bed sites.bed6 [--output stats.tsv] [--mod-type m6A]

INPUTS
    --genome      Genome FASTA file (plain or .gz)
    --annotation  GTF or GFF3 annotation file (plain or .gz)
    --bed         Modification sites BED6 file: chrom start end name score strand

OUTPUTS
    Key-value TSV (--output), or printed to stdout if omitted
    Columns: metric, value
    Key metrics: exon_A_count, m6A_per_1000A, 5utr_m6A_sites, cds_m6A_sites, 3utr_m6A_sites, lncrna_exon_sites

PYTHON DEPENDENCIES
    stdlib only (gzip, collections, pathlib, argparse)

EXTERNAL TOOL DEPENDENCIES
    none

NOTES
    Exons are merged before A counting to avoid double-counting overlapping regions.
    Regional distribution (5UTR/CDS/3UTR/lncRNA) requires the annotation to have CDS features.
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import sys, gzip, re
from collections import defaultdict, Counter
from pathlib import Path

def sanitize_transcript_id(identifier):
    if not identifier:
        return identifier
    return identifier.replace(":", "_")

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

def parse_gtf_exons(gtf_file):
    exons_by_chr = defaultdict(list)
    opener = gzip.open if gtf_file.endswith('.gz') else open
    with opener(gtf_file, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] != 'exon':
                continue
            exons_by_chr[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    for chrom in exons_by_chr:
        exons_by_chr[chrom] = merge_overlapping_intervals(exons_by_chr[chrom])
    return exons_by_chr

def parse_gff_exons(gff_file):
    exons_by_chr = defaultdict(list)
    opener = gzip.open if gff_file.endswith('.gz') else open
    with opener(gff_file, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] not in ('exon', 'CDS', 'mRNA'):
                continue
            exons_by_chr[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
    for chrom in exons_by_chr:
        exons_by_chr[chrom] = merge_overlapping_intervals(exons_by_chr[chrom])
    return exons_by_chr

def read_fasta(fasta_file):
    sequences = {}
    current_chr = None
    current_seq = []
    opener = gzip.open if fasta_file.endswith('.gz') else open
    with opener(fasta_file, 'rt') as f:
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

def count_A_in_exons(genome_seq, exons_by_chr):
    total_A = 0
    total_bases = 0
    for chrom, exons in exons_by_chr.items():
        if chrom not in genome_seq:
            continue
        for start, end in exons:
            seq = genome_seq[chrom][start:min(end, len(genome_seq[chrom]))]
            total_A += seq.count('A')
            total_bases += len(seq)
    return total_A, total_bases

def is_in_exon(chrom, pos, exons_by_chr):
    if chrom not in exons_by_chr:
        return False
    for start, end in exons_by_chr[chrom]:
        if start <= pos < end:
            return True
    return False

def count_bed_sites_in_exons(bed_file, exons_by_chr):
    total_sites = 0
    exon_sites = 0
    opener = gzip.open if bed_file.endswith('.gz') else open
    with opener(bed_file, 'rt') as f:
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
            if is_in_exon(fields[0], int(fields[1]), exons_by_chr):
                exon_sites += 1
    return total_sites, exon_sites

# -- Annotation model for regional stats --
class TranscriptModel:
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

def _parse_gtf_attrs(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok: continue
        if ' ' in tok:
            k, v = tok.split(' ', 1); parsed[k] = v.strip().strip('"')
        elif '=' in tok:
            k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed

def _parse_gff_attrs(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok or '=' not in tok: continue
        k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed

def parse_annotation_for_regions(annot_path):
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
            attr = _parse_gff_attrs(parts[8]) if is_gff else _parse_gtf_attrs(parts[8])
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
                models[tid] = TranscriptModel(tid, chrom, strand, gid, None, bt)
            if feat == 'exon': models[tid].exons.append((start, end))
            elif feat == 'CDS': models[tid].cds_intervals.append((start, end))
    for m in models.values(): m.finalize()
    return {tid: m for tid, m in models.items() if m.exons}

def classify_region(pos, model):
    in_exon = any(s <= pos < e for s, e in model.exons)
    if not in_exon: return 'intron'
    if not model.cds_intervals:
        bt = getattr(model, 'gene_biotype', '') or ''
        return 'lncrna_exon' if (bt and 'protein_coding' not in bt and 'mRNA' not in bt) else 'noncoding'
    cds_s = model.cds_intervals[0][0]; cds_e = model.cds_intervals[-1][1]
    in_cds = any(s <= pos < e for s, e in model.cds_intervals)
    if in_cds: return 'cds'
    if model.strand == '+': return '5utr' if pos < cds_s else '3utr'
    return '5utr' if pos >= cds_e else '3utr'

def build_binned_index(models, bin_size=100000):
    idx = defaultdict(lambda: defaultdict(list))
    for tid, m in models.items():
        if m.tx_start is None: continue
        for b in range(m.tx_start // bin_size, m.tx_end // bin_size + 1):
            idx[m.chrom][b].append((m.tx_start, m.tx_end, tid))
    return idx

def annotate_site_region(chrom, pos, models, binned_index, bin_size=100000):
    candidates = binned_index.get(chrom, {}).get(pos // bin_size, [])
    best_region = 'intergenic'
    priority = {'cds': 0, '5utr': 1, '3utr': 2, 'lncrna_exon': 3, 'noncoding': 4, 'intron': 5, 'intergenic': 6}
    best_pri = 6
    for s, e, tid in candidates:
        if s <= pos < e:
            r = classify_region(pos, models[tid])
            if priority.get(r, 99) < best_pri:
                best_pri = priority.get(r, 99); best_region = r
    return best_region

def summarize_regions(annot_path, bed_path):
    models = parse_annotation_for_regions(annot_path)
    bidx = build_binned_index(models)
    region_counts = Counter()
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#') or line.startswith('track') or not line.strip(): continue
            parts = line.split('\t')
            if len(parts) < 3: continue
            chrom = parts[0]; pos = (int(parts[1]) + int(parts[2])) // 2
            region_counts[annotate_site_region(chrom, pos, models, bidx)] += 1
    total = sum(region_counts.values())
    tx = sum(region_counts[r] for r in ('5utr', 'cds', '3utr'))
    lnc = region_counts.get('lncrna_exon', 0)
    summary = {
        'transcript_region_m6A_sites': tx,
        'transcript_region_site_percentage': tx / total * 100 if total else 0,
        'lncrna_exon_sites': lnc,
        'lncrna_exon_percentage': lnc / total * 100 if total else 0,
    }
    for r in ('5utr', 'cds', '3utr'):
        c = region_counts[r]
        summary[f'{r}_m6A_sites'] = c
        summary[f'{r}_percentage_of_transcript_regions'] = c / tx * 100 if tx else 0
        summary[f'{r}_percentage_of_all_sites'] = c / total * 100 if total else 0
    return summary

def analyze(genome_file, annotation_file, bed_file, verbose=True):
    if verbose:
        print(f"Genome: {genome_file}"); print(f"Annotation: {annotation_file}"); print(f"BED: {bed_file}")
    if annotation_file.endswith(('.gtf', '.gtf.gz')):
        exons_by_chr = parse_gtf_exons(annotation_file)
    else:
        exons_by_chr = parse_gff_exons(annotation_file)
    if verbose: print(f"[1/4] Exons parsed: {sum(len(v) for v in exons_by_chr.values())} merged regions")
    genome_seq = read_fasta(genome_file)
    if verbose: print(f"[2/4] Genome loaded: {len(genome_seq)} sequences")
    total_A, total_bases = count_A_in_exons(genome_seq, exons_by_chr)
    if verbose: print(f"[3/4] A in exons: {total_A:,}")
    total_sites, exon_sites = count_bed_sites_in_exons(bed_file, exons_by_chr)
    if verbose: print(f"[4/4] BED sites: {total_sites:,} total, {exon_sites:,} in exons")
    region_summary = summarize_regions(annotation_file, bed_file)
    results = {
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
    if verbose:
        print(f"\n{'='*55}")
        print(f"  Exon bases: {results['exon_bases']:,}  A count: {results['exon_A_count']:,}  A%: {results['A_percentage']:.2f}%")
        print(f"  Sites in exon: {results['exon_m6A_sites']:,}/{results['total_m6A_sites']:,}  ({results['exon_site_percentage']:.1f}%)")
        print(f"  Modification rate: {results['m6A_per_1000A']:.2f} per 1000 A")
        print(f"  5UTR/CDS/3UTR: {results['5utr_m6A_sites']:,} / {results['cds_m6A_sites']:,} / {results['3utr_m6A_sites']:,}")
        if results['lncrna_exon_sites'] > 0:
            print(f"  lncRNA exon: {results['lncrna_exon_sites']:,}")
        print(f"{'='*55}")
    return results
# ── END COPIED CODE ──────────────────────────────────────────

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Single-sample RNA modification statistics")
    p.add_argument("--genome", required=True, help="Genome FASTA")
    p.add_argument("--annotation", "--gtf", dest="annotation", required=True, help="GTF or GFF3 annotation")
    p.add_argument("--bed", required=True, help="Modification sites BED6")
    p.add_argument("--output", help="Key-value TSV output file (default: stdout)")
    p.add_argument("--mod-type", default="m6A", help="Modification type label [m6A]")
    args = p.parse_args()
    result = analyze(args.genome, args.annotation, args.bed, verbose=True)
    if args.output:
        with open(args.output, "w") as out:
            out.write("metric\tvalue\n")
            for k, v in result.items():
                if not isinstance(v, (list, dict, tuple)):
                    out.write(f"{k}\t{v}\n")
        print(f"Output: {args.output}")
    else:
        for k, v in result.items():
            if not isinstance(v, (list, dict, tuple)):
                print(f"{k}\t{v}")
