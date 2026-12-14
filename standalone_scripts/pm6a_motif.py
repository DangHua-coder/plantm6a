#!/usr/bin/env python3
"""
pm6a_motif.py — Sequence motif analysis around RNA modification sites

USAGE
    python pm6a_motif.py --genome genome.fa --annotation annotation.gtf --bed sites.bed6 [options]

INPUTS
    --genome      Genome FASTA (must be indexed: samtools faidx genome.fa)
    --annotation  GTF or GFF3 annotation
    --bed         Modification sites BED6

OUTPUTS
    Key-value TSV (--output) with motif counts and percentages.
    Printed to stdout if --output not given.

PYTHON DEPENDENCIES
    pysam>=0.19, numpy>=1.21, pandas>=1.3, (optional: matplotlib, scikit-learn for --mode cluster)

EXTERNAL TOOL DEPENDENCIES
    none (pysam reads FASTA directly; samtools faidx index must exist)

NOTES
    simple mode: classifies each site as RAC / GAT / Others
    complete mode: counts all 16 centered-A 3-mers (XAY)
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import sys, warnings
warnings.filterwarnings('ignore')
from collections import defaultdict, Counter
from pathlib import Path

import pysam
import numpy as np

try:
    import pandas as pd
    HAS_PANDAS = True
except ImportError:
    HAS_PANDAS = False

def merge_overlapping_regions(regions):
    if not regions: return []
    plus_r = [r for r in regions if r[2] == '+']
    minus_r = [r for r in regions if r[2] == '-']
    def _merge(rs):
        if not rs: return []
        rs = sorted(rs, key=lambda x: (x[0], x[1]))
        merged = [rs[0]]
        for cur in rs[1:]:
            last = merged[-1]
            if cur[0] <= last[1]:
                merged[-1] = (last[0], max(last[1], cur[1]), last[2])
            else:
                merged.append(cur)
        return merged
    return _merge(plus_r) + _merge(minus_r)

def parse_annotation_file(annotation_file):
    exons = defaultdict(list)
    is_gff = annotation_file.endswith(('.gff', '.gff3', '.gff.gz', '.gff3.gz'))
    opener = __import__('gzip').open if annotation_file.endswith('.gz') else open
    with opener(annotation_file, 'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            fields = line.strip().split('\t')
            if len(fields) < 9: continue
            feat = fields[2]
            if feat == 'exon' or (is_gff and feat in ['mRNA', 'CDS']):
                try:
                    exons[fields[0]].append((int(float(fields[3])) - 1, int(float(fields[4])), fields[6]))
                except ValueError:
                    pass
    return {chrom: merge_overlapping_regions(v) for chrom, v in exons.items()}

def check_overlap(pos, regions):
    for start, end, strand in regions:
        if start <= pos < end:
            return True, strand
    return False, None

def reverse_complement(seq):
    return seq.translate(str.maketrans('ATGCN', 'TACGN'))[::-1]

def extract_sequence_context(fasta_file, chrom, pos, strand, window=2):
    try:
        seq = fasta_file.fetch(chrom, max(0, pos - window), pos + window + 1).upper()
        if len(seq) != 2 * window + 1: return None
        center_idx = len(seq) // 2
        if strand == '+':
            return seq if seq[center_idx] == 'A' else None
        else:
            rc_seq = reverse_complement(seq)
            return rc_seq if rc_seq[center_idx] == 'A' else None
    except Exception:
        return None

def extract_3mer_motif(sequence):
    if not sequence or len(sequence) < 5: return None, False
    motif = sequence[1:4]
    if len(motif) != 3 or motif[1] != 'A': return None, False
    if not all(b in 'ATGC' for b in motif): return None, False
    return motif, True

def classify_motif_simple(sequence):
    if not sequence or len(sequence) < 5: return 'unknown', sequence
    motif = sequence[1:4]
    if len(motif) != 3 or motif[1] != 'A': return 'not_A_centered', sequence
    if motif in ['AAC', 'GAC']: return 'RAC', motif
    elif motif == 'GAT': return 'GAT', motif
    else: return 'others', motif

def generate_all_3mers_with_A():
    bases = ['A', 'T', 'G', 'C']
    return sorted(f"{b1}A{b3}" for b1 in bases for b3 in bases)

def analyze_motifs(genome_path, annotation_path, bed_path, mode='simple', verbose=True):
    genome_path = str(Path(genome_path).expanduser())
    annotation_path = str(Path(annotation_path).expanduser())
    bed_path = str(Path(bed_path).expanduser())
    if verbose:
        print(f"Motif analysis (mode: {mode})")
        print(f"  Genome: {genome_path}")
        print(f"  Annotation: {annotation_path}")
        print(f"  BED: {bed_path}")
    exons = parse_annotation_file(annotation_path)
    genome = pysam.FastaFile(genome_path)
    if mode == 'simple':
        stats = {'total_sites': 0, 'in_exon': 0, 'RAC': 0, 'GAT': 0, 'others': 0,
                 'unknown': 0, 'not_A_centered': 0, 'seq_extraction_failed': 0}
    else:
        all_3mers = generate_all_3mers_with_A()
        motif_counter = Counter({m: 0 for m in all_3mers})
        stats = {'total_sites': 0, 'in_exon': 0, 'valid_motifs': 0, 'seq_extraction_failed': 0, 'invalid_motif': 0}
    processed = set()
    with open(bed_path) as f:
        for line in f:
            if line.startswith('#') or line.startswith('track'): continue
            fields = line.strip().split('\t')
            if len(fields) < 3: continue
            chrom = fields[0]
            m6a_pos = (int(float(fields[1])) + int(float(fields[2]))) // 2
            bed_strand = fields[5] if len(fields) > 5 else None
            stats['total_sites'] += 1
            if chrom not in exons:
                continue
            is_in_exon, exon_strand = check_overlap(m6a_pos, exons[chrom])
            if not is_in_exon:
                continue
            stats['in_exon'] += 1
            strand = bed_strand if bed_strand in ('+', '-') else (exon_strand or '+')
            pos_key = (chrom, m6a_pos, strand)
            if pos_key in processed: continue
            processed.add(pos_key)
            seq_ctx = extract_sequence_context(genome, chrom, m6a_pos, strand, window=2)
            if seq_ctx:
                if mode == 'simple':
                    motif_type, _ = classify_motif_simple(seq_ctx)
                    stats[motif_type] = stats.get(motif_type, 0) + 1
                else:
                    motif_3mer, is_valid = extract_3mer_motif(seq_ctx)
                    if is_valid:
                        stats['valid_motifs'] += 1
                        motif_counter[motif_3mer] += 1
                    else:
                        stats['invalid_motif'] += 1
            else:
                stats['seq_extraction_failed'] += 1
    genome.close()
    if mode == 'simple':
        total = stats['RAC'] + stats['GAT'] + stats['others']
        result = {'total_sites': stats['total_sites'], 'valid_motifs': total,
                  'RAC_count': stats['RAC'], 'RAC_percentage': stats['RAC'] / total * 100 if total else 0,
                  'GAT_count': stats['GAT'], 'GAT_percentage': stats['GAT'] / total * 100 if total else 0,
                  'others_count': stats['others'], 'others_percentage': stats['others'] / total * 100 if total else 0}
        if verbose:
            print(f"\n  Total: {stats['total_sites']:,}  valid: {total:,}")
            print(f"  RAC: {stats['RAC']:,} ({result['RAC_percentage']:.2f}%)")
            print(f"  GAT: {stats['GAT']:,} ({result['GAT_percentage']:.2f}%)")
            print(f"  Others: {stats['others']:,} ({result['others_percentage']:.2f}%)")
    else:
        all_3mers = generate_all_3mers_with_A()
        result = {'total_sites': stats['total_sites'], 'valid_motifs': stats['valid_motifs']}
        for m in all_3mers:
            cnt = motif_counter[m]
            result[f'{m}_count'] = cnt
            result[f'{m}_pct'] = cnt / stats['valid_motifs'] * 100 if stats['valid_motifs'] else 0
        if verbose:
            print(f"\n  Total: {stats['total_sites']:,}  valid: {stats['valid_motifs']:,}")
            print(f"  Top 5: {', '.join(f'{m}={c}' for m, c in motif_counter.most_common(5))}")
    return result
# ── END COPIED CODE ──────────────────────────────────────────

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Sequence motif analysis around RNA modification sites")
    p.add_argument("--genome", required=True, help="Genome FASTA (indexed with samtools faidx)")
    p.add_argument("--annotation", required=True, help="GTF or GFF3 annotation")
    p.add_argument("--bed", required=True, help="Modification sites BED6")
    p.add_argument("--mode", choices=["simple", "complete"], default="simple",
                   help="simple=RAC/GAT/Others; complete=all 16 3-mers [simple]")
    p.add_argument("--output", help="Key-value TSV output (default: stdout)")
    p.add_argument("--mod-type", default="m6A", help="Modification type label [m6A]")
    args = p.parse_args()
    result = analyze_motifs(args.genome, args.annotation, args.bed, mode=args.mode, verbose=True)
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
