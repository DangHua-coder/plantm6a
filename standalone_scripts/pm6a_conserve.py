#!/usr/bin/env python3
"""
pm6a_conserve.py — Cross-species conserved modification site analysis

USAGE
    python pm6a_conserve.py pair      --sp-a NAME --sp-b NAME --genome-a FA --genome-b FA
                                      --annot-a GTF --annot-b GTF --m6a-a BED --m6a-b BED
                                      --ortholog-file TSV --output conserved.tsv [options]
    python pm6a_conserve.py summarize --conserved-dir DIR --output-dir DIR

INPUTS (pair)
    --sp-a / --sp-b       Species labels
    --genome-a / -b       Genome FASTA (samtools faidx indexed)
    --annot-a / -b        GTF or GFF3 annotation
    --m6a-a / -b          Modification sites BED6
    --ortholog-file       Pairwise ortholog TSV from OrthoFinder/extract-orthologs

INPUTS (summarize)
    --conserved-dir       Directory containing *_conserved_m6A.tsv files from pair

OUTPUTS (pair)
    TSV with per-conserved-site rows including alignment info, regions, scores, contexts

OUTPUTS (summarize)
    pair_summary.tsv, region_distribution.tsv, pair_region_breakdown.tsv,
    multi_species_conserved_OGs.tsv

PYTHON DEPENDENCIES
    parasail>=1.3 (optional; falls back to Biopython pairwise2)

EXTERNAL TOOL DEPENDENCIES
    samtools (must be on PATH for FASTA sequence extraction)

NOTES
    The ortholog file must have columns: OG_ID, <spA>_gene, <spB>_gene, type
    Annotation IDs are sanitized (: -> _) to match OrthoFinder-rewritten IDs.
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import bisect
import csv
import logging
import os
import subprocess
import sys
from collections import defaultdict, Counter
from pathlib import Path

logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(message)s', datefmt='%H:%M:%S')
log = logging.getLogger(__name__)

try:
    import parasail
    USE_PARASAIL = True
except ImportError:
    try:
        from Bio import pairwise2
        USE_PARASAIL = False
    except ImportError:
        USE_PARASAIL = None

TOLERANCE = 1
MATCH = 2
MISMATCH = -1
GAP_OPEN = -2
GAP_EXT = -1


def sanitize_transcript_id(identifier):
    if not identifier:
        return identifier
    return identifier.replace(":", "_")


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

    @property
    def cds_start(self): return self.cds_intervals[0][0] if self.cds_intervals else None

    @property
    def cds_end(self): return self.cds_intervals[-1][1] if self.cds_intervals else None


def parse_gtf_attrs(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok: continue
        if ' ' in tok: k, v = tok.split(' ', 1); parsed[k] = v.strip().strip('"')
        elif '=' in tok: k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed


def parse_gff3_attrs(attrs):
    parsed = {}
    for tok in attrs.split(';'):
        tok = tok.strip()
        if not tok or '=' not in tok: continue
        k, v = tok.split('=', 1); parsed[k] = v.strip().strip('"')
    return parsed


def parse_annotation(annot_path, fmt='gtf', sanitize_ids=False):
    models = {}; transcript_to_gene = {}; transcript_to_name = {}; transcript_to_biotype = {}

    def _norm(value):
        return sanitize_transcript_id(value) if sanitize_ids else value

    with open(annot_path) as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 9: continue
            feat = parts[2]
            chrom = parts[0]; start = int(parts[3]) - 1; end = int(parts[4]); strand = parts[6]; attrs = parts[8]

            if fmt == 'gtf':
                attr = parse_gtf_attrs(attrs)
                tid = _norm(attr.get('transcript_id'))
                gene_id = _norm(attr.get('gene_id')) or tid
                gene_name = _norm(attr.get('gene_name') or attr.get('gene') or attr.get('gene_symbol')) or gene_id
                gene_biotype = attr.get('gene_biotype') or attr.get('gene_type') or attr.get('transcript_biotype') or attr.get('transcript_type') or ""
            else:
                attr = parse_gff3_attrs(attrs)
                if feat in ('mRNA', 'transcript', 'lnc_RNA', 'ncRNA', 'tRNA', 'rRNA', 'snoRNA', 'miRNA'):
                    tid = _norm(attr.get('ID') or attr.get('transcript_id'))
                    gene_id = _norm(attr.get('Parent') or attr.get('gene_id') or attr.get('gene')) or tid
                    gene_name = _norm(attr.get('Name') or attr.get('gene_name')) or gene_id
                    gene_biotype = attr.get('biotype') or attr.get('gene_biotype') or attr.get('transcript_type') or (feat if feat != 'mRNA' else '') or ''
                    if tid: transcript_to_gene[tid] = gene_id; transcript_to_name[tid] = gene_name; transcript_to_biotype[tid] = gene_biotype
                    continue
                parent = _norm(attr.get('Parent', '').split(',')[0]) if attr.get('Parent') else None
                tid = _norm(attr.get('transcript_id')) or parent or _norm(attr.get('ID'))
                gene_id = _norm(attr.get('gene_id') or attr.get('gene')) or transcript_to_gene.get(tid) or tid
                gene_name = _norm(attr.get('Name') or attr.get('gene_name')) or transcript_to_name.get(tid) or gene_id
                gene_biotype = attr.get('biotype') or attr.get('gene_biotype') or transcript_to_biotype.get(tid) or ""

            if feat not in ('exon', 'CDS') or not tid: continue

            if tid not in models:
                models[tid] = TranscriptModel(tid, chrom, strand, gene_id, gene_name, gene_biotype)
            else:
                if gene_id and (not models[tid].gene_id or models[tid].gene_id == tid):
                    models[tid].gene_id = gene_id
                if gene_name and (not models[tid].gene_name or models[tid].gene_name == models[tid].gene_id):
                    models[tid].gene_name = gene_name
                if gene_biotype and not models[tid].gene_biotype:
                    models[tid].gene_biotype = gene_biotype

            if feat == 'exon': models[tid].exons.append((start, end))
            elif feat == 'CDS': models[tid].cds_intervals.append((start, end))

    for m in models.values(): m.finalize()
    models = {t: m for t, m in models.items() if m.exons}
    log.info(f"    Parsed {len(models)} transcripts")
    return models


def build_position_index(models):
    idx = defaultdict(list)
    for tid, m in models.items():
        if m.tx_start is None: continue
        idx[m.chrom].append((m.tx_start, m.tx_end, tid, m.strand))
    for chrom in idx:
        idx[chrom].sort(key=lambda x: x[0])
    return idx


def reverse_complement(seq):
    return seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def get_transcript_sequence(model, fasta_path):
    pieces = []
    for s, e in model.exons:
        region = f"{model.chrom}:{s+1}-{e}"
        cmd = ['samtools', 'faidx', str(fasta_path), region]
        try:
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
            seq = ''.join(result.stdout.split('\n')[1:]).upper()
            pieces.append(seq)
        except subprocess.CalledProcessError:
            return None
    tx_seq = ''.join(pieces)
    if model.strand == '-':
        tx_seq = reverse_complement(tx_seq)
    return tx_seq


def cds_to_tx_pos_plus(model):
    if not model.cds_intervals: return None, None
    cg_start = model.cds_intervals[0][0]; cg_end = model.cds_intervals[-1][1]
    offset = 0; cts = cte = None
    for s, e in model.exons:
        if s <= cg_start < e: cts = offset + (cg_start - s)
        if s < cg_end <= e: cte = offset + (cg_end - s)
        offset += e - s
    return cts, cte


def cds_to_tx_pos_minus(model):
    if not model.cds_intervals: return None, None
    cg_start = model.cds_intervals[0][0]; cg_end = model.cds_intervals[-1][1]
    offset = 0; cts = cte = None
    for s, e in reversed(model.exons):
        if s <= cg_start < e: cte = offset + (e - cg_start)
        if cg_start == s: cte = offset + (e - s)
        if s < cg_end <= e: cts = offset + (e - cg_end)
        offset += e - s
    if cts is None and cte is not None: cts = 0
    return cts, cte


def _region_no_cds(model):
    bt = getattr(model, 'gene_biotype', '') or ''
    if bt and 'protein_coding' not in bt and 'mRNA' not in bt:
        return 'lncrna_exon'
    return 'noncoding'


def classify_region_plus(tx_pos, model):
    cts, cte = cds_to_tx_pos_plus(model)
    if cts is None or cte is None: return _region_no_cds(model)
    if tx_pos < cts: return '5utr'
    if tx_pos >= cte: return '3utr'
    return 'cds'


def classify_region_minus(tx_pos, model):
    cts, cte = cds_to_tx_pos_minus(model)
    if cts is None or cte is None: return _region_no_cds(model)
    if tx_pos < cts: return '5utr'
    if tx_pos >= cte: return '3utr'
    return 'cds'


def genomic_to_transcript_pos(genomic_pos, model):
    exons = model.exons
    if model.strand == '+':
        offset = 0
        for s, e in exons:
            if s <= genomic_pos < e:
                tp = offset + (genomic_pos - s)
                return tp, classify_region_plus(tp, model)
            offset += e - s
    else:
        offset = 0
        for s, e in reversed(exons):
            if s <= genomic_pos < e:
                tp = offset + (e - 1 - genomic_pos)
                return tp, classify_region_minus(tp, model)
            offset += e - s
    return None, None


def _detect_bed_peak_mode(bed_file, probe=200):
    widths = []
    with open(bed_file) as f:
        for line in f:
            if line.startswith('#') or line.startswith('track') or not line.strip(): continue
            parts = line.split('\t')
            if len(parts) < 3: continue
            try: widths.append(int(parts[2]) - int(parts[1]))
            except ValueError: continue
            if len(widths) >= probe: break
    if not widths: return False
    return sum(w > 1 for w in widths) / len(widths) > 0.5


def load_m6a_sites(bed_file):
    peak_mode = _detect_bed_peak_mode(bed_file)
    sites = defaultdict(list)
    with open(bed_file) as f:
        for line in f:
            if line.startswith('#') or line.startswith('track') or not line.strip(): continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 3: continue
            chrom = parts[0]; start = int(parts[1]); end = int(parts[2])
            pos = (start + end) // 2 if peak_mode else start
            strand = parts[5] if len(parts) > 5 else None
            score = float(parts[4]) if len(parts) > 4 and parts[4] not in ('.', '') else 1.0
            sites[chrom].append((pos, strand, score))
    for chrom in sites: sites[chrom].sort(key=lambda item: item[0])
    return sites


def find_m6a_in_transcript(m6a_sites, model):
    chrom = model.chrom
    if chrom not in m6a_sites or model.tx_start is None or model.tx_end is None:
        return []
    sites = m6a_sites[chrom]
    positions = [s[0] for s in sites]
    left = bisect.bisect_left(positions, model.tx_start)
    right = bisect.bisect_left(positions, model.tx_end)
    result = []
    for i in range(left, right):
        pos, site_strand, score = sites[i]
        if site_strand and site_strand != model.strand: continue
        in_exon = any(s <= pos < e for s, e in model.exons)
        if not in_exon: continue
        tx_pos, region = genomic_to_transcript_pos(pos, model)
        if tx_pos is not None:
            result.append((tx_pos, region, score))
    return result


def sw_align(seqA, seqB):
    if USE_PARASAIL is None:
        raise ImportError("Need parasail or biopython for alignment. Install: pip install parasail or pip install biopython")
    if USE_PARASAIL:
        matrix = parasail.matrix_create("ACGTN", MATCH, MISMATCH)
        res = parasail.sw_trace_striped_16(seqA, seqB, int(abs(GAP_OPEN)), int(abs(GAP_EXT)), matrix)
        tb = res.traceback
        ungapped_len_A = sum(1 for ch in tb.query if ch != '-')
        ungapped_len_B = sum(1 for ch in tb.ref if ch != '-')
        startA = res.end_query - ungapped_len_A + 1; startB = res.end_ref - ungapped_len_B + 1
        endA = res.end_query + 1; endB = res.end_ref + 1
        prefix_A = seqA[:startA] + '-' * max(0, startB - startA)
        prefix_B = '-' * max(0, startA - startB) + seqB[:startB]
        suffix_A = seqA[endA:] + '-' * max(0, len(seqB) - endB - (len(seqA) - endA))
        suffix_B = '-' * max(0, len(seqA) - endA - (len(seqB) - endB)) + seqB[endB:]
        return prefix_A + tb.query + suffix_A, prefix_B + tb.ref + suffix_B, res.score, 0, 0
    else:
        from Bio import pairwise2
        alns = pairwise2.align.localms(seqA, seqB, MATCH, MISMATCH, GAP_OPEN, GAP_EXT, one_alignment_only=True)
        if not alns: return None, None, 0, 0, 0
        a = alns[0]
        return str(a.seqA), str(a.seqB), a.score, 0, 0


def build_alignment_map(aligned_seq, start_offset=0):
    tx_to_col = {}; col_to_tx = {}; pos = start_offset
    for col, ch in enumerate(aligned_seq):
        if ch != '-':
            tx_to_col[pos] = col; col_to_tx[col] = pos; pos += 1
    return tx_to_col, col_to_tx


def get_motif(seq, pos, window=2):
    start = max(0, pos - window); end = min(len(seq), pos + window + 1)
    return seq[start:end].upper()


def find_conserved_sites(tidA, tidB, seqA, seqB, m6a_A, m6a_B, tolerance=TOLERANCE):
    if not seqA or not seqB or not m6a_A or not m6a_B: return []
    alnA, alnB, score, startA, startB = sw_align(seqA, seqB)
    if alnA is None: return []
    tx_to_colA, _ = build_alignment_map(alnA, startA)
    tx_to_colB, _ = build_alignment_map(alnB, startB)
    m6a_dict_A = {}
    for tx_pos, region, s in m6a_A:
        if tx_pos not in m6a_dict_A or s > m6a_dict_A[tx_pos][1]:
            m6a_dict_A[tx_pos] = (region, s)
    m6a_dict_B = {}
    for tx_pos, region, s in m6a_B:
        if tx_pos not in m6a_dict_B or s > m6a_dict_B[tx_pos][1]:
            m6a_dict_B[tx_pos] = (region, s)
    conserved = []
    for posA, (regionA, scoreA) in m6a_dict_A.items():
        if posA not in tx_to_colA: continue
        colA = tx_to_colA[posA]
        for posB, (regionB, scoreB) in m6a_dict_B.items():
            if posB not in tx_to_colB: continue
            colB = tx_to_colB[posB]
            if abs(colA - colB) <= tolerance:
                ctx_A = alnA[max(0, colA - 10):colA + 11]
                ctx_B = alnB[max(0, colB - 10):colB + 11]
                cA = colA - max(0, colA - 10); cB = colB - max(0, colB - 10)
                bA = ctx_A[cA].upper() if cA < len(ctx_A) else '?'
                bB = ctx_B[cB].upper() if cB < len(ctx_B) else '?'
                if not ((posA < len(seqA) and bA == seqA[posA].upper()) and
                        (posB < len(seqB) and bB == seqB[posB].upper())):
                    continue
                mapping_status = 'exact' if colA == colB else 'nearby'
                conserved.append({'tidA': tidA, 'tidB': tidB, 'posA': posA, 'regionA': regionA,
                                   'scoreA': scoreA, 'posB': posB, 'regionB': regionB, 'scoreB': scoreB,
                                   'colA': colA, 'colB': colB, 'col_diff': abs(colA - colB),
                                   'aln_score': score, 'aln_len': len(alnA),
                                   'ctx_A': ctx_A, 'ctx_B': ctx_B,
                                   'baseA': seqA[posA].upper(), 'baseB': seqB[posB].upper(),
                                   'motifA': get_motif(seqA, posA), 'motifB': get_motif(seqB, posB),
                                   'mapping_status': mapping_status})
    return conserved


def analyze_species_pair(spA, spB, genome_A, genome_B, annot_A, annot_B, fmt_A, fmt_B,
                          m6a_A_file, m6a_B_file, ortholog_file, output_file,
                          orthologs_only=True, verbose=True):
    if verbose: log.info(f"{'='*60}\n{spA} vs {spB}")
    modelsA = parse_annotation(annot_A, fmt_A, sanitize_ids=True)
    modelsB = parse_annotation(annot_B, fmt_B, sanitize_ids=True)
    m6a_raw_A = load_m6a_sites(m6a_A_file)
    m6a_raw_B = load_m6a_sites(m6a_B_file)
    if verbose:
        log.info(f"  {spA}: {sum(len(v) for v in m6a_raw_A.values())} sites")
        log.info(f"  {spB}: {sum(len(v) for v in m6a_raw_B.values())} sites")
    ortho_pairs = []
    with open(ortholog_file) as f:
        f.readline()
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 4: continue
            og, gA, gB, tp = parts[0], parts[1], parts[2], parts[3]
            if orthologs_only and tp != 'ortholog': continue
            ortho_pairs.append((og, gA, gB))
    if verbose: log.info(f"  Ortholog pairs: {len(ortho_pairs)}")
    n_conserved = n_no_model = 0
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    with open(output_file, 'w') as out:
        out.write('\t'.join(['OG_ID', f'{spA}_transcript', f'{spB}_transcript',
                              f'{spA}_tx_pos', f'{spB}_tx_pos', f'{spA}_region', f'{spB}_region',
                              f'{spA}_m6a_score', f'{spB}_m6a_score', f'{spA}_base', f'{spB}_base',
                              f'{spA}_motif', f'{spB}_motif', 'mapping_status',
                              f'{spA}_aln_col', f'{spB}_aln_col', 'col_diff', 'aln_score', 'aln_len',
                              f'{spA}_context', f'{spB}_context']) + '\n')
        for og, gA, gB in ortho_pairs:
            if gA not in modelsA or gB not in modelsB:
                n_no_model += 1; continue
            m6a_A = find_m6a_in_transcript(m6a_raw_A, modelsA[gA])
            m6a_B = find_m6a_in_transcript(m6a_raw_B, modelsB[gB])
            if not m6a_A or not m6a_B: continue
            seqA = get_transcript_sequence(modelsA[gA], genome_A)
            seqB = get_transcript_sequence(modelsB[gB], genome_B)
            if not seqA or not seqB: continue
            conserved = find_conserved_sites(gA, gB, seqA, seqB, m6a_A, m6a_B)
            for site in conserved:
                out.write('\t'.join(map(str, [og, site['tidA'], site['tidB'],
                                              site['posA'], site['posB'], site['regionA'], site['regionB'],
                                              f"{site['scoreA']:.3f}", f"{site['scoreB']:.3f}",
                                              site['baseA'], site['baseB'], site['motifA'], site['motifB'],
                                              site['mapping_status'], site['colA'], site['colB'],
                                              site['col_diff'], f"{site['aln_score']:.1f}", site['aln_len'],
                                              site['ctx_A'], site['ctx_B']])) + '\n')
                n_conserved += 1
    if verbose: log.info(f"  Conserved sites: {n_conserved}")
    return n_conserved


def summarize_conserved_m6a(conserved_dir, output_dir, verbose=True):
    conserved_dir = Path(conserved_dir); output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    all_files = sorted(conserved_dir.glob("*_conserved_m6A.tsv"))
    if verbose: print(f"Found {len(all_files)} pair files")
    if not all_files:
        print("Error: no *_conserved_m6A.tsv files found"); return {}
    parsed_files = []; summary = []
    for path in all_files:
        stem = path.stem.replace("_conserved_m6A", "")
        pair = stem.split("_vs_", 1)
        if len(pair) != 2: continue
        sp_a, sp_b = pair
        records = []
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            header = reader.fieldnames or []
            tx_cols = [c for c in header if c.endswith("_transcript")]
            if len(tx_cols) != 2: continue
            prefix_a = tx_cols[0][:-len("_transcript")]; prefix_b = tx_cols[1][:-len("_transcript")]

            def _get(d, *names):
                for n in names:
                    if n in d: return d[n]
                return ""

            for row in reader:
                try:
                    records.append({"spA": sp_a, "spB": sp_b, "og": row.get("OG_ID", ""),
                                     "regionA": _get(row, f"{prefix_a}_region"), "regionB": _get(row, f"{prefix_b}_region"),
                                     "scoreA": float(_get(row, f"{prefix_a}_m6a_score") or 0),
                                     "scoreB": float(_get(row, f"{prefix_b}_m6a_score") or 0)})
                except (ValueError, TypeError):
                    pass
        parsed_files.append((path, sp_a, sp_b, records)); summary.append((sp_a, sp_b, len(records)))
    with open(output_dir / 'pair_summary.tsv', 'w') as out:
        out.write("SpeciesA\tSpeciesB\tConserved_m6A_sites\n")
        for spA, spB, n in sorted(summary): out.write(f"{spA}\t{spB}\t{n}\n")
    all_sites = [r for _, _, _, recs in parsed_files for r in recs]
    if verbose: print(f"Total conserved sites: {len(all_sites)}")
    region_counter = Counter(f"{s['regionA']}-{s['regionB']}" for s in all_sites)
    with open(output_dir / 'region_distribution.tsv', 'w') as out:
        out.write("regionA-regionB\tcount\tpercent\n")
        total = len(all_sites)
        for combo, cnt in sorted(region_counter.items(), key=lambda x: -x[1]):
            out.write(f"{combo}\t{cnt}\t{cnt/total*100:.2f}%\n")
    with open(output_dir / 'pair_region_breakdown.tsv', 'w') as out:
        out.write("spA\tspB\tregion_combo\tcount\n")
        for _, spA, spB, recs in parsed_files:
            rc = Counter(f"{r['regionA']}-{r['regionB']}" for r in recs)
            for combo, cnt in rc.items(): out.write(f"{spA}\t{spB}\t{combo}\t{cnt}\n")
    og_sp = defaultdict(set)
    for s in all_sites: og_sp[s['og']].add((s['spA'], s['spB']))
    multi = {og: pairs for og, pairs in og_sp.items() if len(pairs) >= 2}
    if verbose: print(f"OGs conserved in >=2 pairs: {len(multi)}")
    with open(output_dir / 'multi_species_conserved_OGs.tsv', 'w') as out:
        out.write("OG_ID\tN_species_pairs\tSpecies_pairs\n")
        for og, pairs in sorted(multi.items(), key=lambda x: -len(x[1])):
            out.write(f"{og}\t{len(pairs)}\t{';'.join(f'{a}:{b}' for a, b in sorted(pairs))}\n")
    if verbose: print(f"Output: {output_dir}/")
    return {}
# ── END COPIED CODE ──────────────────────────────────────────


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description="Cross-species conserved modification site analysis")
    sub = p.add_subparsers(dest="cmd", required=True)

    pair = sub.add_parser("pair", help="Identify conserved sites for one species pair")
    pair.add_argument("--sp-a", required=True, help="Species A label")
    pair.add_argument("--sp-b", required=True, help="Species B label")
    pair.add_argument("--genome-a", required=True, help="Species A genome FASTA")
    pair.add_argument("--genome-b", required=True, help="Species B genome FASTA")
    pair.add_argument("--annot-a", required=True, help="Species A annotation GTF/GFF")
    pair.add_argument("--annot-b", required=True, help="Species B annotation GTF/GFF")
    pair.add_argument("--fmt-a", default="gtf", choices=["gtf", "gff"], help="Species A annotation format")
    pair.add_argument("--fmt-b", default="gtf", choices=["gtf", "gff"], help="Species B annotation format")
    pair.add_argument("--m6a-a", required=True, help="Species A BED6 modification sites")
    pair.add_argument("--m6a-b", required=True, help="Species B BED6 modification sites")
    pair.add_argument("--ortholog-file", required=True, help="Pairwise ortholog TSV (OG_ID, geneA, geneB, type)")
    pair.add_argument("--output", required=True, help="Output conserved sites TSV")
    pair.add_argument("--include-inparalogs", action="store_true", help="Include inparalog pairs")

    summ = sub.add_parser("summarize", help="Summarize conserved site results")
    summ.add_argument("--conserved-dir", required=True, help="Directory with *_conserved_m6A.tsv files")
    summ.add_argument("--output-dir", required=True, help="Output directory")

    args = p.parse_args()

    if args.cmd == "pair":
        analyze_species_pair(
            args.sp_a, args.sp_b,
            args.genome_a, args.genome_b,
            args.annot_a, args.annot_b,
            args.fmt_a, args.fmt_b,
            args.m6a_a, args.m6a_b,
            args.ortholog_file, args.output,
            orthologs_only=not args.include_inparalogs,
            verbose=True,
        )
    elif args.cmd == "summarize":
        summarize_conserved_m6a(args.conserved_dir, args.output_dir, verbose=True)
