#!/usr/bin/env python3
"""
pm6a_annotate.py — Per-site annotation with region, motif, gene, biotype, strand, and score

USAGE
    python pm6a_annotate.py --genome genome.fa --annotation annotation.gtf --bed sites.bed6 --output annotated.tsv [options]

INPUTS
    --genome      Genome FASTA (indexed: samtools faidx genome.fa)
    --annotation  GTF or GFF3 annotation
    --bed         Modification sites BED6

OUTPUTS
    One row per site, TSV with columns:
      site_index, chrom, start, end, position, bed_name, ratio, bed_strand,
      assigned_strand, motif, motif_type, sequence_context, region,
      gene_biotype, gene_id, gene_name, transcript_id, transcript_position,
      overlap_count, annotation_status

PYTHON DEPENDENCIES
    pysam>=0.19

EXTERNAL TOOL DEPENDENCIES
    samtools (faidx index of the genome must exist)

NOTES
    Region labels: 5utr, cds, 3utr, lncrna_exon, noncoding, intron, intergenic.
    --overlap-policy all emits one row per overlapping transcript.
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import csv
import bisect
import sys
from collections import Counter, defaultdict
from pathlib import Path

OUTPUT_COLUMNS = [
    "site_index", "chrom", "start", "end", "position", "bed_name", "ratio",
    "bed_strand", "assigned_strand", "motif", "motif_type", "sequence_context",
    "region", "gene_biotype", "gene_id", "gene_name", "transcript_id",
    "transcript_position", "overlap_count", "annotation_status",
]

REGION_PRIORITY = {
    "cds": 0, "5utr": 1, "3utr": 2, "lncrna_exon": 3, "noncoding": 4,
    "intron": 5, "intergenic": 6,
}


def sanitize_transcript_id(identifier):
    if not identifier:
        return identifier
    return identifier.replace(":", "_")


class TranscriptModel:
    __slots__ = ["tid", "chrom", "strand", "exons", "cds_intervals", "gene_id", "gene_name", "gene_biotype"]

    def __init__(self, tid, chrom, strand, gene_id=None, gene_name=None, gene_biotype=None):
        self.tid = tid
        self.chrom = chrom
        self.strand = strand
        self.exons = []
        self.cds_intervals = []
        self.gene_id = gene_id or tid
        self.gene_name = gene_name or self.gene_id
        self.gene_biotype = gene_biotype or ""

    def finalize(self):
        self.exons = sorted(set(self.exons), key=lambda x: x[0])
        self.cds_intervals = sorted(set(self.cds_intervals), key=lambda x: x[0])

    @property
    def tx_start(self):
        return self.exons[0][0] if self.exons else None

    @property
    def tx_end(self):
        return self.exons[-1][1] if self.exons else None


def parse_gtf_attrs(attrs):
    parsed = {}
    for tok in attrs.split(";"):
        tok = tok.strip()
        if not tok:
            continue
        if " " in tok:
            k, v = tok.split(" ", 1)
            parsed[k] = v.strip().strip('"')
        elif "=" in tok:
            k, v = tok.split("=", 1)
            parsed[k] = v.strip().strip('"')
    return parsed


def parse_gff3_attrs(attrs):
    parsed = {}
    for tok in attrs.split(";"):
        tok = tok.strip()
        if not tok or "=" not in tok:
            continue
        k, v = tok.split("=", 1)
        parsed[k] = v.strip().strip('"')
    return parsed


def parse_annotation(annot_path, fmt="gtf", sanitize_ids=False):
    models = {}
    transcript_to_gene = {}
    transcript_to_name = {}
    transcript_to_biotype = {}

    def _norm(value):
        return sanitize_transcript_id(value) if sanitize_ids else value

    with open(annot_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feat = parts[2]
            chrom = parts[0]
            start = int(parts[3]) - 1
            end = int(parts[4])
            strand = parts[6]
            attrs = parts[8]

            if fmt == "gtf":
                attr = parse_gtf_attrs(attrs)
                tid = _norm(attr.get("transcript_id"))
                gene_id = _norm(attr.get("gene_id")) or tid
                gene_name = _norm(attr.get("gene_name") or attr.get("gene") or attr.get("gene_symbol")) or gene_id
                gene_biotype = attr.get("gene_biotype") or attr.get("gene_type") or attr.get("transcript_biotype") or attr.get("transcript_type") or ""
            else:
                attr = parse_gff3_attrs(attrs)
                if feat in ("mRNA", "transcript", "lnc_RNA", "ncRNA", "tRNA", "rRNA", "snoRNA", "miRNA"):
                    tid = _norm(attr.get("ID") or attr.get("transcript_id"))
                    gene_id = _norm(attr.get("Parent") or attr.get("gene_id") or attr.get("gene")) or tid
                    gene_name = _norm(attr.get("Name") or attr.get("gene_name")) or gene_id
                    gene_biotype = attr.get("biotype") or attr.get("gene_biotype") or attr.get("transcript_type") or (feat if feat != "mRNA" else "") or ""
                    if tid:
                        transcript_to_gene[tid] = gene_id
                        transcript_to_name[tid] = gene_name
                        transcript_to_biotype[tid] = gene_biotype
                    continue
                parent = _norm(attr.get("Parent", "").split(",")[0]) if attr.get("Parent") else None
                tid = _norm(attr.get("transcript_id")) or parent or _norm(attr.get("ID"))
                gene_id = _norm(attr.get("gene_id") or attr.get("gene")) or transcript_to_gene.get(tid) or tid
                gene_name = _norm(attr.get("Name") or attr.get("gene_name")) or transcript_to_name.get(tid) or gene_id
                gene_biotype = attr.get("biotype") or attr.get("gene_biotype") or transcript_to_biotype.get(tid) or ""

            if feat not in ("exon", "CDS") or not tid:
                continue

            if tid not in models:
                models[tid] = TranscriptModel(tid, chrom, strand, gene_id, gene_name, gene_biotype)
            else:
                if gene_id and (not models[tid].gene_id or models[tid].gene_id == tid):
                    models[tid].gene_id = gene_id
                if gene_name and (not models[tid].gene_name or models[tid].gene_name == models[tid].gene_id):
                    models[tid].gene_name = gene_name
                if gene_biotype and not models[tid].gene_biotype:
                    models[tid].gene_biotype = gene_biotype

            if feat == "exon":
                models[tid].exons.append((start, end))
            elif feat == "CDS":
                models[tid].cds_intervals.append((start, end))

    for m in models.values():
        m.finalize()
    return {tid: m for tid, m in models.items() if m.exons}


def build_position_index(models):
    idx = defaultdict(list)
    for tid, m in models.items():
        if m.tx_start is None:
            continue
        idx[m.chrom].append((m.tx_start, m.tx_end, tid, m.strand))
    for chrom in idx:
        idx[chrom].sort(key=lambda x: x[0])
    return idx


def cds_to_tx_pos_plus(model):
    if not model.cds_intervals:
        return None, None
    cg_start = model.cds_intervals[0][0]
    cg_end = model.cds_intervals[-1][1]
    offset = 0
    cts = cte = None
    for s, e in model.exons:
        if s <= cg_start < e:
            cts = offset + (cg_start - s)
        if s < cg_end <= e:
            cte = offset + (cg_end - s)
        offset += e - s
    return cts, cte


def cds_to_tx_pos_minus(model):
    if not model.cds_intervals:
        return None, None
    cg_start = model.cds_intervals[0][0]
    cg_end = model.cds_intervals[-1][1]
    offset = 0
    cts = cte = None
    for s, e in reversed(model.exons):
        if s <= cg_start < e:
            cte = offset + (e - cg_start)
        if cg_start == s:
            cte = offset + (e - s)
        if s < cg_end <= e:
            cts = offset + (e - cg_end)
        offset += e - s
    if cts is None and cte is not None:
        cts = 0
    return cts, cte


def _region_no_cds(model):
    biotype = getattr(model, "gene_biotype", "") or ""
    if biotype and "protein_coding" not in biotype and "mRNA" not in biotype:
        return "lncrna_exon"
    return "noncoding"


def classify_region_plus(tx_pos, model):
    cts, cte = cds_to_tx_pos_plus(model)
    if cts is None or cte is None:
        return _region_no_cds(model)
    if tx_pos < cts:
        return "5utr"
    if tx_pos >= cte:
        return "3utr"
    return "cds"


def classify_region_minus(tx_pos, model):
    cts, cte = cds_to_tx_pos_minus(model)
    if cts is None or cte is None:
        return _region_no_cds(model)
    if tx_pos < cts:
        return "5utr"
    if tx_pos >= cte:
        return "3utr"
    return "cds"


def genomic_to_transcript_pos(genomic_pos, model):
    exons = model.exons
    if model.strand == "+":
        offset = 0
        for s, e in exons:
            if s <= genomic_pos < e:
                return offset + (genomic_pos - s), classify_region_plus(offset + (genomic_pos - s), model)
            offset += e - s
    else:
        offset = 0
        for s, e in reversed(exons):
            if s <= genomic_pos < e:
                tp = offset + (e - 1 - genomic_pos)
                return tp, classify_region_minus(tp, model)
            offset += e - s
    return None, None


def infer_annotation_format(annotation_path, annotation_format="auto"):
    if annotation_format != "auto":
        return annotation_format
    path = str(annotation_path).lower()
    if path.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")):
        return "gff"
    return "gtf"


def parse_ratio(value):
    if value in (None, ""):
        return ""
    try:
        return float(value)
    except ValueError:
        return ""


def iter_bed_sites(bed_path):
    with open(bed_path) as bed:
        site_index = 0
        for line in bed:
            if line.startswith("#") or line.startswith("track") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            start = int(float(fields[1]))
            end = int(float(fields[2]))
            yield {
                "site_index": site_index,
                "chrom": fields[0],
                "start": start,
                "end": end,
                "position": (start + end) // 2,
                "bed_name": fields[3] if len(fields) > 3 else "",
                "ratio": parse_ratio(fields[4]) if len(fields) > 4 else "",
                "bed_strand": fields[5] if len(fields) > 5 and fields[5] in ["+", "-"] else "",
            }
            site_index += 1


def build_binned_index(position_index, bin_size=100000):
    binned = defaultdict(lambda: defaultdict(list))
    for chrom, intervals in position_index.items():
        for interval in intervals:
            for bin_id in range(interval[0] // bin_size, interval[1] // bin_size + 1):
                binned[chrom][bin_id].append(interval)
    return binned


def candidate_intervals(site, binned_index, bin_size=100000):
    chrom = site["chrom"]
    pos = site["position"]
    intervals = binned_index.get(chrom, {}).get(pos // bin_size, [])
    return [iv for iv in intervals if iv[0] <= pos < iv[1]]


def reverse_complement(seq):
    return seq.translate(str.maketrans("ATGCN", "TACGN"))[::-1]


def extract_sequence_context(fasta_file, chrom, pos, strand, window=2):
    try:
        seq = fasta_file.fetch(chrom, max(0, pos - window), pos + window + 1).upper()
        if len(seq) != 2 * window + 1:
            return None
        center = len(seq) // 2
        if strand == "+":
            return seq if seq[center] == "A" else None
        rc = reverse_complement(seq)
        return rc if rc[center] == "A" else None
    except Exception:
        return None


def extract_3mer_motif(sequence):
    if not sequence or len(sequence) < 5:
        return None, False
    motif = sequence[1:4]
    if len(motif) != 3 or motif[1] != "A":
        return None, False
    if not all(b in "ATGC" for b in motif):
        return None, False
    return motif, True


def classify_motif_simple(sequence):
    if not sequence or len(sequence) < 5:
        return "unknown", sequence
    motif = sequence[1:4]
    if len(motif) != 3 or motif[1] != "A":
        return "not_A_centered", sequence
    if motif in ["AAC", "GAC"]:
        return "RAC", motif
    if motif == "GAT":
        return "GAT", motif
    return "others", motif


def annotate_motif(site, genome, assigned_strand, motif_window=2):
    strand_order = []
    if assigned_strand in ["+", "-"]:
        strand_order.append(assigned_strand)
    if site["bed_strand"] in ["+", "-"] and site["bed_strand"] not in strand_order:
        strand_order.append(site["bed_strand"])
    for fallback in ["+", "-"]:
        if fallback not in strand_order:
            strand_order.append(fallback)
    for strand in strand_order:
        context = extract_sequence_context(genome, site["chrom"], site["position"], strand, window=motif_window)
        if not context:
            continue
        motif, is_valid = extract_3mer_motif(context)
        motif_type, motif_seq = classify_motif_simple(context)
        return strand, motif_seq or "", motif_type, context, ("" if is_valid else "motif_failed")
    return assigned_strand, "", "unknown", "", "motif_failed"


def classify_site_against_model(site, model):
    tx_pos, region = genomic_to_transcript_pos(site["position"], model)
    if tx_pos is not None:
        status = "noncoding" if region in ("noncoding", "lncrna_exon") else "annotated"
        return tx_pos, region, status
    return "", "intron", "intron"


def make_annotation_candidate(model, tx_pos, region, status, overlap_count):
    return {
        "assigned_strand": model.strand,
        "region": region,
        "gene_biotype": getattr(model, "gene_biotype", "") or "",
        "gene_id": model.gene_id,
        "gene_name": model.gene_name,
        "transcript_id": model.tid,
        "transcript_position": tx_pos,
        "overlap_count": overlap_count,
        "annotation_status": status,
    }


def best_candidate(site, candidates):
    if not candidates:
        return None
    bed_strand = site["bed_strand"]

    def sort_key(c):
        strand_penalty = 0 if not bed_strand or c["assigned_strand"] == bed_strand else 1
        has_name_penalty = 0 if c["gene_name"] else 1
        return (strand_penalty, REGION_PRIORITY.get(c["region"], 99), has_name_penalty,
                c["gene_id"] or "", c["transcript_id"] or "")

    return sorted(candidates, key=sort_key)[0]


def annotate_region(site, models, binned_index, overlap_policy="best"):
    intervals = candidate_intervals(site, binned_index)
    if not intervals:
        return [{
            "assigned_strand": site["bed_strand"] or "+",
            "region": "intergenic",
            "gene_biotype": "",
            "gene_id": "", "gene_name": "", "transcript_id": "",
            "transcript_position": "", "overlap_count": 0,
            "annotation_status": "intergenic",
        }]
    candidates = []
    overlap_count = len(intervals)
    for _, _, tid, _ in intervals:
        model = models[tid]
        tx_pos, region, status = classify_site_against_model(site, model)
        candidates.append(make_annotation_candidate(model, tx_pos, region, status, overlap_count))
    if overlap_policy == "all":
        return sorted(candidates, key=lambda c: (REGION_PRIORITY.get(c["region"], 99), c["gene_id"] or "", c["transcript_id"] or ""))
    return [best_candidate(site, candidates)]


def annotate_m6a_sites(genome_path, annotation_path, bed_path, output_path=None,
                       annotation_format="auto", motif_window=2, overlap_policy="best",
                       verbose=True):
    import pysam

    fmt = infer_annotation_format(annotation_path, annotation_format)
    models = parse_annotation(annotation_path, fmt=fmt)
    position_index = build_position_index(models)
    binned_index = build_binned_index(position_index)

    if verbose:
        print(f"Genome: {genome_path}")
        print(f"Annotation: {annotation_path} ({fmt})")
        print(f"BED: {bed_path}")
        print(f"Transcripts: {len(models)}")

    genome = pysam.FastaFile(str(Path(genome_path).expanduser()))
    rows = []
    try:
        for site in iter_bed_sites(str(Path(bed_path).expanduser())):
            for annotation in annotate_region(site, models, binned_index, overlap_policy=overlap_policy):
                motif_strand, motif, motif_type, context, motif_status = annotate_motif(
                    site, genome, annotation["assigned_strand"], motif_window=motif_window)
                status = annotation["annotation_status"]
                if motif_status and status == "annotated":
                    status = motif_status
                rows.append({
                    **site,
                    **annotation,
                    "assigned_strand": motif_strand or annotation["assigned_strand"],
                    "motif": motif,
                    "motif_type": motif_type,
                    "sequence_context": context,
                    "annotation_status": status,
                })
    finally:
        genome.close()

    if output_path:
        with open(output_path, "w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=OUTPUT_COLUMNS, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    if verbose:
        print(f"Annotated rows: {len(rows):,}")
        if output_path:
            print(f"Output: {output_path}")
    return rows
# ── END COPIED CODE ──────────────────────────────────────────


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description="Per-site modification annotation")
    p.add_argument("--genome", required=True, help="Genome FASTA (indexed with samtools faidx)")
    p.add_argument("--annotation", required=True, help="GTF or GFF3 annotation")
    p.add_argument("--bed", required=True, help="Modification sites BED6")
    p.add_argument("--output", required=True, help="Annotated per-site TSV output")
    p.add_argument("--fmt", choices=["auto", "gtf", "gff"], default="auto", help="Annotation format [auto]")
    p.add_argument("--overlap-policy", choices=["best", "all"], default="best",
                   help="best = one transcript per site; all = all overlapping transcripts [best]")
    p.add_argument("--motif-window", type=int, default=2, help="Bases each side for motif context [2]")
    p.add_argument("--mod-type", default="m6A", help="Modification type label [m6A]")
    args = p.parse_args()
    annotate_m6a_sites(args.genome, args.annotation, args.bed, output_path=args.output,
                       annotation_format=args.fmt, motif_window=args.motif_window,
                       overlap_policy=args.overlap_policy, verbose=True)
