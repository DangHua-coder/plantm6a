#!/usr/bin/env python3
"""
pm6a_metagene.py — Metagene profile binning and plotting

USAGE
    python pm6a_metagene.py bin  --bed sites.bed6 --annotation transcripts.bed12 --output bins.tsv [options]
    python pm6a_metagene.py plot --input bins.tsv --output-dir figures/ --labels "Sample1" [options]

INPUTS (bin)
    --bed         BED6 modification sites
    --annotation  BED12 transcript annotation

INPUTS (plot)
    --input       Region-bin table from the bin subcommand

OUTPUTS
    bin:  region-bin TSV (3 columns: region, weighted_position, value)
    plot: PDF, PNG, SVG metagene profile figures

PYTHON DEPENDENCIES
    numpy>=1.21, pandas>=1.3, matplotlib>=3.5, scipy>=1.7

EXTERNAL TOOL DEPENDENCIES
    bedtools (intersectBed must be on PATH)

NOTES
    Use --strand for strand-specific intersection.
    Use --loc to count peak locations (recommended for single-base data).
    --bin sets the number of bins per region (default 100).
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import math, os, subprocess, sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REGION_TYPES = ["UTR5", "CDS", "UTR3", "exonFirst", "exonInternal", "exonLast", "mRNAIntron", "ncRNAIntron"]

def mean(data): return sum(data) / len(data) if data else 0
def _parse_int_list(value): return [int(x) for x in value.rstrip(",").split(",") if x]

def calculate_weights(annot_file):
    mRNA_num = ncRNA_num = 0
    UTR5_sizes = []; CDS_sizes = []; UTR3_sizes = []
    exon_first_sizes = []; exon_internal_sizes = []; exon_last_sizes = []
    with open(annot_file) as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line: continue
            fields = line.split("\t")
            tx_start = int(fields[1]); tx_strand = fields[5]
            cds_start = int(fields[6]); cds_end = int(fields[7])
            exon_lengths = _parse_int_list(fields[10]); exon_starts = _parse_int_list(fields[11])
            exon_len_sum = sum(exon_lengths)
            if cds_start != cds_end:
                mRNA_num += 1
                left_size_sum = left_UTR_size = 0
                for exon_len, exon_start in zip(exon_lengths, exon_starts):
                    start = tx_start + exon_start; end = start + exon_len
                    if cds_start >= start and cds_start < end:
                        left_UTR_size = left_size_sum + cds_start - start; break
                    left_size_sum += exon_len
                right_size_sum = right_UTR_size = 0
                for i in range(len(exon_lengths) - 1, -1, -1):
                    start = tx_start + exon_starts[i]; end = start + exon_lengths[i]
                    if cds_end > start and cds_end <= end:
                        right_UTR_size = right_size_sum + end - cds_end; break
                    right_size_sum += exon_lengths[i]
                if tx_strand == "+": UTR5_sizes.append(left_UTR_size); UTR3_sizes.append(right_UTR_size)
                elif tx_strand == "-": UTR5_sizes.append(right_UTR_size); UTR3_sizes.append(left_UTR_size)
                CDS_sizes.append(exon_len_sum - left_UTR_size - right_UTR_size)
            else:
                ncRNA_num += 1; exon_num = len(exon_lengths)
                if exon_num == 1: exon_first_sizes.append(exon_lengths[0])
                elif exon_num == 2:
                    if tx_strand == "+": exon_first_sizes.append(exon_lengths[0]); exon_last_sizes.append(exon_lengths[1])
                    elif tx_strand == "-": exon_first_sizes.append(exon_lengths[1]); exon_last_sizes.append(exon_lengths[0])
                else:
                    if tx_strand == "+":
                        exon_first_sizes.append(exon_lengths[0]); exon_last_sizes.append(exon_lengths[-1])
                        exon_internal_sizes.append(exon_len_sum - exon_lengths[0] - exon_lengths[-1])
                    elif tx_strand == "-":
                        exon_first_sizes.append(exon_lengths[-1]); exon_last_sizes.append(exon_lengths[0])
                        exon_internal_sizes.append(exon_len_sum - exon_lengths[0] - exon_lengths[-1])
    mean_UTR5 = mean(UTR5_sizes); mean_CDS = mean(CDS_sizes); mean_UTR3 = mean(UTR3_sizes)
    mean_mRNA = mean_UTR5 + mean_CDS + mean_UTR3
    mean_exon_first = mean(exon_first_sizes); mean_exon_internal = mean(exon_internal_sizes); mean_exon_last = mean(exon_last_sizes)
    mean_ncRNA = mean_exon_first + mean_exon_internal + mean_exon_last or 1
    weights = {
        "UTR5": round(3 * mean_UTR5 / mean_mRNA, 3) if mean_mRNA else 1,
        "CDS": round(3 * mean_CDS / mean_mRNA, 3) if mean_mRNA else 1,
        "UTR3": round(3 * mean_UTR3 / mean_mRNA, 3) if mean_mRNA else 1,
        "exonFirst": round(3 * mean_exon_first / mean_ncRNA, 3),
        "exonInternal": round(3 * mean_exon_internal / mean_ncRNA, 3),
        "exonLast": round(3 * mean_exon_last / mean_ncRNA, 3),
        "mRNAIntron": 1, "ncRNAIntron": 1,
    }
    return weights, mRNA_num, ncRNA_num

def default_weights():
    return {"UTR5": 1, "CDS": 1, "UTR3": 1, "exonFirst": 1, "exonInternal": 1, "exonLast": 1, "mRNAIntron": 1, "ncRNAIntron": 1}

def run_intersect(in_file, annot_file, out_file, strand=False):
    tmp_file = f"{out_file}.tmp"
    awk_cmd = "awk -F '\\t' 'BEGIN {OFS=\"\\t\"} {a=int(($2+$3)/2)+1;print $1,a-1,a,$4,$5,$6}'"
    intersect_cmd = f"intersectBed -a - -b {annot_file} -wb -s" if strand else f"intersectBed -a - -b {annot_file} -wb"
    subprocess.run(f"{awk_cmd} {in_file} | {intersect_cmd} > {tmp_file}", shell=True, check=True)
    return tmp_file

def count_peak_total(in_file):
    with open(in_file) as f: return sum(1 for _ in f)

def count_positions(tmp_file):
    pos_num = defaultdict(int)
    with open(tmp_file) as f:
        for line in f:
            fields = line.strip().split("\t")
            pos_num[fields[0] + fields[2] + fields[5]] += 1
    return pos_num

class RegionBinCalculator:
    def __init__(self, bin_sum, pos_num, peak_sum=0, rpm=False, loc_count=False, loc_pct=False):
        self.bin_sum = bin_sum; self.pos_num = pos_num; self.peak_sum = peak_sum
        self.rpm = rpm; self.loc_count = loc_count; self.loc_pct = loc_pct
        self.region_bin = defaultdict(lambda: defaultdict(float))
    def add_value(self, region, bin_idx, loc, peak_value):
        if self.rpm: self.region_bin[region][bin_idx] += 1e6 / self.peak_sum
        elif self.loc_count:
            if self.loc_pct: self.region_bin[region][bin_idx] += 1 / (self.pos_num[loc] * self.peak_sum)
            else: self.region_bin[region][bin_idx] += 1 / self.pos_num[loc]
        elif self.loc_pct: self.region_bin[region][bin_idx] += peak_value / (self.pos_num[loc] * self.peak_sum)
        else: self.region_bin[region][bin_idx] += peak_value / self.pos_num[loc]

def _process_utr5(peak_pos, tx_start, tx_strand, cds_start, exon_num, exon_lengths, exon_starts, bin_sum):
    pos = size_sum = 0; flag_intron = False; intron_length = 0
    for i in range(len(exon_lengths)):
        start = tx_start + exon_starts[i]; end = start + exon_lengths[i]
        if exon_num > 1 and i < exon_num - 1:
            si = end; ei = tx_start + exon_starts[i + 1]
            if peak_pos <= ei and peak_pos > si:
                pos = peak_pos - si; intron_length = ei - si; flag_intron = True; break
        if peak_pos <= end and peak_pos > start: pos = peak_pos - start + size_sum
        if end <= cds_start: size_sum += exon_lengths[i]
        else: size_sum += cds_start - start; break
    if tx_strand == "+":
        if flag_intron: return pos, math.ceil(pos / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil(pos / size_sum * bin_sum) if size_sum else 0, "UTR5", flag_intron
    if tx_strand == "-":
        if flag_intron: return pos, math.ceil((intron_length - pos + 1) / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil((size_sum - pos + 1) / size_sum * bin_sum) if size_sum else 0, "UTR3", flag_intron
    return 0, 0, None, False

def _process_cds(peak_pos, tx_start, tx_strand, cds_start, cds_end, exon_num, exon_lengths, exon_starts, bin_sum):
    pos = size_sum = 0; flag_intron = False; intron_length = 0
    for i in range(len(exon_lengths)):
        start = tx_start + exon_starts[i]; end = start + exon_lengths[i]
        if exon_num > 1 and i < exon_num - 1:
            si = end; ei = tx_start + exon_starts[i + 1]
            if peak_pos <= ei and peak_pos > si:
                pos = peak_pos - si; intron_length = ei - si; flag_intron = True; break
        if end > cds_start and start < cds_end:
            if start <= cds_start:
                if peak_pos <= end and peak_pos > start: pos = peak_pos - cds_start + size_sum
                size_sum += exon_lengths[i] - (cds_start - start)
            elif end >= cds_end:
                if peak_pos <= end and peak_pos > start: pos = peak_pos - start + size_sum
                size_sum += exon_lengths[i] - (end - cds_end)
            else:
                if peak_pos <= end and peak_pos > start: pos = peak_pos - start + size_sum
                size_sum += exon_lengths[i]
    if tx_strand == "+":
        if flag_intron: return pos, math.ceil(pos / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil(pos / size_sum * bin_sum) if size_sum else 0, "CDS", flag_intron
    if tx_strand == "-":
        if flag_intron: return pos, math.ceil((intron_length - pos + 1) / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil((size_sum - pos + 1) / size_sum * bin_sum) if size_sum else 0, "CDS", flag_intron
    return 0, 0, None, False

def _process_utr3(peak_pos, tx_start, tx_strand, cds_end, exon_num, exon_lengths, exon_starts, bin_sum):
    pos = size_sum = 0; flag_intron = False; intron_length = 0
    for i in range(len(exon_lengths) - 1, -1, -1):
        start = tx_start + exon_starts[i]; end = start + exon_lengths[i]
        if exon_num > 1 and i > 0:
            si = tx_start + exon_starts[i-1] + exon_lengths[i-1]; ei = start
            if peak_pos <= ei and peak_pos > si:
                pos = ei - peak_pos + 1; intron_length = ei - si; flag_intron = True; break
        if peak_pos <= end and peak_pos > start: pos = end - peak_pos + 1 + size_sum
        if start >= cds_end: size_sum += exon_lengths[i]
        else: size_sum += end - cds_end; break
    if tx_strand == "+":
        if flag_intron: return pos, math.ceil((intron_length - pos + 1) / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil((size_sum - pos + 1) / size_sum * bin_sum) if size_sum else 0, "UTR3", flag_intron
    if tx_strand == "-":
        if flag_intron: return pos, math.ceil(pos / intron_length * bin_sum), "mRNAIntron", flag_intron
        return pos, math.ceil(pos / size_sum * bin_sum) if size_sum else 0, "UTR5", flag_intron
    return 0, 0, None, False

def _process_ncrna(peak_pos, tx_start, tx_strand, exon_num, exon_lengths, exon_starts, bin_sum):
    pos = size_sum = 0; flag_intron = False; intron_length = 0; exon_type = None
    for i in range(len(exon_lengths)):
        start = tx_start + exon_starts[i]; end = start + exon_lengths[i]
        if exon_num > 1 and i < exon_num - 1:
            si = end; ei = tx_start + exon_starts[i + 1]
            if peak_pos <= ei and peak_pos > si:
                pos = peak_pos - si; intron_length = ei - si; flag_intron = True; break
        if peak_pos <= end and peak_pos > start:
            pos = peak_pos - start + size_sum
            if exon_num == 1: exon_type = "internal"
            elif exon_num == 2: exon_type = "first" if i == 0 else "last"
            elif i == 0: exon_type = "first"
            elif i == exon_num - 1: exon_type = "last"
            else: exon_type = "internal"
        size_sum += exon_lengths[i]
    if tx_strand == "+":
        if flag_intron: return pos, math.ceil(pos / intron_length * bin_sum), "ncRNAIntron", flag_intron
        b = math.ceil(pos / size_sum * bin_sum) if size_sum else 0
        return pos, b, {"first": "exonFirst", "last": "exonLast"}.get(exon_type, "exonInternal"), flag_intron
    if tx_strand == "-":
        if flag_intron: return pos, math.ceil((intron_length - pos + 1) / intron_length * bin_sum), "ncRNAIntron", flag_intron
        b = math.ceil((size_sum - pos + 1) / size_sum * bin_sum) if size_sum else 0
        return pos, b, {"first": "exonLast", "last": "exonFirst"}.get(exon_type, "exonInternal"), flag_intron
    return 0, 0, None, False

def process_intersection(tmp_file, calculator, bin_nums=None, bin_out_file=None):
    bin_out = open(bin_out_file, "w") if bin_out_file else None
    try:
        with open(tmp_file) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("chrM"): continue
                fields = line.split("\t")
                peak_mid = int(fields[2]); peak_value = float(fields[4]); loc = fields[0] + fields[2] + fields[5]
                tx_start = int(fields[7]); tx_strand = fields[11]
                cds_start = int(fields[12]); cds_end = int(fields[13])
                exon_num = int(fields[15]); exon_lengths = _parse_int_list(fields[16]); exon_starts = _parse_int_list(fields[17])
                if cds_start != cds_end:
                    if peak_mid <= cds_start: _, bin_idx, region, _ = _process_utr5(peak_mid, tx_start, tx_strand, cds_start, exon_num, exon_lengths, exon_starts, calculator.bin_sum)
                    elif peak_mid <= cds_end: _, bin_idx, region, _ = _process_cds(peak_mid, tx_start, tx_strand, cds_start, cds_end, exon_num, exon_lengths, exon_starts, calculator.bin_sum)
                    else: _, bin_idx, region, _ = _process_utr3(peak_mid, tx_start, tx_strand, cds_end, exon_num, exon_lengths, exon_starts, calculator.bin_sum)
                else:
                    _, bin_idx, region, _ = _process_ncrna(peak_mid, tx_start, tx_strand, exon_num, exon_lengths, exon_starts, calculator.bin_sum)
                if region and bin_idx > 0:
                    calculator.add_value(region, bin_idx, loc, peak_value)
                    if bin_nums and bin_idx in bin_nums and bin_out:
                        bin_out.write(f"{bin_idx}\t{region}\t{line}\n")
    finally:
        if bin_out: bin_out.close()

def write_output(output_file, calculator, weights, bin_sum):
    with open(output_file, "w") as f:
        for region in REGION_TYPES:
            for j in range(1, bin_sum + 1):
                value = calculator.region_bin[region].get(j, 0)
                if region == "UTR5": wp = weights["UTR5"] * j
                elif region == "CDS": wp = weights["CDS"] * j + weights["UTR5"] * bin_sum
                elif region == "UTR3": wp = weights["UTR3"] * j + weights["UTR5"] * bin_sum + weights["CDS"] * bin_sum
                elif region == "exonFirst": wp = weights["exonFirst"] * j
                elif region == "exonInternal": wp = weights["exonInternal"] * j + weights["exonFirst"] * bin_sum
                elif region == "exonLast": wp = weights["exonLast"] * j + weights["exonFirst"] * bin_sum + weights["exonInternal"] * bin_sum
                else: wp = j
                f.write(f"{region}\t{wp}\t{value}\n")

def run_region2bin(input_bed, annotation_bed12, output_file, keep_tmp=False, strand=False,
                   len_scale=False, loc=False, pct=False, rpm=False, bin_sum=100,
                   bin_numbers=None, bin_output_file=None):
    if rpm and (loc or pct): raise ValueError("rpm is mutually exclusive with loc and pct")
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    weights = calculate_weights(annotation_bed12)[0] if len_scale else default_weights()
    tmp_file = run_intersect(input_bed, annotation_bed12, output_file, strand)
    peak_sum = count_peak_total(input_bed) if pct or rpm else 0
    pos_num = count_positions(tmp_file)
    calc = RegionBinCalculator(bin_sum=bin_sum, pos_num=pos_num, peak_sum=peak_sum, rpm=rpm, loc_count=loc, loc_pct=pct)
    bin_nums = set(int(x) for x in bin_numbers.split(",")) if isinstance(bin_numbers, str) else bin_numbers
    process_intersection(tmp_file, calc, bin_nums, bin_output_file)
    write_output(output_file, calc, weights, bin_sum)
    if not keep_tmp: os.remove(tmp_file)
    return output_file

def compute_density(x_data, adjust=0.5):
    from scipy.stats import gaussian_kde
    if len(x_data) < 2: return np.array([]), np.array([])
    std = np.std(x_data, ddof=1); n = len(x_data)
    bw = std * (n ** (-1/5)) * adjust
    if bw <= 0: bw = 0.1
    kde = gaussian_kde(x_data, bw_method=bw / std if std > 0 else 0.1)
    x_min, x_max = x_data.min(), x_data.max(); x_range = x_max - x_min
    x_eval = np.linspace(x_min - 0.1 * x_range, x_max + 0.1 * x_range, 512)
    return x_eval, kde(x_eval)

def expand_bin_data(bin_positions, bin_values):
    counts = np.maximum(np.round(bin_values).astype(int), 0)
    return np.repeat(bin_positions, counts)

def smooth_plot_line(y_values, line_method="smooth", smooth_window=31, smooth_polyorder=2):
    y = np.asarray(y_values, dtype=float)
    if line_method == "raw" or len(y) < 5: return y
    window = int(smooth_window)
    if window % 2 == 0: window += 1
    window = min(window, len(y) if len(y) % 2 == 1 else len(y) - 1)
    min_w = smooth_polyorder + 3 if (smooth_polyorder + 3) % 2 == 1 else smooth_polyorder + 4
    if window < min_w: return y
    try:
        from scipy.signal import savgol_filter
        return np.clip(savgol_filter(y, window_length=window, polyorder=smooth_polyorder), 0, None)
    except Exception:
        pad = window // 2
        padded = np.pad(y, (pad, pad), mode="edge")
        return np.clip(np.convolve(padded, np.ones(window) / window, mode="valid"), 0, None)

def plot_metagene(bin_file, output_dir, labels, adjust=0.5, line_method="smooth", smooth_window=31):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    if isinstance(labels, str): labels = labels.split(",")
    metagene = pd.read_csv(bin_file, sep="\t", header=None)
    output_dir = Path(output_dir); output_dir.mkdir(parents=True, exist_ok=True)
    colors = plt.cm.tab10.colors
    plt.style.use("seaborn-v0_8-whitegrid")
    plt.rcParams.update({"font.size": 10, "axes.grid": False})
    fig, axes = plt.subplots(2, 1, figsize=(4, 6))
    for panel_idx, (data_slice, label_texts, boundaries, title) in enumerate([
        (metagene.iloc[0:300], ["5' UTR", "CDS", "3' UTR"], [99, 199], "mRNA Metagene Profile"),
        (metagene.iloc[300:600], ["First exon", "Internal exon", "Last exon"], [399, 499], "ncRNA Metagene Profile"),
    ]):
        ax = axes[panel_idx]
        bin_positions = data_slice.iloc[:, 1].values
        b1_end = metagene.iloc[boundaries[0], 1]; b2_end = metagene.iloc[boundaries[1], 1]
        b3_end = data_slice.iloc[-1, 1]
        y_max_all = 0; density_data = []
        for i, label in enumerate(labels):
            col_idx = 2 + i
            if col_idx >= metagene.shape[1]: continue
            expanded = expand_bin_data(bin_positions, data_slice.iloc[:, col_idx].values)
            if len(expanded) < 2: continue
            x_d, y_d = compute_density(expanded, adjust)
            y_max_all = max(y_max_all, y_d.max())
            density_data.append((x_d, y_d, label, colors[i % len(colors)]))
        for x_d, y_d, label, color in density_data:
            y_p = smooth_plot_line(y_d, line_method=line_method, smooth_window=smooth_window)
            ax.plot(x_d, y_p, color=color, linewidth=1.5, label=label)
            ax.fill_between(x_d, y_p, alpha=0.2, color=color)
        ax.axvline(x=b1_end, color="gray", linestyle="dotted", linewidth=1)
        ax.axvline(x=b2_end, color="gray", linestyle="dotted", linewidth=1)
        ry_min = -y_max_all / 30 if y_max_all else -0.01; ry_max = -y_max_all / 60 if y_max_all else -0.005
        rh = ry_max - ry_min; bry_min = ry_min - rh / 4; bry_max = ry_max + rh / 4
        ax.add_patch(Rectangle((0, ry_min), b1_end, rh, facecolor="black", edgecolor="black", alpha=0.99))
        ax.add_patch(Rectangle((b1_end, bry_min), b2_end - b1_end, bry_max - bry_min, facecolor="gray", edgecolor="black", alpha=0.2))
        ax.add_patch(Rectangle((b2_end, ry_min), b3_end - b2_end, rh, facecolor="black", edgecolor="black", alpha=0.99))
        ty = bry_min + bry_max * 3
        ax.text(b1_end / 2, ty, label_texts[0], ha="center", va="bottom", fontsize=8)
        ax.text((b1_end + b2_end) / 2, ty, label_texts[1], ha="center", va="bottom", fontsize=8)
        ax.text((b2_end + b3_end) / 2, ty, label_texts[2], ha="center", va="bottom", fontsize=8)
        ax.set_title(title, fontsize=10); ax.set_ylabel("Density", fontsize=9)
        ax.set_xlim(0, b3_end); ax.set_ylim(bry_min * 1.5, y_max_all * 1.1 if y_max_all else 1)
        ax.set_xticks([])
        for s in ["top", "right", "bottom"]: ax.spines[s].set_visible(False)
        ax.legend(loc="upper right", fontsize=8, framealpha=0.8)
    plt.tight_layout()
    prefix = "metagene" if len(labels) > 1 else labels[0]
    outputs = []
    for fmt in ["pdf", "png", "svg"]:
        out_f = output_dir / f"{prefix}.{fmt}"
        plt.savefig(out_f, format=fmt, dpi=300, bbox_inches="tight")
        outputs.append(str(out_f))
        print(f"  Saved: {out_f}")
    plt.close()
    return outputs
# ── END COPIED CODE ──────────────────────────────────────────

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Metagene profile binning and plotting")
    sub = p.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("bin", help="Map BED6 peaks to BED12 transcript regions")
    b.add_argument("--bed", "--input", dest="bed", required=True, help="BED6 modification sites")
    b.add_argument("--annotation", required=True, help="BED12 transcript annotation")
    b.add_argument("--output", required=True, help="Output region-bin table TSV")
    b.add_argument("--strand", action="store_true", help="Strand-specific intersection")
    b.add_argument("--loc", action="store_true", help="Count site locations (recommended)")
    b.add_argument("--pct", action="store_true", help="Normalize by total site count")
    b.add_argument("--rpm", action="store_true", help="RPM normalization")
    b.add_argument("--bin", type=int, default=100, dest="bin_sum", help="Bins per region [100]")
    b.add_argument("--len-scale", action="store_true", help="Scale region widths by average length")
    b.add_argument("--keep-tmp", action="store_true", help="Keep intermediate intersect file")

    pl = sub.add_parser("plot", help="Draw metagene profile from region-bin table")
    pl.add_argument("--input", required=True, help="Region-bin table from bin subcommand")
    pl.add_argument("--output-dir", required=True, help="Output directory for figures")
    pl.add_argument("--labels", required=True, help="Comma-separated sample labels")
    pl.add_argument("--adjust", type=float, default=0.5, help="KDE bandwidth adjustment [0.5]")
    pl.add_argument("--line-method", choices=["smooth", "raw"], default="smooth")
    pl.add_argument("--smooth-window", type=int, default=31)

    args = p.parse_args()
    if args.cmd == "bin":
        run_region2bin(args.bed, args.annotation, args.output,
                       keep_tmp=args.keep_tmp, strand=args.strand, len_scale=args.len_scale,
                       loc=args.loc, pct=args.pct, rpm=args.rpm, bin_sum=args.bin_sum)
        print(f"Output: {args.output}")
    else:
        plot_metagene(args.input, args.output_dir, args.labels,
                      adjust=args.adjust, line_method=args.line_method, smooth_window=args.smooth_window)
