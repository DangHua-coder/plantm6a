#!/usr/bin/env python3
"""
pm6a_ejc.py — Exon-junction-exon triplet enrichment analysis and visualization

USAGE
    python pm6a_ejc.py triplet --annotation transcripts.bed12 --bed sites.bed6 --output prefix [opts]
    python pm6a_ejc.py batch   --bed12-dir DIR --bed6-dir DIR --output-dir DIR [opts]
    python pm6a_ejc.py plot    --internal file.txt --last file.txt --species-name NAME --output-dir DIR [opts]

INPUTS
    triplet/batch: BED12 annotation + BED6 modification sites
    plot:          *_internal_junctions.txt and *_last_junctions.txt from triplet/batch

OUTPUTS
    triplet: <prefix>_internal_junctions.txt, <prefix>_last_junctions.txt
    plot:    5 SVG figures per species

PYTHON DEPENDENCIES
    numpy>=1.21, pandas>=1.3, matplotlib>=3.5, scipy>=1.7

EXTERNAL TOOL DEPENDENCIES
    none

NOTES
    --window sets bin size in bp. Default 50 for batch, 10 for single triplet.
"""

# -- COPIED FROM plantm6a -----------------------------------------------------
import bisect
import math
import sys
from collections import defaultdict
from pathlib import Path

DEFAULT_EJC_SPECIES_MAP = {
    "human":       ("Homo_sapiens.GRCh38.115.bed12", "human_ratioover0.1.bed6"),
    "arabidopsis": ("TAIR10.release55.bed12", "Col_seedling7days_mR_coverageover20_ratioover0.1.bed6"),
    "rice":        ("IRGSP-1.0.release57.bed12", "Nip_7daysseddlings_cam_mR_coverageover20_ratioover0.1.bed6"),
    "maize":       ("Zm-B73-REFERENCE-NAM-5.0.release55.bed12", "B73_cam_mR_variety_coverageover20_ratioover0.1.bed6"),
    "soybean":     ("Glycine_max_v2.1.release55.bed12", "W82_cam_mR_variety_coverageover20_ratioover0.1.bed6"),
    "tomato":      ("SL3.0.release57.bed12", "tomato_cam_mR_variety_coverageover20_ratioover0.1_fixed.bed6"),
    "tobacco":     ("NbT2T.annot.bed12", "Tobacco_cam_mR_variety_coverageover20_ratioover0.1.bed6"),
    "potato":      ("A157.bed12", "Cam_Potato_32L_A157_leaf_coverageover20_ratioover0.1.bed6"),
    "cucumber":    ("ChineseLong_v3.bed12", "cucumber_mR_coverageover20_ratioover0.1_fixed.bed6"),
    "marchantia":  ("MpTak2_v7.1.fa.pseudo_label.bed12", "Marchantia_mR_coverageover20_ratioover0.1.bed6"),
    "chlamydomonas": ("GCF_000002595.2_Chlamydomonas_reinhardtii_v5.5_genomic.bed12", "AlageWT_mR_coverageover20_ratioover0.1_fixed.bed6"),
    "fly":         ("BDGP6.32.release110.bed12", "Fly_merge_all_sort_coverageover20_ratioover0.1.bed6"),
}


class ExonJunctionTripletAnalyzer:
    def __init__(self, window_size=10, upstream_range=500, downstream_range=500):
        self.window_size = window_size
        self.upstream_range = upstream_range
        self.downstream_range = downstream_range
        self.internal_m6a = defaultdict(int)
        self.internal_coverage = defaultdict(int)
        self.last_m6a = defaultdict(int)
        self.last_coverage = defaultdict(int)
        self.stats = {"total_genes": 0, "internal_junctions": 0, "last_junctions": 0, "skipped_single_exon": 0}

    def parse_bed12_line(self, line):
        fields = line.strip().split("\t")
        if len(fields) < 12:
            return None
        chrom = fields[0]
        tx_start = int(fields[1])
        strand = fields[5]
        exon_count = int(fields[9])
        exon_sizes = [int(x) for x in fields[10].rstrip(",").split(",") if x]
        exon_starts = [int(x) for x in fields[11].rstrip(",").split(",") if x]
        gene_id = fields[3]
        exons = [(tx_start + exon_starts[i], tx_start + exon_starts[i] + exon_sizes[i]) for i in range(exon_count)]
        return {"chrom": chrom, "strand": strand, "exons": exons, "gene_id": gene_id, "exon_count": exon_count}

    def extract_junction_triplets(self, gene_info):
        exons = gene_info["exons"]
        strand = gene_info["strand"]
        if len(exons) < 2:
            return []
        triplets = []
        for i in range(len(exons) - 1):
            is_last = (i == len(exons) - 2) if strand == "+" else (i == 0)
            triplets.append({
                "upstream_exon": exons[i],
                "downstream_exon": exons[i + 1],
                "junction_pos": [exons[i][1], exons[i + 1][0]],
                "is_last": is_last,
                "strand": strand,
            })
        return triplets

    def map_position_to_bin(self, genomic_pos, junction_pos, strand):
        if genomic_pos >= junction_pos[1]:
            relative_pos = genomic_pos - junction_pos[1]
        elif genomic_pos <= junction_pos[0]:
            relative_pos = genomic_pos - junction_pos[0]
        else:
            relative_pos = 0
        if strand == "-":
            relative_pos = -relative_pos
        return math.floor(relative_pos / self.window_size)

    def process_triplet(self, triplet, m6a_sites, is_internal):
        upstream_exon = triplet["upstream_exon"]
        downstream_exon = triplet["downstream_exon"]
        junction_pos = triplet["junction_pos"]
        strand = triplet["strand"]
        m6a_dict = self.internal_m6a if is_internal else self.last_m6a
        coverage_dict = self.internal_coverage if is_internal else self.last_coverage
        for m6a_pos in m6a_sites:
            if (abs(upstream_exon[0] - m6a_pos) + abs(m6a_pos - upstream_exon[1]) == abs(upstream_exon[0] - upstream_exon[1])
                    or abs(downstream_exon[0] - m6a_pos) + abs(m6a_pos - downstream_exon[1]) == abs(downstream_exon[0] - downstream_exon[1])):
                bin_idx = self.map_position_to_bin(m6a_pos, junction_pos, strand)
                m6a_dict[bin_idx] += 1
        for exon in [upstream_exon, downstream_exon]:
            for pos in range(exon[0], exon[1]):
                coverage_dict[self.map_position_to_bin(pos, junction_pos, strand)] += 1 / self.window_size

    def load_m6a_sites(self, bed6_file):
        m6a_dict = defaultdict(list)
        print(f"Loading m6A sites from {bed6_file}...", file=sys.stderr)
        with open(bed6_file) as f:
            for line in f:
                fields = line.strip().split("\t")
                if len(fields) < 6:
                    continue
                m6a_dict[fields[0]].append(int(fields[1]))
        for chrom in m6a_dict:
            m6a_dict[chrom].sort()
        total = sum(len(v) for v in m6a_dict.values())
        print(f"Loaded {total} sites from {len(m6a_dict)} chromosomes", file=sys.stderr)
        return m6a_dict

    def analyze(self, bed12_file, bed6_file):
        m6a_dict = self.load_m6a_sites(bed6_file)
        with open(bed12_file) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                gene_info = self.parse_bed12_line(line)
                if not gene_info:
                    continue
                self.stats["total_genes"] += 1
                if gene_info["exon_count"] < 2:
                    self.stats["skipped_single_exon"] += 1
                    continue
                if self.stats["total_genes"] % 5000 == 0:
                    print(f"  Processed {self.stats['total_genes']} genes...", file=sys.stderr)
                triplets = self.extract_junction_triplets(gene_info)
                m6a_sites = m6a_dict.get(gene_info["chrom"], [])
                for triplet in triplets:
                    is_internal = not triplet["is_last"]
                    self.process_triplet(triplet, m6a_sites, is_internal)
                    if is_internal:
                        self.stats["internal_junctions"] += 1
                    else:
                        self.stats["last_junctions"] += 1
        print(f"\nTotal genes: {self.stats['total_genes']}", file=sys.stderr)
        print(f"Internal junctions: {self.stats['internal_junctions']}", file=sys.stderr)
        print(f"Last junctions: {self.stats['last_junctions']}", file=sys.stderr)

    def calculate_metrics(self, m6a_dict, coverage_dict):
        results = []
        for bin_idx in sorted(set(list(m6a_dict.keys()) + list(coverage_dict.keys()))):
            m6a_level = m6a_dict.get(bin_idx, 0)
            coverage = coverage_dict.get(bin_idx, 0)
            results.append({
                "bin": bin_idx,
                "distance_from_junction": bin_idx * self.window_size,
                "m6a_level": m6a_level,
                "coverage": coverage,
                "m6a_density": m6a_level / self.window_size if self.window_size > 0 else 0,
                "m6a_likelihood": m6a_level / coverage if coverage > 0 else 0,
            })
        return results

    def write_output(self, output_prefix):
        Path(output_prefix).parent.mkdir(parents=True, exist_ok=True)
        internal_results = self.calculate_metrics(self.internal_m6a, self.internal_coverage)
        internal_file = f"{output_prefix}_internal_junctions.txt"
        self._write_metrics(internal_file, internal_results)
        last_results = self.calculate_metrics(self.last_m6a, self.last_coverage)
        last_file = f"{output_prefix}_last_junctions.txt"
        self._write_metrics(last_file, last_results)
        print(f"\nResults:\n  {internal_file}\n  {last_file}", file=sys.stderr)
        return internal_file, last_file

    @staticmethod
    def _write_metrics(output_file, results):
        with open(output_file, "w") as f:
            f.write("bin\tdistance_from_junction\tm6a_level\tcoverage\tm6a_density\tm6a_likelihood\n")
            for item in results:
                f.write(f"{item['bin']}\t{item['distance_from_junction']}\t{item['m6a_level']}\t"
                        f"{item['coverage']}\t{item['m6a_density']:.6f}\t{item['m6a_likelihood']:.6f}\n")


def run_ejc_triplet(annotation_bed12, m6a_bed6, output_prefix, window_size=10, upstream_range=500, downstream_range=500):
    analyzer = ExonJunctionTripletAnalyzer(window_size=window_size, upstream_range=upstream_range, downstream_range=downstream_range)
    analyzer.analyze(annotation_bed12, m6a_bed6)
    internal_file, last_file = analyzer.write_output(output_prefix)
    return {"internal_file": internal_file, "last_file": last_file, "stats": analyzer.stats}


def run_ejc_batch(bed12_dir, bed6_dir, output_dir, species_map=None, species=None,
                  window_size=50, upstream_range=500, downstream_range=500, strict=False):
    species_map = species_map or DEFAULT_EJC_SPECIES_MAP
    selected = set(species) if species else set(species_map)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    results = {}
    for sp in sorted(species_map):
        if sp not in selected:
            continue
        bed12_file, bed6_file = species_map[sp]
        bed12_path = Path(bed12_dir) / bed12_file
        bed6_path = Path(bed6_dir) / bed6_file
        print(f"Processing: {sp}", file=sys.stderr)
        if not bed12_path.is_file():
            if strict:
                raise FileNotFoundError(f"Annotation not found: {bed12_path}")
            print(f"  ERROR: Annotation not found: {bed12_path}", file=sys.stderr)
            results[sp] = {"status": "missing_annotation"}
            continue
        if not bed6_path.is_file():
            if strict:
                raise FileNotFoundError(f"m6A file not found: {bed6_path}")
            print(f"  ERROR: m6A file not found: {bed6_path}", file=sys.stderr)
            results[sp] = {"status": "missing_m6a"}
            continue
        result = run_ejc_triplet(str(bed12_path), str(bed6_path), str(output_dir / sp),
                                  window_size=window_size, upstream_range=upstream_range, downstream_range=downstream_range)
        result["status"] = "completed"
        results[sp] = result
        print(f"  Completed: {sp}", file=sys.stderr)
    return results


def parse_species_map_file(path):
    species_map = {}
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                raise ValueError("Species map rows must have: species<TAB>bed12_file<TAB>bed6_file")
            species_map[parts[0]] = (parts[1], parts[2])
    return species_map


def _smooth_line(y_values, line_method="smooth", smooth_window=21, smooth_polyorder=2):
    import numpy as np
    y = np.asarray(y_values, dtype=float)
    if line_method == "raw" or len(y) < 5:
        return y
    window = int(smooth_window)
    if window % 2 == 0:
        window += 1
    window = min(window, len(y) if len(y) % 2 == 1 else len(y) - 1)
    min_w = smooth_polyorder + 3 if (smooth_polyorder + 3) % 2 == 1 else smooth_polyorder + 4
    if window < min_w:
        return y
    try:
        from scipy.signal import savgol_filter
        smoothed = savgol_filter(y, window_length=window, polyorder=smooth_polyorder)
    except Exception:
        pad = window // 2
        padded = np.pad(y, (pad, pad), mode="edge")
        smoothed = np.convolve(padded, np.ones(window) / window, mode="valid")
    upper_bound = None
    if upper_bound is None:
        return np.clip(smoothed, 0, None)
    return np.clip(smoothed, 0, upper_bound)


def plot_ejc_triplet(internal_file, last_file, species_name, output_dir=".", x_limit=1000, line_method="smooth", smooth_window=21):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd

    def _load(path):
        data = pd.read_csv(path, sep="\t")
        data = data[(data["distance_from_junction"] >= -x_limit) & (data["distance_from_junction"] <= x_limit)].copy()
        data["se"] = np.sqrt(data["m6a_likelihood"] * (1 - data["m6a_likelihood"]) / data["coverage"].clip(lower=1))
        data["ci_lower"] = (data["m6a_likelihood"] - 1.96 * data["se"]).clip(lower=0)
        data["ci_upper"] = data["m6a_likelihood"] + 1.96 * data["se"]
        return data

    def _style(ax, title, ylabel):
        ax.axvline(x=0, linestyle="--", color="black", linewidth=0.5)
        ax.set_xlim(-x_limit, x_limit)
        ax.set_title(title, fontsize=11, fontstyle="italic")
        ax.set_xlabel("Distance to exon junction", fontsize=10)
        ax.set_ylabel(ylabel, fontsize=10)
        ax.grid(True, which="major", color="0.90", linewidth=0.3)
        for spine in ax.spines.values():
            spine.set_visible(True); spine.set_linewidth(0.5)

    int_data = _load(internal_file)
    last_data = _load(last_file)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = []

    plt.style.use("seaborn-v0_8-whitegrid")

    for data, label, color in [(int_data, "Internal", "#2C3E50"), (last_data, "Last", "#E74C3C")]:
        pass  # combined below

    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    for ax, data, label, color in zip(axes, [int_data, last_data], ["Internal", "Last"], ["#2C3E50", "#E74C3C"]):
        x = data["distance_from_junction"].to_numpy(dtype=float)
        y = _smooth_line(data["m6a_level"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window)
        ax.plot(x, y, color=color, linewidth=0.8)
        _style(ax, f"{species_name} - {label} Junctions", "m6A level")
    fig.suptitle(f"{species_name} - m6A Level", fontsize=14, fontweight="bold")
    fig.tight_layout()
    path = output_dir / f"{species_name}_junction_m6a_level.svg"
    fig.savefig(path, format="svg", bbox_inches="tight")
    outputs.append(str(path)); print(f"  {path}"); plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 5))
    for ax, data, label, color, fill in zip(axes, [int_data, last_data], ["Internal", "Last"], ["#2C3E50", "#E74C3C"], ["#3498DB", "#E67E22"]):
        x = data["distance_from_junction"].to_numpy(dtype=float)
        y = _smooth_line(data["m6a_likelihood"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        lower = _smooth_line(data["ci_lower"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        upper = _smooth_line(data["ci_upper"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        ax.fill_between(x, lower, upper, color=fill, alpha=0.3, linewidth=0)
        ax.plot(x, y, color=color, linewidth=0.8)
        _style(ax, f"{species_name} - {label} Junctions", "m6A likelihood")
    fig.suptitle(f"{species_name} - m6A Likelihood", fontsize=14, fontweight="bold")
    fig.tight_layout()
    path = output_dir / f"{species_name}_junction_m6a_likelihood.svg"
    fig.savefig(path, format="svg", bbox_inches="tight")
    outputs.append(str(path)); print(f"  {path}"); plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for ax, data, label, color in zip([axes[0,0], axes[0,1]], [int_data, last_data], ["Internal", "Last"], ["#2C3E50", "#E74C3C"]):
        x = data["distance_from_junction"].to_numpy(dtype=float)
        y = _smooth_line(data["m6a_level"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window)
        ax.plot(x, y, color=color, linewidth=0.8); _style(ax, f"{species_name} - {label} Junctions", "m6A level")
    for ax, data, label, color, fill in zip([axes[1,0], axes[1,1]], [int_data, last_data], ["Internal", "Last"], ["#2C3E50", "#E74C3C"], ["#3498DB", "#E67E22"]):
        x = data["distance_from_junction"].to_numpy(dtype=float)
        y = _smooth_line(data["m6a_likelihood"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        lower = _smooth_line(data["ci_lower"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        upper = _smooth_line(data["ci_upper"].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=1)
        ax.fill_between(x, lower, upper, color=fill, alpha=0.3, linewidth=0); ax.plot(x, y, color=color, linewidth=0.8)
        _style(ax, f"{species_name} - {label} Junctions", "m6A likelihood")
    fig.suptitle(f"{species_name} - Junction m6A Analysis", fontsize=16, fontweight="bold"); fig.tight_layout()
    path = output_dir / f"{species_name}_junction_combined.svg"
    fig.savefig(path, format="svg", bbox_inches="tight")
    outputs.append(str(path)); print(f"  {path}"); plt.close(fig)

    for metric, ylabel, suffix in [("m6a_level", "m6A level", "level_comparison"), ("m6a_likelihood", "m6A likelihood", "likelihood_comparison")]:
        fig, ax = plt.subplots(figsize=(8, 6))
        for data, label, color in [(int_data, "Internal", "#3498DB"), (last_data, "Last", "#E74C3C")]:
            x = data["distance_from_junction"].to_numpy(dtype=float)
            y = _smooth_line(data[metric].to_numpy(dtype=float), line_method=line_method, smooth_window=smooth_window, upper_bound=(1 if metric == "m6a_likelihood" else None))
            ax.plot(x, y, color=color, linewidth=1, label=label)
        _style(ax, f"{species_name} - {ylabel} Comparison", ylabel)
        ax.legend(title="Junction Type", loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=2)
        fig.tight_layout()
        path = output_dir / f"{species_name}_{suffix}.svg"
        fig.savefig(path, format="svg", bbox_inches="tight")
        outputs.append(str(path)); print(f"  {path}"); plt.close(fig)

    return outputs


def _smooth_line(y_values, line_method="smooth", smooth_window=21, smooth_polyorder=2, upper_bound=None):
    import numpy as np
    y = np.asarray(y_values, dtype=float)
    if line_method == "raw" or len(y) < 5:
        return y
    window = int(smooth_window)
    if window % 2 == 0:
        window += 1
    window = min(window, len(y) if len(y) % 2 == 1 else len(y) - 1)
    min_w = smooth_polyorder + 3 if (smooth_polyorder + 3) % 2 == 1 else smooth_polyorder + 4
    if window < min_w:
        return y
    try:
        from scipy.signal import savgol_filter
        smoothed = savgol_filter(y, window_length=window, polyorder=smooth_polyorder)
    except Exception:
        pad = window // 2
        padded = np.pad(y, (pad, pad), mode="edge")
        smoothed = np.convolve(padded, np.ones(window) / window, mode="valid")
    if upper_bound is None:
        return np.clip(smoothed, 0, None)
    return np.clip(smoothed, 0, upper_bound)
# -- END COPIED CODE ----------------------------------------------------------


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description="EJC triplet m6A enrichment analysis")
    sub = p.add_subparsers(dest="cmd", required=True)

    t = sub.add_parser("triplet", help="Single-species EJC triplet analysis")
    t.add_argument("--annotation", "-a", required=True, help="BED12 transcript annotation")
    t.add_argument("--bed", "--m6a", "-m", dest="bed", required=True, help="BED6 modification sites")
    t.add_argument("--output", "-o", required=True, help="Output prefix")
    t.add_argument("--window", "-w", type=int, default=10, help="Bin window size in bp [10]")
    t.add_argument("--upstream", "-u", type=int, default=500)
    t.add_argument("--downstream", "-d", type=int, default=500)

    b = sub.add_parser("batch", help="Multi-species batch EJC analysis")
    b.add_argument("--bed12-dir", required=True, help="Directory with BED12 annotation files")
    b.add_argument("--bed6-dir", required=True, help="Directory with BED6 modification files")
    b.add_argument("--output-dir", required=True, help="Output directory")
    b.add_argument("--map-file", help="TSV: species<TAB>bed12_file<TAB>bed6_file")
    b.add_argument("--species", nargs="+", help="Subset of species names")
    b.add_argument("--window", type=int, default=50)
    b.add_argument("--upstream", type=int, default=500)
    b.add_argument("--downstream", type=int, default=500)
    b.add_argument("--strict", action="store_true")
    b.add_argument("--summary", help="Optional TSV summary output")

    pl = sub.add_parser("plot", help="Draw EJC figures from junction txt files")
    pl.add_argument("--internal", required=True, help="*_internal_junctions.txt file")
    pl.add_argument("--last", required=True, help="*_last_junctions.txt file")
    pl.add_argument("--species-name", required=True, help="Species label for titles and filenames")
    pl.add_argument("--output-dir", required=True, help="Output directory for SVG files")
    pl.add_argument("--x-limit", type=int, default=1000)
    pl.add_argument("--line-method", choices=["smooth", "raw"], default="smooth")
    pl.add_argument("--smooth-window", type=int, default=21)

    args = p.parse_args()

    if args.cmd == "triplet":
        run_ejc_triplet(args.annotation, args.bed, args.output,
                        window_size=args.window, upstream_range=args.upstream, downstream_range=args.downstream)
    elif args.cmd == "batch":
        species_map = parse_species_map_file(args.map_file) if args.map_file else DEFAULT_EJC_SPECIES_MAP
        results = run_ejc_batch(args.bed12_dir, args.bed6_dir, args.output_dir,
                                species_map=species_map, species=args.species,
                                window_size=args.window, upstream_range=args.upstream,
                                downstream_range=args.downstream, strict=args.strict)
        if args.summary:
            import csv
            Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
            with open(args.summary, "w", newline="") as out:
                writer = csv.writer(out, delimiter="\t")
                writer.writerow(["species", "status", "total_genes", "internal_junctions", "last_junctions"])
                for sp, info in sorted(results.items()):
                    stats = info.get("stats", {})
                    writer.writerow([sp, info.get("status", "unknown"), stats.get("total_genes", ""),
                                     stats.get("internal_junctions", ""), stats.get("last_junctions", "")])
    elif args.cmd == "plot":
        plot_ejc_triplet(args.internal, args.last, args.species_name,
                         output_dir=args.output_dir, x_limit=args.x_limit,
                         line_method=args.line_method, smooth_window=args.smooth_window)
