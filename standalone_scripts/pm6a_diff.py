#!/usr/bin/env python3
"""
pm6a_diff.py — Differential RNA modification analysis between two conditions

USAGE
    python pm6a_diff.py --wt wt.bed6 --mut mut.bed6 --annotation annotation.gtf --output results/ [options]

INPUTS
    --wt          WT/control BED6 modification sites (single-base or peak, auto-detected)
    --mut         Mutant/treatment BED6 modification sites
    --annotation  GTF or GFF3 annotation

OUTPUTS
    <output>/diff_m6a_all.tsv        All positions with status, ratios, region
    <output>/diff_m6a_by_region.tsv  Counts by region × status
    <output>/diff_m6a_by_gene.tsv    Per-gene site breakdown
    <output>/diff_m6a_summary.tsv    Overall counts
    <output>/go_input/               Gene lists per category for GO enrichment
    <output>/figures/                Distribution and volcano plots (unless --no-plots)

PYTHON DEPENDENCIES
    numpy>=1.21, pandas>=1.3, matplotlib>=3.5, seaborn>=0.11, intervaltree>=3.1 (optional)

EXTERNAL TOOL DEPENDENCIES
    none

NOTES
    Single-base BED: ratio_threshold AND fc_threshold applied for hyper/hypo classification.
    Peak BED (auto-detected when interval width > 1 bp): overlap-based matching,
    fc_threshold applied to signal scores; ratio_threshold ignored.
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
import bisect as _bisect
import logging
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from intervaltree import IntervalTree
except ImportError:
    IntervalTree = None


class DifferentialGeneModel:
    __slots__ = ["gene_id", "transcript_id", "chrom", "strand", "tx_start", "tx_end", "exons", "cds_intervals"]
    def __init__(self, gene_id, transcript_id, chrom, strand):
        self.gene_id = gene_id; self.transcript_id = transcript_id
        self.chrom = chrom; self.strand = strand
        self.tx_start = self.tx_end = None
        self.exons = []; self.cds_intervals = []
    def finalize(self):
        self.exons = sorted(set(self.exons)); self.cds_intervals = sorted(set(self.cds_intervals))
        if self.exons: self.tx_start = self.exons[0][0]; self.tx_end = self.exons[-1][1]
    def classify_position(self, pos):
        if not any(s <= pos < e for s, e in self.exons): return "intron"
        if not self.cds_intervals: return "noncoding"
        cds_s = self.cds_intervals[0][0]; cds_e = self.cds_intervals[-1][1]
        if any(s <= pos < e for s, e in self.cds_intervals): return "cds"
        if self.strand == "+": return "5utr" if pos < cds_s else "3utr"
        return "5utr" if pos >= cds_e else "3utr"

def _parse_gtf_attrs(attrs):
    parsed = {}
    for tok in attrs.split(";"):
        tok = tok.strip()
        if not tok: continue
        if " " in tok: k, v = tok.split(" ", 1); parsed[k] = v.strip().strip('"')
        elif "=" in tok: k, v = tok.split("=", 1); parsed[k] = v.strip().strip('"')
    return parsed

def _parse_gff_attrs(attrs):
    parsed = {}
    for tok in attrs.split(";"):
        tok = tok.strip()
        if not tok or "=" not in tok: continue
        k, v = tok.split("=", 1); parsed[k] = v.strip().strip('"')
    return parsed

def parse_differential_annotation(annotation_path, verbose=True):
    annotation_path = str(annotation_path)
    is_gff3 = annotation_path.lower().endswith((".gff", ".gff3"))
    models = {}; gene_to_transcripts = defaultdict(list); transcript_to_gene = {}
    if verbose: print(f"Parsing annotation: {annotation_path}")
    with open(annotation_path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip(): continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9: continue
            feature = parts[2]
            if feature not in ("exon", "CDS", "mRNA", "transcript"): continue
            chrom = parts[0]; start = int(parts[3]) - 1; end = int(parts[4]); strand = parts[6]; attrs = parts[8]
            if is_gff3:
                attr = _parse_gff_attrs(attrs)
                if feature in ("mRNA", "transcript"):
                    tid = attr.get("ID") or attr.get("transcript_id")
                    gid = attr.get("Parent") or attr.get("gene_id") or tid
                    if tid: transcript_to_gene[tid] = gid
                    continue
                parent = attr.get("Parent", "").split(",")[0] if attr.get("Parent") else None
                tid = attr.get("transcript_id") or parent or attr.get("ID")
                gid = attr.get("gene_id") or transcript_to_gene.get(tid) or tid
            else:
                attr = _parse_gtf_attrs(attrs); tid = attr.get("transcript_id"); gid = attr.get("gene_id") or tid
            if not tid: continue
            if not gid: gid = tid.rsplit(".", 1)[0]
            if tid not in models:
                models[tid] = DifferentialGeneModel(gid, tid, chrom, strand)
                gene_to_transcripts[gid].append(tid)
            if feature == "exon": models[tid].exons.append((start, end))
            elif feature == "CDS": models[tid].cds_intervals.append((start, end))
    for m in models.values(): m.finalize()
    models = {t: m for t, m in models.items() if m.exons}
    if verbose: print(f"  Transcripts: {len(models)}, Genes: {len(gene_to_transcripts)}")
    return models, _build_differential_index(models)

def _build_differential_index(models, bin_size=100000):
    if IntervalTree is not None:
        trees = defaultdict(lambda: IntervalTree())
        for tid, m in models.items():
            if m.tx_start is not None: trees[m.chrom][m.tx_start:m.tx_end] = tid
        return dict(trees)
    binned = defaultdict(lambda: defaultdict(list))
    for tid, m in models.items():
        if m.tx_start is None: continue
        for b in range(m.tx_start // bin_size, m.tx_end // bin_size + 1):
            binned[m.chrom][b].append(tid)
    return binned

def detect_bed_type(bed_path, probe=200):
    widths = []
    with open(bed_path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("track") or not line.strip(): continue
            parts = line.split("\t")
            if len(parts) < 3: continue
            try: widths.append(int(parts[2]) - int(parts[1]))
            except ValueError: continue
            if len(widths) >= probe: break
    if not widths: return "single_base"
    return "peak" if sum(w > 1 for w in widths) / len(widths) > 0.5 else "single_base"

def load_bed6_sites(bed_path, verbose=True):
    if verbose: print(f"Loading BED: {bed_path}")
    input_type = detect_bed_type(bed_path)
    if verbose: print(f"  Detected: {input_type}")
    sites = []
    with open(bed_path) as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("track") or not line.strip(): continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3: continue
            try: start = int(parts[1]); end = int(parts[2])
            except ValueError: continue
            strand = parts[5] if len(parts) > 5 and parts[5] in ("+", "-") else "."
            try: score = float(parts[4]) if len(parts) > 4 else 0.0
            except ValueError: score = 0.0
            if input_type == "peak":
                sites.append({"chrom": parts[0], "pos": (start + end) // 2, "peak_start": start, "peak_end": end, "strand": strand, "ratio": score, "input_type": "peak"})
            else:
                sites.append({"chrom": parts[0], "pos": start, "peak_start": start, "peak_end": start + 1, "strand": strand, "ratio": score, "input_type": "single_base"})
    if verbose: print(f"  Sites loaded: {len(sites)}")
    return sites

def annotate_differential_sites(sites, models, binned_index, verbose=True, bin_size=100000):
    if verbose: print("Annotating sites...")
    for site in sites:
        chrom = site["chrom"]; pos = site["pos"]; strand = site["strand"]
        gene_id = transcript_id = None; region = "intergenic"
        if IntervalTree is not None:
            if chrom in binned_index:
                overlaps = list(binned_index[chrom][pos])
                best = None; best_len = 0
                for iv in (o for o in overlaps if models[o.data].strand == strand) or overlaps:
                    m = models[iv.data]; l = m.tx_end - m.tx_start
                    if l > best_len: best_len = l; best = m
                if best: gene_id = best.gene_id; transcript_id = best.transcript_id; region = best.classify_position(pos)
        else:
            cands = [models[tid] for tid in binned_index.get(chrom, {}).get(pos // bin_size, []) if models[tid].tx_start <= pos < models[tid].tx_end]
            best = None; best_len = 0
            for m in (c for c in cands if c.strand == strand) or cands:
                l = m.tx_end - m.tx_start
                if l > best_len: best_len = l; best = m
            if best: gene_id = best.gene_id; transcript_id = best.transcript_id; region = best.classify_position(pos)
        site["gene_id"] = gene_id; site["transcript_id"] = transcript_id; site["region"] = region
    if verbose:
        ann = sum(1 for s in sites if s["gene_id"]); print(f"  Annotated: {ann}/{len(sites)} ({ann/len(sites)*100:.1f}%)")
    return sites

def _is_peak_mode(sites):
    return any(s.get("input_type") == "peak" for s in sites)

def _build_peak_overlap_index(sites):
    if IntervalTree is not None:
        trees = defaultdict(IntervalTree)
        for i, s in enumerate(sites):
            if s["peak_end"] > s["peak_start"]: trees[s["chrom"]][s["peak_start"]:s["peak_end"]] = i
        return dict(trees)
    by_chrom = defaultdict(list)
    for i, s in enumerate(sites): by_chrom[s["chrom"]].append((s["peak_start"], s["peak_end"], i))
    for c in by_chrom: by_chrom[c].sort()
    return dict(by_chrom)

def _query_overlapping(index, chrom, start, end):
    if chrom not in index: return []
    node = index[chrom]
    if IntervalTree is not None: return [iv.data for iv in node.overlap(start, end)]
    intervals = node; result = []
    hi = _bisect.bisect_left(intervals, (end, 0, 0))
    for i in range(hi - 1, -1, -1):
        s, e, idx = intervals[i]
        if e <= start: break
        result.append(idx)
    return result

DIFF_SITE_COLUMNS = ["chrom", "pos", "strand", "gene_id", "transcript_id", "region", "wt_ratio", "mut_ratio", "diff", "log2fc", "in_wt", "in_mut", "status"]
GENE_SUMMARY_COLUMNS = ["gene_id", "total_sites", "sites_in_wt", "sites_in_mut", "wt_only", "mut_only", "shared", "hyper_in_mut", "hypo_in_mut", "gain_score", "loss_score", "net_change", "gene_status", "mean_log2fc"]

def find_differential_m6a(wt_sites, mut_sites, ratio_threshold=0.1, fold_change_threshold=1.5, verbose=True):
    if verbose: print("Comparing m6A profiles...")
    pseudo = 0.01
    if _is_peak_mode(wt_sites) or _is_peak_mode(mut_sites):
        if verbose: print("  Mode: peak (overlap-based)")
        wt_index = _build_peak_overlap_index(wt_sites); matched_wt = set(); results = []
        for ms in mut_sites:
            chrom = ms["chrom"]; ps, pe = ms["peak_start"], ms["peak_end"]
            cands = _query_overlapping(wt_index, chrom, ps, pe)
            if ms["strand"] != ".": cands = [i for i in cands if wt_sites[i]["strand"] in (ms["strand"], ".")]
            if cands:
                best_i = max(cands, key=lambda i: min(pe, wt_sites[i]["peak_end"]) - max(ps, wt_sites[i]["peak_start"]))
                matched_wt.add(best_i); ws = wt_sites[best_i]
                fc = (ms["ratio"] + pseudo) / (ws["ratio"] + pseudo)
                status = "hyper_in_mut" if fc >= fold_change_threshold else ("hypo_in_mut" if fc <= 1.0 / fold_change_threshold else "shared")
                results.append({"chrom": chrom, "pos": ms["pos"], "strand": ms["strand"], "gene_id": ws.get("gene_id"), "transcript_id": ws.get("transcript_id"), "region": ws.get("region") or "intergenic", "wt_ratio": ws["ratio"], "mut_ratio": ms["ratio"], "diff": ms["ratio"] - ws["ratio"], "log2fc": np.log2((ms["ratio"] + pseudo) / (ws["ratio"] + pseudo)), "in_wt": True, "in_mut": True, "status": status})
            else:
                results.append({"chrom": chrom, "pos": ms["pos"], "strand": ms["strand"], "gene_id": ms.get("gene_id"), "transcript_id": ms.get("transcript_id"), "region": ms.get("region") or "intergenic", "wt_ratio": 0.0, "mut_ratio": ms["ratio"], "diff": ms["ratio"], "log2fc": np.log2((ms["ratio"] + pseudo) / pseudo), "in_wt": False, "in_mut": True, "status": "mut_only"})
        for i, ws in enumerate(wt_sites):
            if i in matched_wt: continue
            results.append({"chrom": ws["chrom"], "pos": ws["pos"], "strand": ws["strand"], "gene_id": ws.get("gene_id"), "transcript_id": ws.get("transcript_id"), "region": ws.get("region") or "intergenic", "wt_ratio": ws["ratio"], "mut_ratio": 0.0, "diff": -ws["ratio"], "log2fc": np.log2(pseudo / (ws["ratio"] + pseudo)), "in_wt": True, "in_mut": False, "status": "wt_only"})
        results.sort(key=lambda r: (r["chrom"], r["pos"]))
    else:
        wt_idx = {(s["chrom"], s["pos"], s["strand"]): s for s in wt_sites}
        mut_idx = {(s["chrom"], s["pos"], s["strand"]): s for s in mut_sites}
        results = []
        for chrom, pos, strand in sorted(set(wt_idx) | set(mut_idx)):
            key = (chrom, pos, strand); in_wt = key in wt_idx; in_mut = key in mut_idx
            wr = wt_idx[key]["ratio"] if in_wt else 0.0; mr = mut_idx[key]["ratio"] if in_mut else 0.0
            src = wt_idx.get(key) or mut_idx[key]
            if in_wt and not in_mut: status = "wt_only"
            elif not in_wt and in_mut: status = "mut_only"
            else:
                diff = mr - wr; fc = mr / wr if wr > 0 else (float("inf") if mr > 0 else 1.0)
                if fc >= fold_change_threshold and diff >= ratio_threshold: status = "hyper_in_mut"
                elif fc <= 1.0 / fold_change_threshold and diff <= -ratio_threshold: status = "hypo_in_mut"
                else: status = "shared"
            results.append({"chrom": chrom, "pos": pos, "strand": strand, "gene_id": src.get("gene_id"), "transcript_id": src.get("transcript_id"), "region": src.get("region") or "intergenic", "wt_ratio": wr, "mut_ratio": mr, "diff": mr - wr, "log2fc": np.log2((mr + pseudo) / (wr + pseudo)), "in_wt": in_wt, "in_mut": in_mut, "status": status})
    df = pd.DataFrame(results, columns=DIFF_SITE_COLUMNS)
    if verbose:
        print(f"\n  Total: {len(df)}")
        for s, c in df["status"].value_counts().items(): print(f"    {s:15s}: {c:6d} ({c/len(df)*100:.1f}%)")
    return df

def gene_level_summary(df, verbose=True):
    gene_data = []
    for gid, sub in df[df["gene_id"].notna()].groupby("gene_id"):
        nw = (sub["status"] == "wt_only").sum(); nm = (sub["status"] == "mut_only").sum()
        ns = (sub["status"] == "shared").sum(); nh = (sub["status"] == "hyper_in_mut").sum(); nhy = (sub["status"] == "hypo_in_mut").sum()
        gs = nm + nh; ls = nw + nhy; nd = gs + ls
        in_wt = nw + ns + nh + nhy; in_mut = nm + ns + nh + nhy
        if in_wt == 0 and in_mut > 0: gstatus = "gained"
        elif in_mut == 0 and in_wt > 0: gstatus = "lost"
        elif nd == 0: gstatus = "unchanged"
        elif gs >= 2 and ls >= 2 and min(gs, ls) / max(gs, ls) > 0.5: gstatus = "mixed"
        elif gs > ls and gs >= 2: gstatus = "hyper"
        elif ls > gs and ls >= 2: gstatus = "hypo"
        elif gs > ls: gstatus = "hyper"
        elif ls > gs: gstatus = "hypo"
        else: gstatus = "unchanged"
        gene_data.append({"gene_id": gid, "total_sites": len(sub), "sites_in_wt": in_wt, "sites_in_mut": in_mut, "wt_only": nw, "mut_only": nm, "shared": ns, "hyper_in_mut": nh, "hypo_in_mut": nhy, "gain_score": gs, "loss_score": ls, "net_change": gs - ls, "gene_status": gstatus, "mean_log2fc": sub["log2fc"].mean()})
    gdf = pd.DataFrame(gene_data, columns=GENE_SUMMARY_COLUMNS)
    if verbose:
        for s in ["gained", "lost", "hyper", "hypo", "mixed", "unchanged"]:
            c = (gdf["gene_status"] == s).sum()
            if c: print(f"    {s:12s}: {c:6d} genes")
    return gdf

def write_go_inputs(df, gdf, output_dir, verbose=True):
    go_dir = Path(output_dir) / "go_input"; go_dir.mkdir(parents=True, exist_ok=True)
    for status in ["hyper", "hypo", "gained", "lost", "mixed"]:
        genes = gdf[gdf["gene_status"] == status]["gene_id"].tolist() if not gdf.empty else []
        (go_dir / f"genes_{status}.txt").write_text("".join(f"{g}\n" for g in sorted(set(genes))))
        if verbose: print(f"  GO {status}: {len(set(genes))} genes")
    for label, statuses in [("hyper_all", ["hyper", "gained"]), ("hypo_all", ["hypo", "lost"])]:
        genes = gdf[gdf["gene_status"].isin(statuses)]["gene_id"].tolist() if not gdf.empty else []
        (go_dir / f"genes_{label}.txt").write_text("".join(f"{g}\n" for g in sorted(set(genes))))
    bg = set(df[df["gene_id"].notna()]["gene_id"].tolist())
    (go_dir / "background_all_m6a.txt").write_text("".join(f"{g}\n" for g in sorted(bg)))
    if verbose: print(f"  GO background: {len(bg)} genes")

STATUS_COLORS = {"wt_only": "#2196f3", "mut_only": "#f44336", "shared": "#9e9e9e", "hyper_in_mut": "#c62828", "hypo_in_mut": "#1565c0"}
STATUS_LABELS = {"wt_only": "WT only", "mut_only": "Mutant only", "shared": "Shared", "hyper_in_mut": "Hyper in mut", "hypo_in_mut": "Hypo in mut"}

def plot_differential_m6a(df, wt_name, mut_name, fig_dir, verbose=True):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig_dir = Path(fig_dir); fig_dir.mkdir(parents=True, exist_ok=True)
    pseudo = 0.01
    # Volcano
    fig, ax = plt.subplots(figsize=(7, 5.5))
    plot_df = df.copy(); plot_df["mean_ratio"] = (plot_df["wt_ratio"] + plot_df["mut_ratio"]) / 2
    for status in STATUS_COLORS:
        sub = plot_df[plot_df["status"] == status]
        if not sub.empty: ax.scatter(sub["mean_ratio"], sub["log2fc"], c=STATUS_COLORS[status], s=8, alpha=0.4, edgecolors="none", label=f"{STATUS_LABELS[status]} (n={len(sub)})")
    ax.axhline(0, color="grey", lw=0.8, ls=":"); ax.set_xlabel("Mean ratio"); ax.set_ylabel(f"log2FC ({mut_name}/{wt_name})")
    ax.set_title(f"Differential: {mut_name} vs {wt_name}", fontweight="bold"); ax.legend(fontsize=7); ax.spines[["top","right"]].set_visible(False)
    plt.tight_layout()
    for fmt in ["pdf", "svg", "png"]: fig.savefig(fig_dir / f"diff_m6a_volcano.{fmt}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    # Pie
    status_order = ["wt_only", "hypo_in_mut", "shared", "hyper_in_mut", "mut_only"]
    counts = [len(df[df["status"] == s]) for s in status_order]
    nonzero = [(STATUS_LABELS[s], c, STATUS_COLORS[s]) for s, c in zip(status_order, counts) if c > 0]
    if nonzero:
        labels, counts_nz, colors = zip(*nonzero)
        fig, ax = plt.subplots(figsize=(6, 6))
        ax.pie(counts_nz, labels=labels, colors=colors, autopct="%1.1f%%", startangle=90)
        ax.set_title(f"Differential: {mut_name} vs {wt_name}", fontweight="bold")
        plt.tight_layout()
        for fmt in ["pdf", "svg", "png"]: fig.savefig(fig_dir / f"diff_m6a_pie.{fmt}", dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    # Region bar
    regions = ["5utr", "cds", "3utr"]; statuses = list(STATUS_COLORS.keys())
    fig, ax = plt.subplots(figsize=(8, 5)); x = np.arange(len(regions)); width = 0.15
    for i, status in enumerate(statuses):
        counts_r = [len(df[(df["region"] == r) & (df["status"] == status)]) for r in regions]
        ax.bar(x + i * width, counts_r, width, color=STATUS_COLORS[status], label=STATUS_LABELS[status])
    ax.set_xticks(x + width * 2); ax.set_xticklabels(["5' UTR", "CDS", "3' UTR"])
    ax.set_ylabel("Sites"); ax.set_title(f"Region distribution: {mut_name} vs {wt_name}", fontweight="bold"); ax.legend(fontsize=7)
    ax.spines[["top","right"]].set_visible(False); plt.tight_layout()
    for fmt in ["pdf", "svg", "png"]: fig.savefig(fig_dir / f"diff_m6a_region.{fmt}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    if verbose: print(f"  Figures saved to {fig_dir}")

def run_differential_m6a(wt_bed, mut_bed, annotation, output_dir="results/diff_m6a",
                          wt_name="WT", mut_name="Mutant", ratio_threshold=0.1,
                          fold_change_threshold=1.5, make_plots=True, verbose=True):
    output_dir = Path(output_dir); fig_dir = output_dir / "figures"
    output_dir.mkdir(parents=True, exist_ok=True)
    if make_plots: fig_dir.mkdir(parents=True, exist_ok=True)
    if verbose: print(f"{'='*60}\nDifferential: {mut_name} vs {wt_name}\n{'='*60}")
    models, binned_index = parse_differential_annotation(annotation, verbose=verbose)
    wt_sites = annotate_differential_sites(load_bed6_sites(wt_bed, verbose=verbose), models, binned_index, verbose=verbose)
    mut_sites = annotate_differential_sites(load_bed6_sites(mut_bed, verbose=verbose), models, binned_index, verbose=verbose)
    df = find_differential_m6a(wt_sites, mut_sites, ratio_threshold=ratio_threshold, fold_change_threshold=fold_change_threshold, verbose=verbose)
    df.to_csv(output_dir / "diff_m6a_all.tsv", sep="\t", index=False, float_format="%.4f")
    if not df.empty:
        df.groupby(["region", "status"]).size().unstack(fill_value=0).to_csv(output_dir / "diff_m6a_by_region.tsv", sep="\t")
    gdf = gene_level_summary(df, verbose=verbose)
    gdf.to_csv(output_dir / "diff_m6a_by_gene.tsv", sep="\t", index=False, float_format="%.4f")
    summary = {"wt_name": wt_name, "mut_name": mut_name, "total_wt_sites": len(wt_sites), "total_mut_sites": len(mut_sites), "total_unique_positions": len(df)}
    for s in ["wt_only", "mut_only", "shared", "hyper_in_mut", "hypo_in_mut"]:
        summary[s] = int((df["status"] == s).sum()) if not df.empty else 0
    pd.DataFrame([summary]).to_csv(output_dir / "diff_m6a_summary.tsv", sep="\t", index=False)
    write_go_inputs(df, gdf, output_dir, verbose=verbose)
    if make_plots: plot_differential_m6a(df, wt_name, mut_name, fig_dir, verbose=verbose)
    if verbose: print(f"\nDone! Results: {output_dir}/")
    return str(output_dir)
# ── END COPIED CODE ──────────────────────────────────────────

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Differential RNA modification analysis")
    p.add_argument("--wt", required=True, help="WT/control BED6 file")
    p.add_argument("--mut", required=True, help="Mutant/treatment BED6 file")
    p.add_argument("--annotation", "--gtf", dest="annotation", required=True, help="GTF or GFF3 annotation")
    p.add_argument("--output", default="results/diff_m6a", help="Output directory [results/diff_m6a]")
    p.add_argument("--wt-name", default="WT", help="WT sample label [WT]")
    p.add_argument("--mut-name", default="Mutant", help="Mutant sample label [Mutant]")
    p.add_argument("--ratio-threshold", type=float, default=0.1, help="Min ratio diff for hyper/hypo (single-base only) [0.1]")
    p.add_argument("--fc-threshold", type=float, default=1.5, help="Min fold-change for hyper/hypo [1.5]")
    p.add_argument("--no-plots", action="store_true", help="Skip figure generation")
    p.add_argument("--mod-type", default="m6A", help="Modification type label [m6A]")
    args = p.parse_args()
    run_differential_m6a(args.wt, args.mut, args.annotation, output_dir=args.output,
                         wt_name=args.wt_name, mut_name=args.mut_name,
                         ratio_threshold=args.ratio_threshold, fold_change_threshold=args.fc_threshold,
                         make_plots=not args.no_plots, verbose=True)
