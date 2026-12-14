#!/usr/bin/env python3
"""Plot annotation summary from plantm6a annotate-sites output TSV."""

from pathlib import Path
import numpy as np

REGION_COLORS = {
    "5utr":        "#F4A261",
    "cds":         "#2A9D8F",
    "3utr":        "#E9C46A",
    "lncrna_exon": "#9B72CF",
    "noncoding":   "#A8DADC",
    "intron":      "#8D99AE",
    "intergenic":  "#CED4DA",
}
REGION_ORDER = ["cds", "3utr", "5utr", "lncrna_exon", "intron", "noncoding", "intergenic"]


def _save(fig, outdir, name):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(outdir / f"{name}.{ext}", dpi=150, bbox_inches="tight")


def plot_annotation(input_file, output_dir, species_name="", mod_type="m6A", verbose=True):
    """Plot region and biotype distribution from annotate-sites TSV.

    Parameters
    ----------
    input_file   : str/Path  — annotate-sites output TSV
    output_dir   : str/Path
    species_name : str       — displayed in figure titles
    mod_type     : str
    verbose      : bool
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandas as pd

    df = pd.read_csv(input_file, sep="\t", low_memory=False,
                     usecols=lambda c: c in ("region", "gene_biotype"))
    title_prefix = f"{species_name} " if species_name else ""

    # ── region pie ───────────────────────────────────────────────────────────
    region_counts = df["region"].value_counts()
    regions_present = [r for r in REGION_ORDER if r in region_counts.index]
    extra = [r for r in region_counts.index if r not in regions_present]
    regions_all = regions_present + extra
    counts_all  = [region_counts[r] for r in regions_all]
    colors_all  = [REGION_COLORS.get(r, "#999999") for r in regions_all]
    total = sum(counts_all)
    pie_labels = [f"{r}\n({c:,})" for r, c in zip(regions_all, counts_all)]

    fig1, ax1 = plt.subplots(figsize=(6, 5))
    ax1.pie(counts_all, labels=pie_labels, colors=colors_all,
            autopct="%1.1f%%", startangle=140, pctdistance=0.75,
            wedgeprops=dict(edgecolor="white", linewidth=1.2),
            textprops={"fontsize": 8})
    ax1.set_title(f"{title_prefix}{mod_type} sites by genomic region\n(total: {total:,})", fontsize=10)
    _save(fig1, output_dir, "region_distribution")
    plt.close(fig1)
    if verbose:
        print(f"  Saved: {output_dir}/region_distribution.[svg/pdf/png]")

    # ── region horizontal bar ────────────────────────────────────────────────
    fig2, ax2 = plt.subplots(figsize=(6, 4))
    sorted_regions = region_counts.sort_values(ascending=True)
    bar_colors = [REGION_COLORS.get(r, "#999999") for r in sorted_regions.index]
    bars = ax2.barh(sorted_regions.index, sorted_regions.values,
                    color=bar_colors, edgecolor="white")
    ax2.set_xlabel(f"Number of {mod_type} sites")
    ax2.set_title(f"{title_prefix}{mod_type} sites by region")
    ax2.bar_label(bars, fmt="%d", padding=3, fontsize=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    _save(fig2, output_dir, "region_bar")
    plt.close(fig2)
    if verbose:
        print(f"  Saved: {output_dir}/region_bar.[svg/pdf/png]")

    # ── biotype pie ──────────────────────────────────────────────────────────
    bio = df["gene_biotype"].fillna("unknown").replace("", "unknown")
    bio_counts = bio.value_counts()
    top8   = bio_counts.head(8)
    other  = bio_counts.iloc[8:].sum()
    if other > 0:
        import pandas as pd_
        top8 = pd_.concat([top8, pd_.Series({"other": other})])
    cmap = plt.cm.Set3(np.linspace(0, 1, len(top8)))
    bio_labels = [f"{k}\n({v:,})" for k, v in top8.items()]

    fig3, ax3 = plt.subplots(figsize=(6, 5))
    ax3.pie(top8.values, labels=bio_labels, colors=cmap,
            autopct="%1.1f%%", startangle=140, pctdistance=0.75,
            wedgeprops=dict(edgecolor="white", linewidth=1.2),
            textprops={"fontsize": 8})
    ax3.set_title(f"{title_prefix}{mod_type} sites by gene biotype", fontsize=10)
    _save(fig3, output_dir, "biotype_distribution")
    plt.close(fig3)
    if verbose:
        print(f"  Saved: {output_dir}/biotype_distribution.[svg/pdf/png]")


__all__ = ["plot_annotation"]
