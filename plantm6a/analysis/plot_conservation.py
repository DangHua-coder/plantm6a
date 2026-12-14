#!/usr/bin/env python3
"""Plot conservation summary from plantm6a summarize-conservation output."""

from pathlib import Path
import numpy as np

REGION_COMBO_COLORS = {
    "3utr-3utr": "#E9C46A",
    "cds-cds":   "#2A9D8F",
    "5utr-5utr": "#F4A261",
    "cds-3utr":  "#A8DADC",
    "3utr-cds":  "#A8DADC",
    "cds-5utr":  "#CED4DA",
    "5utr-cds":  "#CED4DA",
    "other":     "#8D99AE",
}


def _save(fig, outdir, name):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(outdir / f"{name}.{ext}", dpi=150, bbox_inches="tight")


def plot_conservation(summary_dir, output_dir, min_sites=0, mod_type="m6A", verbose=True):
    """Plot conservation summary from summarize-conservation output directory.

    Parameters
    ----------
    summary_dir : str/Path  — directory with pair_region_breakdown.tsv and pair_summary.tsv
    output_dir  : str/Path
    min_sites   : int       — skip species pairs with fewer conserved sites
    mod_type    : str
    verbose     : bool
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import pandas as pd

    summary_dir = Path(summary_dir)
    region_file  = summary_dir / "pair_region_breakdown.tsv"
    summary_file = summary_dir / "pair_summary.tsv"

    # ── conservation summary bar ─────────────────────────────────────────────
    if summary_file.exists():
        df_sum = pd.read_csv(summary_file, sep="\t")
        df_sum["pair"] = df_sum["SpeciesA"] + " vs\n" + df_sum["SpeciesB"]
        df_sum = df_sum[df_sum["Conserved_m6A_sites"] >= min_sites]
        if len(df_sum):
            fig1, ax1 = plt.subplots(figsize=(max(4, len(df_sum) * 1.8 + 1), 4))
            colors = plt.cm.Set2(np.linspace(0, 1, len(df_sum)))
            bars = ax1.bar(range(len(df_sum)), df_sum["Conserved_m6A_sites"],
                           color=colors, edgecolor="white")
            ax1.set_xticks(range(len(df_sum)))
            ax1.set_xticklabels(df_sum["pair"].tolist(), rotation=20, ha="right")
            ax1.set_ylabel(f"Conserved {mod_type} sites")
            ax1.set_title(f"Cross-species conserved {mod_type} sites")
            ax1.bar_label(bars, fmt="%d", padding=2, fontsize=9)
            ax1.spines["top"].set_visible(False)
            ax1.spines["right"].set_visible(False)
            _save(fig1, output_dir, "conservation_summary")
            plt.close(fig1)
            if verbose:
                print(f"  Saved: {output_dir}/conservation_summary.[svg/pdf/png]")

    # ── region breakdown stacked bar ─────────────────────────────────────────
    if region_file.exists():
        df_reg = pd.read_csv(region_file, sep="\t")
        df_reg["pair"] = df_reg["spA"] + " vs\n" + df_reg["spB"]

        # filter pairs
        pair_totals = df_reg.groupby("pair")["count"].sum()
        valid_pairs = pair_totals[pair_totals >= min_sites].index.tolist()
        df_reg = df_reg[df_reg["pair"].isin(valid_pairs)]

        if len(df_reg):
            # collect all region combos, group minor ones as "other"
            top_combos = (df_reg.groupby("region_combo")["count"].sum()
                          .sort_values(ascending=False))
            main_combos  = top_combos.head(6).index.tolist()
            other_combos = top_combos.iloc[6:].index.tolist()

            pairs = df_reg["pair"].unique().tolist()
            fig2, ax2 = plt.subplots(figsize=(max(5, len(pairs) * 2 + 1), 5))
            bottoms = np.zeros(len(pairs))
            legend_patches = []

            for combo in main_combos:
                sub = df_reg[df_reg["region_combo"] == combo]
                vals = [sub[sub["pair"] == p]["count"].sum() for p in pairs]
                color = REGION_COMBO_COLORS.get(combo, "#999999")
                ax2.bar(range(len(pairs)), vals, bottom=bottoms,
                        color=color, edgecolor="white", linewidth=0.5)
                bottoms += np.array(vals, dtype=float)
                legend_patches.append(mpatches.Patch(color=color, label=combo))

            if other_combos:
                other_vals = []
                for p in pairs:
                    sub_p = df_reg[(df_reg["pair"] == p) &
                                   (df_reg["region_combo"].isin(other_combos))]
                    other_vals.append(sub_p["count"].sum())
                ax2.bar(range(len(pairs)), other_vals, bottom=bottoms,
                        color=REGION_COMBO_COLORS["other"], edgecolor="white", linewidth=0.5)
                legend_patches.append(mpatches.Patch(
                    color=REGION_COMBO_COLORS["other"], label="other"))

            ax2.set_xticks(range(len(pairs)))
            ax2.set_xticklabels(pairs, rotation=20, ha="right")
            ax2.set_ylabel(f"Conserved {mod_type} sites")
            ax2.set_title(f"Conserved {mod_type} sites by region pair")
            ax2.legend(handles=legend_patches, fontsize=8,
                       bbox_to_anchor=(1.01, 1), loc="upper left")
            ax2.spines["top"].set_visible(False)
            ax2.spines["right"].set_visible(False)
            _save(fig2, output_dir, "conservation_region")
            plt.close(fig2)
            if verbose:
                print(f"  Saved: {output_dir}/conservation_region.[svg/pdf/png]")


__all__ = ["plot_conservation"]
