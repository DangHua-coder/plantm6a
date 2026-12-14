#!/usr/bin/env python3
"""Plot motif distribution from plantm6a motif output TSV files."""

from pathlib import Path
import numpy as np

THREE_MERS = [
    "AAA","AAC","AAG","AAT",
    "GAA","GAC","GAG","GAT",
    "TAA","TAC","TAG","TAT",
    "CAA","CAC","CAG","CAT",
]

BASE_COLORS = {
    "A": "#F4A261",
    "G": "#2A9D8F",
    "T": "#E9C46A",
    "C": "#8D99AE",
}

SIMPLE_COLORS = {
    "RAC": "#2A9D8F",
    "GAT": "#E84855",
    "Others": "#CED4DA",
}


def _load_motif(path):
    d = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("metric"):
                continue
            parts = line.strip().split("\t")
            if len(parts) == 2:
                try:
                    d[parts[0]] = float(parts[1])
                except ValueError:
                    d[parts[0]] = parts[1]
    return d


def _save(fig, outdir, name):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(outdir / f"{name}.{ext}", dpi=150, bbox_inches="tight")


def plot_motif(input_files, labels, output_dir, mode="simple", mod_type="m6A", verbose=True):
    """Plot motif distribution from motif TSV files.

    Parameters
    ----------
    input_files : list of str/Path
    labels      : list of str
    output_dir  : str/Path
    mode        : "simple" (RAC/GAT/Others) or "complete" (all 16 3-mers)
    mod_type    : str label
    verbose     : bool
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches

    if len(input_files) != len(labels):
        raise ValueError("input_files and labels must have the same length")

    all_motifs = [_load_motif(p) for p in input_files]

    # ── motif distribution ───────────────────────────────────────────────────
    if mode == "simple":
        keys   = ["RAC", "GAT", "Others"]
        colors = [SIMPLE_COLORS[k] for k in keys]
        x = np.arange(len(keys))
        n = len(input_files)
        width = 0.7 / max(n, 1)
        fig, ax = plt.subplots(figsize=(5, 4))
        for i, (label, md) in enumerate(zip(labels, all_motifs)):
            pcts = [md.get(f"{k}_pct", 0.0) for k in keys]
            offset = (i - (n - 1) / 2) * width
            ax.bar(x + offset, pcts, width, color=colors,
                   label=label, alpha=0.85, edgecolor="white")
        ax.set_xticks(x)
        ax.set_xticklabels(keys)
        ax.set_ylabel("Percentage of valid motifs (%)")
        ax.set_title(f"{mod_type} motif distribution (RAC/GAT/Others)")
        if n > 1:
            ax.legend()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    else:  # complete — all 16 3-mers
        x = np.arange(len(THREE_MERS))
        n = len(input_files)
        width = 0.7 / max(n, 1)
        fig, ax = plt.subplots(figsize=(14, 4))
        for i, (label, md) in enumerate(zip(labels, all_motifs)):
            pcts   = [md.get(f"{m}_pct", 0.0) for m in THREE_MERS]
            colors = [BASE_COLORS[m[0]] for m in THREE_MERS]
            offset = (i - (n - 1) / 2) * width
            hatch  = "//" if i % 2 else ""
            ax.bar(x + offset, pcts, width, color=colors,
                   alpha=0.85 if i == 0 else 0.6,
                   hatch=hatch, edgecolor="white", linewidth=0.3,
                   label=label)
        ax.set_xticks(x)
        ax.set_xticklabels(THREE_MERS, rotation=45, ha="right", fontsize=9)
        ax.set_ylabel("Percentage of valid motifs (%)")
        ax.set_title(f"{mod_type} trinucleotide motif distribution (X[A]Y context)")
        # base color legend
        base_patches = [mpatches.Patch(color=c, label=f"X={b}-")
                        for b, c in BASE_COLORS.items()]
        label_patches = []
        if n > 1:
            import matplotlib.lines as mlines
            for j, lbl in enumerate(labels):
                h = "//" if j % 2 else ""
                label_patches.append(mpatches.Patch(
                    facecolor="white", hatch=h, edgecolor="gray",
                    label=lbl, linewidth=0.5))
        ax.legend(handles=base_patches + label_patches, fontsize=8,
                  ncol=2, loc="upper right")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    _save(fig, output_dir, "motif_distribution")
    plt.close(fig)
    if verbose:
        print(f"  Saved: {output_dir}/motif_distribution.[svg/pdf/png]")

    # ── strand distribution ──────────────────────────────────────────────────
    fig2, ax2 = plt.subplots(figsize=(max(4, len(labels) * 1.5 + 1), 4))
    n = len(input_files)
    width = 0.35
    x2 = np.arange(len(labels))
    pos_counts = [md.get("positive_strand", 0) for md in all_motifs]
    neg_counts = [md.get("negative_strand", 0) for md in all_motifs]
    ax2.bar(x2 - width/2, pos_counts, width, color="#2E86AB", label="+ strand")
    ax2.bar(x2 + width/2, neg_counts, width, color="#E84855", label="− strand")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(labels, rotation=20, ha="right")
    ax2.set_ylabel(f"Number of {mod_type} sites")
    ax2.set_title(f"{mod_type} sites by strand")
    ax2.legend()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    _save(fig2, output_dir, "motif_strand")
    plt.close(fig2)
    if verbose:
        print(f"  Saved: {output_dir}/motif_strand.[svg/pdf/png]")


__all__ = ["plot_motif"]
