#!/usr/bin/env python3
"""Plot statistics from plantm6a stats output TSV files."""

from pathlib import Path
import numpy as np

REGION_COLORS = {
    "5utr":        "#F4A261",
    "cds":         "#2A9D8F",
    "3utr":        "#E9C46A",
    "lncrna_exon": "#9B72CF",
}

REGION_KEYS_FALLBACK = [
    ("5utr",        ["5utr_m6A_sites",   "5utr_modification_sites"]),
    ("cds",         ["cds_m6A_sites",    "cds_modification_sites"]),
    ("3utr",        ["3utr_m6A_sites",   "3utr_modification_sites"]),
    ("lncrna_exon", ["lncrna_exon_sites"]),
]


def _load_stats(path):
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


def _get(d, keys):
    for k in keys:
        if k in d:
            return float(d[k])
    return 0.0


def _save(fig, outdir, name):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("svg", "pdf", "png"):
        fig.savefig(outdir / f"{name}.{ext}", dpi=150, bbox_inches="tight")


def plot_stats(input_files, labels, output_dir, style="bar", mod_type="m6A", verbose=True):
    """Plot region distribution and modification rate from stats TSV files.

    Parameters
    ----------
    input_files : list of str/Path
    labels      : list of str
    output_dir  : str/Path
    style       : "bar" or "pie"
    mod_type    : str label for y-axis
    verbose     : bool
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(input_files) != len(labels):
        raise ValueError("input_files and labels must have the same length")

    all_stats = [_load_stats(p) for p in input_files]

    # ── region distribution ──────────────────────────────────────────────────
    # collect per-sample region percentages
    region_names = []
    for rname, rkeys in REGION_KEYS_FALLBACK:
        # include lncrna_exon only if at least one sample has it
        if rname == "lncrna_exon":
            if not any(_get(s, rkeys) > 0 for s in all_stats):
                continue
        region_names.append(rname)

    sample_pcts = []
    for s in all_stats:
        counts = [_get(s, [k for _, kk in REGION_KEYS_FALLBACK if _[0] == rname for k in kk]
                         if False else
                         next(kk for rn, kk in REGION_KEYS_FALLBACK if rn == rname))
                  for rname in region_names]
        total = sum(counts) or 1
        sample_pcts.append([100 * c / total for c in counts])

    if style == "pie":
        ncols = len(input_files)
        fig, axes = plt.subplots(1, ncols, figsize=(4 * ncols, 4))
        if ncols == 1:
            axes = [axes]
        for ax, label, pcts in zip(axes, labels, sample_pcts):
            colors = [REGION_COLORS[r] for r in region_names]
            ax.pie(pcts, labels=[r.replace("_", "\n") for r in region_names],
                   colors=colors, autopct="%1.1f%%", startangle=140,
                   wedgeprops=dict(edgecolor="white", linewidth=1.2),
                   textprops={"fontsize": 8})
            ax.set_title(label)
        fig.suptitle(f"{mod_type} regional distribution", fontsize=11)
    else:
        x = np.arange(len(region_names))
        n = len(input_files)
        width = 0.7 / max(n, 1)
        fig, ax = plt.subplots(figsize=(max(5, 2 + len(region_names)), 4))
        for i, (label, pcts) in enumerate(zip(labels, sample_pcts)):
            offset = (i - (n - 1) / 2) * width
            bars = ax.bar(x + offset, pcts, width,
                          color=[REGION_COLORS[r] for r in region_names],
                          label=label, alpha=0.85, edgecolor="white")
        ax.set_xticks(x)
        ax.set_xticklabels([r.replace("_", "\n") for r in region_names])
        ax.set_ylabel("Percentage of transcript-region sites (%)")
        ax.set_title(f"{mod_type} regional distribution")
        if n > 1:
            ax.legend()
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    _save(fig, output_dir, "region_distribution")
    plt.close(fig)
    if verbose:
        print(f"  Saved: {output_dir}/region_distribution.[svg/pdf/png]")

    # ── modification rate ────────────────────────────────────────────────────
    rates = [_get(s, ["m6A_per_1000A", "modification_per_1000A"]) for s in all_stats]
    fig2, ax2 = plt.subplots(figsize=(max(4, len(labels) * 1.2 + 1), 4))
    colors_rate = plt.cm.Set2(np.linspace(0, 1, len(labels)))
    bars2 = ax2.bar(range(len(labels)), rates, color=colors_rate, edgecolor="white")
    ax2.set_xticks(range(len(labels)))
    ax2.set_xticklabels(labels, rotation=20, ha="right")
    ax2.set_ylabel(f"{mod_type} sites per 1000 A")
    ax2.set_title(f"{mod_type} modification rate")
    ax2.bar_label(bars2, fmt="%.2f", padding=2, fontsize=9)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    _save(fig2, output_dir, "modification_rate")
    plt.close(fig2)
    if verbose:
        print(f"  Saved: {output_dir}/modification_rate.[svg/pdf/png]")


__all__ = ["plot_stats"]
