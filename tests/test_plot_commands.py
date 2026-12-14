import pytest

from plantm6a.cli import main


def write_stats_tsv(tmp_path, name="stats.tsv", scale=1.0):
    path = tmp_path / name
    path.write_text(
        "metric\tvalue\n"
        f"exon_bases\t1000\n"
        f"exon_A_count\t300\n"
        f"A_percentage\t30.0\n"
        f"total_m6A_sites\t{int(100 * scale)}\n"
        f"exon_m6A_sites\t{int(90 * scale)}\n"
        f"exon_site_percentage\t90.0\n"
        f"5utr_m6A_sites\t{int(10 * scale)}\n"
        f"cds_m6A_sites\t{int(40 * scale)}\n"
        f"3utr_m6A_sites\t{int(50 * scale)}\n"
        f"transcript_region_m6A_sites\t{int(100 * scale)}\n"
        f"m6A_per_1000A\t{20.0 * scale}\n"
    )
    return path


def write_motif_tsv(tmp_path, name="motifs.tsv"):
    path = tmp_path / name
    lines = ["metric\tvalue", "total_sites\t100", "in_exon\t95",
             "valid_motifs\t95", "positive_strand\t50", "negative_strand\t45"]
    for i, m in enumerate(["AAC", "GAC", "GAT"]):
        lines.append(f"{m}_count\t{10 + i}")
        lines.append(f"{m}_pct\t{10.0 + i}")
    lines.append("RAC_count\t20")
    lines.append("RAC_pct\t21.0")
    lines.append("GAT_count\t12")
    lines.append("GAT_pct\t12.6")
    lines.append("Others_count\t60")
    lines.append("Others_pct\t63.2")
    path.write_text("\n".join(lines) + "\n")
    return path


def write_annotated_tsv(tmp_path):
    path = tmp_path / "annotated.tsv"
    rows = [
        "region\tgene_biotype",
        "cds\tprotein_coding",
        "cds\tprotein_coding",
        "3utr\tprotein_coding",
        "5utr\tprotein_coding",
        "3utr\tlncRNA",
        "lncrna_exon\tlncRNA",
        "intron\tprotein_coding",
        "intergenic\t",
        "cds\ttRNA",
    ]
    path.write_text("\n".join(rows) + "\n")
    return path


def write_conservation_dir(tmp_path):
    d = tmp_path / "conservation_summary"
    d.mkdir()
    (d / "pair_summary.tsv").write_text(
        "SpeciesA\tSpeciesB\tConserved_m6A_sites\narabidopsis\trice\t1913\n"
    )
    (d / "pair_region_breakdown.tsv").write_text(
        "spA\tspB\tregion_combo\tcount\n"
        "arabidopsis\trice\t3utr-3utr\t1439\n"
        "arabidopsis\trice\tcds-cds\t464\n"
        "arabidopsis\trice\tcds-3utr\t4\n"
        "arabidopsis\trice\tcds-5utr\t1\n"
    )
    return d


def assert_figure_outputs(outdir, names):
    for name in names:
        for ext in ("svg", "pdf", "png"):
            f = outdir / f"{name}.{ext}"
            assert f.exists(), f"missing {f}"
            assert f.stat().st_size > 0, f"empty {f}"


def test_plot_stats_single_sample(tmp_path):
    from plantm6a.analysis.plot_stats import plot_stats

    stats = write_stats_tsv(tmp_path)
    out = tmp_path / "figs_stats_single"
    plot_stats([str(stats)], ["S1"], str(out), verbose=False)
    assert_figure_outputs(out, ["region_distribution", "modification_rate"])


def test_plot_stats_multi_sample(tmp_path):
    from plantm6a.analysis.plot_stats import plot_stats

    s1 = write_stats_tsv(tmp_path, name="s1.tsv", scale=1.0)
    s2 = write_stats_tsv(tmp_path, name="s2.tsv", scale=2.0)
    out = tmp_path / "figs_stats_multi"
    plot_stats([str(s1), str(s2)], ["A", "B"], str(out), verbose=False)
    assert_figure_outputs(out, ["region_distribution", "modification_rate"])


def test_plot_motif_simple(tmp_path):
    from plantm6a.analysis.plot_motif import plot_motif

    m = write_motif_tsv(tmp_path)
    out = tmp_path / "figs_motif_simple"
    plot_motif([str(m)], ["S1"], str(out), mode="simple", verbose=False)
    assert_figure_outputs(out, ["motif_distribution", "motif_strand"])


def test_plot_motif_complete(tmp_path):
    from plantm6a.analysis.plot_motif import plot_motif

    m = write_motif_tsv(tmp_path)
    out = tmp_path / "figs_motif_complete"
    plot_motif([str(m), str(m)], ["A", "B"], str(out), mode="complete", verbose=False)
    assert_figure_outputs(out, ["motif_distribution", "motif_strand"])


def test_plot_annotation_basic(tmp_path):
    from plantm6a.analysis.plot_annotation import plot_annotation

    ann = write_annotated_tsv(tmp_path)
    out = tmp_path / "figs_annotation"
    plot_annotation(str(ann), str(out), species_name="Arabidopsis", verbose=False)
    assert_figure_outputs(out, ["region_distribution", "region_bar", "biotype_distribution"])


def test_plot_conservation_basic(tmp_path):
    from plantm6a.analysis.plot_conservation import plot_conservation

    summary_dir = write_conservation_dir(tmp_path)
    out = tmp_path / "figs_conservation"
    plot_conservation(str(summary_dir), str(out), verbose=False)
    assert_figure_outputs(out, ["conservation_summary", "conservation_region"])


def test_cli_stats_plot_wiring(tmp_path):
    stats = write_stats_tsv(tmp_path)
    out = tmp_path / "cli_figs"
    rc = main(["stats-plot", "--input", str(stats),
               "--labels", "S1", "--output-dir", str(out)])
    assert rc == 0
    assert_figure_outputs(out, ["region_distribution", "modification_rate"])


def test_cli_motif_plot_wiring(tmp_path):
    m = write_motif_tsv(tmp_path)
    out = tmp_path / "cli_figs_motif"
    rc = main(["motif-plot", "--input", str(m), "--labels", "S1",
               "--output-dir", str(out), "--mode", "complete"])
    assert rc == 0
    assert_figure_outputs(out, ["motif_distribution", "motif_strand"])


def test_cli_annotate_plot_wiring(tmp_path):
    ann = write_annotated_tsv(tmp_path)
    out = tmp_path / "cli_figs_annotate"
    rc = main(["annotate-plot", "--input", str(ann), "--output-dir", str(out),
               "--species-name", "Arabidopsis"])
    assert rc == 0
    assert_figure_outputs(out, ["region_distribution", "region_bar", "biotype_distribution"])


def test_cli_conservation_plot_wiring(tmp_path):
    summary_dir = write_conservation_dir(tmp_path)
    out = tmp_path / "cli_figs_conservation"
    rc = main(["conservation-plot", "--summary-dir", str(summary_dir),
               "--output-dir", str(out)])
    assert rc == 0
    assert_figure_outputs(out, ["conservation_summary", "conservation_region"])
