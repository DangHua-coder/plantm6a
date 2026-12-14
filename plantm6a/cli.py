#!/usr/bin/env python3
"""
Command line interface for plantm6a.
"""

import argparse
import sys
from pathlib import Path



def _require_import(import_callback, package_hint):
    try:
        return import_callback()
    except ImportError as exc:
        raise SystemExit(
            f"Missing optional dependency for this command: {exc}. "
            f"Install with: pip install {package_hint}"
        ) from exc


def _write_key_value_tsv(result, output_file):
    if not output_file:
        return
    with open(output_file, "w") as out:
        out.write("metric\tvalue\n")
        for key, value in result.items():
            if not isinstance(value, (list, dict, tuple)):
                out.write(f"{key}\t{value}\n")


def run_stats(args):
    from plantm6a.analysis.statistics import analyze

    result = analyze(args.genome, args.annotation, args.bed, verbose=True)
    _write_key_value_tsv(result, args.output)


def run_batch(args):
    batch_analyze = _require_import(
        lambda: __import__(
            "plantm6a.analysis.batch", fromlist=["batch_analyze"]
        ).batch_analyze,
        "plantm6a",
    )
    batch_analyze(args.config, args.output)


def run_motif(args):
    analyze_motifs = _require_import(
        lambda: __import__(
            "plantm6a.analysis.motif", fromlist=["analyze_motifs"]
        ).analyze_motifs,
        "plantm6a[motif]",
    )
    result = analyze_motifs(
        genome_path=args.genome,
        annotation_path=args.annotation,
        bed_path=args.bed,
        mode=args.mode,
        verbose=True,
    )
    _write_key_value_tsv(result, args.output)


def run_annotate_sites(args):
    annotate_m6a_sites = _require_import(
        lambda: __import__(
            "plantm6a.analysis.site_annotation", fromlist=["annotate_m6a_sites"]
        ).annotate_m6a_sites,
        "plantm6a[motif]",
    )
    annotate_m6a_sites(
        genome_path=args.genome,
        annotation_path=args.annotation,
        bed_path=args.bed,
        output_path=args.output,
        annotation_format=args.fmt,
        motif_window=args.motif_window,
        overlap_policy=args.overlap_policy,
        verbose=True,
    )


def run_translate_cds(args):
    translate_cds = _require_import(
        lambda: __import__(
            "plantm6a.analysis.conservation", fromlist=["translate_cds"]
        ).translate_cds,
        "plantm6a[conservation]",
    )
    translate_cds(args.input, args.output, verbose=True)


def run_extract_orthologs(args):
    extract_pairwise_orthologs = _require_import(
        lambda: __import__(
            "plantm6a.analysis.conservation", fromlist=["extract_pairwise_orthologs"]
        ).extract_pairwise_orthologs,
        "plantm6a[conservation]",
    )
    extract_pairwise_orthologs(
        args.orthogroups,
        args.orthologues_dir,
        args.output_dir,
        verbose=True,
    )


def run_conserve_pair(args):
    analyze_species_pair = _require_import(
        lambda: __import__(
            "plantm6a.analysis.conservation", fromlist=["analyze_species_pair"]
        ).analyze_species_pair,
        "plantm6a[conservation]",
    )
    analyze_species_pair(
        spA=args.sp_a,
        spB=args.sp_b,
        genome_A=args.genome_a,
        genome_B=args.genome_b,
        annot_A=args.annot_a,
        annot_B=args.annot_b,
        fmt_A=args.fmt_a,
        fmt_B=args.fmt_b,
        m6a_A_file=args.m6a_a,
        m6a_B_file=args.m6a_b,
        ortholog_file=args.ortholog_file,
        output_file=args.output,
        orthologs_only=not args.include_inparalogs,
        verbose=True,
    )


def run_summarize_conservation(args):
    summarize_conserved_m6a = _require_import(
        lambda: __import__(
            "plantm6a.analysis.conservation", fromlist=["summarize_conserved_m6a"]
        ).summarize_conserved_m6a,
        "plantm6a[conservation]",
    )
    summarize_conserved_m6a(args.conserved_dir, args.output_dir, verbose=True)


def run_orthology_prepare(args):
    from plantm6a.analysis.orthology.workflow import prepare_workflow

    prepare_workflow(
        args.manifest,
        args.output_dir,
        gffread=args.gffread,
        min_aa=args.min_aa,
        resume=args.resume,
    )


def run_orthology_run(args):
    from plantm6a.analysis.orthology.workflow import run_workflow

    run_workflow(
        args.manifest,
        args.output_dir,
        orthofinder=args.orthofinder,
        gffread=args.gffread,
        threads=args.threads,
        analysis_threads=args.analysis_threads,
        search_method=args.search_method,
        resume=args.resume,
        run_conservation=not args.skip_conservation,
    )


def run_orthology_validate(args):
    from plantm6a.analysis.orthology.workflow import validate_workflow

    validate_workflow(args.manifest, args.output_dir)


def run_orthology_plot_tree(args):
    from plantm6a.analysis.orthology.species_tree import plot_species_tree

    plot_species_tree(args.input, args.output_dir)


def run_plot_chord(args):
    plot_chord = _require_import(
        lambda: __import__(
            "plantm6a.analysis.conservation", fromlist=["plot_chord"]
        ).plot_chord,
        "plantm6a[visualization]",
    )
    pd = _require_import(lambda: __import__("pandas"), "plantm6a[visualization]")
    df = pd.read_csv(args.input, sep="\t")
    plot_chord(df, args.output, min_sites=args.min_sites)


def run_metagene_bin(args):
    run_region2bin = _require_import(
        lambda: __import__(
            "plantm6a.analysis.metagene", fromlist=["run_region2bin"]
        ).run_region2bin,
        "plantm6a[visualization]",
    )
    run_region2bin(
        input_bed=args.bed,
        annotation_bed12=args.annotation,
        output_file=args.output,
        keep_tmp=args.keep_tmp,
        strand=args.strand,
        len_scale=args.len_scale,
        loc=args.loc,
        pct=args.pct,
        rpm=args.rpm,
        bin_sum=args.bin,
        bin_numbers=args.bin_numbers,
        bin_output_file=args.bin_output,
    )


def run_metagene_plot(args):
    plot_metagene = _require_import(
        lambda: __import__(
            "plantm6a.analysis.metagene", fromlist=["plot_metagene"]
        ).plot_metagene,
        "plantm6a[visualization]",
    )
    plot_metagene(
        args.input,
        args.output_dir,
        args.labels,
        adjust=args.adjust,
        line_method=args.line_method,
        smooth_window=args.smooth_window,
    )


def run_ejc_triplet(args):
    run_ejc_triplet_analysis = _require_import(
        lambda: __import__(
            "plantm6a.analysis.ejc", fromlist=["run_ejc_triplet"]
        ).run_ejc_triplet,
        "plantm6a",
    )
    run_ejc_triplet_analysis(
        annotation_bed12=args.annotation,
        m6a_bed6=args.bed,
        output_prefix=args.output,
        window_size=args.window,
        upstream_range=args.upstream,
        downstream_range=args.downstream,
    )


def run_ejc_batch(args):
    ejc_batch = _require_import(
        lambda: __import__(
            "plantm6a.analysis.ejc", fromlist=["run_ejc_batch", "parse_species_map_file", "DEFAULT_EJC_SPECIES_MAP"]
        ),
        "plantm6a",
    )
    species_map = ejc_batch.DEFAULT_EJC_SPECIES_MAP
    if args.map_file:
        species_map = ejc_batch.parse_species_map_file(args.map_file)
    result = ejc_batch.run_ejc_batch(
        bed12_dir=args.bed12_dir,
        bed6_dir=args.bed6_dir,
        output_dir=args.output_dir,
        species_map=species_map,
        species=args.species,
        window_size=args.window,
        upstream_range=args.upstream,
        downstream_range=args.downstream,
        strict=args.strict,
    )
    if args.summary:
        import csv

        Path(args.summary).parent.mkdir(parents=True, exist_ok=True)
        with open(args.summary, "w", newline="") as out:
            writer = csv.writer(out, delimiter="\t")
            writer.writerow(["species", "status", "internal_file", "last_file", "total_genes", "internal_junctions", "last_junctions", "skipped_single_exon"])
            for sp, info in sorted(result.items()):
                stats = info.get("stats", {})
                writer.writerow([
                    sp,
                    info.get("status", "unknown"),
                    info.get("internal_file", ""),
                    info.get("last_file", ""),
                    stats.get("total_genes", ""),
                    stats.get("internal_junctions", ""),
                    stats.get("last_junctions", ""),
                    stats.get("skipped_single_exon", ""),
                ])


def run_ejc_plot(args):
    plot_ejc_triplet = _require_import(
        lambda: __import__(
            "plantm6a.analysis.ejc", fromlist=["plot_ejc_triplet"]
        ).plot_ejc_triplet,
        "plantm6a[visualization]",
    )
    plot_ejc_triplet(
        internal_file=args.internal,
        last_file=args.last,
        species_name=args.species_name,
        output_dir=args.output_dir,
        x_limit=args.x_limit,
        line_method=args.line_method,
        smooth_window=args.smooth_window,
    )


def run_stats_plot(args):
    from plantm6a.analysis.plot_stats import plot_stats
    plot_stats(
        input_files=args.input,
        labels=args.labels,
        output_dir=args.output_dir,
        style=args.style,
        mod_type=args.mod_type,
        verbose=True,
    )


def run_motif_plot(args):
    from plantm6a.analysis.plot_motif import plot_motif
    plot_motif(
        input_files=args.input,
        labels=args.labels,
        output_dir=args.output_dir,
        mode=args.mode,
        mod_type=args.mod_type,
        verbose=True,
    )


def run_annotate_plot(args):
    from plantm6a.analysis.plot_annotation import plot_annotation
    plot_annotation(
        input_file=args.input,
        output_dir=args.output_dir,
        species_name=args.species_name,
        mod_type=args.mod_type,
        verbose=True,
    )


def run_conservation_plot(args):
    from plantm6a.analysis.plot_conservation import plot_conservation
    plot_conservation(
        summary_dir=args.summary_dir,
        output_dir=args.output_dir,
        min_sites=args.min_sites,
        mod_type=args.mod_type,
        verbose=True,
    )


def run_diff_m6a(args):
    run_differential_m6a = _require_import(
        lambda: __import__(
            "plantm6a.analysis.differential", fromlist=["run_differential_m6a"]
        ).run_differential_m6a,
        "plantm6a[visualization]",
    )
    run_differential_m6a(
        wt_bed=args.wt,
        mut_bed=args.mut,
        annotation=args.annotation,
        output_dir=args.output,
        wt_name=args.wt_name,
        mut_name=args.mut_name,
        ratio_threshold=args.ratio_threshold,
        fold_change_threshold=args.fc_threshold,
        make_plots=not args.no_plots,
        verbose=True,
    )


def run_convert(args):
    from plantm6a.analysis.convert import SUPPORTED_FORMATS
    fmt = args.format.lower().replace("_", "-")
    if fmt not in SUPPORTED_FORMATS:
        raise SystemExit(f"Unsupported format '{args.format}'. "
                         f"Choices: {', '.join(SUPPORTED_FORMATS)}")
    fn = SUPPORTED_FORMATS[fmt]
    kwargs = {"input_path": args.input, "output_path": args.output,
              "mod_type": args.mod_type, "verbose": True}
    # per-format optional args
    if fmt == "camseq":
        if args.min_coverage is not None: kwargs["min_depth"]  = args.min_coverage
        if args.min_ratio    is not None: kwargs["min_ratio"]  = args.min_ratio
        if args.max_pval     is not None: kwargs["max_pval"]   = args.max_pval
        if args.sample       is not None: kwargs["sample"]     = args.sample
    elif fmt in ("macs2-narrowpeak", "macs2-broadpeak"):
        kwargs["use_signal"] = not args.use_int_score
    elif fmt == "exomepeak2":
        if args.min_padj     is not None: kwargs["min_padj"]   = args.min_padj
        if args.score_col    is not None: kwargs["score_col"]  = args.score_col
    elif fmt == "m6anet":
        if args.min_prob     is not None: kwargs["min_prob"]   = args.min_prob
    elif fmt == "pileup":
        if args.min_coverage is not None: kwargs["min_coverage"] = args.min_coverage
        if args.min_ratio    is not None: kwargs["min_ratio"]    = args.min_ratio
        if args.has_header:               kwargs["has_header"]   = True
        if args.pos_base     is not None: kwargs["pos_base"]     = args.pos_base
    fn(**kwargs)


def build_parser():
    parser = argparse.ArgumentParser(
        description="PlantM6A: a toolkit for plant m6A RNA modification analysis"
    )
    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    stats_parser = subparsers.add_parser(
        "stats", help="Statistical analysis for a single species or sample"
    )
    stats_parser.add_argument("--genome", required=True, help="Genome FASTA file")
    stats_parser.add_argument("--annotation", "--gtf", dest="annotation", required=True, help="Annotation GTF/GFF file")
    stats_parser.add_argument("--bed", required=True, help="Modification sites BED file")
    stats_parser.add_argument("--output", help="Optional key-value TSV output")
    stats_parser.add_argument("--mod-type", default="m6A", help="Modification type label (m6A, m5C, Psi, ...)")
    stats_parser.set_defaults(func=run_stats)

    batch_parser = subparsers.add_parser(
        "batch", help="Batch statistical analysis from a YAML config"
    )
    batch_parser.add_argument("--config", required=True, help="Configuration YAML file")
    batch_parser.add_argument("--output", help="Output summary TSV file")
    batch_parser.set_defaults(func=run_batch)

    motif_parser = subparsers.add_parser(
        "motif", help="Analyze sequence motifs around m6A sites"
    )
    motif_parser.add_argument("--genome", required=True, help="Genome FASTA file")
    motif_parser.add_argument("--annotation", required=True, help="Annotation GTF/GFF file")
    motif_parser.add_argument("--bed", required=True, help="Modification sites BED file")
    motif_parser.add_argument(
        "--mode", choices=["simple", "complete"], default="simple",
        help="Motif mode: simple RAC/GAT/Others or complete 16 centered-A 3-mers",
    )
    motif_parser.add_argument("--output", help="Optional key-value TSV output")
    motif_parser.add_argument("--mod-type", default="m6A", help="Modification type label (m6A, m5C, Psi, ...)")
    motif_parser.set_defaults(func=run_motif)

    annotate_parser = subparsers.add_parser(
        "annotate-sites", help="Annotate each BED modification site with region, motif, gene, strand, and score"
    )
    annotate_parser.add_argument("--genome", required=True, help="Genome FASTA file")
    annotate_parser.add_argument("--annotation", required=True, help="Annotation GTF/GFF file")
    annotate_parser.add_argument("--bed", required=True, help="Modification sites BED file")
    annotate_parser.add_argument("--output", required=True, help="Annotated per-site TSV output")
    annotate_parser.add_argument("--mod-type", default="m6A", help="Modification type label (m6A, m5C, Psi, ...)")
    annotate_parser.add_argument(
        "--fmt", choices=["auto", "gtf", "gff"], default="auto",
        help="Annotation format; default auto-detects from file extension",
    )
    annotate_parser.add_argument(
        "--overlap-policy", choices=["best", "all"], default="best",
        help="Use one best transcript per BED site or emit all overlapping transcript annotations",
    )
    annotate_parser.add_argument(
        "--motif-window", type=int, default=2,
        help="Bases on each side of the site for motif context; 2 gives 5 bp context",
    )
    annotate_parser.set_defaults(func=run_annotate_sites)

    translate_parser = subparsers.add_parser(
        "translate-cds", help="Translate CDS FASTA records to protein FASTA"
    )
    translate_parser.add_argument("--input", required=True, help="Input CDS FASTA")
    translate_parser.add_argument("--output", required=True, help="Output protein FASTA")
    translate_parser.set_defaults(func=run_translate_cds)

    ortholog_parser = subparsers.add_parser(
        "extract-orthologs", help="Extract pairwise gene tables from OrthoFinder output"
    )
    ortholog_parser.add_argument("--orthogroups", required=True, help="Orthogroups.tsv")
    ortholog_parser.add_argument(
        "--orthologues-dir", required=True, help="OrthoFinder Orthologues directory"
    )
    ortholog_parser.add_argument("--output-dir", required=True, help="Output directory")
    ortholog_parser.set_defaults(func=run_extract_orthologs)

    conserve_parser = subparsers.add_parser(
        "conserve-pair", help="Identify conserved m6A sites for one species pair"
    )
    conserve_parser.add_argument("--sp-a", required=True, help="Species A label")
    conserve_parser.add_argument("--sp-b", required=True, help="Species B label")
    conserve_parser.add_argument("--genome-a", required=True, help="Species A genome FASTA")
    conserve_parser.add_argument("--genome-b", required=True, help="Species B genome FASTA")
    conserve_parser.add_argument("--annot-a", required=True, help="Species A annotation")
    conserve_parser.add_argument("--annot-b", required=True, help="Species B annotation")
    conserve_parser.add_argument("--fmt-a", default="gtf", choices=["gtf", "gff"], help="Species A annotation format")
    conserve_parser.add_argument("--fmt-b", default="gtf", choices=["gtf", "gff"], help="Species B annotation format")
    conserve_parser.add_argument("--m6a-a", required=True, help="Species A m6A BED file")
    conserve_parser.add_argument("--m6a-b", required=True, help="Species B m6A BED file")
    conserve_parser.add_argument("--ortholog-file", required=True, help="Pairwise ortholog TSV")
    conserve_parser.add_argument("--output", required=True, help="Output conserved m6A TSV")
    conserve_parser.add_argument(
        "--include-inparalogs",
        action="store_true",
        help="Include inparalog_og rows in addition to direct ortholog rows",
    )
    conserve_parser.set_defaults(func=run_conserve_pair)

    summarize_parser = subparsers.add_parser(
        "summarize-conservation", help="Summarize conserved m6A result files"
    )
    summarize_parser.add_argument("--conserved-dir", required=True, help="Directory with *_conserved_m6A.tsv files")
    summarize_parser.add_argument("--output-dir", required=True, help="Summary output directory")
    summarize_parser.set_defaults(func=run_summarize_conservation)

    orthology_parser = subparsers.add_parser("orthology", help="Prepare proteomes and run OrthoFinder")
    orthology_subparsers = orthology_parser.add_subparsers(dest="orthology_command", required=True)

    prepare_parser = orthology_subparsers.add_parser("prepare", help="Prepare one longest protein per gene")
    prepare_parser.add_argument("--manifest", required=True, help="YAML or TSV species manifest")
    prepare_parser.add_argument("--output-dir", required=True, help="Orthology workflow output directory")
    prepare_parser.add_argument("--gffread", help="Path to gffread")
    prepare_parser.add_argument("--min-aa", type=int, help="Minimum protein length")
    prepare_parser.add_argument("--resume", action="store_true", help="Resume matching preparation state")
    prepare_parser.set_defaults(func=run_orthology_prepare)

    run_orthology_parser = orthology_subparsers.add_parser("run", help="Run the integrated orthology workflow")
    run_orthology_parser.add_argument("--manifest", required=True, help="YAML or TSV species manifest")
    run_orthology_parser.add_argument("--output-dir", required=True, help="Orthology workflow output directory")
    run_orthology_parser.add_argument("--orthofinder", help="Path to orthofinder")
    run_orthology_parser.add_argument("--gffread", help="Path to gffread")
    run_orthology_parser.add_argument("--threads", type=int, help="OrthoFinder search threads")
    run_orthology_parser.add_argument("--analysis-threads", type=int, help="OrthoFinder analysis threads")
    run_orthology_parser.add_argument("--search-method", choices=["diamond", "blast", "mmseqs"], help="OrthoFinder search method")
    run_orthology_parser.add_argument("--resume", action="store_true", help="Resume matching workflow state")
    run_orthology_parser.add_argument("--skip-conservation", action="store_true", help="Do not run manifest-defined conservation pairs")
    run_orthology_parser.set_defaults(func=run_orthology_run)

    validate_orthology_parser = orthology_subparsers.add_parser("validate", help="Validate prepared proteomes and OrthoFinder results")
    validate_orthology_parser.add_argument("--manifest", required=True, help="YAML or TSV species manifest")
    validate_orthology_parser.add_argument("--output-dir", required=True, help="Orthology workflow output directory")
    validate_orthology_parser.set_defaults(func=run_orthology_validate)

    plot_tree_parser = orthology_subparsers.add_parser("plot-tree", help="Plot a Newick species tree as SVG")
    plot_tree_parser.add_argument("--input", required=True, help="Newick species tree")
    plot_tree_parser.add_argument("--output-dir", required=True, help="Tree output directory")
    plot_tree_parser.set_defaults(func=run_orthology_plot_tree)

    plot_parser = subparsers.add_parser(
        "plot-chord", help="Plot a chord diagram from pair_region_breakdown.tsv"
    )
    plot_parser.add_argument("--input", required=True, help="pair_region_breakdown.tsv")
    plot_parser.add_argument("--output", required=True, help="Output prefix for PDF/SVG")
    plot_parser.add_argument("--min-sites", type=int, default=100, help="Minimum sites per species pair")
    plot_parser.set_defaults(func=run_plot_chord)

    metagene_bin_parser = subparsers.add_parser(
        "metagene-bin", help="Map BED6 peaks to BED12 transcript regions and write metagene bins"
    )
    metagene_bin_parser.add_argument("--bed", "--input", dest="bed", required=True, help="m6A sites BED6 file")
    metagene_bin_parser.add_argument("--annotation", required=True, help="BED12 transcript annotation")
    metagene_bin_parser.add_argument("--output", required=True, help="Output region-bin table")
    metagene_bin_parser.add_argument("--keep-tmp", action="store_true", help="Keep intermediate intersectBed output")
    metagene_bin_parser.add_argument("--strand", action="store_true", help="Use strand-specific bedtools intersection")
    metagene_bin_parser.add_argument("--len-scale", action="store_true", help="Scale region widths by average region length")
    metagene_bin_parser.add_argument("--loc", action="store_true", help="Count peak locations instead of peak values")
    metagene_bin_parser.add_argument("--pct", action="store_true", help="Normalize by total peak count")
    metagene_bin_parser.add_argument("--rpm", action="store_true", help="RPM normalization; mutually exclusive with --loc/--pct")
    metagene_bin_parser.add_argument("--bin", type=int, default=100, help="Number of bins per region")
    metagene_bin_parser.add_argument("--bin-numbers", help="Comma-separated bin indexes to write extra details for")
    metagene_bin_parser.add_argument("--bin-output", help="Output file for --bin-numbers details")
    metagene_bin_parser.set_defaults(func=run_metagene_bin)

    metagene_plot_parser = subparsers.add_parser(
        "metagene-plot", help="Draw metagene profile from a region-bin table"
    )
    metagene_plot_parser.add_argument("--input", required=True, help="region-bin table from metagene-bin")
    metagene_plot_parser.add_argument("--output-dir", required=True, help="Output directory for PDF/PNG/SVG")
    metagene_plot_parser.add_argument("--labels", required=True, help="Sample labels, comma-separated for multiple columns")
    metagene_plot_parser.add_argument("--adjust", type=float, default=0.5, help="KDE bandwidth adjustment")
    metagene_plot_parser.add_argument("--line-method", choices=["smooth", "raw"], default="smooth", help="Draw geom_smooth-style smoothed lines or original raw lines")
    metagene_plot_parser.add_argument("--smooth-window", type=int, default=31, help="Odd-number smoothing window for --line-method smooth")
    metagene_plot_parser.set_defaults(func=run_metagene_plot)

    ejc_parser = subparsers.add_parser(
        "ejc-triplet", help="Analyze m6A stacking around exon-junction-exon triplets"
    )
    ejc_parser.add_argument("--annotation", "-a", required=True, help="Gene annotation in BED12 format")
    ejc_parser.add_argument("--bed", "--m6a", "-m", dest="bed", required=True, help="m6A sites in BED6 format")
    ejc_parser.add_argument("--output", "-o", required=True, help="Output prefix")
    ejc_parser.add_argument("--window", "-w", type=int, default=10, help="Window size in bp")
    ejc_parser.add_argument("--upstream", "-u", type=int, default=500, help="Upstream range")
    ejc_parser.add_argument("--downstream", "-d", type=int, default=500, help="Downstream range")
    ejc_parser.set_defaults(func=run_ejc_triplet)

    ejc_batch_parser = subparsers.add_parser(
        "ejc-batch", help="Run exon-junction triplet analysis across multiple species"
    )
    ejc_batch_parser.add_argument("--bed12-dir", required=True, help="Directory containing species BED12 annotations")
    ejc_batch_parser.add_argument("--bed6-dir", required=True, help="Directory containing species BED6 m6A files")
    ejc_batch_parser.add_argument("--output-dir", required=True, help="Directory for per-species output prefixes")
    ejc_batch_parser.add_argument("--map-file", help="Optional TSV: species<TAB>bed12_file<TAB>bed6_file")
    ejc_batch_parser.add_argument("--species", nargs="+", help="Optional subset of species names to run")
    ejc_batch_parser.add_argument("--window", type=int, default=50, help="Window size in bp")
    ejc_batch_parser.add_argument("--upstream", type=int, default=500, help="Upstream range")
    ejc_batch_parser.add_argument("--downstream", type=int, default=500, help="Downstream range")
    ejc_batch_parser.add_argument("--strict", action="store_true", help="Fail on missing annotation or m6A file instead of skipping")
    ejc_batch_parser.add_argument("--summary", help="Optional TSV summary output")
    ejc_batch_parser.set_defaults(func=run_ejc_batch)

    ejc_plot_parser = subparsers.add_parser(
        "ejc-plot", help="Draw SVG visualizations from EJC internal/last junction outputs"
    )
    ejc_plot_parser.add_argument("--internal", required=True, help="*_internal_junctions.txt file")
    ejc_plot_parser.add_argument("--last", required=True, help="*_last_junctions.txt file")
    ejc_plot_parser.add_argument("--species-name", required=True, help="Species label used in titles and output filenames")
    ejc_plot_parser.add_argument("--output-dir", required=True, help="Directory for SVG outputs")
    ejc_plot_parser.add_argument("--x-limit", type=int, default=1000, help="Plot distance range on each side of junction")
    ejc_plot_parser.add_argument("--line-method", choices=["smooth", "raw"], default="smooth", help="Draw geom_smooth-style smoothed lines or original raw lines")
    ejc_plot_parser.add_argument("--smooth-window", type=int, default=21, help="Odd-number smoothing window for --line-method smooth")
    ejc_plot_parser.set_defaults(func=run_ejc_plot)

    diff_parser = subparsers.add_parser(
        "diff-m6a", help="Compare differential m6A sites between WT and mutant/condition BED6 files"
    )
    diff_parser.add_argument("--wt", required=True, help="WT/control m6A BED6 file")
    diff_parser.add_argument("--mut", required=True, help="Mutant/treatment m6A BED6 file")
    diff_parser.add_argument("--annotation", "--gtf", required=True, help="GTF/GFF annotation file")
    diff_parser.add_argument("--output", default="results/diff_m6a", help="Output directory")
    diff_parser.add_argument("--wt-name", default="WT", help="WT/control sample name")
    diff_parser.add_argument("--mut-name", default="Mutant", help="Mutant/treatment sample name")
    diff_parser.add_argument("--ratio-threshold", type=float, default=0.1, help="Minimum ratio difference for hyper/hypo calls (single-base mode only; ignored for peak input)")
    diff_parser.add_argument("--fc-threshold", type=float, default=1.5, help="Minimum fold-change for hyper/hypo calls")
    diff_parser.add_argument("--no-plots", action="store_true", help="Skip figure generation")
    diff_parser.add_argument("--mod-type", default="m6A", help="Modification type label recorded in outputs (m6A, m5C, Psi, ...)")
    diff_parser.set_defaults(func=run_diff_m6a)

    convert_parser = subparsers.add_parser(
        "convert", help="Convert tool outputs (CAMseq, MACS2, exomePeak2, m6Anet, pileup) to standard BED6"
    )
    convert_parser.add_argument("--format", required=True,
                                help="Source format: camseq, macs2-narrowpeak, macs2-broadpeak, exomepeak2, m6anet, pileup")
    convert_parser.add_argument("--input", required=True, help="Input file from the source tool")
    convert_parser.add_argument("--output", required=True, help="Output BED6 file")
    convert_parser.add_argument("--mod-type", default="m6A", help="Modification type label recorded in the output header")
    convert_parser.add_argument("--min-coverage", type=int, help="Minimum coverage/depth filter (camseq, pileup)")
    convert_parser.add_argument("--min-ratio", type=float, help="Minimum modification ratio filter (camseq, pileup)")
    convert_parser.add_argument("--max-pval", type=float, help="Maximum p-value filter (camseq)")
    convert_parser.add_argument("--sample", help="CAMseq sample name to use; default aggregates all samples")
    convert_parser.add_argument("--min-padj", type=float, help="exomePeak2 adjusted p-value cutoff")
    convert_parser.add_argument("--score-col", help="exomePeak2 column to use as BED score (log2FC, score, pvalue)")
    convert_parser.add_argument("--min-prob", type=float, help="m6Anet probability cutoff")
    convert_parser.add_argument("--use-int-score", action="store_true", help="MACS2: use col5 integer score instead of signalValue")
    convert_parser.add_argument("--has-header", action="store_true", help="pileup: input has a header row")
    convert_parser.add_argument("--pos-base", type=int, choices=[0, 1], help="pileup: coordinate base of pos column")
    convert_parser.set_defaults(func=run_convert)

    stats_plot_parser = subparsers.add_parser(
        "stats-plot", help="Plot regional distribution and modification rate from stats TSV output"
    )
    stats_plot_parser.add_argument("--input", nargs="+", required=True, help="One or more stats TSV files")
    stats_plot_parser.add_argument("--labels", nargs="+", required=True, help="Sample labels (same order as --input)")
    stats_plot_parser.add_argument("--output-dir", required=True, help="Output directory for figures")
    stats_plot_parser.add_argument("--style", choices=["bar", "pie"], default="bar", help="Plot style")
    stats_plot_parser.add_argument("--mod-type", default="m6A", help="Modification type label")
    stats_plot_parser.set_defaults(func=run_stats_plot)

    motif_plot_parser = subparsers.add_parser(
        "motif-plot", help="Plot trinucleotide motif distribution from motif TSV output"
    )
    motif_plot_parser.add_argument("--input", nargs="+", required=True, help="One or more motif TSV files")
    motif_plot_parser.add_argument("--labels", nargs="+", required=True, help="Sample labels (same order as --input)")
    motif_plot_parser.add_argument("--output-dir", required=True, help="Output directory for figures")
    motif_plot_parser.add_argument("--mode", choices=["simple", "complete"], default="simple",
                                   help="simple = RAC/GAT/Others; complete = all 16 3-mers")
    motif_plot_parser.add_argument("--mod-type", default="m6A", help="Modification type label")
    motif_plot_parser.set_defaults(func=run_motif_plot)

    annotate_plot_parser = subparsers.add_parser(
        "annotate-plot", help="Plot region and biotype distribution from annotate-sites TSV output"
    )
    annotate_plot_parser.add_argument("--input", required=True, help="annotate-sites TSV output file")
    annotate_plot_parser.add_argument("--output-dir", required=True, help="Output directory for figures")
    annotate_plot_parser.add_argument("--species-name", default="", help="Species label for figure titles")
    annotate_plot_parser.add_argument("--mod-type", default="m6A", help="Modification type label")
    annotate_plot_parser.set_defaults(func=run_annotate_plot)

    conservation_plot_parser = subparsers.add_parser(
        "conservation-plot", help="Plot conserved site summary from summarize-conservation output"
    )
    conservation_plot_parser.add_argument("--summary-dir", required=True,
                                          help="Directory containing pair_region_breakdown.tsv and pair_summary.tsv")
    conservation_plot_parser.add_argument("--output-dir", required=True, help="Output directory for figures")
    conservation_plot_parser.add_argument("--min-sites", type=int, default=0,
                                          help="Skip species pairs with fewer conserved sites than this")
    conservation_plot_parser.add_argument("--mod-type", default="m6A", help="Modification type label")
    conservation_plot_parser.set_defaults(func=run_conservation_plot)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if not hasattr(args, "func"):
        parser.print_help()
        return 1

    try:
        args.func(args)
    except FileNotFoundError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    except KeyError as exc:
        print(f"Error: missing expected field {exc}", file=sys.stderr)
        return 2
    except (ValueError, RuntimeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    return 0


if __name__ == "__main__":
    sys.exit(main())
