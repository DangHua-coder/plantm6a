#!/usr/bin/env python3
"""
pm6a_convert.py — Convert tool-specific RNA modification outputs to standard BED6

USAGE
    python pm6a_convert.py --format <fmt> --input <file> --output <file> [options]

INPUTS
    --format    One of: camseq, macs2-narrowpeak, macs2-broadpeak, exomepeak2, m6anet, pileup
    --input     Input file from the source tool (plain or .gz)
    --output    Output BED6 file path

OUTPUTS
    BED6 file: chrom  start(0-based)  end  name  score  strand
    Header comment lines record source format, mod_type, score semantics.

PYTHON DEPENDENCIES
    stdlib only (gzip, pathlib, argparse)

EXTERNAL TOOL DEPENDENCIES
    none

NOTES
    Score column semantics vary by format:
      camseq        → modification ratio (0-1)
      macs2-*       → signalValue (fold enrichment) by default; use --use-int-score for 0-1000
      exomepeak2    → log2FC, score, or pvalue (selectable via --score-col)
      m6anet        → probability_modified
      pileup        → modification ratio computed from mod_count/coverage
    CAMseq input must be the trichromat filter_sites TSV(.gz) with Depth_*/Uncon_*/Ratio_*/pval_* columns.
"""

# ── COPIED FROM plantm6a ────────────────────────────────────
from pathlib import Path
import gzip
import sys


def _open(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def _write_header(out, source_fmt, score_col, mod_type, extra=None):
    out.write(f"# pm6a_convert  source={source_fmt}  mod_type={mod_type}  score={score_col}\n")
    if extra:
        for k, v in extra.items():
            out.write(f"# {k}={v}\n")


def convert_camseq(input_path, output_path, min_depth=10, min_ratio=0.05,
                   max_pval=0.05, sample=None, mod_type="m6A", verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting CAMseq: {input_path}")
    written = skipped = 0
    sample_names = None
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "camseq", "modification_ratio", mod_type,
                      {"min_depth": min_depth, "min_ratio": min_ratio, "max_pval": max_pval})
        for line in fh:
            if line.startswith("#"):
                continue
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if sample_names is None:
                sample_names = [c.removeprefix("Depth_") for c in fields if c.startswith("Depth_")]
                if not sample_names:
                    raise ValueError("Cannot find Depth_* columns in CAMseq header.")
                if verbose:
                    print(f"  Samples found: {sample_names}")
                col_index = {c: i for i, c in enumerate(fields)}
                continue
            chrom = fields[0]
            pos1 = int(fields[1])
            motif = fields[2] if len(fields) > 2 else "."
            use_samples = [sample] if sample else sample_names
            if sample and sample not in sample_names:
                raise ValueError(f"Sample '{sample}' not found. Available: {sample_names}")
            depths = [int(fields[col_index[f"Depth_{s}"]]) for s in use_samples]
            ratios = [float(fields[col_index[f"Ratio_{s}"]]) for s in use_samples]
            pvals  = [float(fields[col_index[f"pval_{s}"]]) for s in use_samples]
            if max(depths) < min_depth or max(ratios) < min_ratio or min(pvals) > max_pval:
                skipped += 1
                continue
            mean_ratio = sum(ratios) / len(ratios)
            out.write(f"{chrom}\t{pos1-1}\t{pos1}\t{motif}\t{mean_ratio:.6f}\t.\n")
            written += 1
    if verbose:
        print(f"  Written: {written}  Skipped: {skipped}")
    return written


def convert_macs2_narrowpeak(input_path, output_path, mod_type="modification",
                              use_signal=True, verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting MACS2 narrowPeak: {input_path}")
    score_desc = "signalValue(fold_enrichment)" if use_signal else "score(0-1000)"
    written = 0
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "macs2_narrowpeak", score_desc, mod_type)
        for line in fh:
            if line.startswith("#") or line.startswith("track") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            chrom, start, end, name = f[0], int(f[1]), int(f[2]), f[3]
            int_score = f[4]
            strand = f[5] if f[5] in ("+", "-") else "."
            signal_val = f[6] if len(f) > 6 else "0"
            peak_offset = int(f[9]) if len(f) > 9 and f[9] not in (".", "-1") else None
            if peak_offset is not None and peak_offset >= 0:
                summit = start + peak_offset
                out_start, out_end = summit, summit + 1
            else:
                out_start, out_end = start, end
            score = signal_val if use_signal else int_score
            out.write(f"{chrom}\t{out_start}\t{out_end}\t{name}\t{score}\t{strand}\n")
            written += 1
    if verbose:
        print(f"  Written: {written}")
    return written


def convert_macs2_broadpeak(input_path, output_path, mod_type="modification",
                             use_signal=True, verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting MACS2 broadPeak: {input_path}")
    score_desc = "signalValue(fold_enrichment)" if use_signal else "score(0-1000)"
    written = 0
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "macs2_broadpeak", score_desc, mod_type)
        for line in fh:
            if line.startswith("#") or line.startswith("track") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            chrom, start, end, name = f[0], f[1], f[2], f[3]
            strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
            signal_val = f[6] if len(f) > 6 else "0"
            int_score = f[4]
            score = signal_val if use_signal else int_score
            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")
            written += 1
    if verbose:
        print(f"  Written: {written}")
    return written


def convert_exomepeak2(input_path, output_path, score_col="log2FC", min_padj=0.05,
                       mod_type="m6A", verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting exomePeak2: {input_path}")
    written = skipped = 0
    header_map = None
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "exomepeak2", score_col, mod_type, {"min_padj": min_padj})
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if header_map is None:
                lower = [c.lower() for c in f]
                chrom_col = next((f[i] for i, c in enumerate(lower)
                                  if c in ("seqnames", "chr", "chrom", "chromosome")), None)
                if chrom_col is None:
                    raise ValueError("Cannot find chromosome column in exomePeak2 header.")
                header_map = {c.lower(): i for i, c in enumerate(f)}
                for alias, canon in [("seqnames", "chr"), ("start", "start"), ("end", "end"), ("strand", "strand")]:
                    if alias in header_map and canon not in header_map:
                        header_map[canon] = header_map[alias]
                if verbose:
                    print(f"  Columns: {list(header_map.keys())}")
                continue

            def get(col, default="."):
                idx = header_map.get(col.lower())
                return f[idx] if idx is not None and idx < len(f) else default

            try:
                padj = float(get("padj", "1"))
            except ValueError:
                padj = 1.0
            if padj > min_padj:
                skipped += 1
                continue
            chrom = get("chr") or get("seqnames")
            start = get("start")
            end = get("end")
            name = get("name", f"{chrom}:{start}-{end}")
            strand = get("strand", ".")
            score = get(score_col, "0")
            try:
                start = str(int(start) - 1)
            except ValueError:
                pass
            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")
            written += 1
    if verbose:
        print(f"  Written: {written}  Skipped (padj>{min_padj}): {skipped}")
    return written


def convert_m6anet(input_path, output_path, min_prob=0.5, mod_type="m6A", verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting m6Anet: {input_path}")
    written = skipped = 0
    header_map = None
    native_mode = None
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "m6anet", "probability_modified", mod_type, {"min_prob": min_prob})
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if header_map is None:
                lower = [c.lower() for c in f]
                header_map = {c: i for i, c in enumerate(lower)}
                native_mode = "transcript_id" in header_map
                if verbose:
                    print("  Detected native transcript-space format." if native_mode else "  Detected genomic BED format.")
                continue

            def get(col, default="."):
                idx = header_map.get(col)
                return f[idx] if idx is not None and idx < len(f) else default

            if native_mode:
                prob = get("probability_modified", "0")
                try:
                    p = float(prob)
                except ValueError:
                    p = 0.0
                if p < min_prob:
                    skipped += 1
                    continue
                tx_id = get("transcript_id")
                tx_pos = get("transcript_position", "0")
                n_reads = get("n_reads", "0")
                try:
                    pos = int(tx_pos)
                except ValueError:
                    skipped += 1
                    continue
                out.write(f"{tx_id}\t{pos}\t{pos+1}\tn={n_reads}\t{prob}\t.\n")
            else:
                prob_col = next((c for c in ["probability_modified", "probability", "prob", "score"] if c in header_map), None)
                prob = get(prob_col, "0") if prob_col else (f[4] if len(f) > 4 else "0")
                try:
                    p = float(prob)
                except ValueError:
                    p = 0.0
                if p < min_prob:
                    skipped += 1
                    continue
                chrom = f[0]
                start = f[1]
                end = f[2]
                name = f[3] if len(f) > 3 else "."
                strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
                out.write(f"{chrom}\t{start}\t{end}\t{name}\t{prob}\t{strand}\n")
            written += 1
    if verbose:
        print(f"  Written: {written}  Skipped: {skipped}")
    return written


def convert_pileup(input_path, output_path, chrom_col=0, pos_col=1, pos_base=1,
                   strand_col=2, coverage_col=3, mod_count_col=4, ratio_col=None,
                   min_coverage=10, min_ratio=0.05, has_header=False,
                   mod_type="modification", verbose=True):
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if verbose:
        print(f"Converting pileup TSV: {input_path}")
    written = skipped = 0
    first = True
    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "pileup", "modification_ratio", mod_type,
                      {"min_coverage": min_coverage, "min_ratio": min_ratio})
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")
            if has_header and first:
                first = False
                continue
            first = False
            try:
                chrom = f[chrom_col]
                pos1 = int(f[pos_col])
                strand = f[strand_col] if strand_col is not None and strand_col < len(f) and f[strand_col] in ("+", "-") else "."
                coverage = int(f[coverage_col])
                mod_cnt = int(f[mod_count_col])
            except (ValueError, IndexError):
                skipped += 1
                continue
            if coverage < min_coverage:
                skipped += 1
                continue
            if ratio_col is not None and ratio_col < len(f):
                try:
                    ratio = float(f[ratio_col])
                except ValueError:
                    ratio = mod_cnt / coverage if coverage > 0 else 0.0
            else:
                ratio = mod_cnt / coverage if coverage > 0 else 0.0
            if ratio < min_ratio:
                skipped += 1
                continue
            start = pos1 - pos_base
            out.write(f"{chrom}\t{start}\t{start+1}\tcov={coverage};mod={mod_cnt}\t{ratio:.6f}\t{strand}\n")
            written += 1
    if verbose:
        print(f"  Written: {written}  Skipped: {skipped}")
    return written


SUPPORTED_FORMATS = {
    "camseq": convert_camseq,
    "macs2-narrowpeak": convert_macs2_narrowpeak,
    "macs2-broadpeak": convert_macs2_broadpeak,
    "exomepeak2": convert_exomepeak2,
    "m6anet": convert_m6anet,
    "pileup": convert_pileup,
}
# ── END COPIED CODE ──────────────────────────────────────────


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(
        description="Convert tool-specific RNA modification outputs to standard BED6.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Supported formats: camseq, macs2-narrowpeak, macs2-broadpeak, exomepeak2, m6anet, pileup",
    )
    p.add_argument("--format", required=True, metavar="FMT",
                   help="Source format (camseq|macs2-narrowpeak|macs2-broadpeak|exomepeak2|m6anet|pileup)")
    p.add_argument("--input", required=True, help="Input file from the source tool (.gz supported)")
    p.add_argument("--output", required=True, help="Output BED6 file")
    p.add_argument("--mod-type", default="m6A", help="Modification type label in output header [m6A]")

    # camseq / pileup shared
    p.add_argument("--min-coverage", type=int, help="Minimum depth filter (camseq, pileup)")
    p.add_argument("--min-ratio", type=float, help="Minimum modification ratio filter")
    p.add_argument("--max-pval", type=float, help="Maximum p-value filter (camseq)")
    p.add_argument("--sample", help="CAMseq: single sample to use; default aggregates all")

    # macs2
    p.add_argument("--use-int-score", action="store_true",
                   help="MACS2: use col5 integer score instead of signalValue")

    # exomepeak2
    p.add_argument("--min-padj", type=float, help="exomePeak2: adjusted p-value cutoff")
    p.add_argument("--score-col", help="exomePeak2: score column to use (log2FC|score|pvalue)")

    # m6anet
    p.add_argument("--min-prob", type=float, help="m6Anet: probability cutoff")

    # pileup
    p.add_argument("--has-header", action="store_true", help="pileup: skip first row as header")
    p.add_argument("--pos-base", type=int, choices=[0, 1], help="pileup: coordinate base of pos column")

    args = p.parse_args()
    fmt = args.format.lower().replace("_", "-")
    if fmt not in SUPPORTED_FORMATS:
        sys.exit(f"Error: unsupported format '{args.format}'. Choose from: {', '.join(SUPPORTED_FORMATS)}")

    fn = SUPPORTED_FORMATS[fmt]
    kwargs = {"input_path": args.input, "output_path": args.output,
              "mod_type": args.mod_type, "verbose": True}

    if fmt == "camseq":
        if args.min_coverage is not None: kwargs["min_depth"] = args.min_coverage
        if args.min_ratio is not None: kwargs["min_ratio"] = args.min_ratio
        if args.max_pval is not None: kwargs["max_pval"] = args.max_pval
        if args.sample is not None: kwargs["sample"] = args.sample
    elif fmt in ("macs2-narrowpeak", "macs2-broadpeak"):
        kwargs["use_signal"] = not args.use_int_score
    elif fmt == "exomepeak2":
        if args.min_padj is not None: kwargs["min_padj"] = args.min_padj
        if args.score_col is not None: kwargs["score_col"] = args.score_col
    elif fmt == "m6anet":
        if args.min_prob is not None: kwargs["min_prob"] = args.min_prob
    elif fmt == "pileup":
        if args.min_coverage is not None: kwargs["min_coverage"] = args.min_coverage
        if args.min_ratio is not None: kwargs["min_ratio"] = args.min_ratio
        if args.has_header: kwargs["has_header"] = True
        if args.pos_base is not None: kwargs["pos_base"] = args.pos_base

    fn(**kwargs)
