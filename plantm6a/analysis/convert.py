#!/usr/bin/env python3
"""
Convert various RNA modification tool outputs to a standard BED6 format.

Standard output columns:
  chrom  start(0-based)  end  name  score  strand

Score semantics depend on the source format and are recorded in the
output file header comment.
"""

from pathlib import Path
import gzip
import sys


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _open(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def _write_header(out, source_fmt, score_col, mod_type, extra=None):
    out.write(f"# plantm6a convert  source={source_fmt}  mod_type={mod_type}  score={score_col}\n")
    if extra:
        for k, v in extra.items():
            out.write(f"# {k}={v}\n")


# ---------------------------------------------------------------------------
# CAMseq (trichromat filter_sites output)
# chrom  pos(1-based)  motif  Depth_s1  Uncon_s1  Ratio_s1  Bg_s1  pval_s1  [...]
# strand is NOT in the file; fwd/rev were merged — output strand as "."
# unless the user passes --strand-col or the motif encodes strand.
# ---------------------------------------------------------------------------

def convert_camseq(
    input_path,
    output_path,
    min_depth=10,
    min_ratio=0.05,
    max_pval=0.05,
    sample=None,
    mod_type="m6A",
    verbose=True,
):
    """Convert m6A-CAMseq / trichromat filter_sites TSV(.gz) to BED6.

    Score column = Ratio for the chosen sample (or mean Ratio across all
    samples when sample is None).  Name = motif context.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if verbose:
        print(f"Converting CAMseq: {input_path}")

    written = skipped = 0
    sample_names = None   # resolved from header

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

            # First real line is the header
            if sample_names is None:
                # cols: chrom pos motif Depth_s Uncon_s Ratio_s Bg_s pval_s ...
                sample_names = [c.removeprefix("Depth_")
                                for c in fields if c.startswith("Depth_")]
                if not sample_names:
                    raise ValueError(
                        "Cannot find Depth_* columns in CAMseq header. "
                        "Make sure you are passing the filtered TSV output."
                    )
                if verbose:
                    print(f"  Samples found: {sample_names}")
                col_index = {c: i for i, c in enumerate(fields)}
                continue

            chrom = fields[0]
            pos1 = int(fields[1])          # 1-based in CAMseq
            motif = fields[2] if len(fields) > 2 else "."

            # Pick the target sample or aggregate
            if sample:
                if sample not in sample_names:
                    raise ValueError(f"Sample '{sample}' not found. Available: {sample_names}")
                use_samples = [sample]
            else:
                use_samples = sample_names

            depths = [int(fields[col_index[f"Depth_{s}"]]) for s in use_samples]
            uncons = [int(fields[col_index[f"Uncon_{s}"]]) for s in use_samples]
            ratios = [float(fields[col_index[f"Ratio_{s}"]]) for s in use_samples]
            pvals  = [float(fields[col_index[f"pval_{s}"]]) for s in use_samples]

            max_depth = max(depths)
            max_ratio = max(ratios)
            min_p     = min(pvals)

            if max_depth < min_depth or max_ratio < min_ratio or min_p > max_pval:
                skipped += 1
                continue

            mean_ratio = sum(ratios) / len(ratios)
            start = pos1 - 1   # convert to 0-based
            end = pos1
            name = motif
            score = f"{mean_ratio:.6f}"
            strand = "."       # CAMseq merges strands; unknown after join

            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")
            written += 1

    if verbose:
        print(f"  Written: {written}  Skipped (threshold): {skipped}")
    return written


# ---------------------------------------------------------------------------
# MACS2 narrowPeak
# chrom chromStart chromEnd name score strand signalValue pValue qValue peak
# col5 (score) is an integer 0-1000; signalValue (col7) is fold enrichment
# ---------------------------------------------------------------------------

def convert_macs2_narrowpeak(
    input_path,
    output_path,
    mod_type="modification",
    use_signal=True,
    verbose=True,
):
    """Convert MACS2 narrowPeak to BED6.

    By default, score = signalValue (fold enrichment, col7).
    With use_signal=False, score = col5 integer score (0-1000).
    Peak centre (chromStart + peak_offset) is used as a single-base
    representative position when the peak offset column is present;
    otherwise the interval is kept as-is.
    """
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
            int_score   = f[4]
            strand      = f[5] if f[5] in ("+", "-") else "."
            signal_val  = f[6] if len(f) > 6 else "0"
            peak_offset = int(f[9]) if len(f) > 9 and f[9] not in (".", "-1") else None

            # Use peak summit as representative point if available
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


# ---------------------------------------------------------------------------
# MACS2 broadPeak (no summit column)
# chrom chromStart chromEnd name score strand signalValue pValue qValue
# ---------------------------------------------------------------------------

def convert_macs2_broadpeak(
    input_path,
    output_path,
    mod_type="modification",
    use_signal=True,
    verbose=True,
):
    """Convert MACS2 broadPeak to BED6 (intervals kept as-is, no summit)."""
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
            strand     = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
            signal_val = f[6] if len(f) > 6 else "0"
            int_score  = f[4]

            score = signal_val if use_signal else int_score
            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")
            written += 1

    if verbose:
        print(f"  Written: {written}")
    return written


# ---------------------------------------------------------------------------
# exomePeak2
# Standard output is a BED-like TSV with extra statistical columns.
# Typical columns: seqnames start end width strand score log2FC pvalue padj
# (column order varies by exomePeak2 version; we auto-detect)
# ---------------------------------------------------------------------------

def convert_exomepeak2(
    input_path,
    output_path,
    score_col="log2FC",
    min_padj=0.05,
    mod_type="m6A",
    verbose=True,
):
    """Convert exomePeak2 output to BED6.

    score_col: 'log2FC', 'score', or 'pvalue' — which column to put in col5.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if verbose:
        print(f"Converting exomePeak2: {input_path}")

    written = skipped = 0
    header_map = None

    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "exomepeak2", score_col, mod_type,
                      {"min_padj": min_padj})

        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")

            if header_map is None:
                # auto-detect header (exomePeak2 always writes a header)
                lower = [c.lower() for c in f]
                # accept seqnames or chr/chrom
                chrom_candidates = ["seqnames", "chr", "chrom", "chromosome"]
                chrom_col = next((f[i] for i, c in enumerate(lower) if c in chrom_candidates), None)
                if chrom_col is None:
                    raise ValueError("Cannot find chromosome column in exomePeak2 header.")
                header_map = {c.lower(): i for i, c in enumerate(f)}
                # normalise aliases
                for alias, canon in [("seqnames", "chr"), ("start", "start"),
                                      ("end", "end"), ("strand", "strand")]:
                    if alias in header_map and canon not in header_map:
                        header_map[canon] = header_map[alias]
                if verbose:
                    print(f"  Columns: {list(header_map.keys())}")
                continue

            def get(col, default="."):
                idx = header_map.get(col.lower())
                return f[idx] if idx is not None and idx < len(f) else default

            # filter by padj
            padj_str = get("padj", "1")
            try:
                padj = float(padj_str)
            except ValueError:
                padj = 1.0
            if padj > min_padj:
                skipped += 1
                continue

            chrom  = get("chr") or get("seqnames")
            start  = get("start")
            end    = get("end")
            name   = get("name", f"{chrom}:{start}-{end}")
            strand = get("strand", ".")
            score  = get(score_col, "0")

            # exomePeak2 uses 1-based coords; convert start to 0-based
            try:
                start = str(int(start) - 1)
            except ValueError:
                pass

            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")
            written += 1

    if verbose:
        print(f"  Written: {written}  Skipped (padj>{min_padj}): {skipped}")
    return written


# ---------------------------------------------------------------------------
# m6Anet
# Typical columns: transcript_id  transcript_position  n_reads  probability_modified
# (genomic coordinates need separate mapping; we convert transcript coords)
# Alternatively, some workflows output a genomic BED with probability column.
# We support the genomic-BED variant here (chr start end name prob strand).
# ---------------------------------------------------------------------------

def convert_m6anet(
    input_path,
    output_path,
    min_prob=0.5,
    mod_type="m6A",
    verbose=True,
):
    """Convert m6Anet genomic output to BED6.

    Expects columns: chrom  pos(0-based start)  end  name  probability  strand
    OR the native transcript-space TSV:
      transcript_id  transcript_position  n_reads  probability_modified  ...

    For native transcript-space format a genome BAM is required for coordinate
    lifting (not implemented here); use the genomic BED variant instead.
    Score = probability_modified.
    """
    input_path = Path(input_path)
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if verbose:
        print(f"Converting m6Anet: {input_path}")

    written = skipped = 0
    header_map = None
    native_mode = None   # True = transcript-space, False = genomic BED

    with _open(input_path) as fh, open(output_path, "w") as out:
        _write_header(out, "m6anet", "probability_modified", mod_type,
                      {"min_prob": min_prob})

        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            f = line.split("\t")

            if header_map is None:
                lower = [c.lower() for c in f]
                header_map = {c: i for i, c in enumerate(lower)}
                # detect mode
                native_mode = "transcript_id" in header_map
                if native_mode:
                    if verbose:
                        print("  Detected native transcript-space format.")
                        print("  WARNING: transcript coordinates cannot be lifted to genome "
                              "without a BAM/GTF. Output will use transcript_id as chrom "
                              "and transcript_position as pos. Use genomic BED output from "
                              "m6Anet for genome-level analysis.")
                else:
                    if verbose:
                        print("  Detected genomic BED format.")
                continue

            def get(col, default="."):
                idx = header_map.get(col)
                return f[idx] if idx is not None and idx < len(f) else default

            if native_mode:
                tx_id   = get("transcript_id")
                tx_pos  = get("transcript_position", "0")
                prob    = get("probability_modified", "0")
                n_reads = get("n_reads", "0")
                try:
                    p = float(prob)
                except ValueError:
                    p = 0.0
                if p < min_prob:
                    skipped += 1
                    continue
                try:
                    pos = int(tx_pos)
                except ValueError:
                    skipped += 1
                    continue
                name = f"n={n_reads}"
                out.write(f"{tx_id}\t{pos}\t{pos+1}\t{name}\t{prob}\t.\n")
            else:
                # genomic BED mode
                prob_col = next(
                    (c for c in ["probability_modified", "probability", "prob", "score"]
                     if c in header_map),
                    None,
                )
                prob = get(prob_col, "0") if prob_col else f[4] if len(f) > 4 else "0"
                try:
                    p = float(prob)
                except ValueError:
                    p = 0.0
                if p < min_prob:
                    skipped += 1
                    continue
                chrom  = f[0]
                start  = f[1]
                end    = f[2]
                name   = f[3] if len(f) > 3 else "."
                strand = f[5] if len(f) > 5 and f[5] in ("+", "-") else "."
                out.write(f"{chrom}\t{start}\t{end}\t{name}\t{prob}\t{strand}\n")

            written += 1

    if verbose:
        print(f"  Written: {written}  Skipped (prob<{min_prob}): {skipped}")
    return written


# ---------------------------------------------------------------------------
# Generic pileup TSV
# chrom  pos(1-based)  strand  coverage  mod_count  [mod_ratio]
# Covers GLORI, MAZTER-seq, custom pileup outputs.
# ---------------------------------------------------------------------------

def convert_pileup(
    input_path,
    output_path,
    chrom_col=0,
    pos_col=1,
    pos_base=1,
    strand_col=2,
    coverage_col=3,
    mod_count_col=4,
    ratio_col=None,
    min_coverage=10,
    min_ratio=0.05,
    has_header=False,
    mod_type="modification",
    verbose=True,
):
    """Convert a generic pileup-style TSV to BED6.

    Columns are 0-indexed. If ratio_col is None, ratio = mod_count/coverage.
    Score = modification ratio.
    """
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
                chrom    = f[chrom_col]
                pos1     = int(f[pos_col])
                strand   = f[strand_col] if strand_col is not None and strand_col < len(f) and f[strand_col] in ("+", "-") else "."
                coverage = int(f[coverage_col])
                mod_cnt  = int(f[mod_count_col])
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

            start = pos1 - pos_base       # convert to 0-based
            end   = start + 1
            name  = f"cov={coverage};mod={mod_cnt}"
            out.write(f"{chrom}\t{start}\t{end}\t{name}\t{ratio:.6f}\t{strand}\n")
            written += 1

    if verbose:
        print(f"  Written: {written}  Skipped (threshold): {skipped}")
    return written


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

SUPPORTED_FORMATS = {
    "camseq":           convert_camseq,
    "macs2-narrowpeak": convert_macs2_narrowpeak,
    "macs2-broadpeak":  convert_macs2_broadpeak,
    "exomepeak2":       convert_exomepeak2,
    "m6anet":           convert_m6anet,
    "pileup":           convert_pileup,
}

__all__ = [
    "convert_camseq",
    "convert_macs2_narrowpeak",
    "convert_macs2_broadpeak",
    "convert_exomepeak2",
    "convert_m6anet",
    "convert_pileup",
    "SUPPORTED_FORMATS",
]
