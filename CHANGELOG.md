# Changelog

## [1.0.0] - 2026-12-14

### Added
- `convert` command: normalize CAMseq, MACS2 narrowPeak/broadPeak, exomePeak2, m6Anet, and generic pileup outputs to standard BED6
- `stats-plot`, `motif-plot`, `annotate-plot`, `conservation-plot` visualization commands
- Peak data auto-detection: single-base vs peak BED is detected automatically across all modules
- `--mod-type` parameter on all analysis commands (m6A, m5C, Psi, etc.)
- lncRNA / ncRNA support: `gene_biotype` column in `annotate-sites` output; `lncrna_exon` region label
- 9 standalone scripts in `standalone_scripts/` — each works without installing the package
- `pm6a_plot.py` standalone plotting script

### Changed
- Unified input parameter names across CLI: `--bed` / `--annotation` are now the primary names; old names kept as aliases
- Core install dependencies reduced to `numpy` + `pandas`; all other deps split into per-feature extras
- `diff-m6a` peak mode uses interval-overlap matching instead of exact position matching; `--ratio-threshold` ignored for peak input
- `summarize_m6a_regions` output adds `lncrna_exon_sites` / `lncrna_exon_percentage` keys (backward-compatible)

### Fixed
- Region priority updated: `lncrna_exon` (3) sits between `3utr` and `noncoding`
- `conserve-pair` peak mode uses peak centre as transcript coordinate input

## [0.1.0] - 2026-06-27

### Added
- Initial release with stats, batch, motif, annotate-sites, metagene-bin/plot, ejc-triplet/batch/plot, diff-m6a, translate-cds, extract-orthologs, conserve-pair, summarize-conservation, orthology workflow, plot-chord
- Full test suite (80 tests)
- Python API and CLI entry points
