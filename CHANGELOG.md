# Changelog

## 0.2.0 (2026-05-16)

Major release: domain-aware archetype recognition, statistical column analysis,
and value-based column relationship detection.

### Added — archetype recognition

peek now identifies the SPECIFIC kind of bioinformatics file it's looking at,
beyond just the format, and applies domain-specific intelligence:

- **DESeq2** differential expression results — surfaces genes tested,
  significance counts at FDR 0.05/0.01, median log2FC, baseMean range.
  Checks `padj >= pvalue` (BH ordering) and `stat ≈ log2FC/lfcSE`.
- **edgeR** results — distinct from DESeq2 via `logCPM`. Same checks adapted.
- **limma** topTable output — fingerprinted via `AveExpr` + `B`. Reports
  significance, B > 0 (posterior prob DE > 50%), median logFC.
- **featureCounts** — bulk RNA-seq counts matrix. Reports gene count,
  per-sample library sizes, max/min ratio, flags unbalanced libraries.
- **Salmon/Kallisto** transcript quantification — checks TPM sums to ~1M,
  detection rate, flags truncated outputs.
- **GWAS summary statistics** — auto-detects via column synonyms
  (CHR/BP/SNP/A1/A2/BETA/SE/P). Computes genomic inflation λ via
  Beasley-Springer-Moro inverse normal + chi-square median ratio.
  Reports significance counts at P<5e-8 and P<1e-5.
- **Cell Ranger** `metrics_summary.csv` — single-row archetype with
  sequencing saturation, cell count, Q30 base quality checks.
- **Seurat FindMarkers** output — single-cell DE via `pct.1`/`pct.2`/
  `p_val_adj` fingerprint.
- **Scanpy rank_genes_groups** export — alternative single-cell DE.
- **MACS2 peaks.xls** — ChIP-seq peaks via pileup + fold_enrichment +
  -log10 columns. Reports peak count, width, fold enrichment, sig at
  q<0.05/0.01.
- **HOMER annotatePeaks** — ChIP-seq peak-to-gene annotation. Distance
  to TSS distribution, breakdown by promoter/nearby/distal/far tiers.
- **DiffBind report** — differential binding for ChIP/ATAC. Sites,
  significance, fold change up/down balance.
- **FIMO** TSV — motif scanning output. Total hits, score and p-value
  range, q-value < p-value ordering check.

Each archetype declares (detect, analyze, warnings) functions in
`peek_bio.archetypes` and registers via a single registry entry. Adding
new archetypes requires no changes to the format-handler code.

### Added — statistical column analysis

For numeric columns in CSV/TSV files, peek now classifies the empirical
distribution shape into one of:

- `normal`, `log-normal`, `right-skewed`, `left-skewed`
- `uniform`, `bimodal`, `zero-inflated`
- `discrete`, `constant`, `near-constant`

The classifier uses Pearson's second skewness coefficient, log-transform
robustness check, simple peak counting on a smoothed histogram, and
a coefficient-of-variation test on bin counts. Returns `None` for
under-powered samples (n < 20) rather than guessing.

### Added — value-based column relationship detection

Pairs of numeric columns are now checked for hidden mathematical
relationships, regardless of column names:

- **Negation** (`B = -A`) — reported as "perfectly anti-correlated"
- **Pure scaling** (`B = m·A`) — with hint when `m ≈ 1/√n` for small `n`
  (consistent with SD → SEM conversion)
- **Pure shift** (`B = A + c`)
- **Full linear** (`B = m·A + c`)
- **Log-transform** (`B = log(A)` or `A = log(B)`)
- **Generic correlation** (Pearson r > 0.98 with no clean transform)

Catches renamed duplicates, unit conversions, derived columns, and
SD↔SEM conversions across paper revisions. Capped at 50 numeric columns
per file to keep pairwise checks tractable.

### Added — automated mean/error pair detection

Inspired by suffix conventions (`X_err`, `X_sd`, `X_sem`, etc.), peek
now identifies effect-size/standard-error column pairs and reports
median SNR and the fraction of rows where error exceeds the absolute
mean. Pairs identified by archetype recognition (e.g. DESeq2's
`log2FoldChange`/`lfcSE`) are also injected into this analysis even
when their names don't follow the suffix convention.

### Added — new format support

- **MTX** (Matrix Market) — sparse count matrices. Detects 10x Genomics
  layout (companion `barcodes.tsv`, `features.tsv`/`genes.tsv`),
  reports cells × genes, sparsity, mean genes per cell, feature types.

### Added — convenience features

- `peek DIRECTORY` — scan a folder, group files by format, count by
  category, detect FASTQ R1/R2 pairs and indexed BAMs.
- `peek -r DIRECTORY` — recursive directory scan.
- `peek R1.fq R2.fq` — paired FASTQ comparison with side-by-side stats.
- `peek https://...` — preview a file from a URL (auto-downloads to a
  temp file, cleans up on exit).
- `peek --explain` — adds plain-English annotations to every metric in
  the output. Aimed at users new to a format.
- `peek --full` — disables truncation (currently in the ideas roadmap;
  not yet implemented).
- File size displayed in the header line for all formats.

### Added — robustness

- `to_numeric()` now strips thousands-separator commas (`"4,231"` → 4231)
  and trailing percent signs (`"62.4%"` → 62.4). Helpful for any
  human-formatted CSV but particularly for Cell Ranger metrics.
- Format auto-detection via content sniffing as fallback when extension
  detection fails (e.g., a `.txt` file containing VCF).
- `_has_header()` heuristic uses the same relaxed numeric parser.
- `.sf` extension recognized as TSV (Salmon's standard quant output).

### Added — testing

- 450 tests, up from 254 in v0.1.0.
- New test modules: `test_analysis.py`, `test_archetypes.py`,
  `test_csv_cleanup.py`, `test_directory.py`, `test_explain.py`,
  `test_mtx.py`, `test_url.py`.
- New fixtures including synthetic-corrupted DESeq2 data, related
  columns CSV, and dirty CSV with planted artifacts.

## 0.1.0 (2026-04-15)

Initial release: 11 format handlers, automatic format detection by
extension and magic bytes, QC warnings, sparkline visualizations.
Published to PyPI and bioconda.
