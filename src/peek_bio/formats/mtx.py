"""Matrix Market (.mtx) file preview — 10x Genomics sparse count matrices."""

import os

from peek_bio.detect import FormatType
from peek_bio.display import (
    Style,
    explain,
    header_line,
    qc_warn,
    section,
    separator,
)
from peek_bio.formats import register
from peek_bio.utils import fmt_int, open_maybe_gzip


def _find_companion(mtx_path, names):
    """Look for a companion file (barcodes.tsv, features.tsv, etc.) in the same dir.

    Checks both plain and .gz variants. Returns (path, is_compressed) or (None, False).
    """
    dirpath = os.path.dirname(mtx_path)
    for name in names:
        for suffix in ("", ".gz"):
            candidate = os.path.join(dirpath, name + suffix)
            if os.path.isfile(candidate):
                return candidate, suffix == ".gz"
    return None, False


def _count_lines(path, is_compressed):
    """Count non-empty lines in a companion TSV file."""
    count = 0
    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#") and not line.startswith("%"):
                count += 1
    return count


def _read_feature_types(path, is_compressed, max_lines=10000):
    """Read feature types from features.tsv (col 3 if present).

    10x features.tsv format: feature_id\tfeature_name\tfeature_type
    Returns a Counter of feature types, or empty Counter.
    """
    from collections import Counter

    types = Counter()
    n = 0
    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) >= 3:
                types[cols[2]] += 1
            n += 1
            if n >= max_lines:
                break
    return types


def _read_mt_gene_indices(features_path, is_compressed):
    """Identify mitochondrial gene row indices from a features.tsv file.

    A gene is considered mitochondrial if its name (col 2 if present, else
    col 1) starts with "MT-", "mt-", or "Mt-" (human, fly, mouse conventions).
    Returns a set of 1-based row indices.
    """
    mt_indices = set()
    with open_maybe_gzip(features_path, is_compressed) as f:
        for i, line in enumerate(f, start=1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            # Prefer col 2 (gene symbol) if present, else col 1 (id)
            name = cols[1] if len(cols) >= 2 else cols[0]
            if name.startswith(("MT-", "mt-", "Mt-")):
                mt_indices.add(i)
    return mt_indices


def _compute_mt_fraction(mtx_path, mtx_compressed, mt_row_indices,
                          n_rows, n_cols, is_genes_in_rows,
                          max_entries=5_000_000):
    """Stream the MTX matrix and compute the per-cell mitochondrial fraction.

    For 10x convention, genes are rows and cells are columns; if the matrix
    is transposed (cells in rows), we swap. Skips computation if the
    matrix has too many entries (returns None).

    Returns dict with:
      - median_mt_pct
      - mean_mt_pct
      - n_high_mt (cells with MT% > 20)
      - pct_high_mt (fraction of cells with MT% > 20)
      - n_cells_evaluated
      - n_cells_with_total_zero
    """
    if not mt_row_indices:
        return None

    n_cells = n_cols if is_genes_in_rows else n_rows
    if n_cells <= 0:
        return None
    total_per_cell = [0] * n_cells
    mt_per_cell = [0] * n_cells

    n_processed = 0
    with open_maybe_gzip(mtx_path, mtx_compressed) as f:
        # Skip header lines (% comments and the first dims line)
        seen_dims = False
        for line in f:
            line = line.strip()
            if not line or line.startswith("%"):
                continue
            if not seen_dims:
                seen_dims = True  # the "rows cols nnz" line
                continue
            parts = line.split()
            if len(parts) < 3:
                continue
            try:
                r = int(parts[0])
                c = int(parts[1])
                v = float(parts[2])
            except ValueError:
                continue
            n_processed += 1
            if n_processed > max_entries:
                return None
            if is_genes_in_rows:
                cell_idx = c - 1
                gene_row = r
            else:
                cell_idx = r - 1
                gene_row = c
            if 0 <= cell_idx < n_cells:
                total_per_cell[cell_idx] += v
                if gene_row in mt_row_indices:
                    mt_per_cell[cell_idx] += v

    fractions = []
    n_zero = 0
    for total, mt in zip(total_per_cell, mt_per_cell):
        if total > 0:
            fractions.append(mt / total * 100)
        else:
            n_zero += 1

    if not fractions:
        return None

    fractions.sort()
    n = len(fractions)
    return {
        "median_mt_pct": fractions[n // 2],
        "mean_mt_pct": sum(fractions) / n,
        "n_high_mt": sum(1 for f in fractions if f > 20),
        "pct_high_mt": sum(1 for f in fractions if f > 20) / n * 100,
        "n_cells_evaluated": n,
        "n_cells_with_total_zero": n_zero,
    }


def peek_mtx(path, is_compressed, opts):
    """Preview a Matrix Market (.mtx) file.

    Parses the header to get dimensions and non-zero count.
    Looks for companion barcodes.tsv and features.tsv files
    (standard 10x Genomics directory layout).
    """
    n_rows = 0
    n_cols = 0
    n_nonzero = 0
    matrix_type = ""
    data_type = ""
    symmetry = ""

    # Parse the Matrix Market header
    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.strip()

            # %%MatrixMarket header line
            if line.startswith("%%MatrixMarket"):
                parts = line.split()
                # %%MatrixMarket matrix coordinate real general
                if len(parts) >= 3:
                    matrix_type = parts[2]  # "coordinate" or "array"
                if len(parts) >= 4:
                    data_type = parts[3]  # "real", "integer", "complex", "pattern"
                if len(parts) >= 5:
                    symmetry = parts[4]  # "general", "symmetric", etc.
                continue

            # Skip comment lines
            if line.startswith("%"):
                continue

            # First non-comment line: rows cols nnz
            parts = line.split()
            if len(parts) >= 3:
                try:
                    n_rows = int(parts[0])
                    n_cols = int(parts[1])
                    n_nonzero = int(parts[2])
                except ValueError:
                    pass
            break

    if n_rows == 0 and n_cols == 0:
        header_line(os.path.basename(path), "empty file")
        return

    # Determine if this looks like a 10x matrix (genes x cells or cells x genes)
    # 10x convention: features (genes) as rows, barcodes (cells) as columns
    # But some tools transpose. We'll detect from companion files.
    barcodes_path, bc_compressed = _find_companion(
        path, ["barcodes.tsv", "cells.tsv"]
    )
    features_path, ft_compressed = _find_companion(
        path, ["features.tsv", "genes.tsv"]
    )

    # Count companion files to validate dimensions
    n_barcodes = None
    n_features = None
    if barcodes_path:
        n_barcodes = _count_lines(barcodes_path, bc_compressed)
    if features_path:
        n_features = _count_lines(features_path, ft_compressed)

    # Determine orientation: are rows=genes, cols=cells (10x standard)?
    is_10x = False
    genes_label = "genes"
    cells_label = "cells"
    n_genes = n_rows
    n_cells = n_cols

    if n_features is not None and n_barcodes is not None:
        if n_features == n_rows and n_barcodes == n_cols:
            is_10x = True
            n_genes = n_rows
            n_cells = n_cols
        elif n_features == n_cols and n_barcodes == n_rows:
            # Transposed
            is_10x = True
            n_genes = n_cols
            n_cells = n_rows

    # Sparsity
    total_entries = n_rows * n_cols if n_rows > 0 and n_cols > 0 else 1
    sparsity = (1 - n_nonzero / total_entries) * 100 if total_entries > 0 else 0

    # Detail string
    detail_parts = ["Matrix Market"]
    if matrix_type:
        detail_parts.append(matrix_type)
    if data_type:
        detail_parts.append(data_type)

    if is_10x:
        summary = f"{fmt_int(n_cells)} cells x {fmt_int(n_genes)} {genes_label}"
    else:
        summary = f"{fmt_int(n_rows)} x {fmt_int(n_cols)}"

    header_line(
        os.path.basename(path),
        summary,
        ", ".join(detail_parts),
        size=opts.get("file_size"),
    )
    separator()

    ex = opts.get("explain", False)
    if ex:
        explain([
            "Matrix Market (.mtx) is a sparse matrix format commonly used by 10x Genomics Cell Ranger.",
            "Each entry represents a non-zero count (e.g., UMI counts for a gene in a cell).",
        ])

    # Non-zero entries + sparsity
    section("Non-zero", f"{fmt_int(n_nonzero)} entries ({sparsity:.1f}% sparse)")
    if ex:
        explain("Most gene-cell combinations have zero counts. 95-99% sparsity is typical for scRNA-seq.")

    # Dimensions
    if is_10x:
        section("Cells", fmt_int(n_cells))
        section("Features", fmt_int(n_genes))
    else:
        section("Rows", fmt_int(n_rows))
        section("Columns", fmt_int(n_cols))

    # Mean counts per cell (rough estimate)
    if is_10x and n_cells > 0:
        mean_per_cell = n_nonzero / n_cells
        section("Mean nnz/cell", fmt_int(int(mean_per_cell)))
        if ex:
            explain("Average number of detected genes (non-zero entries) per cell. Typical range: 500-5,000 for scRNA-seq.")

    # Mitochondrial fraction analysis (only for 10x layouts with features.tsv).
    # Computed by streaming the MTX matrix; can be slow for huge files.
    mt_stats = None
    if is_10x and features_path and n_nonzero <= 5_000_000:
        try:
            mt_indices = _read_mt_gene_indices(features_path, ft_compressed)
            if mt_indices:
                # Determine orientation from the dims-vs-companion mapping
                is_genes_in_rows = (n_features == n_rows)
                mt_stats = _compute_mt_fraction(
                    path, is_compressed, mt_indices,
                    n_rows, n_cols, is_genes_in_rows,
                )
                if mt_stats is not None:
                    section(
                        "Mitochondrial %",
                        f"median {mt_stats['median_mt_pct']:.1f}%, "
                        f"mean {mt_stats['mean_mt_pct']:.1f}%  "
                        f"({mt_stats['n_high_mt']:,} cells > 20%)"
                    )
                    if ex:
                        explain([
                            "Fraction of UMI counts coming from mitochondrial genes per cell.",
                            "High MT% (>20%) typically indicates dying or stressed cells.",
                        ])
        except Exception:
            mt_stats = None

    # Feature types from features.tsv (10x v3 format)
    if features_path:
        feature_types = _read_feature_types(features_path, ft_compressed)
        if feature_types:
            parts = [f"{fmt_int(c)} {t}" for t, c in feature_types.most_common(5)]
            section("Feature types", ", ".join(parts))

    # Companion files
    companions = []
    if barcodes_path:
        companions.append(os.path.basename(barcodes_path))
    if features_path:
        companions.append(os.path.basename(features_path))
    if companions:
        section("Companions", ", ".join(companions))
    else:
        section("Companions", f"{Style.DIM}none found{Style.RESET}")

    # Matrix properties
    if symmetry and symmetry != "general":
        section("Symmetry", symmetry)

    # ── QC warnings ──────────────────────────────────────────────────
    warns = []
    if is_10x and n_cells < 100:
        warns.append(f"Very few cells ({fmt_int(n_cells)})")
    if n_nonzero == 0:
        warns.append("Matrix has zero non-zero entries")
    if is_10x and n_cells > 0:
        mean_per_cell = n_nonzero / n_cells
        if mean_per_cell < 200:
            warns.append(f"Low gene detection ({int(mean_per_cell)} genes/cell). Possible low-quality cells.")
    # Mitochondrial fraction QC
    if mt_stats is not None:
        if mt_stats["median_mt_pct"] > 20:
            warns.append(
                f"High median mitochondrial fraction ({mt_stats['median_mt_pct']:.1f}%). "
                f"Many cells may be dying or stressed."
            )
        elif mt_stats["pct_high_mt"] > 20:
            warns.append(
                f"{mt_stats['pct_high_mt']:.0f}% of cells have MT% > 20. "
                f"Consider tightening cell filtering."
            )
    if not barcodes_path and not features_path:
        warns.append("No companion files found (barcodes.tsv, features.tsv). Is this a 10x directory?")
    if warns:
        print()
        for w in warns:
            qc_warn(w)


register(FormatType.MTX, peek_mtx)
