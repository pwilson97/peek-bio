"""Tests for MTX (Matrix Market) handler."""

import os
import tempfile

from conftest import extract_header, extract_section, fixture_path, has_qc_warning, run_handler
from peek_bio.formats.mtx import peek_mtx


class TestSimpleMtx:
    """test_matrix.mtx: 5x3 sparse matrix, no companion files."""

    def setup_method(self):
        self.output = run_handler(peek_mtx, fixture_path("test_matrix.mtx"))

    def test_dimensions_in_header(self):
        header = extract_header(self.output)
        assert "5" in header
        assert "3" in header

    def test_format_detail(self):
        assert "Matrix Market" in self.output

    def test_nonzero_count(self):
        nz = extract_section(self.output, "Non-zero")
        assert "8" in nz

    def test_sparsity(self):
        nz = extract_section(self.output, "Non-zero")
        assert "46.7%" in nz

    def test_no_companions_warning(self):
        assert has_qc_warning(self.output, "No companion files")


class TestTenXMatrix:
    """10x_matrix/: 5 genes x 3 cells with barcodes.tsv and features.tsv."""

    def setup_method(self):
        self.output = run_handler(
            peek_mtx,
            fixture_path("10x_matrix/matrix.mtx"),
        )

    def test_cells_in_header(self):
        header = extract_header(self.output)
        assert "3 cells" in header

    def test_genes_in_header(self):
        header = extract_header(self.output)
        assert "5 genes" in header

    def test_cells_section(self):
        cells = extract_section(self.output, "Cells")
        assert "3" in cells

    def test_features_section(self):
        feat = extract_section(self.output, "Features")
        assert "5" in feat

    def test_feature_types(self):
        ft = extract_section(self.output, "Feature types")
        assert "Gene Expression" in ft

    def test_companions(self):
        comp = extract_section(self.output, "Companions")
        assert "barcodes.tsv" in comp
        assert "features.tsv" in comp

    def test_mean_nnz(self):
        nnz = extract_section(self.output, "Mean nnz/cell")
        assert nnz is not None

    def test_few_cells_warning(self):
        assert has_qc_warning(self.output, "Very few cells")


class TestEmptyMtx:
    """Test an empty MTX file."""

    def test_empty(self):
        with tempfile.NamedTemporaryFile(suffix=".mtx", mode="w", delete=False) as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n")
            f.write("%\n")
            f.write("0 0 0\n")
            f.flush()
            output = run_handler(peek_mtx, f.name)
        os.unlink(f.name)
        assert "empty file" in output


class TestMtxDetection:
    """Test format detection for .mtx files."""

    def test_detect_mtx_extension(self):
        from peek_bio.detect import FormatType, detect_format

        with tempfile.NamedTemporaryFile(suffix=".mtx", mode="w", delete=False) as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n")
            f.flush()
            fmt, compressed = detect_format(f.name)
        os.unlink(f.name)
        assert fmt == FormatType.MTX
        assert compressed is False

    def test_detect_mtx_gz(self):
        import gzip
        from peek_bio.detect import FormatType, detect_format

        with tempfile.NamedTemporaryFile(suffix=".mtx.gz", delete=False) as f:
            with gzip.open(f.name, "wt") as gz:
                gz.write("%%MatrixMarket matrix coordinate integer general\n")
                gz.write("%\n")
                gz.write("10 5 20\n")
            fmt, compressed = detect_format(f.name)
        os.unlink(f.name)
        assert fmt == FormatType.MTX
        assert compressed is True

    def test_content_sniff_mtx(self):
        """Detect MTX from content when extension is non-standard."""
        from peek_bio.detect import FormatType, detect_format

        with tempfile.NamedTemporaryFile(suffix=".txt", mode="w", delete=False) as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n")
            f.write("%\n")
            f.write("100 50 500\n")
            f.flush()
            fmt, compressed = detect_format(f.name)
        os.unlink(f.name)
        assert fmt == FormatType.MTX
