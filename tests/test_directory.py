"""Tests for directory scan feature."""

import io
import os
import sys
import tempfile

# Ensure peek_bio is importable
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
os.environ["NO_COLOR"] = "1"

from peek_bio.cli import _peek_dir


def _capture_peek_dir(dirpath, recursive=False):
    """Run _peek_dir and capture stdout."""
    buf = io.StringIO()
    old = sys.stdout
    sys.stdout = buf
    try:
        result = _peek_dir(dirpath, recursive=recursive)
    finally:
        sys.stdout = old
    return buf.getvalue(), result


class TestDirectoryFixtures:
    """Test directory scan on the test fixtures folder."""

    def setup_method(self):
        self.dirpath = os.path.join(os.path.dirname(__file__), "fixtures")
        self.output, self.result = _capture_peek_dir(self.dirpath)

    def test_returns_true(self):
        assert self.result is True

    def test_header_shows_dirname(self):
        assert "fixtures/" in self.output

    def test_header_shows_file_count(self):
        assert "genomics files" in self.output

    def test_shows_fastq(self):
        assert "FASTQ" in self.output

    def test_shows_vcf(self):
        assert "VCF" in self.output

    def test_shows_bed(self):
        assert "BED" in self.output

    def test_shows_fasta(self):
        assert "FASTA" in self.output


class TestEmptyDirectory:
    """Test directory scan on an empty directory."""

    def test_empty_dir(self):
        with tempfile.TemporaryDirectory() as td:
            output, result = _capture_peek_dir(td)
            assert result is True
            assert "empty directory" in output


class TestUnrecognizedOnly:
    """Test directory with only unrecognized files."""

    def test_no_genomics(self):
        with tempfile.TemporaryDirectory() as td:
            # Create some non-genomics files
            open(os.path.join(td, "readme.txt"), "w").close()
            open(os.path.join(td, "script.py"), "w").close()
            output, result = _capture_peek_dir(td)
            assert result is True
            assert "no recognized genomics files" in output


class TestSmallDirectory:
    """Test directory with a few files shows filenames."""

    def test_shows_filenames(self):
        with tempfile.TemporaryDirectory() as td:
            # Create a FASTA and a VCF
            with open(os.path.join(td, "test.fa"), "w") as f:
                f.write(">seq1\nACGT\n")
            with open(os.path.join(td, "test.vcf"), "w") as f:
                f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t30\tPASS\t.\n")
            output, result = _capture_peek_dir(td)
            assert "test.fa" in output
            assert "test.vcf" in output


class TestIndexedDetection:
    """Test that BAM index files are detected."""

    def test_indexed_bam(self):
        with tempfile.TemporaryDirectory() as td:
            # Create a fake BAM and its index
            # BAM needs magic bytes to be detected
            with open(os.path.join(td, "sample.bam"), "wb") as f:
                import gzip
                # Write a minimal gzipped BAM header
                content = b"BAM\x01" + b"\x00" * 100
                with gzip.open(f, "wb") as gz:
                    gz.write(content)
            open(os.path.join(td, "sample.bam.bai"), "w").close()
            output, result = _capture_peek_dir(td)
            assert "indexed" in output


class TestHiddenFilesSkipped:
    """Test that hidden files (starting with .) are skipped."""

    def test_hidden_skipped(self):
        with tempfile.TemporaryDirectory() as td:
            with open(os.path.join(td, ".hidden.vcf"), "w") as f:
                f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t30\tPASS\t.\n")
            output, result = _capture_peek_dir(td)
            assert "empty directory" in output


class TestRecursiveDirectory:
    """Test recursive directory scanning."""

    def test_recursive_finds_nested_files(self):
        with tempfile.TemporaryDirectory() as td:
            # Create files in subdirectories
            sub = os.path.join(td, "subdir")
            os.makedirs(sub)
            with open(os.path.join(td, "top.vcf"), "w") as f:
                f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t30\tPASS\t.\n")
            with open(os.path.join(sub, "nested.fa"), "w") as f:
                f.write(">seq1\nACGT\n")
            output, result = _capture_peek_dir(td, recursive=True)
            assert result is True
            assert "VCF" in output
            assert "FASTA" in output
            assert "subdirector" in output  # "subdirectory" or "subdirectories"

    def test_non_recursive_misses_nested(self):
        with tempfile.TemporaryDirectory() as td:
            sub = os.path.join(td, "subdir")
            os.makedirs(sub)
            with open(os.path.join(sub, "nested.fa"), "w") as f:
                f.write(">seq1\nACGT\n")
            # Non-recursive should not find nested file
            output, result = _capture_peek_dir(td, recursive=False)
            assert "empty directory" in output

    def test_recursive_skips_hidden_dirs(self):
        with tempfile.TemporaryDirectory() as td:
            hidden = os.path.join(td, ".hidden_dir")
            os.makedirs(hidden)
            with open(os.path.join(hidden, "secret.vcf"), "w") as f:
                f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t100\t.\tA\tG\t30\tPASS\t.\n")
            output, result = _capture_peek_dir(td, recursive=True)
            assert "empty directory" in output

    def test_recursive_shows_relative_paths(self):
        with tempfile.TemporaryDirectory() as td:
            sub = os.path.join(td, "samples")
            os.makedirs(sub)
            with open(os.path.join(sub, "test.fa"), "w") as f:
                f.write(">seq1\nACGT\n")
            output, result = _capture_peek_dir(td, recursive=True)
            # Should show relative path like "samples/test.fa"
            assert "samples/test.fa" in output
