"""Tests for URL detection and handling."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from peek_bio.cli import _is_url


class TestIsUrl:
    """Test URL detection."""

    def test_http(self):
        assert _is_url("http://example.com/file.vcf") is True

    def test_https(self):
        assert _is_url("https://example.com/file.vcf") is True

    def test_ftp(self):
        assert _is_url("ftp://ftp.ensembl.org/file.gtf.gz") is True

    def test_local_path(self):
        assert _is_url("/home/user/data/file.vcf") is False

    def test_relative_path(self):
        assert _is_url("data/file.vcf") is False

    def test_home_path(self):
        assert _is_url("~/Desktop/file.bam") is False

    def test_empty(self):
        assert _is_url("") is False

    def test_just_filename(self):
        assert _is_url("sample.vcf") is False
