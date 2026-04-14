"""Tests for GTF handler — ground truth from fixture contents.

test_simple.gtf contains 8 features:
  chr1  gene        100-500   gene_id GENE1, gene_name TP53
  chr1  transcript  100-500   gene_id GENE1, transcript_id TX1
  chr1  exon        100-200   gene_id GENE1, transcript_id TX1
  chr1  exon        300-500   gene_id GENE1, transcript_id TX1
  chr2  gene        1000-2000 gene_id GENE2, gene_name BRCA1
  chr2  transcript  1000-2000 gene_id GENE2, transcript_id TX2
  chr2  exon        1000-1500 gene_id GENE2, transcript_id TX2
  chr2  exon        1700-2000 gene_id GENE2, transcript_id TX2

Feature types: 2 genes, 2 transcripts, 4 exons
Genes: 2 (TP53, BRCA1)
Chromosomes: chr1 (4 features), chr2 (4 features)
Source: all "test"
"""

from conftest import extract_header, extract_section, fixture_path, run_handler
from peek_bio.formats.gtf import peek_gtf


class TestSimpleGtf:
    """test_simple.gtf: 8 features, 2 genes, 2 chromosomes."""

    def setup_method(self):
        self.output = run_handler(peek_gtf, fixture_path("test_simple.gtf"))

    def test_feature_count(self):
        header = extract_header(self.output)
        assert "8" in header

    def test_feature_types(self):
        feat_line = extract_section(self.output, "Features")
        assert feat_line is not None
        assert "gene" in feat_line.lower()
        assert "exon" in feat_line.lower()

    def test_gene_count(self):
        genes = extract_section(self.output, "Genes")
        assert genes is not None
        assert "2" in genes

    def test_gene_ids(self):
        # Gene section shows unique gene IDs
        genes = extract_section(self.output, "Genes")
        assert genes is not None
        assert "unique gene ID" in genes

    def test_chromosomes(self):
        chroms = extract_section(self.output, "Chroms")
        assert chroms is not None
        assert "2" in chroms


class TestGtfEmpty:
    """empty.gtf: 0 bytes. Should not crash."""

    def setup_method(self):
        self.output = run_handler(peek_gtf, fixture_path("empty.gtf"))

    def test_no_crash(self):
        assert True
