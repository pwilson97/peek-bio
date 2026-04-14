"""Tests for VCF handler — ground truth from fixture contents.

test_simple.vcf contains 7 variants:
  chr1:100  A→G   SNP, transition (purine→purine: A→G)
  chr1:200  C→T   SNP, transition (pyrimidine→pyrimidine: C→T)
  chr1:300  G→A   SNP, transition (purine→purine: G→A)
  chr1:400  T→C   SNP, transition (pyrimidine→pyrimidine: T→C)
  chr2:100  A→T   SNP, transversion (purine→pyrimidine)
  chr2:200  AA→A  deletion (REF longer than ALT)
  chr2:300  A→AG  insertion (ALT longer than REF)

Variant types: 5 SNPs, 1 deletion, 1 insertion
Ts/Tv: 4 transitions / 1 transversion = 4.00
FILTER: all 7 PASS
Chromosomes: chr1 (4 variants), chr2 (3 variants)
"""

import re
from conftest import extract_header, extract_section, fixture_path, run_handler
from peek_bio.formats.vcf import peek_vcf, _collect_stats, _classify_variant


class TestSimpleVcf:
    """test_simple.vcf: 7 variants, Ts/Tv=4.0."""

    def setup_method(self):
        self.output = run_handler(peek_vcf, fixture_path("test_simple.vcf"))

    def test_variant_count(self):
        header = extract_header(self.output)
        assert "7 variants" in header

    def test_variant_types(self):
        var_line = extract_section(self.output, "Variants")
        assert var_line is not None
        assert "5 snps" in var_line
        assert "1 insertion" in var_line
        assert "1 deletion" in var_line

    def test_ts_tv_ratio(self):
        tstv_line = extract_section(self.output, "Ts/Tv")
        assert tstv_line is not None
        tstv_val = float(tstv_line)
        # 4 transitions / 1 transversion = 4.00
        assert abs(tstv_val - 4.0) < 0.01

    def test_all_pass(self):
        filt_line = extract_section(self.output, "FILTER")
        assert filt_line is not None
        assert "7 PASS" in filt_line

    def test_chrom_counts(self):
        chrom_line = extract_section(self.output, "Chroms")
        assert chrom_line is not None
        assert "2 total" in chrom_line


class TestVcfRawCounts:
    """Test _collect_stats directly for raw transition/transversion counts.

    test_simple.vcf: 4 transitions (A>G, C>T, G>A, T>C), 1 transversion (A>T).
    Testing the raw counts prevents a double-counting bug from hiding
    behind a correct-looking ratio.
    """

    def setup_method(self):
        self.stats = _collect_stats(fixture_path("test_simple.vcf"), False)

    def test_transition_count(self):
        assert self.stats["transitions"] == 4

    def test_transversion_count(self):
        assert self.stats["transversions"] == 1

    def test_total_variants(self):
        assert self.stats["n_variants"] == 7

    def test_snp_count(self):
        assert self.stats["variant_types"]["SNP"] == 5

    def test_insertion_count(self):
        assert self.stats["variant_types"]["Insertion"] == 1

    def test_deletion_count(self):
        assert self.stats["variant_types"]["Deletion"] == 1


class TestVcfAllTsTv:
    """test_all_tstv.vcf: All 12 possible single-base substitutions.

    Transitions (purine↔purine or pyrimidine↔pyrimidine):
      A>G, G>A, C>T, T>C → 4 transitions

    Transversions (purine↔pyrimidine):
      A>C, A>T, C>A, C>G, G>C, G>T, T>A, T>G → 8 transversions

    Ts/Tv = 4/8 = 0.50
    """

    def setup_method(self):
        self.stats = _collect_stats(fixture_path("test_all_tstv.vcf"), False)

    def test_transitions(self):
        assert self.stats["transitions"] == 4

    def test_transversions(self):
        assert self.stats["transversions"] == 8

    def test_ratio(self):
        ratio = self.stats["transitions"] / self.stats["transversions"]
        assert abs(ratio - 0.5) < 0.01


class TestVcfClassifyVariant:
    """Unit tests for _classify_variant — no file I/O needed."""

    def test_snp(self):
        assert _classify_variant("A", "G") == "SNP"

    def test_insertion(self):
        assert _classify_variant("A", "AG") == "Insertion"

    def test_deletion(self):
        assert _classify_variant("AG", "A") == "Deletion"

    def test_complex(self):
        assert _classify_variant("AC", "GT") == "Complex"

    def test_multi_allelic(self):
        assert _classify_variant("A", "G,T") == "Multi-allelic"


class TestVcfEmpty:
    """empty.vcf: header only, no data rows."""

    def setup_method(self):
        self.output = run_handler(peek_vcf, fixture_path("empty.vcf"))

    def test_no_crash(self):
        # Should produce output or handle gracefully
        assert True

    def test_zero_variants(self):
        # Should report 0 variants
        header = extract_header(self.output)
        assert header is not None
        assert "0" in header
