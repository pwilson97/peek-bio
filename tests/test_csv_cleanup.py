"""Integration tests for data-cleanup detection in CSV handler.

Uses test_dirty.csv: a hand-crafted CSV with known problems:
  - dup_1 / dup_2: byte-identical numeric columns
  - perm_1 / perm_2: same values, different order (shuffled)
  - pvalue: 2 values out of [0,1] range (1.50 and -0.05)
  - outlier_col: row 10 has 2.50, next-highest is ~0.07 (>30x)
  - signal_A/signal_A_err: good SNR pair
  - signal_B/signal_B_err: good SNR pair
"""

from conftest import fixture_path, has_qc_warning, run_handler
from peek_bio.formats.csv_tsv import peek_csv


class TestDirtyCsvCleanup:
    def setup_method(self):
        self.output = run_handler(peek_csv, fixture_path("test_dirty.csv"))

    def test_detects_identical_columns(self):
        assert has_qc_warning(self.output, "byte-identical")
        assert "dup_1" in self.output and "dup_2" in self.output

    def test_detects_permutation_columns(self):
        assert has_qc_warning(self.output, "different order")
        assert "perm_1" in self.output and "perm_2" in self.output

    def test_detects_pvalue_violations(self):
        assert has_qc_warning(self.output, "p-value")
        assert has_qc_warning(self.output, "outside expected range")

    def test_detects_extreme_outlier(self):
        assert has_qc_warning(self.output, "outlier_col")
        # Row 10 in 1-indexed = the 2.50 value
        assert "2.50" in self.output

    def test_snr_section_shown(self):
        assert "SNR:" in self.output
        assert "mean/error pair" in self.output

    def test_snr_pairs_listed(self):
        assert "signal_A/signal_A_err" in self.output
        assert "signal_B/signal_B_err" in self.output


class TestRelatedColumnsCsv:
    """test_related.csv: x, y_scale=2x, y_neg=-x, y_log=log(x), noise=random.

    Verifies that value-based relationship detection fires correctly for
    scaled, negated, and log-transformed columns, and that unrelated noise
    doesn't get flagged.
    """

    def setup_method(self):
        self.output = run_handler(peek_csv, fixture_path("test_related.csv"))

    def test_detects_scaled(self):
        assert has_qc_warning(self.output, "scaled copy")
        assert "y_scale" in self.output and "x" in self.output

    def test_detects_negated(self):
        assert has_qc_warning(self.output, "perfectly anti-correlated")
        assert "y_neg" in self.output

    def test_detects_log(self):
        assert has_qc_warning(self.output, "log(")
        assert "y_log" in self.output

    def test_unrelated_noise_not_flagged(self):
        # The 'noise' column is random and should not pair with anything
        # (but might show up in a "correlated" warning if r happened to be high)
        # Crucially, there should be no "noise" in linear/negated/log warnings.
        for line in self.output.splitlines():
            if "⚠" in line and "noise" in line:
                # Only "highly correlated" is borderline-acceptable here
                assert "highly correlated" in line, (
                    f"'noise' appeared in a relationship warning other than "
                    f"correlated: {line}"
                )


class TestCleanCsvNoFalsePositives:
    """The existing test_simple.csv should not trigger any cleanup warnings."""

    def setup_method(self):
        self.output = run_handler(peek_csv, fixture_path("test_simple.csv"))

    def test_no_duplicate_warning(self):
        assert not has_qc_warning(self.output, "byte-identical")
        assert not has_qc_warning(self.output, "different order")

    def test_no_outlier_warning(self):
        # test_simple.csv has no extreme outliers
        assert not has_qc_warning(self.output, "next-highest")

    def test_no_snr_section(self):
        # test_simple.csv has no mean/err column pairs
        assert "SNR:" not in self.output

    def test_no_range_violation(self):
        # No p-value columns in test_simple.csv
        assert not has_qc_warning(self.output, "outside expected range")
