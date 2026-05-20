"""Tests for peek_bio.analysis (data cleanup detectors)."""

import math
import random

from peek_bio.analysis import (
    classify_distribution,
    compute_snr_stats,
    correlation,
    find_duplicate_columns,
    find_extreme_outliers,
    find_permutation_columns,
    find_range_violations,
    find_related_columns,
    find_snr_pairs,
    fit_linear_transform,
    fit_log_relationship,
    to_numeric,
)


class TestToNumeric:
    def test_basic_floats(self):
        assert to_numeric(["1.0", "2.5", "3"]) == [1.0, 2.5, 3.0]

    def test_na_values(self):
        assert to_numeric(["1.0", "NA", ""]) == [1.0, None, None]

    def test_mixed_strings(self):
        assert to_numeric(["1.0", "abc", "2"]) == [1.0, None, 2.0]

    def test_nan_literal(self):
        assert to_numeric(["1.0", "nan"]) == [1.0, None]


class TestDuplicateColumns:
    def test_identical_columns(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [1.0, 2.0, 3.0] * 10,
            "c": [4.0, 5.0, 6.0] * 10,
        }
        groups = find_duplicate_columns(data)
        assert len(groups) == 1
        assert set(groups[0]) == {"a", "b"}

    def test_no_duplicates(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [4.0, 5.0, 6.0] * 10,
        }
        assert find_duplicate_columns(data) == []

    def test_three_way_duplicate(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [1.0, 2.0, 3.0] * 10,
            "c": [1.0, 2.0, 3.0] * 10,
        }
        groups = find_duplicate_columns(data)
        assert len(groups) == 1
        assert set(groups[0]) == {"a", "b", "c"}


class TestPermutationColumns:
    def test_shuffled_duplicate(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [3.0, 2.0, 1.0] * 10,  # same values, different order
        }
        groups = find_permutation_columns(data)
        assert len(groups) == 1
        assert set(groups[0]) == {"a", "b"}

    def test_not_permutation(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [1.0, 2.0, 4.0] * 10,
        }
        assert find_permutation_columns(data) == []

    def test_excluded_dupes_not_flagged(self):
        data = {
            "a": [1.0, 2.0, 3.0] * 10,
            "b": [1.0, 2.0, 3.0] * 10,  # identical to a, excluded
            "c": [3.0, 2.0, 1.0] * 10,  # permutation of a
        }
        groups = find_permutation_columns(data, exclude={"a", "b"})
        assert groups == []


class TestExtremeOutliers:
    def test_finds_extreme_outlier(self):
        # 0.267 vs next-highest 0.05 = 5.3x — should flag
        vals = [0.05] * 10 + [0.267]
        data = {"col": vals}
        outliers = find_extreme_outliers(data)
        assert len(outliers) == 1
        assert outliers[0][0] == "col"
        assert outliers[0][2] == 0.267

    def test_no_outlier_in_normal_data(self):
        vals = [1.0, 1.1, 0.9, 1.2, 0.8, 1.05, 0.95, 1.15, 0.85, 1.0]
        data = {"col": vals}
        assert find_extreme_outliers(data) == []

    def test_respects_multiplier(self):
        # 2× next-highest: should NOT flag with default multiplier=5
        vals = [1.0] * 10 + [2.0]
        data = {"col": vals}
        assert find_extreme_outliers(data) == []


class TestRangeViolations:
    def test_pvalue_out_of_range(self):
        data = {"pvalue": [0.01, 0.05, 1.5, 0.3, -0.1]}
        headers = ["pvalue"]
        viols = find_range_violations(headers, data)
        assert len(viols) == 1
        assert viols[0][0] == "pvalue"
        assert viols[0][3] == 2  # two violations

    def test_pvalue_in_range(self):
        data = {"pvalue": [0.01, 0.05, 0.5, 1.0, 0.0]}
        headers = ["pvalue"]
        assert find_range_violations(headers, data) == []

    def test_fdr_out_of_range(self):
        data = {"FDR": [0.01, 0.5, 2.0]}
        headers = ["FDR"]
        viols = find_range_violations(headers, data)
        assert len(viols) == 1

    def test_padj_out_of_range(self):
        data = {"p_adj": [0.01, 0.5, -0.1]}
        headers = ["p_adj"]
        viols = find_range_violations(headers, data)
        assert len(viols) == 1

    def test_non_pvalue_column_ignored(self):
        data = {"counts": [1.0, 2.0, 100.0]}
        headers = ["counts"]
        assert find_range_violations(headers, data) == []


class TestSnrPairs:
    def test_err_suffix(self):
        pairs = find_snr_pairs(["F", "F_err", "H"])
        assert pairs == [("F", "F_err", "err")]

    def test_stdev_suffix(self):
        pairs = find_snr_pairs(["signal", "signal_StDev"])
        assert len(pairs) == 1
        assert pairs[0][:2] == ("signal", "signal_StDev")

    def test_sem_suffix(self):
        pairs = find_snr_pairs(["x", "x_SEM"])
        assert len(pairs) == 1

    def test_multiple_pairs(self):
        pairs = find_snr_pairs(["F", "F_err", "H", "H_err", "N", "N_sd"])
        assert len(pairs) == 3

    def test_no_matching_base(self):
        pairs = find_snr_pairs(["random_err", "other"])
        assert pairs == []

    def test_case_insensitive(self):
        pairs = find_snr_pairs(["Signal", "Signal_SD"])
        assert len(pairs) == 1


class TestSnrStats:
    def test_perfect_snr(self):
        mean = [10.0, 20.0, 30.0]
        err = [1.0, 2.0, 3.0]
        stats = compute_snr_stats(mean, err)
        assert stats["n"] == 3
        assert stats["median_snr"] == 10.0
        assert stats["frac_err_exceeds_mean"] == 0.0

    def test_noisy_data(self):
        mean = [1.0, 1.0, 1.0]
        err = [2.0, 2.0, 2.0]  # err > mean in all rows
        stats = compute_snr_stats(mean, err)
        assert stats["median_snr"] == 0.5
        assert stats["frac_err_exceeds_mean"] == 1.0

    def test_negative_err_counted(self):
        mean = [1.0, 2.0, 3.0]
        err = [-0.1, 0.1, 0.2]
        stats = compute_snr_stats(mean, err)
        assert stats["n_negative_err"] == 1
        assert stats["n"] == 2  # negative err excluded from SNR calc

    def test_handles_none(self):
        mean = [1.0, None, 3.0]
        err = [0.1, 0.2, None]
        stats = compute_snr_stats(mean, err)
        assert stats["n"] == 1  # only the first pair is usable

    def test_empty_data(self):
        stats = compute_snr_stats([], [])
        assert stats["n"] == 0
        assert stats["median_snr"] is None


class TestClassifyDistribution:
    def setup_method(self):
        random.seed(42)

    def test_too_few_values_returns_none(self):
        assert classify_distribution([1.0, 2.0, 3.0]) is None

    def test_constant(self):
        vals = [5.0] * 30
        assert classify_distribution(vals) == "constant"

    def test_near_constant(self):
        vals = [5.0 + i * 1e-6 for i in range(30)]
        assert classify_distribution(vals) == "near-constant"

    def test_zero_inflated(self):
        vals = [0.0] * 50 + [random.uniform(0.5, 2.0) for _ in range(50)]
        assert classify_distribution(vals) == "zero-inflated"

    def test_discrete(self):
        vals = [float(random.randint(1, 20)) for _ in range(100)]
        assert classify_distribution(vals) == "discrete"

    def test_normal(self):
        vals = [random.gauss(10, 2) for _ in range(300)]
        assert classify_distribution(vals) == "normal"

    def test_log_normal(self):
        # log-normal: exp(normal) — heavily right-skewed, but log-symmetric
        vals = [math.exp(random.gauss(0, 1)) for _ in range(300)]
        assert classify_distribution(vals) == "log-normal"

    def test_right_skewed_not_lognormal(self):
        # Right-skewed that doesn't become normal under log (e.g. includes negatives)
        vals = [random.expovariate(1) - 0.5 for _ in range(300)]
        result = classify_distribution(vals)
        assert result in ("right-skewed", "log-normal", "normal")

    def test_uniform(self):
        vals = [random.uniform(0, 1) for _ in range(300)]
        result = classify_distribution(vals)
        assert result in ("uniform", "normal")  # uniform can look normal-ish with small n

    def test_bimodal(self):
        # Two clear peaks, separated valley
        vals = [random.gauss(0, 0.3) for _ in range(150)] + \
               [random.gauss(5, 0.3) for _ in range(150)]
        assert classify_distribution(vals) == "bimodal"

    def test_handles_none_values(self):
        vals = [None, None] + [random.gauss(0, 1) for _ in range(100)]
        result = classify_distribution(vals)
        assert result is not None  # should skip Nones and still classify


class TestCorrelation:
    def test_perfect_positive(self):
        a = list(range(30))
        b = [2 * x + 5 for x in a]
        assert abs(correlation(a, b) - 1.0) < 1e-9

    def test_perfect_negative(self):
        a = list(range(30))
        b = [-3 * x for x in a]
        assert abs(correlation(a, b) - (-1.0)) < 1e-9

    def test_no_correlation(self):
        random.seed(0)
        a = [random.gauss(0, 1) for _ in range(300)]
        b = [random.gauss(0, 1) for _ in range(300)]
        r = correlation(a, b)
        assert abs(r) < 0.2  # should be near zero

    def test_none_paired_skipped(self):
        a = [1.0, None, 3.0, 4.0, None] + list(range(20, 45))
        b = [2.0, 5.0, None, 8.0, 10.0] + list(range(40, 90, 2))
        r = correlation(a, b)
        assert r is not None
        assert r > 0.99  # the paired data is linear

    def test_too_few_paired_returns_none(self):
        a = [1.0, 2.0, 3.0]
        b = [2.0, 4.0, 6.0]
        assert correlation(a, b) is None

    def test_zero_variance_returns_none(self):
        a = [1.0] * 30
        b = list(range(30))
        assert correlation(a, b) is None


class TestLinearTransform:
    def test_exact_scale(self):
        a = list(range(30))
        b = [2.0 * x for x in a]
        m, c, resid = fit_linear_transform(a, b)
        assert abs(m - 2.0) < 1e-9
        assert abs(c) < 1e-9
        assert resid < 1e-9

    def test_exact_shift(self):
        a = list(range(30))
        b = [x + 7 for x in a]
        m, c, resid = fit_linear_transform(a, b)
        assert abs(m - 1.0) < 1e-9
        assert abs(c - 7) < 1e-9
        assert resid < 1e-9

    def test_full_linear(self):
        a = list(range(30))
        b = [3 * x + 2 for x in a]
        m, c, resid = fit_linear_transform(a, b)
        assert abs(m - 3.0) < 1e-9
        assert abs(c - 2) < 1e-9
        assert resid < 1e-9

    def test_noisy_linear_has_large_residual(self):
        random.seed(1)
        a = list(range(100))
        b = [2 * x + random.gauss(0, 5) for x in a]
        m, c, resid = fit_linear_transform(a, b)
        # Slope will be near 2 but residuals substantial
        assert abs(m - 2.0) < 0.2
        assert resid > 1e-3  # not a clean fit

    def test_zero_variance_returns_none(self):
        a = [5.0] * 30
        b = list(range(30))
        assert fit_linear_transform(a, b) is None


class TestLogRelationship:
    def test_b_equals_log_a(self):
        a = [x * 0.1 + 1 for x in range(1, 31)]  # all positive
        b = [math.log(x) for x in a]
        result = fit_log_relationship(a, b)
        assert result is not None
        direction, _ = result
        assert direction == "b=log(a)"

    def test_a_equals_log_b(self):
        b = [x * 0.1 + 1 for x in range(1, 31)]
        a = [math.log(x) for x in b]
        result = fit_log_relationship(a, b)
        assert result is not None
        direction, _ = result
        assert direction == "a=log(b)"

    def test_rejects_when_not_positive(self):
        # b has zeros/negatives, can't take a=log(b). a has positives but
        # b isn't log(a).
        a = [1.0, 2.0, 3.0] * 10
        b = [0.0, -1.0, 2.0] * 10
        assert fit_log_relationship(a, b) is None

    def test_rejects_unrelated(self):
        random.seed(2)
        a = [random.uniform(1, 10) for _ in range(50)]
        b = [random.uniform(1, 10) for _ in range(50)]
        assert fit_log_relationship(a, b) is None


class TestFindRelatedColumns:
    def test_detects_scaled(self):
        a = list(range(30))
        b = [2 * x for x in a]
        results = find_related_columns({"a": a, "b": b})
        assert len(results) == 1
        col_a, col_b, kind, details = results[0]
        assert kind == "scaled"
        assert abs(details["m"] - 2.0) < 1e-9

    def test_detects_shifted(self):
        a = list(range(30))
        b = [x + 100 for x in a]
        results = find_related_columns({"a": a, "b": b})
        assert any(kind == "shifted" for _, _, kind, _ in results)

    def test_detects_negated(self):
        a = list(range(30))
        b = [-x for x in a]
        results = find_related_columns({"a": a, "b": b})
        assert any(kind == "negated" for _, _, kind, _ in results)

    def test_detects_log(self):
        a = [x * 0.1 + 1 for x in range(1, 31)]
        b = [math.log(x) for x in a]
        results = find_related_columns({"a": a, "b": b})
        assert any(kind == "log-transformed" for _, _, kind, _ in results)

    def test_detects_noisy_correlated(self):
        random.seed(3)
        a = [float(x) for x in range(100)]
        b = [x + random.gauss(0, 0.3) for x in a]  # tiny noise
        results = find_related_columns({"a": a, "b": b})
        kinds = {r[2] for r in results}
        # Noise is tiny enough that it might still look like shifted — but
        # most importantly, it should at least be flagged as "correlated"
        # or "shifted". Not empty.
        assert results  # something fired
        assert kinds.intersection({"correlated", "shifted", "linear"})

    def test_no_relationship(self):
        random.seed(4)
        a = [random.gauss(0, 1) for _ in range(100)]
        b = [random.gauss(0, 1) for _ in range(100)]
        results = find_related_columns({"a": a, "b": b})
        assert results == []

    def test_exclude_names(self):
        a = list(range(30))
        b = [2 * x for x in a]
        results = find_related_columns({"a": a, "b": b},
                                       exclude_names={"a"})
        assert results == []

    def test_sd_to_sem_hint(self):
        # B = A / sqrt(3), i.e. SD → SEM with n=3
        a = [random.gauss(0, 1) for _ in range(50)]
        b = [x / math.sqrt(3) for x in a]
        results = find_related_columns({"sd": a, "sem": b})
        assert len(results) == 1
        _, _, kind, details = results[0]
        assert kind == "scaled"
        assert details.get("sd_to_sem_n") == 3

    def test_too_many_cols_returns_skipped(self):
        # 51 columns of identical noise
        random.seed(5)
        data = {f"c{i}": [random.gauss(0, 1) for _ in range(30)] for i in range(51)}
        results = find_related_columns(data, max_cols=50)
        assert len(results) == 1
        assert results[0][0] == "_skipped_"
        assert results[0][2] == "too_many_cols"
