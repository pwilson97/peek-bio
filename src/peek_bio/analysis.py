"""Data quality analysis: duplicates, outliers, unit sanity, SNR,
distribution shape classification.

Pure-Python (stdlib only). Designed to be called from format handlers
to surface data-cleanliness issues as QC warnings.
"""

import math
import re
from math import isnan


_NA_VALUES = {
    "", "NA", "N/A", "na", "n/a", "NaN", "nan", ".",
    "None", "none", "NULL", "null", "-",
}


def to_numeric(values):
    """Convert list of strings to list of (float or None).

    None = missing or non-numeric. Preserves order and length.
    Also strips common human-formatting noise: thousands separators
    (commas) and trailing percent signs (returned as the raw percent,
    e.g. "62.4%" -> 62.4, not 0.624).
    """
    out = []
    for v in values:
        s = v.strip() if isinstance(v, str) else v
        if isinstance(s, str):
            if s in _NA_VALUES:
                out.append(None)
                continue
            # Strip common human-formatting noise
            s2 = s.replace(",", "")
            if s2.endswith("%"):
                s2 = s2[:-1]
            try:
                f = float(s2)
                if isnan(f):
                    out.append(None)
                else:
                    out.append(f)
            except (ValueError, TypeError):
                out.append(None)
            continue
        try:
            f = float(s)
            if isnan(f):
                out.append(None)
            else:
                out.append(f)
        except (ValueError, TypeError):
            out.append(None)
    return out


def _clean(nums):
    """Drop None values."""
    return [x for x in nums if x is not None]


# ── Duplicate / permutation column detection ─────────────────────────────

def find_duplicate_columns(numeric_data, min_rows=10):
    """Find groups of columns with identical values (same order).

    numeric_data: dict of col_name -> list of (float or None)
    Returns: list of tuples (col1, col2, ...) — groups of identical columns.
    """
    names = list(numeric_data.keys())
    groups = []
    assigned = set()

    for i, a in enumerate(names):
        if a in assigned:
            continue
        vals_a = numeric_data[a]
        clean_a = _clean(vals_a)
        if len(clean_a) < min_rows:
            continue

        group = [a]
        for b in names[i + 1:]:
            if b in assigned:
                continue
            vals_b = numeric_data[b]
            if len(vals_a) != len(vals_b):
                continue
            if vals_a == vals_b:
                group.append(b)

        if len(group) > 1:
            groups.append(tuple(group))
            for g in group:
                assigned.add(g)

    return groups


def find_permutation_columns(numeric_data, min_rows=10, exclude=None):
    """Find groups of columns that are permutations of each other.

    Same set of values, different order. Skips columns already in the
    exclude set (e.g. already flagged as exact duplicates).
    """
    exclude = exclude or set()
    # Pre-sort each column once for O(n²) comparison
    sorted_vals = {}
    names = list(numeric_data.keys())
    for name in names:
        if name in exclude:
            continue
        clean = _clean(numeric_data[name])
        if len(clean) < min_rows:
            continue
        sorted_vals[name] = tuple(sorted(clean))

    groups = []
    assigned = set()
    keys = list(sorted_vals.keys())
    for i, a in enumerate(keys):
        if a in assigned:
            continue
        group = [a]
        for b in keys[i + 1:]:
            if b in assigned:
                continue
            if sorted_vals[a] == sorted_vals[b] and numeric_data[a] != numeric_data[b]:
                group.append(b)
        if len(group) > 1:
            groups.append(tuple(group))
            for g in group:
                assigned.add(g)
    return groups


# ── Value-based column relationships ─────────────────────────────────────


def _paired(a, b):
    """Return parallel lists of (a_i, b_i) where both are non-None."""
    xs, ys = [], []
    for ai, bi in zip(a, b):
        if ai is None or bi is None:
            continue
        xs.append(ai)
        ys.append(bi)
    return xs, ys


def correlation(a, b, min_paired=20):
    """Pearson correlation of two numeric lists, skipping None-paired entries.

    Returns None when:
      - fewer than min_paired non-None pairs exist
      - either side has zero variance on the paired subset
    """
    xs, ys = _paired(a, b)
    n = len(xs)
    if n < min_paired:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
    vx = sum((xs[i] - mx) ** 2 for i in range(n))
    vy = sum((ys[i] - my) ** 2 for i in range(n))
    if vx == 0 or vy == 0:
        return None
    return num / math.sqrt(vx * vy)


def fit_linear_transform(a, b):
    """Fit b = m*a + c via least squares on paired non-None entries.

    Returns (m, c, max_relative_residual) where max_relative_residual is
    max|b_i - (m*a_i + c)| scaled by (max(b) - min(b)). Small values
    (< 1e-6) indicate a true linear relationship; larger values mean the
    fit is approximate.

    Returns None if insufficient data or a has zero variance.
    """
    xs, ys = _paired(a, b)
    n = len(xs)
    if n < 20:
        return None
    mx = sum(xs) / n
    my = sum(ys) / n
    vx = sum((xs[i] - mx) ** 2 for i in range(n))
    if vx == 0:
        return None
    cov = sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
    m = cov / vx
    c = my - m * mx

    # Residuals
    y_range = max(ys) - min(ys)
    if y_range == 0:
        return (m, c, 0.0)
    max_resid = max(abs(ys[i] - (m * xs[i] + c)) for i in range(n))
    return (m, c, max_resid / y_range)


def fit_log_relationship(a, b):
    """Test whether b = log(a) or a = log(b) to high precision.

    Returns (direction, max_relative_residual) where direction is
    "b=log(a)" or "a=log(b)"; or None if neither transform is well-fit
    or the required side has non-positive values.

    Only returns a match when the fit is essentially exact
    (max_relative_residual < 1e-4).
    """
    xs, ys = _paired(a, b)
    n = len(xs)
    if n < 20:
        return None

    # Try b = log(a) — a must be strictly positive
    if all(x > 0 for x in xs):
        y_range = max(ys) - min(ys)
        if y_range > 0:
            resid = max(abs(ys[i] - math.log(xs[i])) for i in range(n))
            if resid / y_range < 1e-4:
                return ("b=log(a)", resid / y_range)

    # Try a = log(b) — b must be strictly positive
    if all(y > 0 for y in ys):
        x_range = max(xs) - min(xs)
        if x_range > 0:
            resid = max(abs(xs[i] - math.log(ys[i])) for i in range(n))
            if resid / x_range < 1e-4:
                return ("a=log(b)", resid / x_range)

    return None


def find_related_columns(numeric_data, exclude_names=None, r_threshold=0.98,
                         max_cols=50, max_work=2_000_000, log_gate=0.85):
    """Find pairs of numeric columns with strong relationships.

    For each pair of columns not in exclude_names:
      - Compute correlation; skip if |r| < r_threshold
      - Try to classify as a clean linear transform, log-transform,
        or negation; fall back to "highly correlated"

    Returns a list of tuples:
      (col_a, col_b, relation_type, details)

    relation_type ∈ {"negated", "scaled", "shifted", "linear",
                     "log-transformed", "correlated"}

    details is a dict with relevant numbers (r, m, c, direction, etc.).

    Returns [("_skipped_", n_cols, "too_many_cols", {})] when more than
    max_cols numeric columns are provided, to signal the caller.
    """
    exclude = exclude_names or set()

    # Only consider columns that aren't excluded and have reasonable variance
    candidates = {}
    for name, vals in numeric_data.items():
        if name in exclude:
            continue
        clean = _clean(vals)
        if len(clean) < 20:
            continue
        if max(clean) == min(clean):
            continue  # zero variance
        candidates[name] = vals

    names = list(candidates.keys())
    if len(names) > max_cols:
        return [("_skipped_", len(names), "too_many_cols", {})]

    # Row-aware work guardrail: pair count * mean column length. Without this,
    # a 30-column 50k-row file with 435 pairs (each one walking the column
    # twice for correlation + log-fit) takes tens of seconds.
    n_pairs = len(names) * (len(names) - 1) // 2
    mean_rows = (sum(len(candidates[n]) for n in names) // len(names)) if names else 0
    if n_pairs * mean_rows > max_work:
        return [("_skipped_", len(names), "too_many_cells", {})]

    out = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            r = correlation(candidates[a], candidates[b])
            high_corr = r is not None and abs(r) >= r_threshold

            # Linear transform — only meaningful when Pearson r is high
            if high_corr:
                lin = fit_linear_transform(candidates[a], candidates[b])
                if lin is not None:
                    m, c, resid = lin
                    ys = _clean(candidates[b])
                    y_scale = max(abs(max(ys)), abs(min(ys))) or 1.0

                    # Identity (should be caught as exact duplicate earlier)
                    if resid < 1e-6 and abs(m - 1) < 1e-6 and abs(c) < 1e-6 * y_scale:
                        continue

                    if resid < 1e-6:
                        if abs(m + 1) < 1e-3 and abs(c) < 1e-6 * y_scale:
                            out.append((a, b, "negated", {"r": r, "m": m, "c": c}))
                            continue
                        if abs(c) < 1e-6 * y_scale:
                            details = {"r": r, "m": m, "c": c}
                            for nn in range(2, 11):
                                if abs(abs(m) - 1 / math.sqrt(nn)) < 0.001:
                                    details["sd_to_sem_n"] = nn
                                    break
                            out.append((a, b, "scaled", details))
                            continue
                        if abs(m - 1) < 1e-6:
                            out.append((a, b, "shifted", {"r": r, "m": m, "c": c}))
                            continue
                        out.append((a, b, "linear", {"r": r, "m": m, "c": c}))
                        continue

            # Log relationship — only try when Pearson r already indicates a
            # strongly monotonic relationship. A true y = log(x) over typical
            # positive ranges yields Pearson r >= 0.85, so this gate doesn't
            # lose real log relationships but skips ~all unrelated pairs.
            if r is not None and abs(r) >= log_gate:
                log_fit = fit_log_relationship(candidates[a], candidates[b])
                if log_fit is not None:
                    direction, _ = log_fit
                    details = {"direction": direction}
                    if r is not None:
                        details["r"] = r
                    out.append((a, b, "log-transformed", details))
                    continue

            # Fall back to generic correlated warning only if Pearson was high
            if high_corr:
                out.append((a, b, "correlated", {"r": r}))

    return out


# ── P-value distribution uniformity ──────────────────────────────────────


def check_pvalue_uniformity(p_values, min_n=200, tail_lo=0.05, n_bins=10,
                             ratio_threshold=2.5):
    """Test whether the tail of a p-value distribution is approximately uniform.

    Under the null hypothesis, p-values should be uniform on [0, 1]. With
    real signal, you expect a spike near 0; the tail (p > tail_lo) should
    still be approximately uniform if the test is well-calibrated. A bumpy
    or non-uniform tail indicates a miscalibrated test (population
    stratification, model misspecification, batch effects, etc.).

    Bins p-values in (tail_lo, 1] into n_bins equal-width bins and reports
    whether the max:min bin-count ratio exceeds the threshold.

    Returns None if too few values, otherwise a dict with:
      - is_uniform: bool
      - max_min_ratio: float (max bin / min bin)
      - bins: list of int (bin counts)
      - tail_n: int (number of values used)
    """
    tail = [p for p in p_values
            if p is not None and tail_lo < p <= 1.0]
    if len(tail) < min_n:
        return None
    counts = [0] * n_bins
    width = (1.0 - tail_lo) / n_bins
    for p in tail:
        idx = min(int((p - tail_lo) / width), n_bins - 1)
        counts[idx] += 1
    if min(counts) == 0:
        return {"is_uniform": False, "max_min_ratio": float("inf"),
                "bins": counts, "tail_n": len(tail)}
    ratio = max(counts) / min(counts)
    return {
        "is_uniform": ratio < ratio_threshold,
        "max_min_ratio": ratio,
        "bins": counts,
        "tail_n": len(tail),
    }


# ── Read length distribution shape detection ─────────────────────────────


def detect_read_length_anomaly(lengths, min_n=200):
    """Detect anomalous read length distributions.

    Returns None if too few reads or distribution is normal. Otherwise
    returns a dict with:
      - shape: 'bimodal' or 'irregular' (multi-modal but not cleanly bimodal)
      - n_modes: int

    Pure single-length and gradually-varying distributions return None.
    A bimodal distribution typically indicates an adapter-trimming artifact
    or a mixed library; irregular indicates more complex preprocessing
    issues.
    """
    if len(lengths) < min_n:
        return None
    if min(lengths) == max(lengths):
        return None
    counts = _bin_counts(lengths, n_bins=15)
    n_peaks = _count_peaks(counts)
    if n_peaks >= 3:
        return {"shape": "irregular", "n_modes": n_peaks}
    if n_peaks == 2:
        return {"shape": "bimodal", "n_modes": 2}
    return None


# ── Strand bias check (proportional fraction) ────────────────────────────


def check_strand_bias(n_forward, n_reverse, min_n=1000, max_dev=10):
    """Flag strand bias when forward/reverse fraction departs from 50/50.

    Returns None if too few reads. Otherwise returns dict with:
      - balanced: bool
      - forward_pct: float
      - reverse_pct: float
    """
    total = n_forward + n_reverse
    if total < min_n:
        return None
    fwd_pct = n_forward / total * 100
    return {
        "balanced": abs(fwd_pct - 50) <= max_dev,
        "forward_pct": fwd_pct,
        "reverse_pct": 100 - fwd_pct,
    }


# ── Extreme outlier detection ────────────────────────────────────────────

def find_extreme_outliers(numeric_data, min_rows=10, multiplier=5.0):
    """Find columns where one value is drastically larger than the rest.

    Criterion: the largest value is > multiplier × the second-largest
    (by absolute value). Very conservative to avoid false positives on
    normal heavy-tailed distributions.

    Returns: list of (col_name, row_idx, value, next_highest).
    """
    out = []
    for name, vals in numeric_data.items():
        clean = [(i, v) for i, v in enumerate(vals) if v is not None]
        if len(clean) < min_rows:
            continue

        # Sort by absolute value, descending
        by_abs = sorted(clean, key=lambda p: abs(p[1]), reverse=True)
        top_idx, top_val = by_abs[0]
        _, second_val = by_abs[1]

        if abs(second_val) == 0:
            continue  # avoid div-by-zero; unusual signal, skip
        if abs(top_val) > multiplier * abs(second_val):
            out.append((name, top_idx, top_val, second_val))

    return out


# ── Unit / range sanity checks ───────────────────────────────────────────

# Patterns for columns whose values should be constrained.
# These match a term surrounded by word boundaries (start/end of name,
# or an underscore/dot/hyphen separator), so "p_adj", "adj.p", "FDR",
# "pvalue", "gene_pvalue_corrected" all hit.
_WB = r"(?:^|[_\-\.])"  # word-start boundary
_WE = r"(?:[_\-\.]|$)"  # word-end boundary

_RANGE_PATTERNS = [
    # (regex, label, min, max)
    (re.compile(_WB + r"(?:p[_\-\.]?val(?:ue)?|pvalue|pval)s?" + _WE, re.I),
     "p-value", 0.0, 1.0),
    (re.compile(_WB + r"(?:q[_\-\.]?val(?:ue)?|qvalue|qval|fdr|padj|p[_\-\.]?adj|adj[_\-\.]?p(?:val)?)s?" + _WE, re.I),
     "q-value/FDR", 0.0, 1.0),
    (re.compile(_WB + r"(?:fraction|frac|pct|percent|proportion|rate)s?" + _WE, re.I),
     "fraction/percent", None, None),
]


def find_range_violations(headers, numeric_data):
    """Find columns whose name implies a range the values violate.

    Returns: list of (col_name, label, expected_range_str, n_violations).
    """
    out = []
    for name in headers:
        if name not in numeric_data:
            continue
        clean = _clean(numeric_data[name])
        if len(clean) < 3:
            continue

        for pat, label, lo, hi in _RANGE_PATTERNS:
            if not pat.search(name):
                continue
            if label == "fraction/percent":
                # Two possibilities: 0-1 or 0-100
                if max(clean) <= 1.0 and min(clean) >= 0.0:
                    continue
                if max(clean) <= 100.0 and min(clean) >= 0.0:
                    continue
                n_bad = sum(1 for v in clean if v < 0 or v > 100)
                if n_bad > 0:
                    out.append((name, label, "0-1 or 0-100", n_bad))
                break
            else:
                n_bad = sum(1 for v in clean if v < lo or v > hi)
                if n_bad > 0:
                    out.append((name, label, f"{lo}-{hi}", n_bad))
                break
    return out


# ── SNR: mean/error column pair detection ────────────────────────────────

# Suffixes that identify an "error" column. Checked case-insensitively.
_ERR_SUFFIXES = ["_err", "_error", "_sd", "_stdev", "_std", "_sem", "_se"]


def find_snr_pairs(headers):
    """Auto-detect (mean_col, err_col) pairs by name.

    Matches e.g. 'F' + 'F_err', 'signal' + 'signal_sd',
    'Hnf4a_binding' + 'Hnf4a_binding_SEM'.

    Returns: list of (mean_col, err_col, err_type).
    """
    header_set = {h: h for h in headers}  # preserve case via lookup
    lower = {h.lower(): h for h in headers}
    pairs = []
    used_err = set()

    for h in headers:
        hl = h.lower()
        for suf in _ERR_SUFFIXES:
            if hl.endswith(suf):
                # Strip suffix to find base
                base_lower = hl[: -len(suf)]
                if not base_lower:
                    continue
                if base_lower in lower and lower[base_lower] in header_set:
                    mean_col = lower[base_lower]
                    if mean_col == h:
                        continue
                    if h in used_err:
                        continue
                    pairs.append((mean_col, h, suf.lstrip("_")))
                    used_err.add(h)
                    break
    return pairs


# ── Distribution shape classification ────────────────────────────────────


def _std(values, mean):
    """Sample standard deviation (n-1)."""
    n = len(values)
    if n < 2:
        return 0.0
    return math.sqrt(sum((v - mean) ** 2 for v in values) / (n - 1))


def _skewness(values, mean, std):
    """Pearson's second skewness coefficient: 3 * (mean - median) / std.

    Robust and fast — doesn't require computing third moments.
    Positive = right-skewed (long tail to the right).
    """
    if std == 0:
        return 0.0
    median = sorted(values)[len(values) // 2]
    return 3 * (mean - median) / std


def _bin_counts(values, n_bins=15):
    """Histogram counts in n_bins uniform bins over [min, max]."""
    if not values:
        return []
    lo, hi = min(values), max(values)
    if lo == hi:
        return [len(values)]
    width = (hi - lo) / n_bins
    counts = [0] * n_bins
    for v in values:
        idx = min(int((v - lo) / width), n_bins - 1)
        counts[idx] += 1
    return counts


def _count_peaks(counts, min_prominence=0.3):
    """Count significant peaks in a histogram.

    A peak is a local max that's at least `min_prominence` fraction of
    the overall max above the surrounding valleys. Returns number of peaks.
    """
    if len(counts) < 3:
        return 1 if sum(counts) > 0 else 0

    # Smooth with a 3-wide moving average to reduce binning noise
    smoothed = []
    for i in range(len(counts)):
        lo = max(0, i - 1)
        hi = min(len(counts), i + 2)
        smoothed.append(sum(counts[lo:hi]) / (hi - lo))

    peak_max = max(smoothed) if smoothed else 0
    if peak_max == 0:
        return 0

    threshold = min_prominence * peak_max
    peaks = []
    for i in range(1, len(smoothed) - 1):
        if smoothed[i] > smoothed[i - 1] and smoothed[i] > smoothed[i + 1]:
            if smoothed[i] >= threshold:
                peaks.append(i)

    # Require a real valley between peaks — drop peaks that aren't separated
    # by at least one bin with count < 0.6 * min(adjacent peaks)
    if len(peaks) < 2:
        return len(peaks) if peaks else 1

    real_peaks = [peaks[0]]
    for p in peaks[1:]:
        prev = real_peaks[-1]
        valley = min(smoothed[prev + 1:p]) if p - prev > 1 else smoothed[p]
        if valley < 0.6 * min(smoothed[prev], smoothed[p]):
            real_peaks.append(p)
    return len(real_peaks)


def _is_uniform(counts):
    """Check if histogram bins are approximately equal."""
    if not counts or len(counts) < 5:
        return False
    mean_c = sum(counts) / len(counts)
    if mean_c == 0:
        return False
    # Coefficient of variation
    var = sum((c - mean_c) ** 2 for c in counts) / len(counts)
    std = math.sqrt(var)
    cv = std / mean_c
    return cv < 0.3


def classify_distribution(values, min_n=20):
    """Classify the shape of a numeric distribution.

    Returns one of:
      "constant", "near-constant", "discrete", "zero-inflated",
      "bimodal", "uniform", "log-normal", "normal",
      "right-skewed", "left-skewed", or None if we can't classify.

    Returns None for too-small samples (< min_n values).
    """
    clean = [v for v in values if v is not None]
    n = len(clean)
    if n < min_n:
        return None

    lo, hi = min(clean), max(clean)
    rng = hi - lo
    mean = sum(clean) / n

    # Constant / near-constant
    if rng == 0:
        return "constant"
    if rng / (abs(mean) + 1e-9) < 0.001:
        return "near-constant"

    # Zero-inflated: >20% of values are exactly zero
    n_zero = sum(1 for v in clean if v == 0)
    if n_zero / n > 0.2:
        return "zero-inflated"

    # Discrete: all values are integer-valued (even if stored as float)
    if all(v == int(v) for v in clean):
        # Only call it "discrete" if it has reasonable variety
        if len(set(clean)) > 3:
            return "discrete"

    # Bin the histogram for shape analysis
    counts = _bin_counts(clean, n_bins=min(15, n // 3))
    n_peaks = _count_peaks(counts)

    if n_peaks >= 2:
        return "bimodal"

    if _is_uniform(counts):
        return "uniform"

    # Skewness-based classification
    std = _std(clean, mean)
    if std == 0:
        return "constant"
    skew = _skewness(clean, mean, std)

    # Roughly symmetric → normal
    if abs(skew) < 0.4:
        return "normal"

    # Right-skewed: check if log transform makes it symmetric → log-normal
    if skew > 0.4 and lo > 0:
        log_vals = [math.log(v) for v in clean]
        log_mean = sum(log_vals) / n
        log_std = _std(log_vals, log_mean)
        if log_std > 0:
            log_skew = _skewness(log_vals, log_mean, log_std)
            if abs(log_skew) < 0.4:
                return "log-normal"

    return "right-skewed" if skew > 0 else "left-skewed"


def compute_snr_stats(mean_vals, err_vals):
    """Compute SNR stats for aligned mean/err columns.

    Returns dict with: n (paired observations), median_snr,
    frac_err_exceeds_mean, n_negative_err (sanity).
    """
    snrs = []
    n_neg_err = 0
    n_err_gt_mean = 0
    for m, e in zip(mean_vals, err_vals):
        if m is None or e is None:
            continue
        if e < 0:
            n_neg_err += 1
            continue
        if e == 0:
            continue
        snrs.append(abs(m) / e)
        if e > abs(m):
            n_err_gt_mean += 1

    if not snrs:
        return {
            "n": 0,
            "median_snr": None,
            "frac_err_exceeds_mean": None,
            "n_negative_err": n_neg_err,
        }

    snrs_sorted = sorted(snrs)
    median_snr = snrs_sorted[len(snrs_sorted) // 2]
    frac = n_err_gt_mean / len(snrs)
    return {
        "n": len(snrs),
        "median_snr": median_snr,
        "frac_err_exceeds_mean": frac,
        "n_negative_err": n_neg_err,
    }
