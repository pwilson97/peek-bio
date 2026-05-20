"""Archetype recognition — identify specific KINDS of files beyond format.

Format detection tells us a file is a CSV. Archetype detection tells us
it's DESeq2 differential expression output, GWAS summary stats, Cell Ranger
metrics, etc. Once recognized, archetype-specific intelligence fires:
domain checks, domain summaries, and semantically-named relationships
(e.g. log2FoldChange is the effect estimate for lfcSE, even though the
names don't follow a suffix convention).

Each archetype defines three functions:
  - detect(headers, numeric_data) -> bool
  - analyze(headers, numeric_data) -> dict with keys:
      display_label: str (goes in the header detail)
      section_title: str (e.g. "DESeq2:", "GWAS:")
      lines: list of (label, value_str) tuples to print
      effect_pair: (mean_col, err_col) or None  — canonical effect/SE pair
  - warnings(headers, numeric_data) -> list of str warnings
"""

import math

from peek_bio.analysis import _clean, check_pvalue_uniformity


# ── Helper: case-insensitive column lookup ────────────────────────────────

def _col(headers, name, numeric_data):
    """Return numeric values for `name` looking up case-insensitively.

    Returns None if the column isn't in the file.
    """
    lower_to_orig = {h.lower(): h for h in headers}
    key = lower_to_orig.get(name.lower())
    if key is None:
        return None
    return numeric_data.get(key)


def _has_col(headers, name):
    """Case-insensitive column presence check."""
    return name.lower() in {h.lower() for h in headers}


# ── DESeq2 ────────────────────────────────────────────────────────────────

_DESEQ2_CORE = {"baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"}


def detect_deseq2(headers, numeric_data):
    """DESeq2 output has a very specific column fingerprint.

    Returns True if at least 4 of the 6 standard DESeq2 columns are present
    (allowing for the common case where one or two may have been dropped
    from published tables).
    """
    lower = {h.lower() for h in headers}
    required = {c.lower() for c in _DESEQ2_CORE}
    return len(lower & required) >= 4


def analyze_deseq2(headers, numeric_data):
    """Produce DESeq2-specific summary info.

    Returns both a display-friendly `lines` list and raw values (n_genes,
    n_sig_05, etc.) for programmatic use.
    """
    pvalue = _col(headers, "pvalue", numeric_data)
    padj = _col(headers, "padj", numeric_data)
    log2fc = _col(headers, "log2FoldChange", numeric_data)
    basemean = _col(headers, "baseMean", numeric_data)

    lines = []
    n_genes = None
    n_sig_05 = None
    n_sig_01 = None
    median_log2fc = None
    baseMean_range = None

    if log2fc is not None:
        n_genes = sum(1 for v in log2fc if v is not None)
        lines.append(("Genes tested", f"{n_genes:,}"))

    if padj is not None:
        clean = _clean(padj)
        if clean and n_genes:
            n_sig_05 = sum(1 for v in clean if v < 0.05)
            n_sig_01 = sum(1 for v in clean if v < 0.01)
            lines.append(("Sig (FDR 0.05)", f"{n_sig_05:,}  ({n_sig_05 / n_genes * 100:.1f}%)"))
            lines.append(("Sig (FDR 0.01)", f"{n_sig_01:,}  ({n_sig_01 / n_genes * 100:.1f}%)"))

    if log2fc is not None:
        clean = sorted(_clean(log2fc))
        if clean:
            median_log2fc = clean[len(clean) // 2]
            note = "  (well-normalized)" if abs(median_log2fc) < 0.1 else ""
            lines.append(("Median log2FC", f"{median_log2fc:.3f}{note}"))

    if basemean is not None:
        clean = _clean(basemean)
        if clean:
            baseMean_range = (min(clean), max(clean))
            lines.append(("baseMean range", f"{baseMean_range[0]:.2f} … {baseMean_range[1]:.2f}"))

    lower_to_orig = {h.lower(): h for h in headers}
    effect_pair = None
    if "log2foldchange" in lower_to_orig and "lfcse" in lower_to_orig:
        effect_pair = (lower_to_orig["log2foldchange"], lower_to_orig["lfcse"])
        lines.append(("Effect / SE", f"{effect_pair[0]} / {effect_pair[1]}"))

    return {
        "display_label": "DESeq2 differential expression",
        "section_title": "DESeq2",
        "lines": lines,
        "effect_pair": effect_pair,
        # Raw values for programmatic use / tests
        "n_genes": n_genes,
        "n_sig_05": n_sig_05,
        "n_sig_01": n_sig_01,
        "median_log2fc": median_log2fc,
        "baseMean_range": baseMean_range,
    }


def warnings_deseq2(headers, numeric_data):
    """DESeq2-specific QC warnings.

    Returns a list of warning strings.
    """
    warns = []

    pvalue = _col(headers, "pvalue", numeric_data)
    padj = _col(headers, "padj", numeric_data)
    stat = _col(headers, "stat", numeric_data)
    log2fc = _col(headers, "log2FoldChange", numeric_data)
    lfcSE = _col(headers, "lfcSE", numeric_data)

    # Check 1: padj >= pvalue always (BH is order-preserving)
    if pvalue is not None and padj is not None:
        n_bad = 0
        for p, q in zip(pvalue, padj):
            if p is None or q is None:
                continue
            if q < p - 1e-10:  # numerical slop
                n_bad += 1
        if n_bad > 0:
            warns.append(
                f"padj < pvalue in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(BH correction should preserve order — file may be corrupted)"
            )

    # Check 2: stat should equal log2FoldChange / lfcSE (by definition)
    if stat is not None and log2fc is not None and lfcSE is not None:
        n_inconsistent = 0
        n_checked = 0
        max_deviation = 0.0
        for s, fc, se in zip(stat, log2fc, lfcSE):
            if s is None or fc is None or se is None or se == 0:
                continue
            n_checked += 1
            expected = fc / se
            if abs(s - expected) > 1e-3 * max(abs(s), 1e-6):
                n_inconsistent += 1
                max_deviation = max(max_deviation, abs(s - expected))
        if n_checked > 20 and n_inconsistent > n_checked * 0.01:
            pct = n_inconsistent / n_checked * 100
            warns.append(
                f"stat ≠ log2FoldChange / lfcSE in {pct:.1f}% of rows "
                f"(max deviation {max_deviation:.3g}) — columns may be from "
                f"different DESeq2 runs"
            )

    # Check 3: median |log2FoldChange| shouldn't be large (normalization bias)
    if log2fc is not None:
        clean = _clean(log2fc)
        if len(clean) > 100:
            abs_clean = sorted(abs(v) for v in clean)
            median_abs = abs_clean[len(abs_clean) // 2]
            abs_median_fc = abs(sorted(clean)[len(clean) // 2])
            if abs_median_fc > 0.3:
                warns.append(
                    f"Median log2FoldChange is {sorted(clean)[len(clean) // 2]:.2f} "
                    f"(should be ~0 for well-normalized data; possible bias)"
                )

    # Check 4: zero significant genes
    if padj is not None:
        clean = _clean(padj)
        if len(clean) > 100:
            n_sig = sum(1 for v in clean if v < 0.05)
            if n_sig == 0:
                warns.append(
                    "Zero genes significant at FDR 0.05 — analysis may have "
                    "failed or contrast may be incorrect"
                )

    # Check 5: p-value distribution uniformity in the tail (p > 0.05)
    if pvalue is not None:
        u = check_pvalue_uniformity(pvalue)
        if u is not None and not u["is_uniform"]:
            warns.append(
                f"pvalue distribution is non-uniform in tail (max:min bin "
                f"ratio {u['max_min_ratio']:.1f}). Possible test "
                f"miscalibration, batch effects, or model misspecification."
            )

    return warns


# ── GWAS summary statistics ───────────────────────────────────────────────

_GWAS_CHR_SYN = {"chr", "chrom", "chromosome", "#chrom", "#chr"}
_GWAS_POS_SYN = {"bp", "pos", "position", "base_pair_location", "basepair"}
_GWAS_ID_SYN = {"snp", "markername", "marker_name", "rsid", "variant_id", "id"}
_GWAS_EFFECT_SYN = {"beta", "or", "log_or", "logor", "effect"}
_GWAS_SE_SYN = {"se", "stderr", "beta_se", "standard_error", "sebeta"}
_GWAS_P_SYN = {"p", "pval", "pvalue", "p_value"}


def _find_col(headers, synonyms):
    """Return the original-case column name matching any synonym (lowercase)."""
    for h in headers:
        if h.lower() in synonyms:
            return h
    return None


def detect_gwas(headers, numeric_data):
    """GWAS summary stats: need P-value, effect size, and a variant locator."""
    p_col = _find_col(headers, _GWAS_P_SYN)
    effect_col = _find_col(headers, _GWAS_EFFECT_SYN)
    id_col = _find_col(headers, _GWAS_ID_SYN)
    chr_col = _find_col(headers, _GWAS_CHR_SYN)
    pos_col = _find_col(headers, _GWAS_POS_SYN)

    has_locator = id_col is not None or (chr_col is not None and pos_col is not None)
    return p_col is not None and effect_col is not None and has_locator


# ── Inverse standard normal CDF (Beasley-Springer-Moro approximation) ────

_BSM_A = [-3.969683028665376e+01, 2.209460984245205e+02,
         -2.759285104469687e+02, 1.383577518672690e+02,
         -3.066479806614716e+01, 2.506628277459239e+00]
_BSM_B = [-5.447609879822406e+01, 1.615858368580409e+02,
         -1.556989798598866e+02, 6.680131188771972e+01,
         -1.328068155288572e+01]
_BSM_C = [-7.784894002430293e-03, -3.223964580411365e-01,
         -2.400758277161838e+00, -2.549732539343734e+00,
         4.374664141464968e+00, 2.938163982698783e+00]
_BSM_D = [7.784695709041462e-03, 3.224671290700398e-01,
         2.445134137142996e+00, 3.754408661907416e+00]


def _inv_normal_cdf(p):
    """Beasley-Springer-Moro inverse of the standard normal CDF.

    Accurate to ~1e-9 over (0, 1). Used for computing chi-square values
    from GWAS p-values (λ genomic inflation).
    """
    if p <= 0 or p >= 1:
        return float("nan")
    plow = 0.02425
    phigh = 1 - plow
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((_BSM_C[0]*q+_BSM_C[1])*q+_BSM_C[2])*q+_BSM_C[3])*q+_BSM_C[4])*q+_BSM_C[5]) / \
               ((((_BSM_D[0]*q+_BSM_D[1])*q+_BSM_D[2])*q+_BSM_D[3])*q+1)
    if p <= phigh:
        q = p - 0.5
        r = q*q
        return (((((_BSM_A[0]*r+_BSM_A[1])*r+_BSM_A[2])*r+_BSM_A[3])*r+_BSM_A[4])*r+_BSM_A[5])*q / \
               (((((_BSM_B[0]*r+_BSM_B[1])*r+_BSM_B[2])*r+_BSM_B[3])*r+_BSM_B[4])*r+1)
    q = math.sqrt(-2 * math.log(1 - p))
    return -(((((_BSM_C[0]*q+_BSM_C[1])*q+_BSM_C[2])*q+_BSM_C[3])*q+_BSM_C[4])*q+_BSM_C[5]) / \
            ((((_BSM_D[0]*q+_BSM_D[1])*q+_BSM_D[2])*q+_BSM_D[3])*q+1)


def _chi_sq_1df_from_p(p):
    """Chi-square (1 df) value corresponding to upper-tail p-value.

    Uses the relation χ²₁ = Z² where Z is the two-sided standard normal
    quantile: Z = Φ⁻¹(1 - p/2).
    """
    if p <= 0 or p >= 1:
        return float("nan")
    z = _inv_normal_cdf(1 - p / 2)
    return z * z


def _genomic_inflation_lambda(p_values):
    """Compute λ_GC: ratio of observed to expected median chi-square (1df).

    Expected median under the null = 0.4549 (i.e. qchisq(0.5, 1)).
    λ ≈ 1.0 = well-calibrated; λ > 1.1 = inflation.
    """
    clean = [p for p in p_values if p is not None and 0 < p < 1]
    if len(clean) < 20:
        return None
    chi_sqs = [_chi_sq_1df_from_p(p) for p in clean]
    chi_sqs = [c for c in chi_sqs if c == c]  # drop NaN
    if not chi_sqs:
        return None
    chi_sqs.sort()
    median_chi_sq = chi_sqs[len(chi_sqs) // 2]
    return median_chi_sq / 0.4549


def analyze_gwas(headers, numeric_data):
    """GWAS-specific summary: variant count, λ, GWS hits."""
    p_col = _find_col(headers, _GWAS_P_SYN)
    effect_col = _find_col(headers, _GWAS_EFFECT_SYN)
    se_col = _find_col(headers, _GWAS_SE_SYN)
    chr_col = _find_col(headers, _GWAS_CHR_SYN)

    lines = []

    p_values = numeric_data.get(p_col) if p_col else None
    clean_p = _clean(p_values) if p_values else []
    n_variants = len(clean_p)

    if n_variants:
        lines.append(("Variants tested", f"{n_variants:,}"))

        # Significance counts
        n_gws = sum(1 for p in clean_p if p < 5e-8)
        n_sugg = sum(1 for p in clean_p if p < 1e-5)
        lines.append((
            "Genome-wide sig (P<5e-8)",
            f"{n_gws:,}  ({n_gws / n_variants * 100:.3f}%)"
        ))
        lines.append((
            "Suggestive (P<1e-5)",
            f"{n_sugg:,}  ({n_sugg / n_variants * 100:.2f}%)"
        ))

        # Genomic inflation λ
        lam = _genomic_inflation_lambda(clean_p)
        if lam is not None:
            note = ""
            if lam < 1.05:
                note = "  (well-calibrated)"
            elif lam > 1.15:
                note = "  (inflation: possible stratification/cryptic relatedness)"
            elif lam > 1.05:
                note = "  (mild inflation)"
            lines.append(("Genomic inflation λ", f"{lam:.3f}{note}"))

        # Median -log10(P) sanity
        import math as _m
        neglog = sorted(-_m.log10(p) for p in clean_p if p > 0)
        if neglog:
            median_nl = neglog[len(neglog) // 2]
            lines.append(("Median -log10(P)", f"{median_nl:.3f}"))

    # Chromosome coverage
    if chr_col:
        chr_vals = numeric_data.get(chr_col)
        # CHR may be numeric or string; we only have numeric_data here.
        # Skip unless it's numeric (e.g., 1..22). String chroms handled via
        # raw-row access in the caller would be nicer, but for now numeric only.
        if chr_vals:
            unique_chrs = {v for v in chr_vals if v is not None}
            if unique_chrs:
                lines.append(("Chromosomes", f"{len(unique_chrs)} distinct"))

    # Effect size distribution
    if effect_col:
        effect_vals = _clean(numeric_data.get(effect_col, []))
        if effect_vals:
            effect_vals_sorted = sorted(effect_vals)
            median_eff = effect_vals_sorted[len(effect_vals_sorted) // 2]
            lines.append(("Median effect", f"{median_eff:.3f}"))

    # Effect/SE pair
    effect_pair = None
    if effect_col and se_col:
        effect_pair = (effect_col, se_col)
        lines.append(("Effect / SE", f"{effect_col} / {se_col}"))

    return {
        "display_label": "GWAS summary statistics",
        "section_title": "GWAS",
        "lines": lines,
        "effect_pair": effect_pair,
    }


def warnings_gwas(headers, numeric_data):
    """GWAS-specific QC warnings."""
    warns = []
    p_col = _find_col(headers, _GWAS_P_SYN)
    se_col = _find_col(headers, _GWAS_SE_SYN)

    if p_col:
        p_vals = numeric_data.get(p_col, [])
        clean = _clean(p_vals)
        if len(clean) >= 20:
            # Range check
            n_bad = sum(1 for v in clean if v < 0 or v > 1)
            if n_bad > 0:
                warns.append(
                    f"P-value column '{p_col}' has {n_bad} value{'s' if n_bad != 1 else ''} "
                    f"outside [0, 1]"
                )

            # Inflation
            lam = _genomic_inflation_lambda(clean)
            if lam is not None and lam > 1.15:
                warns.append(
                    f"Genomic inflation λ = {lam:.2f} (expected ~1.0). "
                    f"Possible population stratification, cryptic relatedness, "
                    f"or miscalibrated test."
                )
            if lam is not None and lam < 0.9:
                warns.append(
                    f"Genomic inflation λ = {lam:.2f} (expected ~1.0). "
                    f"Unusually deflated — possible over-correction or "
                    f"conservative test."
                )

            # Zero genome-wide significant in a full GWAS is suspicious
            if len(clean) > 10000:
                n_gws = sum(1 for v in clean if v < 5e-8)
                if n_gws == 0:
                    warns.append(
                        "No genome-wide significant hits (P < 5e-8) in a full "
                        "GWAS — may be underpowered, or analysis incomplete"
                    )

    if se_col:
        se_vals = numeric_data.get(se_col, [])
        n_neg = sum(1 for v in se_vals if v is not None and v < 0)
        if n_neg > 0:
            warns.append(
                f"SE column '{se_col}' has {n_neg} negative value{'s' if n_neg != 1 else ''} "
                f"(standard errors should be non-negative)"
            )

    return warns


# ── Salmon / Kallisto transcript quantification ──────────────────────────

_SALMON_TXID_SYN = {"name", "target_id", "transcript_id"}
_SALMON_LEN_SYN = {"length"}
_SALMON_EFFLEN_SYN = {"effectivelength", "eff_length", "effective_length"}
_SALMON_TPM_SYN = {"tpm"}
_SALMON_COUNTS_SYN = {"numreads", "est_counts", "num_reads"}


def detect_salmon(headers, numeric_data):
    """Salmon or Kallisto transcript quantification output."""
    txid = _find_col(headers, _SALMON_TXID_SYN)
    tpm = _find_col(headers, _SALMON_TPM_SYN)
    counts = _find_col(headers, _SALMON_COUNTS_SYN)
    # Need transcript ID + TPM + counts to be confident
    return txid is not None and tpm is not None and counts is not None


def analyze_salmon(headers, numeric_data):
    """Salmon/Kallisto-specific summary."""
    tpm_col = _find_col(headers, _SALMON_TPM_SYN)
    counts_col = _find_col(headers, _SALMON_COUNTS_SYN)
    efflen_col = _find_col(headers, _SALMON_EFFLEN_SYN)

    lines = []
    tpm_sum = None
    n_detected = None
    n_total = None

    if tpm_col:
        tpm_vals = _clean(numeric_data.get(tpm_col, []))
        n_total = len(tpm_vals)
        if n_total:
            tpm_sum = sum(tpm_vals)
            n_detected = sum(1 for v in tpm_vals if v > 0)

            lines.append(("Transcripts", f"{n_total:,}"))
            lines.append((
                "Detected (TPM > 0)",
                f"{n_detected:,}  ({n_detected / n_total * 100:.1f}%)"
            ))
            # TPM sum check (should be ~1,000,000)
            deviation_pct = (tpm_sum - 1_000_000) / 1_000_000 * 100
            note = ""
            if abs(deviation_pct) < 1:
                note = "  (well-normalized)"
            elif abs(deviation_pct) < 5:
                note = "  (slightly off from 1M)"
            else:
                note = f"  ({deviation_pct:+.1f}% off expected 1M)"
            lines.append(("TPM sum", f"{tpm_sum:,.0f}{note}"))

    if counts_col:
        counts_vals = _clean(numeric_data.get(counts_col, []))
        if counts_vals:
            total_reads = sum(counts_vals)
            lines.append(("Total reads", f"{total_reads:,.0f}"))

    if efflen_col:
        efflen_vals = _clean(numeric_data.get(efflen_col, []))
        if efflen_vals:
            el_sorted = sorted(efflen_vals)
            lines.append((
                "Effective length",
                f"median {el_sorted[len(el_sorted) // 2]:.0f}, "
                f"range {min(efflen_vals):.0f}\u2013{max(efflen_vals):.0f}"
            ))

    return {
        "display_label": "Salmon/Kallisto transcript quantification",
        "section_title": "Quant",
        "lines": lines,
        "effect_pair": None,
        "n_transcripts": n_total,
        "n_detected": n_detected,
        "tpm_sum": tpm_sum,
    }


def warnings_salmon(headers, numeric_data):
    """Salmon/Kallisto QC warnings."""
    warns = []
    tpm_col = _find_col(headers, _SALMON_TPM_SYN)
    counts_col = _find_col(headers, _SALMON_COUNTS_SYN)

    if tpm_col:
        tpm_vals = numeric_data.get(tpm_col, [])
        clean = _clean(tpm_vals)
        if clean:
            tpm_sum = sum(clean)
            # TPMs should sum to ~1e6 per sample
            deviation_pct = abs(tpm_sum - 1_000_000) / 1_000_000 * 100
            if deviation_pct > 10 and len(clean) > 1000:
                warns.append(
                    f"TPM sum is {tpm_sum:,.0f} (expected ~1,000,000). "
                    f"{deviation_pct:.1f}% deviation — file may be truncated "
                    f"or incomplete."
                )
            # Negative TPMs are a data error
            n_neg = sum(1 for v in clean if v < 0)
            if n_neg > 0:
                warns.append(
                    f"TPM column '{tpm_col}' has {n_neg} negative value{'s' if n_neg != 1 else ''} "
                    f"(TPMs should be non-negative)"
                )
            # Detection rate sanity
            n_detected = sum(1 for v in clean if v > 0)
            detection_rate = n_detected / len(clean)
            if detection_rate < 0.05:
                warns.append(
                    f"Only {detection_rate * 100:.1f}% of transcripts detected "
                    f"(TPM > 0) — possible alignment failure or under-sequencing"
                )

    if counts_col:
        counts_vals = numeric_data.get(counts_col, [])
        n_neg = sum(1 for v in counts_vals if v is not None and v < 0)
        if n_neg > 0:
            warns.append(
                f"Read count column '{counts_col}' has {n_neg} negative value{'s' if n_neg != 1 else ''} "
                f"(counts should be non-negative)"
            )

    return warns


# ── FIMO motif-scanning output ────────────────────────────────────────────

_FIMO_REQUIRED = {"motif_id", "sequence_name", "start", "stop"}


def detect_fimo(headers, numeric_data):
    """FIMO TSV output: motif_id + sequence_name + start + stop + p-value."""
    lower = {h.lower() for h in headers}
    has_core = _FIMO_REQUIRED.issubset(lower)
    # p-value column may be literally "p-value" (hyphenated)
    has_pval = "p-value" in lower or "pvalue" in lower or "p_value" in lower
    return has_core and has_pval


def analyze_fimo(headers, numeric_data):
    """FIMO-specific summary."""
    # Find columns (case-insensitive)
    lower_to_orig = {h.lower(): h for h in headers}
    motif_col = lower_to_orig.get("motif_id")
    alt_col = lower_to_orig.get("motif_alt_id")
    seq_col = lower_to_orig.get("sequence_name")
    strand_col = lower_to_orig.get("strand")
    score_col = lower_to_orig.get("score")
    pval_col = lower_to_orig.get("p-value") or lower_to_orig.get("pvalue") or lower_to_orig.get("p_value")
    qval_col = lower_to_orig.get("q-value") or lower_to_orig.get("qvalue") or lower_to_orig.get("q_value")

    lines = []

    # Note: motif_id and sequence_name are string columns, so they won't be
    # in numeric_data usefully. We need the raw values via the caller.
    # For now, we'll pull what we can from numeric_data and skip string
    # breakdowns (the caller can pass them separately later if we want).

    # Total hits is just the number of rows that have a motif_id (strings
    # aren't in numeric_data, so we infer from score/pval column length).
    n_hits = None
    if score_col:
        n_hits = sum(1 for v in numeric_data.get(score_col, []) if v is not None)
    elif pval_col:
        n_hits = sum(1 for v in numeric_data.get(pval_col, []) if v is not None)

    if n_hits:
        lines.append(("Total hits", f"{n_hits:,}"))

    if score_col:
        scores = _clean(numeric_data.get(score_col, []))
        if scores:
            ss = sorted(scores)
            lines.append((
                "Score",
                f"min {ss[0]:.2f}, median {ss[len(ss) // 2]:.2f}, max {ss[-1]:.2f}"
            ))

    if pval_col:
        pvals = _clean(numeric_data.get(pval_col, []))
        if pvals:
            ps = sorted(pvals)
            lines.append((
                "p-value",
                f"min {ps[0]:.2e}, median {ps[len(ps) // 2]:.2e}"
            ))

    return {
        "display_label": "FIMO motif-scanning output",
        "section_title": "FIMO",
        "lines": lines,
        "effect_pair": None,
        "n_hits": n_hits,
    }


def warnings_fimo(headers, numeric_data):
    """FIMO-specific QC warnings."""
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pval_col = lower_to_orig.get("p-value") or lower_to_orig.get("pvalue") or lower_to_orig.get("p_value")
    qval_col = lower_to_orig.get("q-value") or lower_to_orig.get("qvalue") or lower_to_orig.get("q_value")

    # Check: q-value >= p-value always (BH ordering)
    if pval_col and qval_col:
        pv = numeric_data.get(pval_col, [])
        qv = numeric_data.get(qval_col, [])
        n_bad = 0
        for p, q in zip(pv, qv):
            if p is None or q is None:
                continue
            if q < p - 1e-12:
                n_bad += 1
        if n_bad > 0:
            warns.append(
                f"q-value < p-value in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(multiple-testing correction should preserve order)"
            )

    # P-value range check
    if pval_col:
        pv = _clean(numeric_data.get(pval_col, []))
        n_bad = sum(1 for v in pv if v < 0 or v > 1)
        if n_bad > 0:
            warns.append(
                f"p-value column has {n_bad} value{'s' if n_bad != 1 else ''} "
                f"outside [0, 1]"
            )

    return warns


# ── Cell Ranger metrics_summary ───────────────────────────────────────────

# Cell Ranger metrics_summary.csv is a single-row CSV with human-readable
# metric names and values that include commas and percent signs.
_CR_FINGERPRINT = {
    "estimated number of cells",
    "mean reads per cell",
    "median genes per cell",
    "sequencing saturation",
    "number of reads",
    "valid barcodes",
    "q30 bases in barcode",
    "q30 bases in rna read",
}


def detect_cellranger(headers, numeric_data):
    """Cell Ranger metrics_summary: 2+ specific metric-name columns."""
    lower = {h.lower() for h in headers}
    return len(lower & _CR_FINGERPRINT) >= 2


def _parse_cr_value(s):
    """Parse a Cell Ranger value: strip commas and % signs, return float."""
    if s is None:
        return None
    s = str(s).strip().replace(",", "")
    if s.endswith("%"):
        try:
            return float(s[:-1])
        except ValueError:
            return None
    try:
        return float(s)
    except ValueError:
        return None


def analyze_cellranger(headers, numeric_data):
    """Cell Ranger metrics_summary analysis.

    Note: metrics_summary values often have commas ("4,231") and percent
    signs ("92.5%") that don't auto-parse as floats, so we use numeric_data
    where it's populated and accept None for string-formatted columns.
    """
    lines = []
    # Map label → value for the common metrics
    lower_to_orig = {h.lower(): h for h in headers}

    # For Cell Ranger, numeric_data already has converted values where
    # possible. But many CR values have commas/% and won't be numeric.
    # We just show them as whatever lives in the one-row CSV.

    # The common metrics we want to surface, in preferred display order
    display_order = [
        "Estimated Number of Cells",
        "Mean Reads per Cell",
        "Median Genes per Cell",
        "Sequencing Saturation",
        "Median UMI Counts per Cell",
        "Reads Mapped to Genome",
        "Valid Barcodes",
        "Q30 Bases in Barcode",
        "Q30 Bases in RNA Read",
    ]

    for label in display_order:
        orig = lower_to_orig.get(label.lower())
        if orig:
            # Use numeric_data if present (first row's value)
            raw = numeric_data.get(orig, [None])[0] if numeric_data.get(orig) else None
            if raw is not None:
                value_str = f"{raw:,.0f}" if raw >= 100 else f"{raw:.2f}"
                lines.append((label, value_str))
            else:
                lines.append((label, "(non-numeric)"))

    return {
        "display_label": "Cell Ranger metrics summary",
        "section_title": "Cell Ranger",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_cellranger(headers, numeric_data):
    """Cell Ranger QC warnings based on known sane thresholds."""
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}

    def _first_val(label):
        orig = lower_to_orig.get(label.lower())
        if not orig:
            return None
        vals = numeric_data.get(orig, [])
        return vals[0] if vals and vals[0] is not None else None

    saturation = _first_val("Sequencing Saturation")
    if saturation is not None and saturation < 50:
        warns.append(
            f"Sequencing saturation is {saturation:.1f}% (below 50%) — "
            f"additional sequencing would likely recover more information"
        )

    n_cells = _first_val("Estimated Number of Cells")
    if n_cells is not None and n_cells < 500:
        warns.append(
            f"Only {n_cells:,.0f} cells captured — below typical 10x yield. "
            f"Possible capture failure or low input."
        )

    q30_barcode = _first_val("Q30 Bases in Barcode")
    if q30_barcode is not None and q30_barcode < 80:
        warns.append(
            f"Q30 bases in barcode is {q30_barcode:.1f}% (below 80%) — "
            f"may affect barcode calling and cell assignment"
        )

    return warns


# ── edgeR differential expression output ─────────────────────────────────

_EDGER_CORE = {"logfc", "logcpm", "pvalue", "fdr"}


def detect_edger(headers, numeric_data):
    lower = {h.lower() for h in headers}
    # edgeR-specific: logCPM distinguishes from DESeq2 (which uses baseMean)
    # and limma (which uses AveExpr).
    return "logcpm" in lower and "logfc" in lower and \
        ("pvalue" in lower or "p.value" in lower) and \
        ("fdr" in lower or "adj.p.val" in lower)


def analyze_edger(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    logfc_col = lower_to_orig.get("logfc")
    fdr_col = lower_to_orig.get("fdr") or lower_to_orig.get("adj.p.val")
    logcpm_col = lower_to_orig.get("logcpm")

    lines = []
    n_genes = None
    if logfc_col:
        logfc_vals = numeric_data.get(logfc_col, [])
        n_genes = sum(1 for v in logfc_vals if v is not None)
        lines.append(("Genes tested", f"{n_genes:,}"))

    if fdr_col and n_genes:
        clean = _clean(numeric_data.get(fdr_col, []))
        if clean:
            n_sig_05 = sum(1 for v in clean if v < 0.05)
            n_sig_01 = sum(1 for v in clean if v < 0.01)
            lines.append(("Sig (FDR 0.05)", f"{n_sig_05:,}  ({n_sig_05 / n_genes * 100:.1f}%)"))
            lines.append(("Sig (FDR 0.01)", f"{n_sig_01:,}  ({n_sig_01 / n_genes * 100:.1f}%)"))

    if logfc_col:
        clean = sorted(_clean(numeric_data.get(logfc_col, [])))
        if clean:
            median_fc = clean[len(clean) // 2]
            note = "  (well-normalized)" if abs(median_fc) < 0.1 else ""
            lines.append(("Median logFC", f"{median_fc:.3f}{note}"))

    if logcpm_col:
        clean = _clean(numeric_data.get(logcpm_col, []))
        if clean:
            lines.append(("logCPM range", f"{min(clean):.2f} … {max(clean):.2f}"))

    return {
        "display_label": "edgeR differential expression",
        "section_title": "edgeR",
        "lines": lines,
        "effect_pair": None,  # edgeR doesn't output SE directly
    }


def warnings_edger(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pval_col = lower_to_orig.get("pvalue") or lower_to_orig.get("p.value")
    fdr_col = lower_to_orig.get("fdr") or lower_to_orig.get("adj.p.val")
    logfc_col = lower_to_orig.get("logfc")

    # FDR should be >= PValue (BH ordering)
    if pval_col and fdr_col:
        pv = numeric_data.get(pval_col, [])
        fv = numeric_data.get(fdr_col, [])
        n_bad = sum(
            1 for p, f in zip(pv, fv)
            if p is not None and f is not None and f < p - 1e-10
        )
        if n_bad > 0:
            warns.append(
                f"FDR < PValue in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(BH correction should preserve order)"
            )

    # Normalization bias
    if logfc_col:
        clean = _clean(numeric_data.get(logfc_col, []))
        if len(clean) > 100:
            m = sorted(clean)[len(clean) // 2]
            if abs(m) > 0.3:
                warns.append(
                    f"Median logFC is {m:.2f} (should be ~0 for well-normalized data)"
                )

    # P-value distribution uniformity check
    if pval_col:
        pv = numeric_data.get(pval_col, [])
        u = check_pvalue_uniformity(pv)
        if u is not None and not u["is_uniform"]:
            warns.append(
                f"PValue distribution is non-uniform in tail (max:min bin "
                f"ratio {u['max_min_ratio']:.1f}). Possible test "
                f"miscalibration or batch effects."
            )

    return warns


# ── limma differential expression output (topTable) ──────────────────────

_LIMMA_CORE = {"logfc", "aveexpr", "p.value", "adj.p.val"}


def detect_limma(headers, numeric_data):
    lower = {h.lower() for h in headers}
    return "logfc" in lower and "aveexpr" in lower and \
        "p.value" in lower and "adj.p.val" in lower


def analyze_limma(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    logfc_col = lower_to_orig.get("logfc")
    aveexpr_col = lower_to_orig.get("aveexpr")
    adjp_col = lower_to_orig.get("adj.p.val")
    t_col = lower_to_orig.get("t")
    b_col = lower_to_orig.get("b")

    lines = []
    n_genes = None
    if logfc_col:
        logfc_vals = numeric_data.get(logfc_col, [])
        n_genes = sum(1 for v in logfc_vals if v is not None)
        lines.append(("Genes tested", f"{n_genes:,}"))

    if adjp_col and n_genes:
        clean = _clean(numeric_data.get(adjp_col, []))
        if clean:
            n_sig_05 = sum(1 for v in clean if v < 0.05)
            n_sig_01 = sum(1 for v in clean if v < 0.01)
            lines.append(("Sig (FDR 0.05)", f"{n_sig_05:,}  ({n_sig_05 / n_genes * 100:.1f}%)"))
            lines.append(("Sig (FDR 0.01)", f"{n_sig_01:,}  ({n_sig_01 / n_genes * 100:.1f}%)"))

    if logfc_col:
        clean = sorted(_clean(numeric_data.get(logfc_col, [])))
        if clean:
            median_fc = clean[len(clean) // 2]
            note = "  (well-normalized)" if abs(median_fc) < 0.1 else ""
            lines.append(("Median logFC", f"{median_fc:.3f}{note}"))

    if aveexpr_col:
        clean = _clean(numeric_data.get(aveexpr_col, []))
        if clean:
            lines.append(("AveExpr range", f"{min(clean):.2f} … {max(clean):.2f}"))

    if b_col:
        clean = _clean(numeric_data.get(b_col, []))
        if clean:
            n_above_zero = sum(1 for v in clean if v > 0)
            lines.append(("B > 0 (prob DE > 50%)", f"{n_above_zero:,}"))

    return {
        "display_label": "limma differential expression",
        "section_title": "limma",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_limma(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pval_col = lower_to_orig.get("p.value")
    adjp_col = lower_to_orig.get("adj.p.val")
    logfc_col = lower_to_orig.get("logfc")

    if pval_col and adjp_col:
        pv = numeric_data.get(pval_col, [])
        av = numeric_data.get(adjp_col, [])
        n_bad = sum(
            1 for p, a in zip(pv, av)
            if p is not None and a is not None and a < p - 1e-10
        )
        if n_bad > 0:
            warns.append(
                f"adj.P.Val < P.Value in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(multiple testing correction should preserve order)"
            )

    if logfc_col:
        clean = _clean(numeric_data.get(logfc_col, []))
        if len(clean) > 100:
            m = sorted(clean)[len(clean) // 2]
            if abs(m) > 0.3:
                warns.append(
                    f"Median logFC is {m:.2f} (should be ~0 for well-normalized data)"
                )

    # P-value distribution uniformity
    if pval_col:
        pv = numeric_data.get(pval_col, [])
        u = check_pvalue_uniformity(pv)
        if u is not None and not u["is_uniform"]:
            warns.append(
                f"P.Value distribution is non-uniform in tail (max:min bin "
                f"ratio {u['max_min_ratio']:.1f}). Possible test "
                f"miscalibration or batch effects."
            )

    return warns


# ── featureCounts (gene-level counts matrix) ──────────────────────────────

_FC_META_COLS = {"geneid", "chr", "start", "end", "strand", "length"}


def detect_featurecounts(headers, numeric_data):
    """featureCounts: 6 metadata columns + per-sample count columns."""
    lower = {h.lower() for h in headers}
    # Must have all 6 metadata columns and at least one extra column
    return _FC_META_COLS.issubset(lower) and len(headers) >= 7


def analyze_featurecounts(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    length_col = lower_to_orig.get("length")

    # Sample columns: anything not in the metadata set
    sample_cols = [h for h in headers if h.lower() not in _FC_META_COLS]

    lines = []

    # Row count = genes
    if length_col:
        lens = _clean(numeric_data.get(length_col, []))
        n_genes = len(lens)
        lines.append(("Genes", f"{n_genes:,}"))
        if lens:
            ls = sorted(lens)
            lines.append((
                "Gene length",
                f"median {ls[len(ls) // 2]:,.0f}, range {min(lens):,.0f}\u2013{max(lens):,.0f} bp"
            ))

    lines.append(("Samples", f"{len(sample_cols)}"))

    # Per-sample library size
    if sample_cols:
        lib_sizes = []
        n_detected_per_sample = []
        for c in sample_cols:
            vals = _clean(numeric_data.get(c, []))
            if vals:
                lib_sizes.append((c, sum(vals)))
                n_detected_per_sample.append((c, sum(1 for v in vals if v > 0)))

        if lib_sizes:
            ls_sorted = sorted(s for _, s in lib_sizes)
            lines.append((
                "Library size",
                f"median {ls_sorted[len(ls_sorted) // 2]:,.0f}, "
                f"range {min(ls_sorted):,.0f}\u2013{max(ls_sorted):,.0f}"
            ))

            # Balance ratio
            if min(ls_sorted) > 0:
                ratio = max(ls_sorted) / min(ls_sorted)
                note = ""
                if ratio < 2:
                    note = "  (well-balanced)"
                elif ratio < 5:
                    note = "  (moderately balanced)"
                else:
                    note = "  (highly unbalanced)"
                lines.append(("Max/min ratio", f"{ratio:.1f}×{note}"))

    return {
        "display_label": "featureCounts gene-level counts",
        "section_title": "featureCounts",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_featurecounts(headers, numeric_data):
    warns = []
    sample_cols = [h for h in headers if h.lower() not in _FC_META_COLS]

    # Library sizes
    lib_sizes = []
    for c in sample_cols:
        vals = _clean(numeric_data.get(c, []))
        if vals:
            lib_sizes.append((c, sum(vals)))

    if len(lib_sizes) >= 2:
        sizes = [s for _, s in lib_sizes]
        mn, mx = min(sizes), max(sizes)
        if mn > 0 and mx / mn > 5:
            low_sample = min(lib_sizes, key=lambda x: x[1])[0]
            warns.append(
                f"Library sizes span {mx / mn:.1f}× (min {mn:,.0f} in '{low_sample}', "
                f"max {mx:,.0f}). Consider normalization or sample QC."
            )

        # Samples with zero reads
        for name, size in lib_sizes:
            if size == 0:
                warns.append(
                    f"Sample '{name}' has zero total reads — likely failed or empty"
                )

    return warns


# ── Seurat FindMarkers output (single-cell DE) ───────────────────────────

_SEURAT_CORE = {"p_val", "avg_log2fc", "pct.1", "pct.2", "p_val_adj"}
_SEURAT_CORE_OLDER = {"p_val", "avg_logfc", "pct.1", "pct.2", "p_val_adj"}  # older Seurat


def detect_seurat(headers, numeric_data):
    lower = {h.lower() for h in headers}
    # pct.1 and pct.2 with literal dots are the smoking gun
    return "pct.1" in lower and "pct.2" in lower and "p_val_adj" in lower


def analyze_seurat(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    log2fc_col = lower_to_orig.get("avg_log2fc") or lower_to_orig.get("avg_logfc")
    padj_col = lower_to_orig.get("p_val_adj")
    pct1_col = lower_to_orig.get("pct.1")
    pct2_col = lower_to_orig.get("pct.2")
    cluster_col = lower_to_orig.get("cluster")

    lines = []
    n_markers = None
    if log2fc_col:
        n_markers = sum(1 for v in numeric_data.get(log2fc_col, []) if v is not None)
        lines.append(("Markers", f"{n_markers:,}"))

    if padj_col and n_markers:
        clean = _clean(numeric_data.get(padj_col, []))
        if clean:
            n_sig = sum(1 for v in clean if v < 0.05)
            lines.append(("Sig (adj P<0.05)", f"{n_sig:,}  ({n_sig / n_markers * 100:.1f}%)"))

    if log2fc_col:
        clean = sorted(_clean(numeric_data.get(log2fc_col, [])))
        if clean:
            median_fc = clean[len(clean) // 2]
            # Seurat FindMarkers is typically one-sided (positive markers only)
            # so median won't be near 0 by design
            lines.append((
                "Median avg_log2FC",
                f"{median_fc:.3f}"
            ))

    if pct1_col and pct2_col:
        p1 = _clean(numeric_data.get(pct1_col, []))
        p2 = _clean(numeric_data.get(pct2_col, []))
        if p1 and p2:
            lines.append((
                "Expression fraction",
                f"pct.1 median {sorted(p1)[len(p1) // 2]:.2f}, "
                f"pct.2 median {sorted(p2)[len(p2) // 2]:.2f}"
            ))

    # Cluster breakdown if cluster column present
    if cluster_col:
        clusters = numeric_data.get(cluster_col, [])
        clean = [c for c in clusters if c is not None]
        if clean:
            n_clusters = len(set(clean))
            lines.append(("Clusters", f"{n_clusters}"))

    return {
        "display_label": "Seurat FindMarkers (single-cell DE)",
        "section_title": "Seurat markers",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_seurat(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pval_col = lower_to_orig.get("p_val")
    padj_col = lower_to_orig.get("p_val_adj")
    pct1_col = lower_to_orig.get("pct.1")
    pct2_col = lower_to_orig.get("pct.2")

    if pval_col and padj_col:
        pv = numeric_data.get(pval_col, [])
        av = numeric_data.get(padj_col, [])
        n_bad = sum(
            1 for p, a in zip(pv, av)
            if p is not None and a is not None and a < p - 1e-10
        )
        if n_bad > 0:
            warns.append(
                f"p_val_adj < p_val in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(correction should preserve order)"
            )

    # Both pct.1 and pct.2 very low = marker barely expressed anywhere,
    # probably noise. Count how many markers have both pct < 0.1.
    if pct1_col and pct2_col:
        p1 = numeric_data.get(pct1_col, [])
        p2 = numeric_data.get(pct2_col, [])
        n_bad = sum(
            1 for a, b in zip(p1, p2)
            if a is not None and b is not None and a < 0.1 and b < 0.1
        )
        total = sum(1 for a in p1 if a is not None)
        if total > 50 and n_bad / total > 0.2:
            warns.append(
                f"{n_bad / total * 100:.0f}% of markers have pct.1 < 0.1 AND pct.2 < 0.1 "
                f"(expressed in <10% of either group). May indicate noisy clustering "
                f"or low-quality cells."
            )

    return warns


# ── MACS2 peaks.xls (tab-separated, not actually Excel) ──────────────────

_MACS2_CORE = {"chr", "start", "end", "pileup", "fold_enrichment"}


def detect_macs2(headers, numeric_data):
    lower = {h.lower() for h in headers}
    # Distinctive: pileup + fold_enrichment + -log10 columns
    has_pileup = "pileup" in lower
    has_enrichment = "fold_enrichment" in lower
    has_logp = "-log10(pvalue)" in lower or "-log10(qvalue)" in lower
    return has_pileup and has_enrichment and has_logp


def analyze_macs2(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    pileup_col = lower_to_orig.get("pileup")
    enrich_col = lower_to_orig.get("fold_enrichment")
    logq_col = lower_to_orig.get("-log10(qvalue)") or lower_to_orig.get("-log10(pvalue)")
    length_col = lower_to_orig.get("length")
    start_col = lower_to_orig.get("start")
    end_col = lower_to_orig.get("end")

    lines = []

    # Number of peaks
    n_peaks = None
    if enrich_col:
        n_peaks = sum(1 for v in numeric_data.get(enrich_col, []) if v is not None)
        lines.append(("Peaks", f"{n_peaks:,}"))

    # Peak width
    widths = []
    if length_col:
        widths = _clean(numeric_data.get(length_col, []))
    elif start_col and end_col:
        starts = numeric_data.get(start_col, [])
        ends = numeric_data.get(end_col, [])
        widths = [e - s for s, e in zip(starts, ends) if s is not None and e is not None]
    if widths:
        ws = sorted(widths)
        lines.append((
            "Width",
            f"median {ws[len(ws) // 2]:.0f}, range {min(ws):.0f}\u2013{max(ws):.0f} bp"
        ))

    if pileup_col:
        pv = _clean(numeric_data.get(pileup_col, []))
        if pv:
            ps = sorted(pv)
            lines.append((
                "Pileup",
                f"median {ps[len(ps) // 2]:.1f}, range {min(pv):.1f}\u2013{max(pv):.1f}"
            ))

    if enrich_col:
        ev = _clean(numeric_data.get(enrich_col, []))
        if ev:
            es = sorted(ev)
            lines.append((
                "Fold enrichment",
                f"median {es[len(ev) // 2]:.2f}, max {max(ev):.2f}"
            ))

    if logq_col and n_peaks:
        lqv = _clean(numeric_data.get(logq_col, []))
        if lqv:
            # Count significant peaks at common thresholds
            # -log10(q) = 2 means q=0.01, =1.3 means q=0.05
            n_q01 = sum(1 for v in lqv if v >= 2)
            n_q05 = sum(1 for v in lqv if v >= 1.3)
            lines.append(("Sig (q<0.05)", f"{n_q05:,}  ({n_q05 / n_peaks * 100:.1f}%)"))
            lines.append(("Sig (q<0.01)", f"{n_q01:,}  ({n_q01 / n_peaks * 100:.1f}%)"))

    return {
        "display_label": "MACS2 peaks (peaks.xls)",
        "section_title": "MACS2",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_macs2(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    enrich_col = lower_to_orig.get("fold_enrichment")
    length_col = lower_to_orig.get("length")

    # Weak enrichment overall
    if enrich_col:
        ev = _clean(numeric_data.get(enrich_col, []))
        if len(ev) > 50:
            median_e = sorted(ev)[len(ev) // 2]
            if median_e < 2.0:
                warns.append(
                    f"Median fold enrichment is {median_e:.2f} (below 2.0) — "
                    f"overall signal is weak, possible poor IP quality"
                )

    # Very narrow peaks (likely artifacts)
    if length_col:
        wv = _clean(numeric_data.get(length_col, []))
        if wv:
            n_tiny = sum(1 for w in wv if w < 50)
            if n_tiny > len(wv) * 0.05:
                warns.append(
                    f"{n_tiny / len(wv) * 100:.0f}% of peaks are narrower than 50 bp — "
                    f"may indicate artifacts or over-aggressive splitting"
                )

    return warns


# ── HOMER annotatePeaks output ────────────────────────────────────────────

_HOMER_DISTINCTIVE = {"distance to tss", "nearest promoterid"}


def detect_homer(headers, numeric_data):
    lower = {h.lower() for h in headers}
    # "Distance to TSS" + "Nearest PromoterID" are very HOMER-specific
    return lower.issuperset(_HOMER_DISTINCTIVE)


def analyze_homer(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    dist_col = lower_to_orig.get("distance to tss")
    annotation_col = lower_to_orig.get("annotation")

    lines = []

    if dist_col:
        dists = _clean(numeric_data.get(dist_col, []))
        n_peaks = len(dists)
        if n_peaks:
            lines.append(("Peaks annotated", f"{n_peaks:,}"))
            abs_dists = [abs(d) for d in dists]
            abs_sorted = sorted(abs_dists)
            median_dist = abs_sorted[len(abs_sorted) // 2]
            lines.append(("Median |dist to TSS|", f"{median_dist:,.0f} bp"))

            # Breakdown by distance tier
            n_promoter = sum(1 for d in abs_dists if d <= 2000)
            n_nearby = sum(1 for d in abs_dists if 2000 < d <= 10000)
            n_distal = sum(1 for d in abs_dists if 10000 < d <= 100000)
            n_far = sum(1 for d in abs_dists if d > 100000)
            lines.append((
                "Distance tier",
                f"{n_promoter:,} promoter (≤2kb), {n_nearby:,} nearby (2–10kb), "
                f"{n_distal:,} distal (10–100kb), {n_far:,} far (>100kb)"
            ))

    return {
        "display_label": "HOMER annotatePeaks",
        "section_title": "HOMER",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_homer(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    dist_col = lower_to_orig.get("distance to tss")

    if dist_col:
        dists = _clean(numeric_data.get(dist_col, []))
        if len(dists) > 100:
            abs_dists = [abs(d) for d in dists]
            n_far = sum(1 for d in abs_dists if d > 500000)
            if n_far / len(abs_dists) > 0.1:
                warns.append(
                    f"{n_far / len(abs_dists) * 100:.0f}% of peaks are >500kb from any TSS — "
                    f"possible wrong gene annotation or unusual genome"
                )
    return warns


# ── Scanpy rank_genes_groups output ──────────────────────────────────────

# When exported via sc.get.rank_genes_groups_df() to CSV:
# Columns typically: names, scores, logfoldchanges, pvals, pvals_adj
# Sometimes with a 'group' column added
_SCANPY_CORE = {"names", "scores", "logfoldchanges", "pvals", "pvals_adj"}


def detect_scanpy(headers, numeric_data):
    lower = {h.lower() for h in headers}
    return _SCANPY_CORE.issubset(lower)


def analyze_scanpy(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    scores_col = lower_to_orig.get("scores")
    logfc_col = lower_to_orig.get("logfoldchanges")
    padj_col = lower_to_orig.get("pvals_adj")
    group_col = lower_to_orig.get("group")

    lines = []
    n_markers = None
    if scores_col:
        n_markers = sum(1 for v in numeric_data.get(scores_col, []) if v is not None)
        lines.append(("Markers", f"{n_markers:,}"))

    if padj_col and n_markers:
        clean = _clean(numeric_data.get(padj_col, []))
        if clean:
            n_sig = sum(1 for v in clean if v < 0.05)
            lines.append(("Sig (adj P<0.05)", f"{n_sig:,}  ({n_sig / n_markers * 100:.1f}%)"))

    if logfc_col:
        clean = sorted(_clean(numeric_data.get(logfc_col, [])))
        if clean:
            median_fc = clean[len(clean) // 2]
            lines.append(("Median logfoldchanges", f"{median_fc:.3f}"))

    if scores_col:
        scores = _clean(numeric_data.get(scores_col, []))
        if scores:
            ss = sorted(scores)
            lines.append((
                "Scores",
                f"median {ss[len(ss) // 2]:.2f}, range {min(scores):.2f}\u2013{max(scores):.2f}"
            ))

    if group_col:
        groups = numeric_data.get(group_col, [])
        unique = {g for g in groups if g is not None}
        if unique:
            lines.append(("Groups", f"{len(unique)}"))

    return {
        "display_label": "Scanpy rank_genes_groups (single-cell DE)",
        "section_title": "Scanpy markers",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_scanpy(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pvals_col = lower_to_orig.get("pvals")
    padj_col = lower_to_orig.get("pvals_adj")

    if pvals_col and padj_col:
        pv = numeric_data.get(pvals_col, [])
        av = numeric_data.get(padj_col, [])
        n_bad = sum(
            1 for p, a in zip(pv, av)
            if p is not None and a is not None and a < p - 1e-10
        )
        if n_bad > 0:
            warns.append(
                f"pvals_adj < pvals in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(correction should preserve order)"
            )

    return warns


# ── DiffBind report (ChIP/ATAC differential binding) ──────────────────────

_DIFFBIND_CORE = {"conc", "fold"}


def detect_diffbind(headers, numeric_data):
    lower = {h.lower() for h in headers}
    # Need: seqnames or chr, plus Conc, Fold, and p-value + FDR
    has_chr = "seqnames" in lower or "chr" in lower or "chrom" in lower
    has_core = "conc" in lower and "fold" in lower
    has_stats = ("p-value" in lower or "pvalue" in lower) and \
                ("fdr" in lower or "adj.p.val" in lower)
    return has_chr and has_core and has_stats


def analyze_diffbind(headers, numeric_data):
    lower_to_orig = {h.lower(): h for h in headers}
    fold_col = lower_to_orig.get("fold")
    conc_col = lower_to_orig.get("conc")
    fdr_col = lower_to_orig.get("fdr") or lower_to_orig.get("adj.p.val")
    start_col = lower_to_orig.get("start")
    end_col = lower_to_orig.get("end")

    lines = []

    n_sites = None
    if fold_col:
        n_sites = sum(1 for v in numeric_data.get(fold_col, []) if v is not None)
        lines.append(("Binding sites", f"{n_sites:,}"))

    if fdr_col and n_sites:
        clean = _clean(numeric_data.get(fdr_col, []))
        if clean:
            n_sig_05 = sum(1 for v in clean if v < 0.05)
            n_sig_01 = sum(1 for v in clean if v < 0.01)
            lines.append(("Sig (FDR 0.05)", f"{n_sig_05:,}  ({n_sig_05 / n_sites * 100:.1f}%)"))
            lines.append(("Sig (FDR 0.01)", f"{n_sig_01:,}  ({n_sig_01 / n_sites * 100:.1f}%)"))

    if fold_col:
        folds = _clean(numeric_data.get(fold_col, []))
        if folds:
            fs = sorted(folds)
            median_fold = fs[len(fs) // 2]
            n_up = sum(1 for f in folds if f > 0)
            n_down = sum(1 for f in folds if f < 0)
            lines.append((
                "Fold (log2)",
                f"median {median_fold:.2f}, {n_up:,} up / {n_down:,} down"
            ))

    if conc_col:
        concs = _clean(numeric_data.get(conc_col, []))
        if concs:
            cs = sorted(concs)
            lines.append(("Mean Conc", f"median {cs[len(cs) // 2]:.2f}"))

    # Width distribution
    if start_col and end_col:
        starts = numeric_data.get(start_col, [])
        ends = numeric_data.get(end_col, [])
        widths = [e - s for s, e in zip(starts, ends) if s is not None and e is not None]
        if widths:
            ws = sorted(widths)
            lines.append((
                "Width",
                f"median {ws[len(ws) // 2]:.0f}, range {min(ws):.0f}\u2013{max(ws):.0f} bp"
            ))

    return {
        "display_label": "DiffBind differential binding",
        "section_title": "DiffBind",
        "lines": lines,
        "effect_pair": None,
    }


def warnings_diffbind(headers, numeric_data):
    warns = []
    lower_to_orig = {h.lower(): h for h in headers}
    pval_col = lower_to_orig.get("p-value") or lower_to_orig.get("pvalue")
    fdr_col = lower_to_orig.get("fdr") or lower_to_orig.get("adj.p.val")
    fold_col = lower_to_orig.get("fold")

    if pval_col and fdr_col:
        pv = numeric_data.get(pval_col, [])
        fv = numeric_data.get(fdr_col, [])
        n_bad = sum(
            1 for p, f in zip(pv, fv)
            if p is not None and f is not None and f < p - 1e-10
        )
        if n_bad > 0:
            warns.append(
                f"FDR < p-value in {n_bad} row{'s' if n_bad != 1 else ''} "
                f"(correction should preserve order)"
            )

    # Imbalanced up/down can indicate normalization bias
    if fold_col:
        folds = _clean(numeric_data.get(fold_col, []))
        if len(folds) > 100:
            n_up = sum(1 for f in folds if f > 0)
            n_down = sum(1 for f in folds if f < 0)
            total = n_up + n_down
            if total > 0:
                up_frac = n_up / total
                if up_frac > 0.8 or up_frac < 0.2:
                    warns.append(
                        f"Fold changes heavily skewed: {up_frac * 100:.0f}% up vs "
                        f"{(1 - up_frac) * 100:.0f}% down. Possible normalization issue."
                    )

    return warns


# ── Registry ──────────────────────────────────────────────────────────────

# List of (name, detect_fn, analyze_fn, warnings_fn). Order matters: first
# match wins. More-specific archetypes should come before less-specific ones.
_REGISTRY = [
    ("deseq2", detect_deseq2, analyze_deseq2, warnings_deseq2),
    ("edger", detect_edger, analyze_edger, warnings_edger),
    ("limma", detect_limma, analyze_limma, warnings_limma),
    ("seurat_markers", detect_seurat, analyze_seurat, warnings_seurat),
    ("scanpy_markers", detect_scanpy, analyze_scanpy, warnings_scanpy),
    ("featurecounts", detect_featurecounts, analyze_featurecounts, warnings_featurecounts),
    ("gwas", detect_gwas, analyze_gwas, warnings_gwas),
    ("salmon", detect_salmon, analyze_salmon, warnings_salmon),
    ("fimo", detect_fimo, analyze_fimo, warnings_fimo),
    ("macs2", detect_macs2, analyze_macs2, warnings_macs2),
    ("homer", detect_homer, analyze_homer, warnings_homer),
    ("diffbind", detect_diffbind, analyze_diffbind, warnings_diffbind),
    ("cellranger", detect_cellranger, analyze_cellranger, warnings_cellranger),
]


def detect_archetype(headers, numeric_data):
    """Try each registered archetype; return (name, analysis, warnings) or None."""
    for name, detect_fn, analyze_fn, warn_fn in _REGISTRY:
        if detect_fn(headers, numeric_data):
            return {
                "name": name,
                "analysis": analyze_fn(headers, numeric_data),
                "warnings": warn_fn(headers, numeric_data),
            }
    return None
