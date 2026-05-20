"""Tests for archetype recognition (DESeq2, GWAS, future archetypes)."""

import math
import random

from peek_bio.archetypes import (
    _chi_sq_1df_from_p,
    _genomic_inflation_lambda,
    _inv_normal_cdf,
    analyze_cellranger,
    analyze_deseq2,
    analyze_diffbind,
    analyze_edger,
    analyze_featurecounts,
    analyze_fimo,
    analyze_gwas,
    analyze_homer,
    analyze_limma,
    analyze_macs2,
    analyze_salmon,
    analyze_scanpy,
    analyze_seurat,
    detect_archetype,
    detect_cellranger,
    detect_deseq2,
    detect_diffbind,
    detect_edger,
    detect_featurecounts,
    detect_fimo,
    detect_gwas,
    detect_homer,
    detect_limma,
    detect_macs2,
    detect_salmon,
    detect_scanpy,
    detect_seurat,
    warnings_cellranger,
    warnings_deseq2,
    warnings_diffbind,
    warnings_edger,
    warnings_featurecounts,
    warnings_fimo,
    warnings_gwas,
    warnings_homer,
    warnings_limma,
    warnings_macs2,
    warnings_salmon,
    warnings_scanpy,
    warnings_seurat,
)


def _make_deseq2_data(n=200, seed=0):
    """Generate a synthetic DESeq2-like dataset with legitimate stat values."""
    random.seed(seed)
    headers = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
    data = {h: [] for h in headers}
    for _ in range(n):
        bm = random.uniform(5, 1000)
        fc = random.gauss(0, 1.0)
        se = random.uniform(0.1, 1.0)
        stat = fc / se
        # Rough p from stat (not needed to be real)
        p = random.uniform(0, 1)
        data["baseMean"].append(bm)
        data["log2FoldChange"].append(fc)
        data["lfcSE"].append(se)
        data["stat"].append(stat)
        data["pvalue"].append(p)
        data["padj"].append(min(p * 1.1, 1.0))  # padj >= pvalue
    return headers, data


class TestDetectDeseq2:
    def test_full_columns(self):
        headers = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
        assert detect_deseq2(headers, {}) is True

    def test_missing_one_column_still_matches(self):
        headers = ["baseMean", "log2FoldChange", "lfcSE", "stat", "padj"]
        assert detect_deseq2(headers, {}) is True

    def test_case_insensitive(self):
        headers = ["basemean", "LOG2FOLDCHANGE", "lfcse", "STAT", "pvalue", "padj"]
        assert detect_deseq2(headers, {}) is True

    def test_too_few_columns(self):
        headers = ["log2FoldChange", "pvalue"]
        assert detect_deseq2(headers, {}) is False

    def test_random_csv_doesnt_match(self):
        headers = ["gene", "expression", "tissue"]
        assert detect_deseq2(headers, {}) is False


class TestAnalyzeDeseq2:
    def test_counts_significant(self):
        headers, data = _make_deseq2_data(n=200, seed=1)
        # Force first 20 genes below padj 0.01 (strictly)
        for i in range(20):
            data["padj"][i] = 0.001
        a = analyze_deseq2(headers, data)
        assert a["n_genes"] == 200
        assert a["n_sig_05"] >= 20
        assert a["n_sig_01"] >= 20

    def test_median_log2fc(self):
        headers, data = _make_deseq2_data(n=500, seed=2)
        a = analyze_deseq2(headers, data)
        # Random normal, median should be near 0
        assert abs(a["median_log2fc"]) < 0.3

    def test_effect_pair_identified(self):
        headers, data = _make_deseq2_data(n=30)
        a = analyze_deseq2(headers, data)
        assert a["effect_pair"] == ("log2FoldChange", "lfcSE")

    def test_display_label(self):
        headers, data = _make_deseq2_data(n=30)
        a = analyze_deseq2(headers, data)
        assert "DESeq2" in a["display_label"]


class TestWarningsDeseq2:
    def test_no_warnings_clean_data(self):
        headers, data = _make_deseq2_data(n=200, seed=3)
        warns = warnings_deseq2(headers, data)
        # Clean synthetic data should pass all checks
        assert warns == []

    def test_padj_less_than_pvalue_warned(self):
        headers, data = _make_deseq2_data(n=200, seed=4)
        # Corrupt: make padj < pvalue in several rows
        for i in range(5):
            data["padj"][i] = data["pvalue"][i] * 0.5
        warns = warnings_deseq2(headers, data)
        assert any("padj < pvalue" in w for w in warns)

    def test_inconsistent_stat_warned(self):
        headers, data = _make_deseq2_data(n=200, seed=5)
        # Corrupt stat in many rows so check triggers
        for i in range(len(data["stat"])):
            data["stat"][i] = data["stat"][i] + 5.0
        warns = warnings_deseq2(headers, data)
        assert any("stat" in w for w in warns)

    def test_normalization_bias_warned(self):
        headers, data = _make_deseq2_data(n=200, seed=6)
        # Shift all log2FC up by 0.5
        data["log2FoldChange"] = [x + 0.5 for x in data["log2FoldChange"]]
        warns = warnings_deseq2(headers, data)
        assert any("Median log2FoldChange" in w for w in warns)

    def test_zero_significant_warned(self):
        headers, data = _make_deseq2_data(n=200, seed=7)
        # Force all padj to 1.0 — nothing significant
        data["padj"] = [1.0] * len(data["padj"])
        warns = warnings_deseq2(headers, data)
        assert any("Zero genes significant" in w for w in warns)


class TestDetectArchetype:
    def test_detects_deseq2(self):
        headers, data = _make_deseq2_data(n=30)
        result = detect_archetype(headers, data)
        assert result is not None
        assert result["name"] == "deseq2"

    def test_returns_none_for_unknown(self):
        headers = ["gene", "tissue", "expression"]
        data = {h: [0.1, 0.2, 0.3] * 10 for h in headers}
        assert detect_archetype(headers, data) is None


# ── GWAS archetype tests ──────────────────────────────────────────────────


def _make_gwas_data(n=1000, seed=0, inflation=1.0):
    """Generate synthetic GWAS summary statistics.

    inflation: target λ value. Under the null (no inflation), set to 1.0.
    """
    random.seed(seed)
    headers = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"]
    data = {h: [] for h in headers}
    for i in range(n):
        # Uniform p-values under the null
        p = random.uniform(1e-6, 1.0)
        if inflation > 1.0:
            # Shift p-values toward smaller values to simulate inflation
            p = p ** inflation
        data["SNP"].append(f"rs{i}")
        data["CHR"].append(random.randint(1, 22))
        data["BP"].append(random.randint(1, int(2.5e8)))
        data["A1"].append("A")
        data["A2"].append("G")
        data["BETA"].append(random.gauss(0, 0.1))
        data["SE"].append(random.uniform(0.01, 0.2))
        data["P"].append(p)
    return headers, data


class TestInvNormalCdf:
    def test_median(self):
        assert abs(_inv_normal_cdf(0.5)) < 1e-9

    def test_known_quantiles(self):
        # 1.96 is the ~0.975 quantile of the standard normal
        assert abs(_inv_normal_cdf(0.975) - 1.96) < 0.01
        assert abs(_inv_normal_cdf(0.025) - (-1.96)) < 0.01

    def test_symmetric(self):
        assert abs(_inv_normal_cdf(0.8) + _inv_normal_cdf(0.2)) < 1e-9


class TestChiSqFromP:
    def test_median_p_gives_expected_chi_sq(self):
        # For 1df chi-sq, median under null = 0.4549
        assert abs(_chi_sq_1df_from_p(0.5) - 0.4549) < 0.01

    def test_small_p_gives_large_chi_sq(self):
        assert _chi_sq_1df_from_p(1e-10) > 40  # chi-sq for P=1e-10 ≈ 41


class TestGenomicInflation:
    def test_well_calibrated(self):
        headers, data = _make_gwas_data(n=2000, seed=10, inflation=1.0)
        lam = _genomic_inflation_lambda(data["P"])
        assert lam is not None
        assert abs(lam - 1.0) < 0.15  # allow reasonable deviation for n=2000

    def test_inflated(self):
        headers, data = _make_gwas_data(n=2000, seed=11, inflation=2.0)
        lam = _genomic_inflation_lambda(data["P"])
        assert lam > 1.3  # clearly inflated

    def test_too_few_returns_none(self):
        assert _genomic_inflation_lambda([0.1, 0.5, 0.9]) is None


class TestDetectGwas:
    def test_standard_columns(self):
        headers = ["SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P"]
        assert detect_gwas(headers, {}) is True

    def test_plink_style(self):
        headers = ["CHR", "BP", "MarkerName", "Effect", "StdErr", "P-value"]
        # Has chr, bp, and "Effect" should match effect synonyms... actually
        # "effect" is in _GWAS_EFFECT_SYN and "p-value" is not in _GWAS_P_SYN
        # (we have p, pval, pvalue, p_value, not p-value). So this should fail.
        assert detect_gwas(headers, {}) is False

    def test_regenie_style(self):
        headers = ["CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "BETA", "SE", "PVALUE"]
        # Note: CHROM is in _GWAS_CHR_SYN. GENPOS is NOT in _GWAS_POS_SYN.
        # But ID is in _GWAS_ID_SYN, so variant locator is satisfied via ID.
        assert detect_gwas(headers, {}) is True

    def test_users_eopc_style(self):
        """The real file format the user has locally."""
        headers = ["variant_id", "chrom", "pos", "ref", "alt", "maf",
                   "n_carriers", "beta", "se", "OR", "OR_CI_lo", "OR_CI_hi",
                   "pvalue", "bonferroni_sig", "fdr_bh"]
        assert detect_gwas(headers, {}) is True

    def test_missing_effect(self):
        headers = ["SNP", "CHR", "BP", "P"]
        assert detect_gwas(headers, {}) is False

    def test_missing_p(self):
        headers = ["SNP", "CHR", "BP", "BETA", "SE"]
        assert detect_gwas(headers, {}) is False

    def test_missing_locator(self):
        headers = ["BETA", "SE", "P"]
        assert detect_gwas(headers, {}) is False


class TestAnalyzeGwas:
    def test_counts_variants(self):
        headers, data = _make_gwas_data(n=500)
        a = analyze_gwas(headers, data)
        # Lines contain "Variants tested" label
        labels = {label for label, _ in a["lines"]}
        assert "Variants tested" in labels

    def test_identifies_effect_pair(self):
        headers, data = _make_gwas_data(n=500)
        a = analyze_gwas(headers, data)
        assert a["effect_pair"] == ("BETA", "SE")

    def test_display_label(self):
        headers, data = _make_gwas_data(n=500)
        a = analyze_gwas(headers, data)
        assert "GWAS" in a["display_label"]


class TestWarningsGwas:
    def test_no_warnings_clean_data(self):
        headers, data = _make_gwas_data(n=2000, seed=20, inflation=1.0)
        warns = warnings_gwas(headers, data)
        # Might fire "no genome-wide significant hits" only if n > 10k, and
        # we have 2k so that check is skipped.
        assert warns == []

    def test_inflation_warned(self):
        headers, data = _make_gwas_data(n=2000, seed=21, inflation=3.0)
        warns = warnings_gwas(headers, data)
        assert any("λ" in w or "inflation" in w.lower() for w in warns)

    def test_out_of_range_p_warned(self):
        headers, data = _make_gwas_data(n=500, seed=22)
        data["P"][0] = 1.5  # illegal
        data["P"][1] = -0.1  # illegal
        warns = warnings_gwas(headers, data)
        assert any("outside" in w for w in warns)

    def test_negative_se_warned(self):
        headers, data = _make_gwas_data(n=500, seed=23)
        data["SE"][0] = -0.1
        warns = warnings_gwas(headers, data)
        assert any("negative" in w for w in warns)


class TestDetectArchetypeGwas:
    def test_detects_gwas(self):
        headers, data = _make_gwas_data(n=100)
        result = detect_archetype(headers, data)
        assert result is not None
        assert result["name"] == "gwas"


# ── Salmon / Kallisto archetype tests ─────────────────────────────────────


def _make_salmon_data(n=1000, seed=0, tpm_sum=1_000_000):
    """Synthetic Salmon quant data with TPMs summing to target."""
    random.seed(seed)
    headers = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]
    data = {h: [] for h in headers}
    tpms = []
    for i in range(n):
        if random.random() < 0.3:
            tpms.append(0.0)
        else:
            tpms.append(math.exp(random.gauss(0, 2)))
    total = sum(tpms)
    tpms = [t / total * tpm_sum for t in tpms]
    for i, tpm in enumerate(tpms):
        length = random.randint(200, 10000)
        efflen = max(length - 100, 50)
        reads = int(tpm * efflen / 1000)
        data["Name"].append(None)  # string col, goes None in numeric_data
        data["Length"].append(float(length))
        data["EffectiveLength"].append(float(efflen))
        data["TPM"].append(tpm)
        data["NumReads"].append(float(reads))
    return headers, data


class TestDetectSalmon:
    def test_standard(self):
        headers = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]
        assert detect_salmon(headers, {}) is True

    def test_kallisto(self):
        headers = ["target_id", "length", "eff_length", "tpm", "est_counts"]
        assert detect_salmon(headers, {}) is True

    def test_missing_tpm(self):
        headers = ["Name", "Length", "NumReads"]
        assert detect_salmon(headers, {}) is False

    def test_missing_counts(self):
        headers = ["Name", "Length", "TPM"]
        assert detect_salmon(headers, {}) is False


class TestAnalyzeSalmon:
    def test_tpm_sum_well_normalized(self):
        headers, data = _make_salmon_data(n=5000, seed=30, tpm_sum=1_000_000)
        a = analyze_salmon(headers, data)
        assert abs(a["tpm_sum"] - 1_000_000) < 1

    def test_detection_count(self):
        headers, data = _make_salmon_data(n=500, seed=31)
        a = analyze_salmon(headers, data)
        # ~70% of transcripts should have TPM > 0 (30% were forced to zero)
        assert a["n_detected"] > 300
        assert a["n_transcripts"] == 500


class TestWarningsSalmon:
    def test_clean_data(self):
        headers, data = _make_salmon_data(n=2000, seed=32, tpm_sum=1_000_000)
        assert warnings_salmon(headers, data) == []

    def test_truncated_tpm_sum_warned(self):
        headers, data = _make_salmon_data(n=2000, seed=33, tpm_sum=500_000)
        warns = warnings_salmon(headers, data)
        assert any("TPM sum" in w for w in warns)

    def test_negative_tpm_warned(self):
        headers, data = _make_salmon_data(n=500, seed=34)
        data["TPM"][0] = -1.0
        warns = warnings_salmon(headers, data)
        assert any("negative" in w for w in warns)


# ── FIMO archetype tests ──────────────────────────────────────────────────


def _make_fimo_data(n=100, seed=0):
    """Synthetic FIMO output."""
    random.seed(seed)
    headers = ["motif_id", "motif_alt_id", "sequence_name", "start", "stop",
               "strand", "score", "p-value", "q-value", "matched_sequence"]
    data = {h: [] for h in headers}
    for i in range(n):
        start = random.randint(1, 1_000_000)
        stop = start + 14
        p = random.uniform(1e-10, 1e-3)
        data["motif_id"].append(None)
        data["motif_alt_id"].append(None)
        data["sequence_name"].append(None)
        data["start"].append(float(start))
        data["stop"].append(float(stop))
        data["strand"].append(None)
        data["score"].append(random.uniform(10, 25))
        data["p-value"].append(p)
        data["q-value"].append(p * 1.5)  # q >= p
        data["matched_sequence"].append(None)
    return headers, data


class TestDetectFimo:
    def test_standard_fimo(self):
        headers = ["motif_id", "motif_alt_id", "sequence_name", "start", "stop",
                   "strand", "score", "p-value", "q-value", "matched_sequence"]
        assert detect_fimo(headers, {}) is True

    def test_missing_pvalue(self):
        headers = ["motif_id", "sequence_name", "start", "stop", "score"]
        assert detect_fimo(headers, {}) is False

    def test_missing_core_field(self):
        headers = ["motif_id", "start", "stop", "p-value"]  # no sequence_name
        assert detect_fimo(headers, {}) is False


class TestWarningsFimo:
    def test_clean(self):
        headers, data = _make_fimo_data(n=100, seed=40)
        assert warnings_fimo(headers, data) == []

    def test_q_less_than_p_warned(self):
        headers, data = _make_fimo_data(n=100, seed=41)
        data["q-value"] = [0.0] * 100  # all q < p (since p > 0)
        warns = warnings_fimo(headers, data)
        assert any("q-value < p-value" in w for w in warns)


# ── Cell Ranger archetype tests ───────────────────────────────────────────


class TestDetectCellranger:
    def test_standard_metrics(self):
        headers = ["Estimated Number of Cells", "Mean Reads per Cell",
                   "Median Genes per Cell", "Sequencing Saturation"]
        assert detect_cellranger(headers, {}) is True

    def test_two_matches_sufficient(self):
        headers = ["Estimated Number of Cells", "Q30 Bases in Barcode", "Other Column"]
        assert detect_cellranger(headers, {}) is True

    def test_one_match_insufficient(self):
        headers = ["Estimated Number of Cells", "Foo", "Bar"]
        assert detect_cellranger(headers, {}) is False

    def test_random_csv(self):
        headers = ["gene", "expression"]
        assert detect_cellranger(headers, {}) is False


class TestWarningsCellranger:
    def test_low_saturation(self):
        headers = ["Estimated Number of Cells", "Sequencing Saturation"]
        data = {
            "Estimated Number of Cells": [5000.0],
            "Sequencing Saturation": [32.0],
        }
        warns = warnings_cellranger(headers, data)
        assert any("saturation" in w.lower() for w in warns)

    def test_low_cell_count(self):
        headers = ["Estimated Number of Cells", "Sequencing Saturation"]
        data = {
            "Estimated Number of Cells": [200.0],
            "Sequencing Saturation": [80.0],
        }
        warns = warnings_cellranger(headers, data)
        assert any("cells captured" in w for w in warns)

    def test_good_data_no_warnings(self):
        headers = ["Estimated Number of Cells", "Sequencing Saturation",
                   "Q30 Bases in Barcode"]
        data = {
            "Estimated Number of Cells": [5000.0],
            "Sequencing Saturation": [80.0],
            "Q30 Bases in Barcode": [95.0],
        }
        assert warnings_cellranger(headers, data) == []


# ── edgeR archetype tests ─────────────────────────────────────────────────


def _make_edger_data(n=500, seed=0):
    random.seed(seed)
    headers = ["gene", "logFC", "logCPM", "LR", "PValue", "FDR"]
    data = {h: [] for h in headers}
    for _ in range(n):
        data["gene"].append(None)
        data["logFC"].append(random.gauss(0, 0.5))
        data["logCPM"].append(random.uniform(-5, 10))
        data["LR"].append(random.uniform(0, 30))
        p = random.uniform(0, 1)
        data["PValue"].append(p)
        data["FDR"].append(min(p * 1.05, 1.0))
    return headers, data


class TestDetectEdger:
    def test_standard(self):
        headers = ["logFC", "logCPM", "LR", "PValue", "FDR"]
        assert detect_edger(headers, {}) is True

    def test_wont_false_match_deseq2(self):
        headers = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
        assert detect_edger(headers, {}) is False

    def test_wont_false_match_limma(self):
        headers = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"]
        assert detect_edger(headers, {}) is False


class TestWarningsEdger:
    def test_fdr_inversion_warned(self):
        headers, data = _make_edger_data(n=500)
        data["FDR"][0] = data["PValue"][0] * 0.5  # FDR < PValue
        warns = warnings_edger(headers, data)
        assert any("FDR < PValue" in w for w in warns)

    def test_bias_warned(self):
        headers, data = _make_edger_data(n=500)
        data["logFC"] = [x + 0.5 for x in data["logFC"]]
        warns = warnings_edger(headers, data)
        assert any("Median logFC" in w for w in warns)


# ── limma archetype tests ─────────────────────────────────────────────────


def _make_limma_data(n=500, seed=0):
    random.seed(seed)
    headers = ["gene", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"]
    data = {h: [] for h in headers}
    for _ in range(n):
        data["gene"].append(None)
        data["logFC"].append(random.gauss(0, 0.5))
        data["AveExpr"].append(random.uniform(2, 14))
        data["t"].append(random.gauss(0, 2))
        p = random.uniform(0, 1)
        data["P.Value"].append(p)
        data["adj.P.Val"].append(min(p * 1.05, 1.0))
        data["B"].append(random.gauss(-2, 2))
    return headers, data


class TestDetectLimma:
    def test_standard(self):
        headers = ["logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"]
        assert detect_limma(headers, {}) is True

    def test_wont_false_match_edger(self):
        headers = ["logFC", "logCPM", "LR", "PValue", "FDR"]
        assert detect_limma(headers, {}) is False

    def test_wont_false_match_deseq2(self):
        headers = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
        assert detect_limma(headers, {}) is False


class TestWarningsLimma:
    def test_adjp_inversion_warned(self):
        headers, data = _make_limma_data(n=500)
        data["adj.P.Val"][0] = data["P.Value"][0] * 0.5
        warns = warnings_limma(headers, data)
        assert any("adj.P.Val" in w for w in warns)


# ── featureCounts archetype tests ────────────────────────────────────────


def _make_featurecounts_data(n=500, seed=0, unbalanced=False):
    random.seed(seed)
    headers = ["Geneid", "Chr", "Start", "End", "Strand", "Length",
               "sample1", "sample2", "sample3"]
    data = {h: [] for h in headers}
    for i in range(n):
        length = random.randint(200, 50000)
        data["Geneid"].append(None)
        data["Chr"].append(None)
        data["Start"].append(float(i * 1000))
        data["End"].append(float(i * 1000 + length))
        data["Strand"].append(None)
        data["Length"].append(float(length))
        data["sample1"].append(float(random.randint(0, 5000)))
        data["sample2"].append(float(random.randint(0, 5000)))
        if unbalanced:
            data["sample3"].append(float(random.randint(0, 200)))
        else:
            data["sample3"].append(float(random.randint(0, 5000)))
    return headers, data


class TestDetectFeaturecounts:
    def test_standard(self):
        headers = ["Geneid", "Chr", "Start", "End", "Strand", "Length",
                   "sample1", "sample2"]
        assert detect_featurecounts(headers, {}) is True

    def test_missing_metadata_column(self):
        headers = ["Geneid", "Chr", "Start", "End", "Strand",
                   "sample1", "sample2"]  # no Length
        assert detect_featurecounts(headers, {}) is False

    def test_no_sample_columns(self):
        headers = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
        assert detect_featurecounts(headers, {}) is False


class TestWarningsFeaturecounts:
    def test_balanced_no_warning(self):
        headers, data = _make_featurecounts_data(n=500, seed=50, unbalanced=False)
        warns = warnings_featurecounts(headers, data)
        assert warns == []

    def test_unbalanced_libraries_warned(self):
        headers, data = _make_featurecounts_data(n=500, seed=51, unbalanced=True)
        warns = warnings_featurecounts(headers, data)
        assert any("Library sizes" in w for w in warns)


# ── Seurat FindMarkers archetype tests ───────────────────────────────────


def _make_seurat_data(n=200, seed=0, noisy=False):
    random.seed(seed)
    headers = ["gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster"]
    data = {h: [] for h in headers}
    for _ in range(n):
        data["gene"].append(None)
        p = random.uniform(1e-20, 0.5)
        data["p_val"].append(p)
        data["avg_log2FC"].append(random.uniform(0.25, 4.0))
        if noisy:
            data["pct.1"].append(random.uniform(0, 0.09))  # very low
            data["pct.2"].append(random.uniform(0, 0.09))
        else:
            data["pct.1"].append(random.uniform(0.2, 1.0))
            data["pct.2"].append(random.uniform(0.0, 0.4))
        data["p_val_adj"].append(min(p * 1.1, 1.0))
        data["cluster"].append(float(random.randint(0, 9)))
    return headers, data


class TestDetectSeurat:
    def test_standard(self):
        headers = ["gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster"]
        assert detect_seurat(headers, {}) is True

    def test_older_seurat(self):
        headers = ["gene", "p_val", "avg_logFC", "pct.1", "pct.2", "p_val_adj"]
        assert detect_seurat(headers, {}) is True

    def test_missing_pct(self):
        headers = ["gene", "p_val", "avg_log2FC", "p_val_adj"]
        assert detect_seurat(headers, {}) is False


class TestWarningsSeurat:
    def test_clean_no_warning(self):
        headers, data = _make_seurat_data(n=200, seed=60, noisy=False)
        warns = warnings_seurat(headers, data)
        assert warns == []

    def test_noisy_pct_warned(self):
        headers, data = _make_seurat_data(n=200, seed=61, noisy=True)
        warns = warnings_seurat(headers, data)
        assert any("pct.1 < 0.1" in w for w in warns)

    def test_padj_inversion_warned(self):
        headers, data = _make_seurat_data(n=200, seed=62)
        data["p_val_adj"][0] = data["p_val"][0] * 0.5
        warns = warnings_seurat(headers, data)
        assert any("p_val_adj" in w for w in warns)


# ── MACS2 archetype tests ─────────────────────────────────────────────────


def _make_macs2_data(n=500, seed=0, weak=False, narrow=False):
    random.seed(seed)
    headers = ["chr", "start", "end", "length", "abs_summit",
               "pileup", "-log10(pvalue)", "fold_enrichment", "-log10(qvalue)", "name"]
    data = {h: [] for h in headers}
    for i in range(n):
        length = 30 if narrow else random.randint(150, 1500)
        start = random.randint(1, int(2.5e8))
        data["chr"].append(None)
        data["start"].append(float(start))
        data["end"].append(float(start + length))
        data["length"].append(float(length))
        data["abs_summit"].append(float(start + length // 2))
        data["pileup"].append(random.uniform(5, 200))
        data["-log10(pvalue)"].append(random.uniform(1, 100))
        data["fold_enrichment"].append(random.uniform(1.0, 1.5) if weak else random.uniform(2, 30))
        data["-log10(qvalue)"].append(random.uniform(1, 100))
        data["name"].append(None)
    return headers, data


class TestDetectMacs2:
    def test_standard(self):
        headers = ["chr", "start", "end", "length", "pileup",
                   "-log10(pvalue)", "fold_enrichment", "-log10(qvalue)"]
        assert detect_macs2(headers, {}) is True

    def test_missing_enrichment(self):
        headers = ["chr", "start", "end", "pileup", "-log10(pvalue)"]
        assert detect_macs2(headers, {}) is False


class TestWarningsMacs2:
    def test_weak_enrichment_warned(self):
        headers, data = _make_macs2_data(n=500, seed=70, weak=True)
        warns = warnings_macs2(headers, data)
        assert any("fold enrichment" in w.lower() for w in warns)

    def test_narrow_peaks_warned(self):
        headers, data = _make_macs2_data(n=500, seed=71, narrow=True)
        warns = warnings_macs2(headers, data)
        assert any("narrower than 50" in w for w in warns)


# ── HOMER archetype tests ─────────────────────────────────────────────────


def _make_homer_data(n=200, seed=0, all_far=False):
    random.seed(seed)
    headers = ["PeakID", "Chr", "Start", "End", "Strand", "Peak Score",
               "Annotation", "Distance to TSS", "Nearest PromoterID", "Gene Name"]
    data = {h: [] for h in headers}
    for i in range(n):
        data["PeakID"].append(None)
        data["Chr"].append(None)
        data["Start"].append(float(random.randint(1, int(2.5e8))))
        data["End"].append(float(random.randint(1, int(2.5e8))))
        data["Strand"].append(None)
        data["Peak Score"].append(float(random.randint(10, 1000)))
        data["Annotation"].append(None)
        if all_far:
            data["Distance to TSS"].append(float(random.choice([-1e6, 1e6])))
        else:
            data["Distance to TSS"].append(float(random.randint(-500_000, 500_000)))
        data["Nearest PromoterID"].append(None)
        data["Gene Name"].append(None)
    return headers, data


class TestDetectHomer:
    def test_standard(self):
        headers = ["PeakID", "Chr", "Start", "End", "Strand", "Distance to TSS",
                   "Nearest PromoterID"]
        assert detect_homer(headers, {}) is True

    def test_missing_distance(self):
        headers = ["PeakID", "Chr", "Start", "End"]
        assert detect_homer(headers, {}) is False


class TestWarningsHomer:
    def test_far_peaks_warned(self):
        headers, data = _make_homer_data(n=200, seed=80, all_far=True)
        warns = warnings_homer(headers, data)
        assert any("500kb" in w for w in warns)

    def test_normal_no_warning(self):
        headers, data = _make_homer_data(n=200, seed=81)
        warns = warnings_homer(headers, data)
        assert warns == []


# ── Scanpy archetype tests ────────────────────────────────────────────────


def _make_scanpy_data(n=300, seed=0):
    random.seed(seed)
    headers = ["names", "scores", "logfoldchanges", "pvals", "pvals_adj", "group"]
    data = {h: [] for h in headers}
    for _ in range(n):
        data["names"].append(None)
        data["scores"].append(random.uniform(2, 30))
        data["logfoldchanges"].append(random.uniform(0.5, 5.0))
        p = random.uniform(1e-30, 0.1)
        data["pvals"].append(p)
        data["pvals_adj"].append(min(p * 1.1, 1.0))
        data["group"].append(float(random.randint(0, 9)))
    return headers, data


class TestDetectScanpy:
    def test_standard(self):
        headers = ["names", "scores", "logfoldchanges", "pvals", "pvals_adj"]
        assert detect_scanpy(headers, {}) is True

    def test_wont_false_match_seurat(self):
        headers = ["gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj"]
        assert detect_scanpy(headers, {}) is False


class TestWarningsScanpy:
    def test_padj_inversion_warned(self):
        headers, data = _make_scanpy_data(n=200)
        data["pvals_adj"][0] = data["pvals"][0] * 0.5
        warns = warnings_scanpy(headers, data)
        assert any("pvals_adj" in w for w in warns)


# ── DiffBind archetype tests ──────────────────────────────────────────────


def _make_diffbind_data(n=500, seed=0, skewed=False):
    random.seed(seed)
    headers = ["seqnames", "start", "end", "width", "strand",
               "Conc", "Conc_Group1", "Conc_Group2", "Fold", "p-value", "FDR"]
    data = {h: [] for h in headers}
    for _ in range(n):
        start = random.randint(1, int(2.5e8))
        width = random.randint(150, 2000)
        data["seqnames"].append(None)
        data["start"].append(float(start))
        data["end"].append(float(start + width))
        data["width"].append(float(width))
        data["strand"].append(None)
        data["Conc"].append(random.uniform(2, 12))
        data["Conc_Group1"].append(random.uniform(2, 12))
        data["Conc_Group2"].append(random.uniform(2, 12))
        if skewed:
            data["Fold"].append(abs(random.gauss(1.5, 0.3)))  # nearly all positive
        else:
            data["Fold"].append(random.gauss(0, 1.5))
        p = random.uniform(0, 1)
        data["p-value"].append(p)
        data["FDR"].append(min(p * 1.05, 1.0))
    return headers, data


class TestDetectDiffbind:
    def test_standard(self):
        headers = ["seqnames", "start", "end", "width", "Conc", "Fold",
                   "p-value", "FDR"]
        assert detect_diffbind(headers, {}) is True

    def test_missing_conc(self):
        headers = ["seqnames", "start", "end", "Fold", "p-value", "FDR"]
        assert detect_diffbind(headers, {}) is False


class TestWarningsDiffbind:
    def test_skewed_folds_warned(self):
        headers, data = _make_diffbind_data(n=500, seed=90, skewed=True)
        warns = warnings_diffbind(headers, data)
        assert any("skewed" in w.lower() for w in warns)

    def test_fdr_inversion_warned(self):
        headers, data = _make_diffbind_data(n=500, seed=91)
        data["FDR"][0] = data["p-value"][0] * 0.5
        warns = warnings_diffbind(headers, data)
        assert any("FDR" in w for w in warns)
