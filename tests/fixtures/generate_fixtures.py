#!/usr/bin/env python3
"""Generate messy/edge-case test fixtures for stress-testing a genomics file previewer."""

import csv
import gzip
import io
import os
import random

OUTDIR = os.path.dirname(os.path.abspath(__file__))
random.seed(42)

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def path(name):
    return os.path.join(OUTDIR, name)


# ---------------------------------------------------------------------------
# 1. empty.bed — completely empty file (0 bytes)
# ---------------------------------------------------------------------------
with open(path("empty.bed"), "wb") as f:
    pass  # 0 bytes

# ---------------------------------------------------------------------------
# 2. just_header.csv — CSV with header row but no data
# ---------------------------------------------------------------------------
with open(path("just_header.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["chrom", "start", "end", "name", "score", "strand", "pvalue", "fold_enrichment"])

# ---------------------------------------------------------------------------
# 3. no_header.csv — CSV with numeric data but no header row
# ---------------------------------------------------------------------------
with open(path("no_header.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    for i in range(25):
        writer.writerow([i, round(random.uniform(0, 100), 4), random.randint(0, 1000), round(random.gauss(50, 15), 4)])

# ---------------------------------------------------------------------------
# 4. bom.csv — CSV with UTF-8 BOM at start
# ---------------------------------------------------------------------------
with open(path("bom.csv"), "wb") as f:
    f.write(b"\xef\xbb\xbf")  # UTF-8 BOM
    text = "gene,log2FC,padj,cluster\n"
    for i in range(20):
        gene = f"GENE{i+1}"
        fc = round(random.gauss(0, 2), 4)
        padj = round(random.uniform(0, 1), 6)
        cluster = random.choice(["A", "B", "C"])
        text += f"{gene},{fc},{padj},{cluster}\n"
    f.write(text.encode("utf-8"))

# ---------------------------------------------------------------------------
# 5. semicolon.csv — European-style CSV with semicolons and comma decimals
# ---------------------------------------------------------------------------
with open(path("semicolon.csv"), "w") as f:
    f.write("gene;log2FC;padj;baseMean\n")
    for i in range(15):
        gene = f"GENE{i+1}"
        fc = f"{random.gauss(0, 2):.4f}".replace(".", ",")
        padj = f"{random.uniform(0, 1):.6f}".replace(".", ",")
        bm = f"{random.uniform(10, 10000):.2f}".replace(".", ",")
        f.write(f"{gene};{fc};{padj};{bm}\n")

# ---------------------------------------------------------------------------
# 6. mixed_types.csv — columns that change type mid-file
# ---------------------------------------------------------------------------
with open(path("mixed_types.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["id", "value", "score", "label"])
    # First block: clean integers
    for i in range(5):
        writer.writerow([i, random.randint(1, 100), random.randint(0, 10), "normal"])
    # Second block: floats sneak in
    for i in range(5, 10):
        writer.writerow([i, round(random.uniform(1, 100), 3), round(random.uniform(0, 10), 2), "normal"])
    # Third block: strings / NA in numeric cols
    writer.writerow([10, "NA", ".", "missing"])
    writer.writerow([11, "not_a_number", "inf", "broken"])
    writer.writerow(["twelve", "", "-", "weird"])
    writer.writerow([13, "1e-5", "NaN", "scientific"])
    writer.writerow([14, "TRUE", "FALSE", "boolean_ish"])

# ---------------------------------------------------------------------------
# 7. huge_cols.csv — CSV with 200 columns but only 3 rows
# ---------------------------------------------------------------------------
with open(path("huge_cols.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    header = [f"feature_{i:03d}" for i in range(200)]
    writer.writerow(header)
    for _ in range(3):
        writer.writerow([round(random.gauss(0, 1), 4) for _ in range(200)])

# ---------------------------------------------------------------------------
# 8. quoted_commas.csv — CSV with commas inside quoted fields
# ---------------------------------------------------------------------------
with open(path("quoted_commas.csv"), "w", newline="") as f:
    writer = csv.writer(f, quoting=csv.QUOTE_ALL)
    writer.writerow(["gene", "description", "aliases", "GO_terms"])
    writer.writerow(["TP53", "tumor protein p53, isoform a", "p53, LFS1, TRP53", "GO:0006915, GO:0008283"])
    writer.writerow(["BRCA1", "breast cancer type 1, susceptibility protein", "RING finger protein 53, BRCA1/BRCA2-containing complex", "GO:0006281, GO:0006974, GO:0045893"])
    writer.writerow(["FOXA1", 'forkhead box A1, aka "HNF-3alpha"', "HNF3A, TCF3A", "GO:0006357, GO:0007275"])
    writer.writerow(["HNF4A", "hepatocyte nuclear factor 4 alpha, variant 2", "HNF4, NR2A1, TCF14", "GO:0006355, GO:0007165"])
    writer.writerow(["MYC", 'v-myc avian myelocytomatosis viral oncogene homolog, "master regulator"', "c-Myc, bHLHe39", "GO:0006355, GO:0008283, GO:0045944"])

# ---------------------------------------------------------------------------
# 9. track_header.bed — BED file with track/browser header lines before data
# ---------------------------------------------------------------------------
with open(path("track_header.bed"), "w") as f:
    f.write('browser position chr1:1000000-2000000\n')
    f.write('browser hide all\n')
    f.write('track name="FOXA1_peaks" description="FoxA1 ChIP-seq peaks" visibility=2 color=0,0,255\n')
    for i in range(20):
        chrom = random.choice(CHROMS[:5])
        start = random.randint(1000000, 50000000)
        end = start + random.randint(100, 5000)
        name = f"peak_{i+1}"
        score = random.randint(0, 1000)
        strand = random.choice(["+", "-"])
        f.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")

# ---------------------------------------------------------------------------
# 10. unsorted.bed — BED file that's explicitly unsorted
# ---------------------------------------------------------------------------
with open(path("unsorted.bed"), "w") as f:
    entries = []
    for i in range(30):
        chrom = "chr1"
        start = random.randint(100000, 90000000)
        end = start + random.randint(200, 3000)
        entries.append((chrom, start, end, f"peak_{i+1}", random.randint(100, 900), "+"))
    # Deliberately shuffle
    random.shuffle(entries)
    for e in entries:
        f.write(f"{e[0]}\t{e[1]}\t{e[2]}\t{e[3]}\t{e[4]}\t{e[5]}\n")

# ---------------------------------------------------------------------------
# 11. chr_mixed.bed — BED file mixing "chr1" and "1" naming conventions
# ---------------------------------------------------------------------------
with open(path("chr_mixed.bed"), "w") as f:
    for i in range(20):
        # Half use "chr" prefix, half don't
        if i % 2 == 0:
            chrom = f"chr{random.randint(1, 22)}"
        else:
            chrom = str(random.randint(1, 22))
        start = random.randint(1000000, 50000000)
        end = start + random.randint(200, 2000)
        f.write(f"{chrom}\t{start}\t{end}\tpeak_{i+1}\t{random.randint(0, 1000)}\t{random.choice(['+', '-'])}\n")

# ---------------------------------------------------------------------------
# 12. negative_coords.bed — BED file with negative start coordinates (malformed)
# ---------------------------------------------------------------------------
with open(path("negative_coords.bed"), "w") as f:
    f.write("chr1\t1000\t2000\tgood_peak_1\t500\t+\n")
    f.write("chr1\t5000\t6000\tgood_peak_2\t300\t-\n")
    f.write("chr1\t-500\t1000\tbad_peak_1\t100\t+\n")
    f.write("chr2\t-1\t500\tbad_peak_2\t200\t-\n")
    f.write("chr3\t5000\t3000\tbad_peak_3\t400\t+\n")
    f.write("chr2\t10000\t20000\tgood_peak_3\t700\t+\n")
    f.write("chr5\t0\t100\tedge_case\t50\t+\n")

# ---------------------------------------------------------------------------
# 13. bed_with_comments.bed — BED file with # comment lines scattered throughout
# ---------------------------------------------------------------------------
with open(path("bed_with_comments.bed"), "w") as f:
    f.write("# This is a BED file with comments\n")
    f.write("# Generated for testing purposes\n")
    for i in range(15):
        if i == 5:
            f.write("# --- section break: high-confidence peaks ---\n")
        if i == 10:
            f.write("# --- section break: low-confidence peaks ---\n")
            f.write("# threshold: score >= 200\n")
        chrom = random.choice(CHROMS[:5])
        start = random.randint(1000000, 50000000)
        end = start + random.randint(200, 3000)
        score = random.randint(100, 1000) if i < 10 else random.randint(0, 300)
        f.write(f"{chrom}\t{start}\t{end}\tpeak_{i+1}\t{score}\t+\n")
    f.write("# EOF\n")

# ---------------------------------------------------------------------------
# 14. single_peak.bed — BED file with exactly 1 peak
# ---------------------------------------------------------------------------
with open(path("single_peak.bed"), "w") as f:
    f.write("chr7\t55086714\t55275031\tEGFR_locus\t999\t+\n")

# ---------------------------------------------------------------------------
# 15. narrowpeak_real.narrowPeak — realistic narrowPeak with 10 columns, ~100 peaks
# ---------------------------------------------------------------------------
with open(path("narrowpeak_real.narrowPeak"), "w") as f:
    for i in range(100):
        chrom = random.choice(CHROMS)
        start = random.randint(1000000, 200000000)
        length = random.randint(100, 2000)
        end = start + length
        name = f"FOXA1_peak_{i+1}"
        score = min(1000, random.randint(50, 1200))
        strand = "."
        signal_value = round(random.uniform(1, 50), 5)
        pvalue = round(random.uniform(2, 30), 5)      # -log10(pvalue)
        qvalue = round(random.uniform(1, 25), 5)       # -log10(qvalue)
        peak_offset = random.randint(0, length)         # relative summit position
        f.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\t{signal_value}\t{pvalue}\t{qvalue}\t{peak_offset}\n")

# ---------------------------------------------------------------------------
# 16. all_missing.csv — CSV where some columns are entirely NA/NaN/null
# ---------------------------------------------------------------------------
with open(path("all_missing.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gene", "log2FC", "empty_col1", "padj", "empty_col2", "cluster"])
    for i in range(20):
        gene = f"GENE{i+1}"
        fc = round(random.gauss(0, 2), 4)
        padj = round(random.uniform(0, 0.1), 6) if random.random() > 0.3 else "NA"
        cluster = random.choice(["A", "B", "C"])
        empty1 = random.choice(["NA", "NaN", "", "null", "None", "."])
        empty2 = ""
        writer.writerow([gene, fc, empty1, padj, empty2, cluster])

# ---------------------------------------------------------------------------
# 17. whitespace.tsv — TSV with trailing whitespace, blank lines, inconsistent tabs
# ---------------------------------------------------------------------------
with open(path("whitespace.tsv"), "w") as f:
    f.write("chrom\tstart\tend\tname\tscore  \n")  # trailing spaces in header
    f.write("\n")  # blank line
    f.write("chr1\t1000\t2000\tpeak_1\t500\n")
    f.write("chr1\t3000\t4000\tpeak_2\t300  \n")  # trailing spaces
    f.write("\t\t\t\t\n")  # line of just tabs
    f.write("chr2\t5000\t6000\t\t200\n")  # empty name field
    f.write("\n")
    f.write("chr2\t7000\t8000\tpeak_4\t100\t\n")  # trailing tab
    f.write("chr3\t9000\t10000\tpeak_5 \t 400\n")  # spaces around values
    f.write("  chr4\t11000\t12000\tpeak_6\t600\n")  # leading spaces
    f.write("\n\n")  # multiple blank lines at end

# ---------------------------------------------------------------------------
# 18. unicode_cols.csv — CSV with unicode in column names
# ---------------------------------------------------------------------------
with open(path("unicode_cols.csv"), "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["position", "Hnf4\u03b1_signal", "FoxA1\u2013Hnf4\u03b1_coop", "\u0394log2FC", "p_value\u2020", "na\u00efve_score"])
    for i in range(15):
        pos = random.randint(-85, 96)
        hnf4a = round(random.uniform(0, 5), 3)
        coop = round(random.uniform(-2, 2), 3)
        delta = round(random.gauss(0, 1), 4)
        pval = round(random.uniform(0, 0.05), 6)
        naive = round(random.uniform(0, 100), 2)
        writer.writerow([pos, hnf4a, coop, delta, pval, naive])

# ---------------------------------------------------------------------------
# 19. one_col.csv — CSV with a single column (no delimiter at all)
# ---------------------------------------------------------------------------
with open(path("one_col.csv"), "w") as f:
    f.write("gene_id\n")
    genes = ["TP53", "BRCA1", "FOXA1", "HNF4A", "MYC", "EGFR", "KRAS", "PTEN",
             "RB1", "APC", "CDH1", "VHL", "NF1", "SMAD4", "ATM"]
    for g in genes:
        f.write(f"{g}\n")

# ---------------------------------------------------------------------------
# 20. tabs_in_csv.csv — a file with .csv extension but actually tab-separated
# ---------------------------------------------------------------------------
with open(path("tabs_in_csv.csv"), "w") as f:
    f.write("chrom\tstart\tend\tname\tscore\n")
    for i in range(10):
        chrom = random.choice(CHROMS[:5])
        start = random.randint(1000000, 50000000)
        end = start + random.randint(200, 2000)
        f.write(f"{chrom}\t{start}\t{end}\tpeak_{i+1}\t{random.randint(100, 1000)}\n")

# ---------------------------------------------------------------------------
# 21. very_long_lines.bed — BED file where name field (col4) is 500+ characters
# ---------------------------------------------------------------------------
with open(path("very_long_lines.bed"), "w") as f:
    for i in range(10):
        chrom = random.choice(CHROMS[:5])
        start = random.randint(1000000, 50000000)
        end = start + random.randint(200, 5000)
        long_name = f"peak_{i+1}_" + "_".join(
            random.choice(["FOXA1", "HNF4A", "enhancer", "promoter", "super_enhancer",
                           "CTCF_boundary", "H3K27ac", "H3K4me3", "open_chromatin",
                           "DNase_hypersensitive"]) for _ in range(60)
        )
        while len(long_name) < 520:
            long_name += "_extra_annotation_padding"
        score = random.randint(100, 1000)
        f.write(f"{chrom}\t{start}\t{end}\t{long_name}\t{score}\t+\n")

# ---------------------------------------------------------------------------
# 22. duplicate_colnames.csv — CSV where two columns have the same name
# ---------------------------------------------------------------------------
with open(path("duplicate_colnames.csv"), "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gene", "score", "score", "pvalue", "gene", "cluster"])
    for i in range(12):
        gene = f"GENE{i+1}"
        s1 = round(random.uniform(0, 100), 2)
        s2 = round(random.uniform(0, 1), 4)
        pval = round(random.uniform(0, 0.05), 6)
        gene2 = f"ALT_{gene}"
        cluster = random.choice(["C1", "C2", "C3"])
        writer.writerow([gene, s1, s2, pval, gene2, cluster])

# ---------------------------------------------------------------------------
# 23. gzipped.bed.gz — a gzipped BED file with ~50 peaks
# ---------------------------------------------------------------------------
lines = []
for i in range(50):
    chrom = random.choice(CHROMS)
    start = random.randint(1000000, 200000000)
    end = start + random.randint(200, 5000)
    name = f"gz_peak_{i+1}"
    score = random.randint(50, 1000)
    strand = random.choice(["+", "-", "."])
    lines.append(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")

with gzip.open(path("gzipped.bed.gz"), "wt") as f:
    f.writelines(lines)


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
print("All fixtures generated successfully in:")
print(f"  {OUTDIR}\n")

all_files = sorted(os.listdir(OUTDIR))
all_files = [fn for fn in all_files if fn != "generate_fixtures.py" and not fn.startswith("__")]
print(f"{'#':<4} {'Filename':<40} {'Size':>10}")
print("-" * 56)
for idx, fn in enumerate(all_files, 1):
    fp = os.path.join(OUTDIR, fn)
    size = os.path.getsize(fp)
    if size < 1024:
        size_str = f"{size} B"
    else:
        size_str = f"{size / 1024:.1f} KB"
    print(f"{idx:<4} {fn:<40} {size_str:>10}")
print(f"\nTotal: {len(all_files)} fixture files")
