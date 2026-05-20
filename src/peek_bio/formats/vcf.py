"""VCF format handler."""

import os
import re
from collections import Counter

from peek_bio.detect import FormatType
from peek_bio.display import Style, explain, header_line, qc_warn, section, separator
from peek_bio.formats import register
from peek_bio.utils import fmt_int, fmt_float, open_maybe_gzip, sparkbar, sparkline


# Well-known INFO fields to prioritize, in display order.
# Tuple: (field_name, human_label)
_PRIORITY_FIELDS = [
    ("AF", "AF"),
    ("DP", "DP"),
    ("AC", "AC"),
    ("AN", "AN"),
    ("MQ", "MQ"),
    ("QD", "QD"),
    # ClinVar
    ("CLNSIG", "CLNSIG"),
    ("CLNDN", "CLNDN"),
    ("MC", "Consequence"),
    ("ORIGIN", "Origin"),
    # Functional
    ("CSQ", "VEP"),
    ("ANN", "SnpEff"),
]
_PRIORITY_NAMES = [f[0] for f in _PRIORITY_FIELDS]


def _parse_info_header(line):
    """Parse ##INFO=<ID=AF,Number=A,Type=Float,Description="...">

    Returns (id, number, type, description) or None.
    """
    m = re.match(
        r'##INFO=<ID=([^,]+),Number=([^,]+),Type=([^,]+),Description="([^"]*)"',
        line,
    )
    if m:
        return m.group(1), m.group(2), m.group(3), m.group(4)
    return None


def _parse_info_field(info_str):
    """Parse an INFO column string into a dict of key→value.

    Flags (no =) get value True. Multi-value fields stay as strings.
    """
    if info_str == ".":
        return {}
    result = {}
    for part in info_str.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            result[k] = v
        else:
            result[part] = True
    return result


def _classify_variant(ref, alt):
    """Classify a variant from REF and ALT alleles."""
    if "," in alt:
        return "Multi-allelic"
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) < len(alt):
        return "Insertion"
    if len(ref) > len(alt):
        return "Deletion"
    return "Complex"


def _natural_chr_sort(name):
    """Sort chromosomes naturally: 1,2,...22,X,Y,MT."""
    s = name.replace("chr", "")
    if s.isdigit():
        return (0, int(s), "")
    order = {"X": 1, "Y": 2, "M": 3, "MT": 3}
    return (1, order.get(s, 99), s)


def _collect_stats(path, is_compressed):
    """Single-pass VCF parsing — returns stats dict."""
    n_variants = 0
    samples = []
    chr_counts = Counter()
    variant_types = Counter()
    filter_counts = Counter()
    qual_values = []
    transitions = 0
    transversions = 0
    n_af_sum_invalid = 0  # multiallelic sites where AF values sum > 1
    n_af_sum_checked = 0
    n_invalid_gt = 0  # genotypes with allele index outside ALT range
    n_gt_checked = 0
    # Per-sample genotype tracking (first 10k variants only)
    sample_gt_stats = None  # initialized after header is parsed

    # INFO field tracking
    info_defs = {}  # field_name → {"number": str, "type": str, "desc": str}
    info_numeric = {}  # field_name → list of float values (first 10k variants)
    info_string = {}  # field_name → Counter of values (first 10k variants)
    info_flag = {}  # field_name → count (first 10k variants)

    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.rstrip("\n\r")

            # Meta-information lines
            if line.startswith("##"):
                if line.startswith("##INFO="):
                    parsed = _parse_info_header(line)
                    if parsed:
                        fid, number, ftype, desc = parsed
                        info_defs[fid] = {
                            "number": number,
                            "type": ftype,
                            "desc": desc,
                        }
                        # Initialize collectors based on type
                        if ftype in ("Integer", "Float"):
                            info_numeric[fid] = []
                        elif ftype == "Flag":
                            info_flag[fid] = 0
                        else:
                            info_string[fid] = Counter()
                continue

            # Header line
            if line.startswith("#CHROM"):
                cols = line.split("\t")
                if len(cols) > 9:
                    samples = cols[9:]
                    sample_gt_stats = {
                        s: {"called": 0, "het": 0, "hom_alt": 0, "missing": 0}
                        for s in samples
                    }
                continue

            # Data line
            fields = line.split("\t")
            if len(fields) < 8:
                continue

            n_variants += 1
            chrom = fields[0]
            ref = fields[3]
            alt = fields[4]
            qual = fields[5]
            filt = fields[6]
            info_str = fields[7]

            chr_counts[chrom] += 1
            vtype = _classify_variant(ref, alt)
            variant_types[vtype] += 1
            filter_counts[filt] += 1

            # Ts/Tv classification for SNPs
            if vtype == "SNP":
                pair = ref.upper() + alt.upper()
                if pair in ("AG", "GA", "CT", "TC"):
                    transitions += 1
                else:
                    transversions += 1

            if qual != ".":
                try:
                    qual_values.append(float(qual))
                except ValueError:
                    pass

            # Parse INFO fields (first 10k variants)
            if n_variants <= 10000 and info_str != ".":
                info = _parse_info_field(info_str)
                for k, v in info.items():
                    if k in info_flag:
                        info_flag[k] += 1
                    elif k in info_numeric:
                        # Take first value for multi-value fields (e.g., AF=0.1,0.2)
                        try:
                            val_str = v.split(",")[0] if isinstance(v, str) else str(v)
                            info_numeric[k].append(float(val_str))
                        except (ValueError, TypeError):
                            pass
                    elif k in info_string:
                        # For string fields, count values (take first for multi)
                        val = v.split(",")[0] if isinstance(v, str) else str(v)
                        # Truncate very long values (e.g., VEP CSQ)
                        if len(val) > 60:
                            val = val[:57] + "..."
                        info_string[k][val] += 1
                    # Fields not in header but present in data — track as string
                    elif isinstance(v, str) and k not in info_defs:
                        info_string[k] = Counter()
                        val = v.split(",")[0]
                        if len(val) > 60:
                            val = val[:57] + "..."
                        info_string[k][val] += 1
                        info_defs[k] = {"number": ".", "type": "String", "desc": ""}

            # AF sum check at multiallelic sites (first 10k variants)
            if n_variants <= 10000 and "," in alt and info_str != ".":
                af_str = None
                for part in info_str.split(";"):
                    if part.startswith("AF="):
                        af_str = part[3:]
                        break
                if af_str is not None:
                    try:
                        afs = [float(x) for x in af_str.split(",")]
                        if all(0 <= a <= 1 for a in afs):
                            n_af_sum_checked += 1
                            if sum(afs) > 1.05:
                                n_af_sum_invalid += 1
                    except ValueError:
                        pass

            # GT plausibility: every allele index in GT must reference an
            # existing ALT (or be 0 for ref, or "." for missing).
            n_alts = alt.count(",") + 1 if alt != "." else 0

            # Parse genotypes (first 10k variants, multi-sample only)
            if sample_gt_stats and n_variants <= 10000 and len(fields) > 9:
                fmt_fields = fields[8].split(":")
                gt_idx = fmt_fields.index("GT") if "GT" in fmt_fields else -1
                if gt_idx >= 0:
                    for si, sname in enumerate(samples):
                        if 9 + si < len(fields):
                            gt_raw = fields[9 + si].split(":")[gt_idx] if gt_idx < len(fields[9 + si].split(":")) else "."
                            gt = gt_raw.replace("|", "/")
                            if gt in ("./.", ".", "."):
                                sample_gt_stats[sname]["missing"] += 1
                            else:
                                sample_gt_stats[sname]["called"] += 1
                                alleles = gt.split("/")
                                # Validate allele indices vs declared ALTs
                                for a in alleles:
                                    if a == "." or a == "":
                                        continue
                                    n_gt_checked += 1
                                    try:
                                        if int(a) > n_alts:
                                            n_invalid_gt += 1
                                    except ValueError:
                                        n_invalid_gt += 1
                                if len(alleles) == 2:
                                    if alleles[0] != alleles[1]:
                                        sample_gt_stats[sname]["het"] += 1
                                    elif alleles[0] != "0":
                                        sample_gt_stats[sname]["hom_alt"] += 1

    return {
        "n_variants": n_variants,
        "samples": samples,
        "chr_counts": chr_counts,
        "variant_types": variant_types,
        "filter_counts": filter_counts,
        "qual_values": qual_values,
        "transitions": transitions,
        "transversions": transversions,
        "sample_gt_stats": sample_gt_stats,
        "info_defs": info_defs,
        "info_numeric": info_numeric,
        "info_string": info_string,
        "info_flag": info_flag,
        "n_af_sum_invalid": n_af_sum_invalid,
        "n_af_sum_checked": n_af_sum_checked,
        "n_invalid_gt": n_invalid_gt,
        "n_gt_checked": n_gt_checked,
    }


def _fmt_info_numeric(vals, info_type):
    """Format a list of numeric INFO values with appropriate precision.

    Uses integer formatting for Integer-type fields, float for Float-type.
    """
    vs = sorted(vals)
    vmin, vmax = vs[0], vs[-1]
    vmean = sum(vals) / len(vals)
    vmedian = vs[len(vs) // 2]
    spark = sparkline(vals)
    spark_str = f"  {Style.CYAN}{spark}{Style.RESET}" if spark else ""

    if vmin == vmax:
        if info_type == "Integer":
            return f"{fmt_int(int(vmin))} (all equal)"
        return f"{fmt_float(vmin)} (all equal)"

    if info_type == "Integer":
        return (
            f"min {fmt_int(int(vmin))}  median {fmt_int(int(vmedian))}  "
            f"mean {fmt_int(int(vmean))}  max {fmt_int(int(vmax))}{spark_str}"
        )
    return (
        f"min {fmt_float(vmin)}  median {fmt_float(vmedian)}  "
        f"mean {fmt_float(vmean)}  max {fmt_float(vmax)}{spark_str}"
    )


def peek_vcf(path, is_compressed, opts):
    """Preview a VCF file."""
    stats = _collect_stats(path, is_compressed)

    n_variants = stats["n_variants"]
    samples = stats["samples"]
    chr_counts = stats["chr_counts"]
    variant_types = stats["variant_types"]
    filter_counts = stats["filter_counts"]
    qual_values = stats["qual_values"]

    # Display
    n_samples = len(samples)
    sample_note = f", {fmt_int(n_samples)} sample{'s' if n_samples != 1 else ''}" if n_samples else ""
    filename = os.path.basename(path)

    header_line(filename, f"{fmt_int(n_variants)} variant{'s' if n_variants != 1 else ''}", f"VCF{sample_note}", size=opts.get("file_size"))
    separator()

    ex = opts.get("explain", False)

    # Variant types
    type_order = ["SNP", "Insertion", "Deletion", "Multi-allelic", "Complex"]
    type_parts = []
    for t in type_order:
        count = variant_types.get(t, 0)
        if count > 0:
            base = t.lower()
            if count != 1:
                label = base + "es" if base.endswith("x") else base + "s"
            else:
                label = base
            type_parts.append(f"{fmt_int(count)} {label}")
    if type_parts:
        section("Variants", ", ".join(type_parts))
        if ex:
            explain([
                "SNP = single nucleotide change (e.g. A>G). Insertion/deletion = bases added/removed.",
                "Multi-allelic = position with multiple alternate alleles.",
            ])

    # Ts/Tv ratio (key QC metric — belongs in default)
    ts = stats["transitions"]
    tv = stats["transversions"]
    if ts or tv:
        ratio = f"{ts / tv:.2f}" if tv > 0 else "inf"
        section("Ts/Tv", ratio)
        if ex:
            explain([
                "Transition/transversion ratio. Transitions (A<>G, C<>T) are chemically",
                "favored over transversions (all other changes). Whole-genome ~2.0, exome ~2.8.",
                "A low ratio can indicate sequencing artifacts or contamination.",
            ])

    # FILTER stats
    pass_count = filter_counts.pop("PASS", 0)
    pass_count += filter_counts.pop(".", 0)
    filtered_count = sum(filter_counts.values())
    if pass_count or filtered_count:
        filt_str = f"{fmt_int(pass_count)} PASS"
        if filtered_count:
            filter_names = sorted(filter_counts.keys())
            if len(filter_names) <= 3:
                names_str = ", ".join(filter_names)
            else:
                names_str = ", ".join(filter_names[:3]) + ", ..."
            filt_str += f", {fmt_int(filtered_count)} filtered ({names_str})"
        section("FILTER", filt_str)
        if ex:
            explain("PASS = variant passed all quality filters. Filtered variants failed one or more checks.")

    # QUAL stats
    if qual_values:
        qual_sorted = sorted(qual_values)
        q_min = min(qual_values)
        q_max = max(qual_values)
        q_mean = sum(qual_values) / len(qual_values)
        mid = len(qual_sorted) // 2
        q_median = qual_sorted[mid] if len(qual_sorted) % 2 else (qual_sorted[mid - 1] + qual_sorted[mid]) / 2
        spark = sparkline(qual_values)
        qual_str = f"min {fmt_float(q_min)}  median {fmt_float(q_median)}  mean {fmt_float(q_mean)}  max {fmt_float(q_max)}"
        if spark:
            qual_str += f"  {Style.CYAN}{spark}{Style.RESET}"
        section("QUAL", qual_str)
        if ex:
            explain("Phred-scaled confidence that the variant exists. Higher = more confident. Q30 = 1 in 1,000 error rate.")

    # ── INFO field summaries ────────────────────────────────────────────
    info_defs = stats["info_defs"]
    info_numeric = stats["info_numeric"]
    info_string = stats["info_string"]
    info_flag = stats["info_flag"]

    if info_defs:
        n_info = len(info_defs)
        # Build display list: prioritized fields first, then auto-detected
        display_fields = []  # list of (name, summary_string)
        seen = set()
        max_display = 6

        # Pass 1: priority fields that have data
        for fname, flabel in _PRIORITY_FIELDS:
            if len(display_fields) >= max_display:
                break
            if fname in info_numeric and info_numeric[fname]:
                vals = info_numeric[fname]
                itype = info_defs.get(fname, {}).get("type", "Float")
                display_fields.append((flabel, _fmt_info_numeric(vals, itype)))
                seen.add(fname)
            elif fname in info_string and info_string[fname]:
                counts = info_string[fname]
                top = counts.most_common(5)
                parts = [f"{v} ({fmt_int(c)})" for v, c in top]
                n_unique = len(counts)
                summary = ", ".join(parts)
                if n_unique > 5:
                    summary += f", ... ({fmt_int(n_unique)} unique)"
                display_fields.append((flabel, summary))
                seen.add(fname)
            elif fname in info_flag and info_flag[fname] > 0:
                count = info_flag[fname]
                n_sampled = min(n_variants, 10000)
                pct = count / n_sampled * 100 if n_sampled > 0 else 0
                display_fields.append((flabel, f"{fmt_int(count)} ({pct:.1f}%)"))
                seen.add(fname)

        # Pass 2: auto-detect interesting non-priority fields
        # Score each field by "interestingness"
        auto_candidates = []
        for fname in info_numeric:
            if fname in seen or not info_numeric[fname]:
                continue
            vals = info_numeric[fname]
            if len(vals) < 10:
                continue
            vs = sorted(vals)
            # Skip if all same value (boring)
            if vs[0] == vs[-1]:
                continue
            auto_candidates.append(("numeric", fname, len(vals)))

        for fname in info_string:
            if fname in seen or not info_string[fname]:
                continue
            counts = info_string[fname]
            n_unique = len(counts)
            total = sum(counts.values())
            if total < 10:
                continue
            # Skip if single value or too many unique (likely IDs)
            if n_unique == 1:
                continue
            if n_unique > 100:
                continue
            auto_candidates.append(("string", fname, total))

        for fname in info_flag:
            if fname in seen or info_flag[fname] == 0:
                continue
            auto_candidates.append(("flag", fname, info_flag[fname]))

        # Sort auto candidates by data count (most populated first)
        auto_candidates.sort(key=lambda x: -x[2])

        for kind, fname, _ in auto_candidates:
            if len(display_fields) >= max_display:
                break
            if kind == "numeric":
                vals = info_numeric[fname]
                itype = info_defs.get(fname, {}).get("type", "Float")
                display_fields.append((fname, _fmt_info_numeric(vals, itype)))
            elif kind == "string":
                counts = info_string[fname]
                top = counts.most_common(5)
                parts = [f"{v} ({fmt_int(c)})" for v, c in top]
                n_unique = len(counts)
                summary = ", ".join(parts)
                if n_unique > 5:
                    summary += f", ... ({fmt_int(n_unique)} unique)"
                display_fields.append((fname, summary))
            elif kind == "flag":
                count = info_flag[fname]
                n_sampled = min(n_variants, 10000)
                pct = count / n_sampled * 100 if n_sampled > 0 else 0
                display_fields.append((fname, f"{fmt_int(count)} ({pct:.1f}%)"))

        # Display
        if display_fields:
            n_hidden = n_info - len(display_fields)
            info_header = f"{n_info} fields"
            if n_hidden > 0:
                info_header += f" (showing {len(display_fields)})"
            section("INFO", info_header)

            # Align field names
            max_name = max(len(f[0]) for f in display_fields)
            for fname, summary in display_fields:
                print(
                    f"   {Style.GREEN}{fname:<{max_name}}{Style.RESET}"
                    f"  {summary}"
                )
        elif n_info > 0:
            section("INFO", f"{n_info} fields defined")

    # Chromosome distribution
    n_chroms = len(chr_counts)
    if n_chroms:
        sorted_chroms = sorted(chr_counts.keys(), key=_natural_chr_sort)
        top3 = sorted(chr_counts.items(), key=lambda x: -x[1])[:3]
        top3_str = ", ".join(f"{c} ({fmt_int(n)})" for c, n in top3)
        section("Chroms", f"{n_chroms} total — top: {top3_str}")

        if n_chroms <= 50:
            counts = [chr_counts[c] for c in sorted_chroms]
            labels = [c.replace("chr", "") or c for c in sorted_chroms]
            # Truncate long contig names (e.g. NT_113889.1 → NT_11…)
            labels = [l[:5] + "…" if len(l) > 6 else l for l in labels]
            bar = sparkbar(counts)

            if bar:
                bar_chars = list(bar)
                spaced_bar = ""
                spaced_labels = ""
                for i, (ch, label) in enumerate(zip(bar_chars, labels)):
                    w = max(len(label), 1)
                    if i < len(labels) - 1:
                        spaced_bar += ch + " " * w
                        spaced_labels += f"{label:<{w + 1}}"
                    else:
                        spaced_bar += ch
                        spaced_labels += label
                print(f"          {Style.CYAN}{spaced_bar}{Style.RESET}")
                print(f"          {Style.DIM}{spaced_labels}{Style.RESET}")

    # Per-sample genotype stats (multi-sample VCFs)
    sample_gt_stats = stats.get("sample_gt_stats")
    if sample_gt_stats and n_samples > 0:
        # Compute per-sample metrics
        gt_rates = []
        het_hom_ratios = []
        for sname in samples:
            sg = sample_gt_stats[sname]
            total = sg["called"] + sg["missing"]
            if total > 0:
                rate = sg["called"] / total * 100
                gt_rates.append(rate)
            if sg["hom_alt"] > 0:
                het_hom_ratios.append(sg["het"] / sg["hom_alt"])

        if n_samples <= 3:
            for sname in samples:
                sg = sample_gt_stats[sname]
                total = sg["called"] + sg["missing"]
                rate = sg["called"] / total * 100 if total > 0 else 0
                hh = f"{sg['het'] / sg['hom_alt']:.1f}" if sg["hom_alt"] > 0 else "n/a"
                section(sname, f"{rate:.1f}% genotyped, {fmt_int(sg['het'])} het, {fmt_int(sg['hom_alt'])} hom-alt (het/hom {hh})")
            if ex:
                explain([
                    "Genotyped = % of sites where this sample has a called genotype (not missing).",
                    "Het = heterozygous (one copy of each allele). Hom-alt = homozygous alternate (two copies).",
                    "Het/hom ratio: typically ~1.5-2.0 for human WGS.",
                ])
        else:
            if gt_rates:
                mean_rate = sum(gt_rates) / len(gt_rates)
                section("Genotype rate", f"mean {mean_rate:.1f}% across {n_samples} samples")
                if ex:
                    explain("Fraction of variant sites with a called genotype. Low rates suggest poor coverage or data quality.")
            if het_hom_ratios:
                mean_hh = sum(het_hom_ratios) / len(het_hom_ratios)
                section("Het/Hom ratio", f"mean {mean_hh:.2f} across {len(het_hom_ratios)} samples")
                if ex:
                    explain("Heterozygous to homozygous-alt ratio. Typically ~1.5-2.0 for human WGS.")

    # ── QC warnings ──────────────────────────────────────────────────
    warns = []

    # Ts/Tv ratio checks
    ts = stats["transitions"]
    tv = stats["transversions"]
    if tv > 0 and ts > 0:
        tstv = ts / tv
        if tstv < 1.0:
            warns.append(f"Ts/Tv ratio {tstv:.2f} is very low — possible artifact or enrichment bias")
        elif tstv < 1.5 and n_variants > 100:
            warns.append(f"Ts/Tv ratio {tstv:.2f} is below expected (~2.0 WGS, ~2.8 WES)")

    # High filter-fail rate
    total_calls = pass_count + filtered_count
    if total_calls > 0 and filtered_count > 0:
        fail_pct = filtered_count / total_calls * 100
        if fail_pct > 50:
            warns.append(f"{fail_pct:.0f}% of variants fail FILTER — heavy filtering applied")

    # Low genotype rate
    if sample_gt_stats and gt_rates:
        mean_gt_rate = sum(gt_rates) / len(gt_rates)
        if mean_gt_rate < 90:
            warns.append(f"Low genotype rate ({mean_gt_rate:.0f}%). Many missing genotypes.")

    # Multiallelic fraction
    multi = variant_types.get("Multi-allelic", 0)
    if n_variants > 100 and multi > 0:
        multi_pct = multi / n_variants * 100
        if multi_pct > 20:
            warns.append(f"{multi_pct:.0f}% multiallelic sites — consider splitting before analysis")

    # AF sum check at multiallelic sites — sum should be ≤1
    n_af_invalid = stats.get("n_af_sum_invalid", 0)
    n_af_checked = stats.get("n_af_sum_checked", 0)
    if n_af_invalid > 0 and n_af_checked > 5:
        warns.append(
            f"AF values sum > 1 at {n_af_invalid} multiallelic site"
            f"{'s' if n_af_invalid != 1 else ''} (of {n_af_checked} checked) — "
            f"possible inconsistent allele frequencies"
        )

    # Invalid genotype indices (allele index out of ALT range)
    n_inv_gt = stats.get("n_invalid_gt", 0)
    n_gt_total = stats.get("n_gt_checked", 0)
    if n_inv_gt > 0 and n_gt_total > 100:
        pct = n_inv_gt / n_gt_total * 100
        warns.append(
            f"{n_inv_gt} genotype{'s' if n_inv_gt != 1 else ''} reference an "
            f"allele index outside the declared ALT range ({pct:.2f}%) — "
            f"possible truncation or version mismatch"
        )

    if warns:
        print()
        for w in warns:
            qc_warn(w)


register(FormatType.VCF, peek_vcf)
