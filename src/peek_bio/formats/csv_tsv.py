"""CSV and TSV file preview."""

import csv
import os

from peek_bio.detect import FormatType, format_label
from peek_bio.display import (
    Style,
    columns_section,
    header_line,
    qc_warn,
    separator,
    table,
)
from peek_bio.analysis import (
    classify_distribution,
    compute_snr_stats,
    find_duplicate_columns,
    find_extreme_outliers,
    find_permutation_columns,
    find_range_violations,
    find_related_columns,
    find_snr_pairs,
    to_numeric,
)
from peek_bio.archetypes import detect_archetype
from peek_bio.formats import register
from peek_bio.utils import (
    count_lines,
    fmt_int,
    fmt_float,
    open_maybe_gzip,
    smart_type,
    summarize_column,
)


def _detect_delimiter(path, is_compressed):
    """Detect delimiter from first few lines."""
    with open_maybe_gzip(path, is_compressed) as f:
        sample = ""
        for i, line in enumerate(f):
            sample += line
            if i >= 10:
                break

    # Try csv.Sniffer
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,;|")
        return dialect.delimiter
    except csv.Error:
        pass

    # Fallback: count delimiters
    tab_count = sample.count("\t")
    comma_count = sample.count(",")
    if tab_count > comma_count:
        return "\t"
    return ","


def _delimiter_name(delim):
    names = {"\t": "tab-separated", ",": "comma-separated", ";": "semicolon-separated", "|": "pipe-separated"}
    return names.get(delim, f"'{delim}'-separated")


def _looks_numeric(cell):
    """Check if a cell looks numeric, tolerating commas and trailing %."""
    s = cell.strip().replace(",", "")
    if s.endswith("%"):
        s = s[:-1]
    try:
        float(s)
        return True
    except ValueError:
        return False


def _has_header(first_line_cells, second_line_cells):
    """Heuristic: if first line looks like strings and second looks more numeric, it's a header."""
    if not second_line_cells:
        return True

    first_numeric = sum(1 for c in first_line_cells if _looks_numeric(c))
    second_numeric = sum(1 for c in second_line_cells if _looks_numeric(c))

    # If first row is less numeric than second row, probably a header
    return first_numeric < second_numeric


def peek_csv(path, is_compressed, opts):
    """Preview a CSV/TSV file."""
    n_head = opts.get("head", 5)
    delim = _detect_delimiter(path, is_compressed)
    fmt = FormatType.TSV if delim == "\t" else FormatType.CSV

    # Read rows (cap at 10k for speed).
    # Leading '#'-prefixed lines are buffered separately. The last one is
    # accepted as the header only if its field count matches the data field
    # count; otherwise it is dropped as a comment. This prevents arbitrary
    # commented prose with delimiter characters in it (fitting-tool
    # preambles, timestamps, citations) from being misidentified as the
    # header row.
    rows = []
    leading_comments = []  # cells from leading '#'-lines containing delim
    skip_initial = 0
    first_data_seen = False

    def _split(s):
        if delim == "\t":
            return s.split("\t")
        try:
            return next(csv.reader([s], delimiter=delim))
        except (StopIteration, csv.Error):
            return [s]

    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.strip()
            # BOM on the very first read
            if not rows and not leading_comments and line.startswith("\ufeff"):
                line = line[1:]
            if not line:
                skip_initial += 1
                continue
            if line.startswith("#") and not first_data_seen:
                # Always drop '##' metadata (VCF/GFF/etc.)
                if line.startswith("##"):
                    skip_initial += 1
                    continue
                # Single '#': buffer the (stripped) cells as a header
                # candidate. Only consider lines that look tabular.
                stripped = line[1:]
                if delim in stripped:
                    leading_comments.append(_split(stripped))
                skip_initial += 1
                continue
            first_data_seen = True
            rows.append(list(_split(line)))
            if len(rows) > 10000:
                break

    if not rows:
        header_line(os.path.basename(path), "empty file")
        return

    # Decide whether any buffered '#'-line is the real header. Use the modal
    # field count of the first 50 data rows as ground truth.
    from collections import Counter as _Counter
    sample_fc = _Counter(len(r) for r in rows[:50])
    data_n_fields = sample_fc.most_common(1)[0][0] if sample_fc else len(rows[0])
    header_from_comment = None
    for cmt in reversed(leading_comments):
        if len(cmt) == data_n_fields:
            header_from_comment = cmt
            break

    # Detect header
    if header_from_comment is not None:
        headers = header_from_comment
        data_rows = rows
        has_hdr = True
    else:
        has_hdr = _has_header(rows[0], rows[1] if len(rows) > 1 else [])
        if has_hdr:
            headers = rows[0]
            data_rows = rows[1:]
        else:
            headers = [f"col{i+1}" for i in range(len(rows[0]))]
            data_rows = rows

    n_cols = len(headers)

    # Get total line count
    if len(rows) <= 10000:
        n_rows = len(data_rows)
        exact_count = True
    else:
        n_rows = count_lines(path, is_compressed) - skip_initial - (1 if has_hdr else 0)
        exact_count = False

    # Build numeric view of all columns for distribution classification,
    # archetype detection, and downstream cleanup analyses.
    numeric_data = {}
    for i, name in enumerate(headers):
        vals = [row[i] if i < len(row) else "" for row in data_rows]
        numeric_data[name] = to_numeric(vals)

    # Archetype detection (DESeq2, GWAS, etc.) — adds a label to the header
    # and unlocks archetype-specific analysis/warnings below.
    archetype = detect_archetype(headers, numeric_data)

    # Header (includes archetype label if detected)
    count_str = fmt_int(n_rows) if exact_count else f">{fmt_int(n_rows)}"
    detail = f"{format_label(fmt)}, {_delimiter_name(delim)}"
    if archetype:
        detail += f", {archetype['analysis']['display_label']}"
    header_line(
        os.path.basename(path),
        f"{count_str} x {n_cols}",
        detail,
        size=opts.get("file_size"),
    )
    separator()

    # Column summaries (cap at 15 to avoid flooding terminal)
    max_show = 15
    col_infos = []
    for i, name in enumerate(headers[:max_show]):
        col_values = [row[i] for row in data_rows[:1000] if i < len(row)]
        dtype = smart_type(col_values)
        summary = summarize_column(col_values, dtype)

        # Append distribution shape label for numeric columns
        if dtype in ("int", "float"):
            shape = classify_distribution(numeric_data[name])
            if shape:
                summary = f"{summary}  {Style.DIM}[{shape}]{Style.RESET}"

        col_infos.append((name, dtype, summary))
    columns_section(col_infos)
    if n_cols > max_show:
        print(f"   {Style.DIM}... and {n_cols - max_show} more columns{Style.RESET}")

    # Missing data summary
    _NA_VALUES = {"", "NA", "N/A", "na", "n/a", "NaN", "nan", ".", "None", "none", "NULL", "null", "-"}
    na_cols = []
    for i, name in enumerate(headers):
        na_count = sum(1 for row in data_rows if i < len(row) and row[i].strip() in _NA_VALUES)
        if na_count > 0:
            na_cols.append((name, na_count))
    if na_cols:
        print()
        if len(na_cols) <= 5:
            parts = [f"{name} ({fmt_int(n)})" for name, n in na_cols]
            print(f" {Style.BOLD}Missing:{Style.RESET}  {', '.join(parts)}")
        else:
            parts = [f"{name} ({fmt_int(n)})" for name, n in na_cols[:4]]
            print(f" {Style.BOLD}Missing:{Style.RESET}  {', '.join(parts)}, ...  ({len(na_cols)} cols with NAs)")

    # Preview rows
    print()
    print(f" {Style.BOLD}Head:{Style.RESET}")
    preview_rows = data_rows[:n_head]
    display_rows = []
    for row in preview_rows:
        # Truncate long cells
        display_rows.append([cell[:40] for cell in row[:n_cols]])
    table(headers[:n_cols], display_rows)

    if n_rows > n_head:
        count_note = fmt_int(n_rows) if exact_count else f">{fmt_int(10000)}"
        print(f"   {Style.DIM}({count_note} rows total){Style.RESET}")

    # ── Data cleanup analyses (dupes, outliers, ranges, SNR) ─────────
    # Only analyze columns that are mostly numeric — avoid matching
    # string columns by accident (e.g. gene names with "_err" suffix).
    numeric_cols = {
        name: vals for name, vals in numeric_data.items()
        if sum(1 for v in vals if v is not None) >= max(10, 0.5 * len(vals))
    }

    # Duplicate + permutation detection
    dup_groups = find_duplicate_columns(numeric_cols)
    dup_names = {n for grp in dup_groups for n in grp}
    perm_groups = find_permutation_columns(numeric_cols, exclude=dup_names)

    # Value-based column relationships (correlation > 0.98, linear/log transforms)
    already_flagged = dup_names | {n for grp in perm_groups for n in grp}
    related = find_related_columns(numeric_cols, exclude_names=already_flagged)

    # Extreme outliers
    outliers = find_extreme_outliers(numeric_cols)

    # Range violations (p-values etc.)
    range_viols = find_range_violations(headers, numeric_cols)

    # SNR pairs
    snr_pairs = find_snr_pairs(headers)
    snr_reports = []  # list of (mean_col, err_col, err_type, stats)
    for mean_col, err_col, err_type in snr_pairs:
        if mean_col not in numeric_cols or err_col not in numeric_cols:
            continue
        stats = compute_snr_stats(numeric_cols[mean_col], numeric_cols[err_col])
        if stats["n"] > 0:
            snr_reports.append((mean_col, err_col, err_type, stats))

    # If an archetype is detected and it identifies an effect/SE pair,
    # compute SNR for that pair and inject into snr_reports so it appears
    # in the SNR section (even when the names don't match the suffix pattern).
    if archetype:
        pair = archetype["analysis"].get("effect_pair")
        if pair and pair[0] in numeric_cols and pair[1] in numeric_cols:
            mean_col, err_col = pair
            # Avoid duplicate if somehow already matched
            if not any(m == mean_col and e == err_col for m, e, _, _ in snr_reports):
                stats = compute_snr_stats(
                    numeric_cols[mean_col], numeric_cols[err_col]
                )
                if stats["n"] > 0:
                    snr_reports.append(
                        (mean_col, err_col, archetype["name"], stats)
                    )

    # Display SNR section if we found any pairs
    if snr_reports:
        print()
        print(f" {Style.BOLD}SNR:{Style.RESET}  {len(snr_reports)} mean/error pair{'s' if len(snr_reports) != 1 else ''} detected")
        max_name = max(len(f"{m}/{e}") for m, e, _, _ in snr_reports)
        for mean_col, err_col, err_type, stats in snr_reports[:6]:
            pair_str = f"{mean_col}/{err_col}"
            median_snr = stats["median_snr"]
            frac_bad = stats["frac_err_exceeds_mean"] * 100
            print(
                f"   {Style.GREEN}{pair_str:<{max_name}}{Style.RESET}  "
                f"median SNR {fmt_float(median_snr)}  "
                f"{Style.DIM}({frac_bad:.0f}% of rows: err > |mean|){Style.RESET}"
            )
        if len(snr_reports) > 6:
            print(f"   {Style.DIM}... and {len(snr_reports) - 6} more pairs{Style.RESET}")

    # Archetype-specific section
    if archetype:
        _print_archetype_section(archetype)

    # ── QC warnings ──────────────────────────────────────────────────
    warns = []
    n_data = len(data_rows)
    if n_data > 0 and na_cols:
        # Heavy missingness warning
        heavy = [(name, cnt) for name, cnt in na_cols if cnt / n_data > 0.5]
        if heavy:
            names = ", ".join(name for name, _ in heavy[:4])
            if len(heavy) > 4:
                names += f", ... ({len(heavy)} total)"
            warns.append(f"{len(heavy)} column{'s' if len(heavy) > 1 else ''} >50% missing: {names}")

    # Mixed-type detection: columns typed as str that contain many numeric values
    for i, (name, dtype, _summary) in enumerate(col_infos):
        if dtype == "str":
            col_values = [row[i] for row in data_rows[:1000] if i < len(row) and row[i].strip() not in _NA_VALUES]
            if len(col_values) > 10:
                n_numeric = sum(1 for v in col_values if _is_numeric(v))
                pct_numeric = n_numeric / len(col_values) * 100
                if 20 < pct_numeric < 95:
                    warns.append(f"Column '{name}' is mixed type — {pct_numeric:.0f}% numeric, rest strings")

    # Duplicate columns (identical values)
    for grp in dup_groups:
        names = ", ".join(grp)
        warns.append(f"Columns {names} are byte-identical (possible copy/paste error)")

    # Permutation-equivalent columns
    for grp in perm_groups:
        names = ", ".join(grp)
        warns.append(f"Columns {names} contain the same values in different order (shuffled duplicates)")

    # Value-based column relationships
    # Suppress generic "correlated" warnings for pairs already covered by
    # the SNR section (name-based mean/err detection).
    snr_pair_set = set()
    for mean_col, err_col, _, _ in snr_reports:
        snr_pair_set.add(frozenset((mean_col, err_col)))

    for entry in related:
        a, b, kind, details = entry
        if kind == "_skipped_":
            # Too many numeric columns — inform but don't flood warnings
            warns.append(
                f"{a} numeric columns exceeds pairwise-correlation cap; "
                f"skipping cross-column relationship analysis"
            )
            continue
        # Suppress when already reported as a named SNR pair
        if frozenset((a, b)) in snr_pair_set:
            continue

        if kind == "negated":
            warns.append(f"Column '{b}' = -'{a}' (perfectly anti-correlated)")
        elif kind == "scaled":
            m = details["m"]
            hint = ""
            if "sd_to_sem_n" in details:
                hint = f" — consistent with SD→SEM conversion (n={details['sd_to_sem_n']})"
            warns.append(f"Column '{b}' = '{a}' × {fmt_float(m)} (scaled copy){hint}")
        elif kind == "shifted":
            c = details["c"]
            sign = "+" if c >= 0 else "-"
            warns.append(f"Column '{b}' = '{a}' {sign} {fmt_float(abs(c))} (shifted copy)")
        elif kind == "linear":
            m, c = details["m"], details["c"]
            sign = "+" if c >= 0 else "-"
            warns.append(
                f"Column '{b}' = '{a}' × {fmt_float(m)} {sign} {fmt_float(abs(c))} (linear transform)"
            )
        elif kind == "log-transformed":
            direction = details["direction"]
            if direction == "b=log(a)":
                warns.append(f"Column '{b}' = log('{a}')")
            else:
                warns.append(f"Column '{a}' = log('{b}')")
        elif kind == "correlated":
            r = details["r"]
            warns.append(
                f"Columns '{a}' and '{b}' highly correlated (r = {r:.3f}) — "
                f"possibly the same measurement"
            )

    # Extreme outliers
    for name, row_idx, val, next_val in outliers[:5]:
        ratio = abs(val) / abs(next_val) if next_val != 0 else float("inf")
        warns.append(
            f"Column '{name}' row {row_idx + 1}: value {fmt_float(val)} is "
            f"{ratio:.1f}× the next-highest ({fmt_float(next_val)})"
        )

    # Range violations (p-values etc.)
    for name, label, expected, n_bad in range_viols:
        warns.append(
            f"Column '{name}' is labeled {label} but {n_bad} value{'s' if n_bad != 1 else ''} "
            f"fall outside expected range ({expected})"
        )

    # Archetype-specific warnings (DESeq2 consistency checks, etc.)
    if archetype:
        for w in archetype.get("warnings", []):
            warns.append(w)

    # Poor SNR warnings — suppress for archetype-injected pairs, where low
    # SNR is expected by design (e.g. in DESeq2 output, most genes aren't
    # differentially expressed, so lfcSE > |log2FC| is normal).
    archetype_tag = archetype["name"] if archetype else None
    for mean_col, err_col, err_type, stats in snr_reports:
        is_archetype_pair = (err_type == archetype_tag) if archetype_tag else False
        if is_archetype_pair:
            # Still warn about obvious data errors (negative SE) but skip
            # the "low SNR" and "err > |mean|" warnings which are expected.
            if stats["n_negative_err"] > 0:
                warns.append(
                    f"Column '{err_col}' has {stats['n_negative_err']} negative value{'s' if stats['n_negative_err'] != 1 else ''} "
                    f"(errors/SDs should be non-negative)"
                )
            continue

        if stats["median_snr"] is not None and stats["median_snr"] < 2.0:
            warns.append(
                f"Low SNR for {mean_col}/{err_col}: median {fmt_float(stats['median_snr'])}. "
                f"Measurements may be unreliable."
            )
        if stats["frac_err_exceeds_mean"] is not None and stats["frac_err_exceeds_mean"] > 0.2:
            pct = stats["frac_err_exceeds_mean"] * 100
            warns.append(
                f"In {mean_col}/{err_col}: {pct:.0f}% of rows have error > |mean|. "
                f"Signal may be at the noise floor."
            )
        if stats["n_negative_err"] > 0:
            warns.append(
                f"Column '{err_col}' has {stats['n_negative_err']} negative value{'s' if stats['n_negative_err'] != 1 else ''} "
                f"(errors/SDs should be non-negative)"
            )

    if warns:
        print()
        for w in warns:
            qc_warn(w)


def _is_numeric(s):
    """Check if a string looks numeric."""
    try:
        float(s.strip())
        return True
    except (ValueError, AttributeError):
        return False


def _print_archetype_section(archetype):
    """Display archetype-specific summary info using the normalized shape.

    Each archetype's analyze() function returns a dict with:
      - section_title: str (e.g. "DESeq2", "GWAS")
      - lines: list of (label, value) tuples
    This printer is format-agnostic — adding a new archetype requires no
    changes here.
    """
    a = archetype["analysis"]
    lines = a.get("lines", [])
    title = a.get("section_title", "")
    if not lines:
        return

    print()
    print(f" {Style.BOLD}{title}:{Style.RESET}")
    max_name = max(len(label) for label, _ in lines)
    for label, value in lines:
        print(f"   {Style.DIM}{label:<{max_name}}{Style.RESET}  {value}")


def peek_tsv(path, is_compressed, opts):
    """TSV is handled by the same function as CSV."""
    return peek_csv(path, is_compressed, opts)


# Register handlers
register(FormatType.CSV, peek_csv)
register(FormatType.TSV, peek_tsv)
