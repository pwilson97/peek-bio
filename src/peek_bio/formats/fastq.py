"""FASTQ file preview."""

import os

from peek_bio.detect import FormatType
from peek_bio.display import (
    Style,
    explain,
    header_line,
    qc_warn,
    section,
    separator,
)
from peek_bio.analysis import detect_read_length_anomaly
from peek_bio.formats import register
from peek_bio.utils import fmt_int, open_maybe_gzip, sparkline


# Common adapter prefixes (first 12bp)
_ADAPTERS = ("AGATCGGAAGAG", "CTGTCTCTTATA")  # Illumina, Nextera


def _collect_fastq_stats(path, is_compressed):
    """Parse a FASTQ file and return a stats dict.

    Returns dict with keys: n_reads, total_bp, lengths, gc_pct,
    encoding_name, q_mean, q_median, qual_min, qual_max,
    read_mean_quals, adapter_pct, first5_mean, last5_mean,
    len_min, len_max, len_mean, len_median, all_same_len.
    """
    lengths = []
    read_mean_quals = []
    gc_count = 0
    total_bp = 0
    encoding_offset = 33
    encoding_detected = False
    min_qual_ord = 999
    max_qual_ord = 0

    pos_qual_first10 = {}
    pos_qual_last10 = {}
    n_adapter_reads = 0

    state = 0
    current_seq_len = 0
    current_seq_gc = 0

    with open_maybe_gzip(path, is_compressed) as f:
        for line in f:
            line = line.rstrip("\n\r")

            if state == 0:
                if line.startswith("@"):
                    current_seq_len = 0
                    current_seq_gc = 0
                state = 1

            elif state == 1:
                seq = line.strip()
                current_seq_len += len(seq)
                upper = seq.upper()
                current_seq_gc += upper.count("G") + upper.count("C")
                tail = upper[-20:] if len(upper) >= 20 else upper
                for adpt in _ADAPTERS:
                    if adpt in tail:
                        n_adapter_reads += 1
                        break
                state = 2

            elif state == 2:
                state = 3

            elif state == 3:
                qual = line.strip()

                if not encoding_detected and qual:
                    lo = min(ord(c) for c in qual)
                    if lo < 64:
                        encoding_offset = 33
                    else:
                        encoding_offset = 64
                    encoding_detected = True

                if qual:
                    for c in qual:
                        o = ord(c)
                        if o < min_qual_ord:
                            min_qual_ord = o
                        if o > max_qual_ord:
                            max_qual_ord = o

                if qual:
                    q_sum = sum(ord(c) - encoding_offset for c in qual)
                    q_mean = q_sum / len(qual)
                    read_mean_quals.append(q_mean)

                    qlen = len(qual)
                    for p in range(min(10, qlen)):
                        q = ord(qual[p]) - encoding_offset
                        s, c = pos_qual_first10.get(p, (0, 0))
                        pos_qual_first10[p] = (s + q, c + 1)
                    for p in range(max(0, qlen - 10), qlen):
                        rp = p - qlen
                        q = ord(qual[p]) - encoding_offset
                        s, c = pos_qual_last10.get(rp, (0, 0))
                        pos_qual_last10[rp] = (s + q, c + 1)

                lengths.append(current_seq_len)
                total_bp += current_seq_len
                gc_count += current_seq_gc
                state = 0

    n_reads = len(lengths)
    if n_reads == 0:
        return {"n_reads": 0, "total_bp": 0, "filename": os.path.basename(path)}

    lengths_sorted = sorted(lengths)
    len_min = lengths_sorted[0]
    len_max = lengths_sorted[-1]
    len_mean = total_bp // n_reads
    len_median = lengths_sorted[n_reads // 2]
    all_same_len = len_min == len_max

    gc_pct = (gc_count / total_bp * 100) if total_bp > 0 else 0.0
    encoding_name = "Phred+33" if encoding_offset == 33 else "Phred+64"

    qual_min = min_qual_ord - encoding_offset if min_qual_ord < 999 else 0
    qual_max = max_qual_ord - encoding_offset if max_qual_ord > 0 else 0

    if read_mean_quals:
        quals_sorted = sorted(read_mean_quals)
        q_mean_all = sum(read_mean_quals) / len(read_mean_quals)
        q_median = quals_sorted[len(quals_sorted) // 2]
    else:
        q_mean_all = 0
        q_median = 0

    # 3' quality drop
    first5_mean = None
    last5_mean = None
    if pos_qual_first10 and pos_qual_last10:
        first5_quals = [pos_qual_first10[p][0] / pos_qual_first10[p][1]
                        for p in range(min(5, len(pos_qual_first10)))]
        last5_quals = [pos_qual_last10[p][0] / pos_qual_last10[p][1]
                       for p in range(-min(5, len(pos_qual_last10)), 0)]
        if first5_quals and last5_quals:
            first5_mean = sum(first5_quals) / len(first5_quals)
            last5_mean = sum(last5_quals) / len(last5_quals)

    adapter_pct = (n_adapter_reads / n_reads * 100) if n_reads > 0 else 0.0

    return {
        "filename": os.path.basename(path),
        "n_reads": n_reads,
        "total_bp": total_bp,
        "lengths": lengths,
        "len_min": len_min,
        "len_max": len_max,
        "len_mean": len_mean,
        "len_median": len_median,
        "all_same_len": all_same_len,
        "gc_pct": gc_pct,
        "encoding_name": encoding_name,
        "q_mean": q_mean_all,
        "q_median": q_median,
        "qual_min": qual_min,
        "qual_max": qual_max,
        "read_mean_quals": read_mean_quals,
        "adapter_pct": adapter_pct,
        "first5_mean": first5_mean,
        "last5_mean": last5_mean,
    }


def _fastq_warnings(stats):
    """Return list of QC warning strings for a FASTQ stats dict."""
    warns = []
    q_mean = stats["q_mean"]
    gc_pct = stats["gc_pct"]
    adapter_pct = stats["adapter_pct"]

    if q_mean < 20 and stats["read_mean_quals"]:
        warns.append(f"Low mean quality (Q{q_mean:.1f})")
    if q_mean > 0 and q_mean < 28 and stats["read_mean_quals"]:
        if not warns or "Low mean quality" not in warns[0]:
            warns.append(f"Below-average quality (Q{q_mean:.1f})")

    if stats["first5_mean"] is not None and stats["last5_mean"] is not None:
        drop = stats["first5_mean"] - stats["last5_mean"]
        if drop > 10:
            warns.append(f"Quality drops {drop:.0f} points at 3' end (Q{stats['first5_mean']:.0f} -> Q{stats['last5_mean']:.0f})")
        elif drop > 5:
            warns.append(f"Moderate quality drop at 3' end (Q{stats['first5_mean']:.0f} -> Q{stats['last5_mean']:.0f})")

    if gc_pct < 25 or gc_pct > 65:
        warns.append(f"Unusual GC content ({gc_pct:.1f}%)")

    if adapter_pct > 5:
        warns.append(f"Adapter contamination detected ({adapter_pct:.1f}%). Consider trimming with fastp or Trim Galore.")

    # Read length distribution shape — flag bimodal / multimodal
    if not stats["all_same_len"] and stats["lengths"]:
        anomaly = detect_read_length_anomaly(stats["lengths"])
        if anomaly is not None:
            if anomaly["shape"] == "bimodal":
                warns.append(
                    "Read length distribution is bimodal. Possible adapter "
                    "trimming artifact or mixed library."
                )
            elif anomaly["shape"] == "irregular":
                warns.append(
                    f"Read length distribution has {anomaly['n_modes']} modes "
                    "(irregular). Possible preprocessing inconsistency."
                )

    return warns


def _display_fastq(stats, opts=None):
    """Display a single FASTQ file's stats (the normal peek output)."""
    ex = (opts or {}).get("explain", False)

    if stats["n_reads"] == 0:
        header_line(stats["filename"], "empty file")
        return

    header_line(
        stats["filename"],
        f"{fmt_int(stats['n_reads'])} reads, {_fmt_bp(stats['total_bp'])}",
        f"FASTQ, {stats['encoding_name']}",
        size=(opts or {}).get("file_size"),
    )
    separator()

    # Read length
    if stats["all_same_len"]:
        section("Read length", f"all {fmt_int(stats['len_min'])} bp")
    else:
        spark = sparkline(stats["lengths"])
        spark_str = f"  {Style.CYAN}{spark}{Style.RESET}" if spark else ""
        section(
            "Read length",
            f"min {fmt_int(stats['len_min'])}  median {fmt_int(stats['len_median'])}  "
            f"mean {fmt_int(stats['len_mean'])}  max {fmt_int(stats['len_max'])}{spark_str}",
        )
    if ex:
        explain("Length of each sequencing read in base pairs. Illumina is typically 75-300 bp. Nanopore/PacBio can be 10,000+ bp.")

    # Quality
    if stats["read_mean_quals"]:
        q_spark = sparkline(stats["read_mean_quals"])
        q_spark_str = f"  {Style.CYAN}{q_spark}{Style.RESET}" if q_spark else ""
        section(
            "Quality",
            f"mean Q{stats['q_mean']:.1f}  median Q{stats['q_median']:.0f}  "
            f"range Q{stats['qual_min']}–Q{stats['qual_max']}{q_spark_str}",
        )
        if ex:
            explain([
                "Phred quality score per base. Q30 = 99.9% accuracy (1 error per 1,000 bases).",
                "Q20 = 99% accuracy. Below Q20 is considered low quality.",
            ])

    # GC content
    section("GC content", f"{stats['gc_pct']:.1f}%")
    if ex:
        explain([
            "Percentage of bases that are G or C. Reflects organism composition.",
            "Human ~40%, E. coli ~51%. Extreme values (<25% or >65%) may indicate contamination.",
        ])

    # Adapter content
    if stats["adapter_pct"] >= 1:
        section("Adapters", f"~{stats['adapter_pct']:.1f}% reads with adapter sequence")
        if ex:
            explain([
                "Adapter sequences are synthetic DNA added during library prep. They should be trimmed",
                "before alignment. High adapter rates mean short inserts or over-sequencing.",
            ])

    # QC warnings
    warns = _fastq_warnings(stats)
    if warns:
        print()
        for w in warns:
            qc_warn(w)


def peek_fastq(path, is_compressed, opts):
    """Preview a FASTQ file."""
    stats = _collect_fastq_stats(path, is_compressed)
    _display_fastq(stats, opts)


def compare_fastq(paths, compressed_flags):
    """Compare two FASTQ files side by side (e.g. paired-end R1/R2).

    Shows a comparison table with key metrics for each file,
    with match/mismatch indicators.
    """
    s1 = _collect_fastq_stats(paths[0], compressed_flags[0])
    s2 = _collect_fastq_stats(paths[1], compressed_flags[1])

    name1 = s1["filename"]
    name2 = s2["filename"]

    # Header
    print(f" {Style.BOLD}{Style.CYAN}Paired FASTQ Comparison{Style.RESET}")
    separator()

    # Determine max label width for alignment
    label_w = 14

    def _match(v1, v2, tolerance=0):
        """Return a green check or yellow X."""
        if tolerance:
            if abs(v1 - v2) <= tolerance:
                return f"{Style.GREEN}\u2713{Style.RESET}"
            return f"{Style.YELLOW}\u2717{Style.RESET}"
        if v1 == v2:
            return f"{Style.GREEN}\u2713{Style.RESET}"
        return f"{Style.YELLOW}\u2717{Style.RESET}"

    # Column header
    # Truncate filenames to 20 chars
    def _trunc(s, w=22):
        return s if len(s) <= w else s[:w - 1] + "…"

    n1, n2 = _trunc(name1), _trunc(name2)
    col_w = max(len(n1), len(n2), 22)

    print(f" {'':>{label_w}}  {Style.BOLD}{n1:<{col_w}}{Style.RESET}  {Style.BOLD}{n2:<{col_w}}{Style.RESET}")

    # Rows
    def _row(label, v1, v2, match_str=""):
        print(f" {Style.DIM}{label:>{label_w}}{Style.RESET}  {v1:<{col_w}}  {v2:<{col_w}}  {match_str}")

    # Handle empty files
    if s1["n_reads"] == 0 or s2["n_reads"] == 0:
        _row("Reads", fmt_int(s1["n_reads"]), fmt_int(s2["n_reads"]))
        if s1["n_reads"] == 0:
            print()
            qc_warn(f"{name1} is empty")
        if s2["n_reads"] == 0:
            print()
            qc_warn(f"{name2} is empty")
        return

    # Read count
    _row("Reads",
         fmt_int(s1["n_reads"]),
         fmt_int(s2["n_reads"]),
         _match(s1["n_reads"], s2["n_reads"]))

    # Total bp
    _row("Total bp",
         _fmt_bp(s1["total_bp"]),
         _fmt_bp(s2["total_bp"]))

    # Read length
    if s1["all_same_len"] and s2["all_same_len"]:
        _row("Read length",
             f"{fmt_int(s1['len_min'])} bp",
             f"{fmt_int(s2['len_min'])} bp",
             _match(s1["len_min"], s2["len_min"]))
    else:
        _row("Read length",
             f"{fmt_int(s1['len_min'])}-{fmt_int(s1['len_max'])} bp",
             f"{fmt_int(s2['len_min'])}-{fmt_int(s2['len_max'])} bp")

    # Quality
    _row("Mean quality",
         f"Q{s1['q_mean']:.1f}",
         f"Q{s2['q_mean']:.1f}",
         _match(s1["q_mean"], s2["q_mean"], tolerance=3.0))

    # GC
    _row("GC content",
         f"{s1['gc_pct']:.1f}%",
         f"{s2['gc_pct']:.1f}%",
         _match(s1["gc_pct"], s2["gc_pct"], tolerance=5.0))

    # Encoding
    _row("Encoding",
         s1["encoding_name"],
         s2["encoding_name"],
         _match(s1["encoding_name"], s2["encoding_name"]))

    # Adapters (only if detected in either)
    if s1["adapter_pct"] >= 1 or s2["adapter_pct"] >= 1:
        _row("Adapters",
             f"~{s1['adapter_pct']:.1f}%" if s1["adapter_pct"] >= 1 else "none",
             f"~{s2['adapter_pct']:.1f}%" if s2["adapter_pct"] >= 1 else "none")

    # QC warnings
    warns = []

    # Mismatched read counts (bad for paired-end)
    if s1["n_reads"] != s2["n_reads"]:
        warns.append(f"Read count mismatch ({fmt_int(s1['n_reads'])} vs {fmt_int(s2['n_reads'])}). Paired-end files should have equal reads.")

    # Collect individual file warnings
    for stats, name in [(s1, name1), (s2, name2)]:
        for w in _fastq_warnings(stats):
            warns.append(f"{name}: {w}")

    if warns:
        print()
        for w in warns:
            qc_warn(w)


def _fmt_bp(bp):
    """Format base pair count: 3.1 Gb, 24.5 Mb, 8,412 bp."""
    if bp >= 1e9:
        return f"{bp / 1e9:.1f} Gb"
    if bp >= 1e6:
        return f"{bp / 1e6:.1f} Mb"
    if bp >= 1e3:
        return f"{bp / 1e3:.1f} kb"
    return f"{fmt_int(bp)} bp"


register(FormatType.FASTQ, peek_fastq)
