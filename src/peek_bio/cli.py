"""CLI entry point for peek."""

import argparse
import io
import json
import os
import re
import sys
from collections import Counter

from peek_bio import __version__
from peek_bio.detect import FormatType, detect_format, format_label
from peek_bio.display import Style, error, set_color, header_line, separator, section
from peek_bio.formats import get_handler
from peek_bio.utils import file_size_str


def _supported_formats():
    """List all supported formats and their install status."""
    from peek_bio.display import separator

    print(f" {Style.BOLD}peek-bio{Style.RESET} v{__version__} — supported formats:\n")

    # Core (always available)
    core = [
        ("CSV/TSV", ".csv, .tsv, .txt", "built-in"),
        ("BED", ".bed, .narrowPeak, .broadPeak, .bedGraph", "built-in"),
        ("FASTA", ".fa, .fasta", "built-in"),
        ("GTF/GFF", ".gtf, .gff, .gff3", "built-in"),
        ("VCF", ".vcf, .vcf.gz", "built-in"),
        ("FASTQ", ".fq, .fastq", "built-in"),
        ("MTX", ".mtx", "built-in"),
    ]

    # Optional
    optional = []

    try:
        import openpyxl  # noqa: F401
        optional.append(("Excel", ".xlsx, .xls", f"{Style.GREEN}installed{Style.RESET}"))
    except ImportError:
        optional.append(("Excel", ".xlsx, .xls", f"{Style.YELLOW}pip install peek-bio[excel]{Style.RESET}"))

    try:
        import anndata  # noqa: F401
        optional.append(("H5AD", ".h5ad", f"{Style.GREEN}installed{Style.RESET}"))
    except ImportError:
        optional.append(("H5AD", ".h5ad", f"{Style.YELLOW}pip install peek-bio[h5ad]{Style.RESET}"))

    try:
        import pyBigWig  # noqa: F401
        optional.append(("BigWig", ".bw, .bigwig", f"{Style.GREEN}installed{Style.RESET}"))
    except ImportError:
        optional.append(("BigWig", ".bw, .bigwig", f"{Style.YELLOW}pip install peek-bio[bigwig]{Style.RESET}"))

    try:
        import pysam  # noqa: F401
        optional.append(("SAM/BAM", ".sam, .bam, .cram", f"{Style.GREEN}installed{Style.RESET}"))
    except ImportError:
        optional.append(("SAM/BAM", ".sam, .bam, .cram", f"{Style.YELLOW}pip install peek-bio[bam]{Style.RESET}"))

    # Print
    max_name = max(len(f[0]) for f in core + optional)
    max_ext = max(len(f[1]) for f in core + optional)

    for name, ext, status in core:
        print(f"   {Style.BOLD}{name:<{max_name}}{Style.RESET}  {Style.DIM}{ext:<{max_ext}}{Style.RESET}  {status}")
    print()
    for name, ext, status in optional:
        print(f"   {Style.BOLD}{name:<{max_name}}{Style.RESET}  {Style.DIM}{ext:<{max_ext}}{Style.RESET}  {status}")

    # Coming soon (placeholder for future formats)
    # print(f"\n {Style.DIM}Coming soon: ...{Style.RESET}")


def _is_fastq_pair(files):
    """Check if two files are both FASTQ format."""
    for f in files:
        if not os.path.exists(f) or os.path.isdir(f):
            return False
        fmt, _ = detect_format(f)
        if fmt != FormatType.FASTQ:
            return False
    return True


def _compare_fastq_pair(files):
    """Run paired FASTQ comparison."""
    from peek_bio.formats.fastq import compare_fastq

    compressed = []
    for f in files:
        _, is_compressed = detect_format(f)
        compressed.append(is_compressed)

    compare_fastq(files, compressed)


def _peek_dir(dirpath, recursive=False):
    """Scan a directory and show an inventory of recognized genomics files."""
    # Index extensions to skip in the main listing
    _index_exts = {".bai", ".csi", ".tbi", ".fai", ".idx", ".gzi", ".crai"}

    total_size = 0
    format_files = {}  # FormatType → list of display names
    unrecognized = []
    index_files = set()  # track which data files have companions
    n_subdirs = 0

    if recursive:
        # Walk all subdirectories
        all_files = []  # (fpath, display_name)
        abs_root = os.path.abspath(dirpath)
        for root, dirs, files in os.walk(dirpath):
            # Skip hidden directories
            dirs[:] = sorted(d for d in dirs if not d.startswith("."))
            if root != dirpath:
                n_subdirs += 1
            for name in sorted(files):
                if name.startswith("."):
                    continue
                fpath = os.path.join(root, name)
                # Build relative display name (e.g., "subdir/file.bam")
                rel = os.path.relpath(fpath, dirpath)
                all_files.append((fpath, rel))
    else:
        # Flat scan
        try:
            names = sorted(os.listdir(dirpath))
        except PermissionError:
            error(f"permission denied: {dirpath}")
            return False
        all_files = []
        for name in names:
            if name.startswith("."):
                continue
            fpath = os.path.join(dirpath, name)
            if not os.path.isfile(fpath):
                continue
            all_files.append((fpath, name))

    for fpath, display_name in all_files:
        # Check if it's an index file
        lower = display_name.lower()
        is_index = False
        for iext in _index_exts:
            if lower.endswith(iext):
                is_index = True
                stem = display_name[:len(display_name) - len(iext)]
                index_files.add(stem.lower())
                break

        if is_index:
            continue

        try:
            total_size += os.path.getsize(fpath)
        except OSError:
            pass

        fmt, _ = detect_format(fpath)
        if fmt == FormatType.UNKNOWN:
            unrecognized.append(display_name)
        else:
            if fmt not in format_files:
                format_files[fmt] = []
            format_files[fmt].append(display_name)

    total_files = sum(len(v) for v in format_files.values())

    dir_display = os.path.basename(os.path.abspath(dirpath)) + "/"

    if total_files == 0 and not unrecognized:
        header_line(dir_display, "empty directory")
        return True

    if total_files == 0:
        header_line(
            dir_display,
            f"no recognized genomics files ({len(unrecognized)} other files)",
        )
        return True

    # Format total size
    if total_size < 1024:
        size_str = f"{total_size} B"
    elif total_size < 1024 * 1024:
        size_str = f"{total_size / 1024:.1f} KB"
    elif total_size < 1024 * 1024 * 1024:
        size_str = f"{total_size / (1024 * 1024):.1f} MB"
    else:
        size_str = f"{total_size / (1024 * 1024 * 1024):.1f} GB"

    file_word = "file" if total_files == 1 else "files"
    subdir_note = ""
    if recursive and n_subdirs > 0:
        subdir_word = "subdirectory" if n_subdirs == 1 else "subdirectories"
        subdir_note = f" across {n_subdirs} {subdir_word}"
    header_line(
        dir_display,
        f"{total_files} genomics {file_word}{subdir_note}, {size_str}",
    )
    separator()

    # Group related formats for cleaner display
    _FORMAT_GROUPS = {
        "FASTQ": [FormatType.FASTQ],
        "FASTA": [FormatType.FASTA],
        "BAM/SAM/CRAM": [FormatType.BAM, FormatType.SAM, FormatType.CRAM],
        "VCF": [FormatType.VCF],
        "BED": [FormatType.BED, FormatType.NARROWPEAK, FormatType.BROADPEAK, FormatType.BEDGRAPH],
        "GTF/GFF": [FormatType.GTF, FormatType.GFF],
        "BigWig": [FormatType.BIGWIG],
        "H5AD": [FormatType.H5AD],
        "MTX": [FormatType.MTX],
        "Excel": [FormatType.EXCEL],
        "CSV/TSV": [FormatType.CSV, FormatType.TSV],
    }

    for group_name, group_fmts in _FORMAT_GROUPS.items():
        group_files = []
        for fmt in group_fmts:
            group_files.extend(format_files.get(fmt, []))
        if not group_files:
            continue

        count = len(group_files)

        # Build annotation notes
        notes = []

        # FASTQ: detect pairs (R1/R2 naming convention)
        if group_name == "FASTQ":
            r1_count = sum(1 for f in group_files
                          if "_R1" in f or "_1." in f or "_R1_" in f)
            r2_count = sum(1 for f in group_files
                          if "_R2" in f or "_2." in f or "_R2_" in f)
            n_pairs = min(r1_count, r2_count)
            if n_pairs > 0:
                notes.append(f"{n_pairs} pair{'s' if n_pairs != 1 else ''}")

        # BAM/SAM/CRAM: check for indexed files
        if group_name == "BAM/SAM/CRAM":
            n_indexed = sum(1 for f in group_files if f.lower() in index_files)
            if n_indexed > 0:
                notes.append(f"{n_indexed} indexed")

        # Build the display line
        note_str = f"  {Style.DIM}({', '.join(notes)}){Style.RESET}" if notes else ""

        # Show filenames if small count, otherwise just the count
        if count <= 4:
            names_str = ", ".join(sorted(group_files))
            print(f"   {Style.BOLD}{count} {group_name}{Style.RESET}  {Style.DIM}{names_str}{Style.RESET}{note_str}")
        else:
            print(f"   {Style.BOLD}{count} {group_name}{Style.RESET}{note_str}")

    # Mention unrecognized files
    if unrecognized:
        n_unrec = len(unrecognized)
        print(f" {Style.DIM}+ {n_unrec} unrecognized file{'s' if n_unrec != 1 else ''}{Style.RESET}")

    return True


def _is_url(path):
    """Check if a path looks like a URL."""
    return path.startswith("http://") or path.startswith("https://") or path.startswith("ftp://")


def _download_url(url):
    """Download a URL to a temp file. Returns (temp_path, original_filename) or (None, None)."""
    import tempfile
    try:
        from urllib.request import urlopen, Request
        from urllib.error import URLError, HTTPError
        from urllib.parse import urlparse, unquote
    except ImportError:
        error("urllib not available")
        return None, None

    # Extract filename from URL
    parsed = urlparse(url)
    url_path = unquote(parsed.path)
    filename = os.path.basename(url_path) or "download"

    # Preserve the extension(s) for format detection (e.g., .vcf.gz)
    # Find the real extension: could be .vcf.gz, .fastq.gz, etc.
    base = filename
    ext_parts = []
    while True:
        b, e = os.path.splitext(base)
        if not e:
            break
        ext_parts.insert(0, e)
        base = b
    suffix = "".join(ext_parts) if ext_parts else ""

    print(f" {Style.DIM}Downloading {filename}...{Style.RESET}", file=sys.stderr, flush=True)

    try:
        req = Request(url, headers={"User-Agent": "peek-bio"})
        response = urlopen(req, timeout=30)

        # Stream to temp file
        tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix, prefix="peek_")
        total = 0
        while True:
            chunk = response.read(65536)
            if not chunk:
                break
            tmp.write(chunk)
            total += len(chunk)
        tmp.close()

        # Show download size
        if total >= 1024 * 1024:
            size_str = f"{total / (1024 * 1024):.1f} MB"
        elif total >= 1024:
            size_str = f"{total / 1024:.1f} KB"
        else:
            size_str = f"{total} B"
        print(f" {Style.DIM}Downloaded {size_str}{Style.RESET}", file=sys.stderr, flush=True)

        return tmp.name, filename

    except HTTPError as e:
        error(f"HTTP {e.code}: {url}")
        return None, None
    except URLError as e:
        error(f"download failed: {e.reason}")
        return None, None
    except Exception as e:
        error(f"download failed: {e}")
        return None, None


def _peek_url(url, opts):
    """Download a URL to a temp file and preview it."""
    tmp_path, filename = _download_url(url)
    if tmp_path is None:
        return False

    try:
        # Temporarily swap the basename for display purposes
        # by passing the file through _peek_one
        fmt, is_compressed = detect_format(tmp_path)

        if fmt == FormatType.UNKNOWN:
            error(f"unrecognized format: {filename}")
            return False

        handler = get_handler(fmt)
        if handler is None:
            label = format_label(fmt)
            error(f"{label} format detected but handler not available")
            return False

        # Rename temp file to preserve original filename for display
        tmp_dir = os.path.dirname(tmp_path)
        display_path = os.path.join(tmp_dir, filename)
        try:
            os.rename(tmp_path, display_path)
            tmp_path = display_path
        except OSError:
            pass  # Keep original temp path if rename fails

        try:
            opts["file_size"] = file_size_str(tmp_path)
        except OSError:
            pass

        handler(tmp_path, is_compressed, opts)
        return True

    except Exception as exc:
        error(f"failed to read {filename}: {exc}")
        return False
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass


_ANSI_RE = re.compile(r"\033\[[0-9;]*m")


def _capture_handler(handler, path, is_compressed, opts):
    """Run a handler with stdout captured. Return (warnings, header_line, format_label).

    `warnings` is a list of strings (the QC warnings emitted by the handler,
    with the leading ⚠ symbol stripped).
    `header_line` is the first non-empty line of the captured output (the
    file header line peek normally prints first).
    """
    buf = io.StringIO()
    old_stdout = sys.stdout
    sys.stdout = buf
    try:
        handler(path, is_compressed, opts)
    finally:
        sys.stdout = old_stdout

    raw = _ANSI_RE.sub("", buf.getvalue())
    lines = raw.splitlines()
    warnings = []
    header = None
    for line in lines:
        stripped = line.strip()
        if header is None and stripped and not stripped.startswith("─"):
            header = stripped
        if "⚠" in stripped:
            warnings.append(stripped.lstrip("⚠ ").strip())
    return warnings, header


def _emit_check(path, warnings):
    """Emit `peek --check` output: warnings only, scoped per file."""
    if warnings:
        print(f"{Style.BOLD}{path}{Style.RESET}")
        for w in warnings:
            print(f"  {Style.YELLOW}⚠{Style.RESET} {w}")


def _emit_json(path, warnings, header, fmt, file_size):
    """Emit a single JSON document for `peek --json` mode."""
    result = {
        "file": path,
        "format": format_label(fmt) if fmt is not None else None,
        "size": file_size,
        "header": header,
        "warnings": warnings,
        "n_warnings": len(warnings),
    }
    print(json.dumps(result, indent=2))


def _peek_one(path, opts):
    """Preview a single file."""
    if not os.path.exists(path):
        error(f"file not found: {path}")
        return False

    if os.path.isdir(path):
        return _peek_dir(path, recursive=opts.get("recursive", False))

    # Skip index / auxiliary files with a friendly message
    lower = os.path.basename(path).lower()
    _index_labels = {
        ".bai": "BAM index", ".csi": "CSI index", ".tbi": "tabix index",
        ".fai": "FASTA index", ".idx": "index", ".gzi": "bgzip index",
    }
    for iext, ilabel in _index_labels.items():
        if lower.endswith(iext):
            # Silently skip — these are companion files, not data
            return True

    fmt, is_compressed = detect_format(path)

    if fmt == FormatType.UNKNOWN:
        error(f"unrecognized format: {path}")
        return False

    handler = get_handler(fmt)
    if handler is None:
        # Format recognized but handler not available (missing optional dep)
        label = format_label(fmt)
        error(f"{label} format detected but handler not available")
        dep_hints = {
            FormatType.EXCEL: "pip install peek-bio[excel]",
            FormatType.H5AD: "pip install peek-bio[h5ad]",
            FormatType.BIGWIG: "pip install peek-bio[bigwig]",
            FormatType.SAM: "pip install peek-bio[bam]",
            FormatType.BAM: "pip install peek-bio[bam]",
            FormatType.CRAM: "pip install peek-bio[bam]",
        }
        hint = dep_hints.get(fmt)
        if hint:
            print(f"   Run: {hint}", file=sys.stderr)
        return False

    try:
        opts["file_size"] = file_size_str(path)
    except OSError:
        pass

    # Audit modes: --check (warnings only) or --json (structured output).
    if opts.get("check") or opts.get("json"):
        try:
            warnings, header = _capture_handler(handler, path, is_compressed, opts)
        except Exception as exc:
            error(f"failed to read {path}: {exc}")
            return False
        if opts.get("json"):
            _emit_json(path, warnings, header, fmt, opts.get("file_size"))
        else:
            _emit_check(path, warnings)
        # Return False on any warnings so the caller can set non-zero exit.
        return len(warnings) == 0

    try:
        handler(path, is_compressed, opts)
    except Exception as exc:
        error(f"failed to read {path}: {exc}")
        return False

    return True


def main(argv=None):
    """Main CLI entry point."""
    parser = argparse.ArgumentParser(
        prog="peek",
        description="Universal file preview for genomics data",
    )
    parser.add_argument(
        "files",
        nargs="*",
        help="file(s) to preview",
    )
    parser.add_argument(
        "--head", "-n",
        type=int,
        default=5,
        help="number of preview rows to show (default: 5)",
    )
    parser.add_argument(
        "--no-color",
        action="store_true",
        help="disable colored output",
    )
    parser.add_argument(
        "--explain",
        action="store_true",
        help="add plain-English explanations of metrics",
    )
    parser.add_argument(
        "--recursive", "-r",
        action="store_true",
        help="scan directories recursively",
    )
    parser.add_argument(
        "--check",
        action="store_true",
        help="audit mode: print only QC warnings (exit non-zero if any)",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="output a JSON document with format, header, warnings, and counts",
    )
    parser.add_argument(
        "--formats",
        action="store_true",
        help="list supported file formats",
    )
    parser.add_argument(
        "--version", "-v",
        action="version",
        version=f"peek-bio {__version__}",
    )

    args = parser.parse_args(argv)

    if args.no_color:
        set_color(False)

    if args.formats:
        _supported_formats()
        return

    if not args.files:
        parser.print_help()
        sys.exit(1)

    # In audit modes (--check / --json), strip color and force non-color
    # output so captured stdout is grep/jq-friendly.
    if args.check or args.json:
        set_color(False)

    opts = {
        "head": args.head,
        "explain": args.explain,
        "recursive": args.recursive,
        "check": args.check,
        "json": args.json,
    }
    success = True

    # Paired-file comparison: exactly 2 FASTQ files → side-by-side
    if len(args.files) == 2 and _is_fastq_pair(args.files):
        _compare_fastq_pair(args.files)
    else:
        for i, path in enumerate(args.files):
            if i > 0:
                print()  # Blank line between files
            if _is_url(path):
                if not _peek_url(path, opts):
                    success = False
            elif not _peek_one(path, opts):
                success = False

    if not success:
        sys.exit(1)


if __name__ == "__main__":
    main()
