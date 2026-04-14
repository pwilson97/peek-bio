"""Shared test utilities for peek-bio tests."""

import os
import re
import sys
from io import StringIO

# Ensure peek_bio is importable from the source tree
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

# Disable color before importing any peek modules
os.environ["NO_COLOR"] = "1"

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")


def fixture_path(name):
    """Return absolute path to a test fixture file."""
    return os.path.join(FIXTURES, name)


def run_handler(handler_func, path, is_compressed=False, opts=None):
    """Call a peek handler and capture its stdout as a plain string.

    Returns the raw printed output with ANSI codes stripped.
    """
    if opts is None:
        opts = {"head": 5}
    buf = StringIO()
    old_stdout = sys.stdout
    sys.stdout = buf
    try:
        handler_func(path, is_compressed, opts)
    finally:
        sys.stdout = old_stdout
    raw = buf.getvalue()
    # Strip ANSI escape codes
    return re.sub(r"\033\[[0-9;]*m", "", raw)


def extract_section(output, label):
    """Extract the value from a 'Label:  value' section line.

    Returns the stripped value string, or None if not found.
    """
    pattern = rf"^\s*{re.escape(label)}:\s+(.+)$"
    m = re.search(pattern, output, re.MULTILINE)
    if m:
        return m.group(1).strip()
    return None


def extract_header(output):
    """Extract the header line summary (between — and optional parens)."""
    m = re.search(r"—\s+(.+?)(?:\s+\(|$)", output, re.MULTILINE)
    if m:
        return m.group(1).strip()
    return None


def has_qc_warning(output, substring):
    """Check if the output contains a QC warning with the given text."""
    for line in output.splitlines():
        if "⚠" in line and substring in line:
            return True
    return False
