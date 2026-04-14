"""Format handler registry."""

from peek_bio.detect import FormatType

# Handler map: FormatType → module.peek_file(path, is_compressed, opts)
# Populated lazily to avoid importing optional deps at startup.
_HANDLERS = {}


def register(fmt, handler_func):
    """Register a handler function for a format type."""
    _HANDLERS[fmt] = handler_func


def get_handler(fmt):
    """Get the handler function for a format type, or None."""
    # Lazy import of built-in handlers
    if not _HANDLERS:
        _load_builtin()
    return _HANDLERS.get(fmt)


def _load_builtin():
    """Import all built-in format handlers (registers them on import)."""
    from peek_bio.formats import csv_tsv  # noqa: F401
    from peek_bio.formats import bed  # noqa: F401
    from peek_bio.formats import fasta  # noqa: F401
    from peek_bio.formats import gtf  # noqa: F401
    from peek_bio.formats import vcf  # noqa: F401
    from peek_bio.formats import fastq  # noqa: F401

    # Optional handlers — only register if deps available
    try:
        from peek_bio.formats import excel  # noqa: F401
    except ImportError:
        pass
    try:
        from peek_bio.formats import h5ad  # noqa: F401
    except ImportError:
        pass
    try:
        from peek_bio.formats import bigwig  # noqa: F401
    except ImportError:
        pass
    try:
        from peek_bio.formats import sam_bam  # noqa: F401
    except ImportError:
        pass
