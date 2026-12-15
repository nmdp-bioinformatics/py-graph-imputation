"""Transparent gzip support for the graph CSV files (nodes, edges, top_links, ...).

Graph files can be stored as ``edges.csv`` or ``edges.csv.gz``. Configs keep
naming the plain ``.csv`` file; readers call :func:`resolve_path` to find
whichever variant exists on disk, and :func:`open_text` to open it.
"""

import gzip
from pathlib import Path


def is_gzip_path(path):
    return str(path).endswith(".gz")


def resolve_path(path):
    """Return the existing variant of ``path`` (plain or ``.gz``).

    The path as given wins if it exists. Otherwise the other variant is tried.
    If neither exists the original path is returned unchanged, so callers keep
    their normal "file not found" behavior.
    """
    p = str(path)
    if Path(p).exists():
        return p
    alt = p[:-3] if is_gzip_path(p) else p + ".gz"
    if Path(alt).exists():
        return alt
    return p


def output_path(path, compress):
    """Path to write to: ``path`` with a ``.gz`` suffix when ``compress`` is set."""
    p = str(path)
    if compress and not is_gzip_path(p):
        return p + ".gz"
    return p


def open_text(path, mode="r", **kwargs):
    """``open()`` for text files that gzips/gunzips when ``path`` ends in ``.gz``.

    ``mode`` is a text mode ("r", "w", "a"); the "t" is added for gzip.
    """
    if is_gzip_path(path):
        if "b" in mode:
            return gzip.open(path, mode, **kwargs)
        return gzip.open(path, mode.replace("t", "") + "t", **kwargs)
    return open(path, mode, **kwargs)


def open_for_write(path, **kwargs):
    """Open ``path`` for text writing and remove the other (plain/.gz) variant.

    Removing the sibling keeps :func:`resolve_path` from picking up a stale file
    left over from an earlier build with the opposite compression setting.
    """
    p = str(path)
    alt = Path(p[:-3] if is_gzip_path(p) else p + ".gz")
    if alt.exists():
        alt.unlink()
    return open_text(p, mode="w", **kwargs)
