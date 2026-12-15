"""Tests for gzip-aware graph file I/O."""

import gzip

import numpy as np

from grim.fileio import open_for_write, open_text, output_path, resolve_path
from grim.imputation.networkx_graph import Graph


def test_output_path():
    assert output_path("a/edges.csv", True) == "a/edges.csv.gz"
    assert output_path("a/edges.csv.gz", True) == "a/edges.csv.gz"
    assert output_path("a/edges.csv", False) == "a/edges.csv"


def test_roundtrip_gzip_and_plain(tmp_path):
    for name in ("x.csv", "x.csv.gz"):
        p = str(tmp_path / name)
        with open_for_write(p) as f:
            f.write("a,b\n1,2\n")
        with open_text(p) as f:
            assert f.read() == "a,b\n1,2\n"
    with gzip.open(tmp_path / "x.csv.gz", "rt") as f:
        assert f.read() == "a,b\n1,2\n"


def test_resolve_prefers_existing_and_finds_other_variant(tmp_path):
    plain = str(tmp_path / "e.csv")
    assert resolve_path(plain) == plain  # nothing exists: unchanged
    with open_for_write(plain + ".gz") as f:
        f.write("x\n")
    assert resolve_path(plain) == plain + ".gz"
    assert resolve_path(plain + ".gz") == plain + ".gz"


def test_open_for_write_removes_stale_variant(tmp_path):
    plain = str(tmp_path / "e.csv")
    with open_for_write(plain) as f:
        f.write("old\n")
    with open_for_write(plain + ".gz") as f:
        f.write("new\n")
    assert not (tmp_path / "e.csv").exists()
    assert resolve_path(plain) == plain + ".gz"


def _write_graph(d, compress):
    rows = {
        "nodes.csv": [
            "haplotypeId:ID(HAPLOTYPE),name,loci:LABEL,frequency:DOUBLE[]",
            "0,A*01:01~B*08:01,AB,0.5",
            "1,A*01:01,A,0.5",
            "2,B*08:01,B,0.5",
        ],
        "top_links.csv": [
            ":START_ID(HAPLOTYPE),:END_ID(HAPLOTYPE),:TYPE",
            "1,0,TOP",
            "2,0,TOP",
        ],
        "edges.csv": [
            ":START_ID(HAPLOTYPE),:END_ID(HAPLOTYPE),CP:DOUBLE[],:TYPE",
            "1,0,1.0,CP",
            "2,0,1.0,CP",
        ],
    }
    for name, lines in rows.items():
        with open_for_write(output_path(str(d / name), compress)) as f:
            f.write("\n".join(lines) + "\n")


def _build(d):
    config = {"full_loci": "AB", "nodes_for_plan_A": False}
    g = Graph(config)
    # Same call shape as the imputation service: nodes, top_links, edges.
    g.build_graph(str(d / "nodes.csv"), str(d / "top_links.csv"), str(d / "edges.csv"))
    return g


def test_build_graph_identical_from_plain_and_gzip(tmp_path):
    plain, gz = tmp_path / "plain", tmp_path / "gz"
    plain.mkdir()
    gz.mkdir()
    _write_graph(plain, compress=False)
    _write_graph(gz, compress=True)
    assert not (gz / "nodes.csv").exists() and (gz / "nodes.csv.gz").exists()

    a, b = _build(plain), _build(gz)
    assert len(a.Vertices) == 3
    assert np.array_equal(a.Vertices, b.Vertices)
    assert len(a.Edges) > 0
    assert np.array_equal(a.Edges, b.Edges)
    assert np.array_equal(a.Whole_Edges, b.Whole_Edges)
    assert np.array_equal(a.Neighbors_start, b.Neighbors_start)
    assert a.Vertices_attributes == b.Vertices_attributes
