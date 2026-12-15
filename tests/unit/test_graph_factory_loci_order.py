"""Tests that graph_factory builds loci maps in alphabetical order.

Imputation.gl2haps sorts each input haplotype's alleles alphabetically before
looking it up, so graph node names must use alphabetical locus order. HFX
bundles list loci in their own order (e.g. A,C,B,DRB1,DQB1,DPB1); a positional
map from that order produced node names like A~C~B~... that no lookup could
hit, so every such input fell through to plan C.
"""

from graph_factory import alphabetical_loci_map
from graph_generation.generate_neo4j_multi_hpf import make_allele_list


def test_six_locus_hfx_order_becomes_alphabetical():
    loci_map = alphabetical_loci_map(["A", "C", "B", "DRB1", "DQB1", "DPB1"])
    assert loci_map == {
        "A": 1,
        "B": 2,
        "C": 3,
        "DPB1": 4,
        "DQB1": 5,
        "DRB1": 6,
    }


def test_drb345_share_one_alphabetical_slot():
    # 9-locus HFX order
    loci = ["A", "C", "B", "DRB3", "DRB4", "DRB5", "DRB1", "DQA1", "DQB1"]
    loci += ["DPA1", "DPB1"]
    loci_map = alphabetical_loci_map(loci)
    assert [loci_map[x] for x in ("A", "B", "C", "DPA1", "DPB1")] == [1, 2, 3, 4, 5]
    assert [loci_map[x] for x in ("DQA1", "DQB1", "DRB1")] == [6, 7, 8]
    for locus in ("DRB3", "DRB4", "DRB5", "DRBX"):
        assert loci_map[locus] == 9
    assert len(set(loci_map.values())) == 9


def test_node_name_matches_sorted_lookup_key():
    """Generator node name == the key gl2haps builds from sorted alleles."""
    hfx_hap = "A*01:01~C*07:01~B*08:01~DRB1*03:01~DQB1*02:01~DPB1*04:01"
    loci_map = alphabetical_loci_map(["A", "C", "B", "DRB1", "DQB1", "DPB1"])
    node_name = "~".join(make_allele_list(hfx_hap, loci_map, 6))
    lookup_key = "~".join(sorted(hfx_hap.split("~")))
    assert node_name == lookup_key


def test_drb345_allele_sorts_into_its_slot():
    hfx_hap = "A*01:01~B*08:01~DRB4*01:03~DRB1*04:01"
    loci_map = alphabetical_loci_map(["A", "B", "DRB3", "DRB4", "DRB5", "DRB1"])
    node_name = "~".join(make_allele_list(hfx_hap, loci_map, 4))
    assert node_name == "~".join(sorted(hfx_hap.split("~")))
