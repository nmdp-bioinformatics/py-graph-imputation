"""Tests for the guards that keep plan-C fallbacks from passing silently.

Background: a graph whose node names were not in alphabetical locus order
made every 4-6 locus request fall through to plan C, and the API returned
those results as status "ok". The service now refuses to load such a graph
and labels any plan-C response explicitly.
"""

import pytest

from imputation_service import (
    GraphLociOrderError,
    _used_plan_c,
    check_loci_order,
)

# --- load-time locus-order check ---------------------------------------------


def test_alphabetical_six_locus_map_passes():
    check_loci_order({"A": 1, "B": 2, "C": 3, "DPB1": 4, "DQB1": 5, "DRB1": 6})


def test_hfx_order_six_locus_map_is_rejected():
    with pytest.raises(GraphLociOrderError, match="A~C~B~DRB1~DQB1~DPB1"):
        check_loci_order({"A": 1, "C": 2, "B": 3, "DRB1": 4, "DQB1": 5, "DPB1": 6})


def test_shared_drb345_slot_after_drb1_passes():
    loci_map = {
        "A": 1,
        "B": 2,
        "C": 3,
        "DPA1": 4,
        "DPB1": 5,
        "DQA1": 6,
        "DQB1": 7,
        "DRB1": 8,
        "DRB3": 9,
        "DRB4": 9,
        "DRB5": 9,
        "DRBX": 9,
    }
    check_loci_order(loci_map)


def test_shared_drb345_slot_before_drb1_is_rejected():
    with pytest.raises(GraphLociOrderError):
        check_loci_order({"A": 1, "DRB3": 2, "DRB4": 2, "DRB1": 3})


def test_repo_configs_pass():
    # minimal-configuration.json and WMDA-minimal-configuration.json maps
    check_loci_order({"A": 1, "B": 2, "C": 3, "DQB1": 4, "DRB1": 5})


# --- per-request plan-C detection ---------------------------------------------


def test_plan_c_detected_from_unphased_pops():
    res_muugs = {"Haps": {"x": 1e-44}, "Pops": {"all_pops,all_pops": 1e-44}}
    assert _used_plan_c(res_muugs, None)


def test_plan_c_detected_from_phased_pops():
    res_haps = {"Haps": [], "Probs": [1e-44], "Pops": [["all_pops", "all_pops"]]}
    assert _used_plan_c(None, res_haps)


def test_normal_results_are_not_plan_c():
    res_muugs = {"Haps": {"x": 7e-4}, "Pops": {"CAU,CAU": 7e-4, "API,CAU": 3e-5}}
    res_haps = {"Haps": [], "Probs": [7e-4], "Pops": [["CAU", "CAU"]]}
    assert not _used_plan_c(res_muugs, res_haps)


def test_missing_results_are_not_plan_c():
    assert not _used_plan_c(None, None)
    assert not _used_plan_c({"Pops": {}}, {"Pops": []})
