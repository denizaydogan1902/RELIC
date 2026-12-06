"""BANC replication: type matching, compartment partition and metric-4 arithmetic."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.replicate import (
    banc_metric4,
    banc_population,
    resolve_banc_type,
)


def _meta() -> pd.DataFrame:
    """Three PNs plus downstream LH, KC and 'other' partners, BANC-style columns."""
    rows = [
        # root_id, cell_type, cell_class, fafb_cell_type
        (1, "DL4_adPN", "ALPN", "DL4_adPN"),
        (2, "DM2_lPN", "ALPN", "DM2_lPN"),
        (3, "DA1_adPN", "ALPN", "DA1_adPN"),
        (10, "LHAV1a1", "", "LHAV1a1"),
        (11, "LHAV2b10", "", "LHAV2b10"),
        (20, "KCab", "Kenyon_Cell", "KCab"),
        (21, "KCg-m", "Kenyon_Cell", "KCg-m"),
        (30, "MBON01", "MBON", "MBON01"),
        (40, "ORN_DL4", "ALON", "ORN_DL4"),
    ]
    return pd.DataFrame(rows, columns=["root_id", "cell_type", "cell_class", "fafb_cell_type"]).set_index(
        "root_id", drop=False
    )


def _edges() -> pd.DataFrame:
    # DL4_adPN: 60 to LH, 20 to KC, 20 to MBON -> LH share 0.6 of (60+20+20)
    # DM2_lPN: 10 to LH, 40 to KC -> LH share 0.2
    # DA1_adPN: 5 to LH only -> LH share 1.0
    rows = [
        (1, 10, 40),
        (1, 11, 20),
        (1, 20, 10),
        (1, 21, 10),
        (1, 30, 20),
        (2, 10, 10),
        (2, 20, 40),
        (3, 11, 5),
    ]
    return pd.DataFrame(rows, columns=["pre", "post", "syn"])


def test_resolve_banc_type_prefers_fafb_mapping():
    ids, column = resolve_banc_type(_meta(), "DL4_adPN")
    assert column == "fafb_cell_type"
    assert ids.tolist() == [1]


def test_resolve_banc_type_missing_returns_empty():
    ids, column = resolve_banc_type(_meta(), "NOPE_adPN")
    assert ids.size == 0 and column == ""


def test_banc_metric4_shares_use_third_order_denominator():
    result = banc_metric4(_meta(), _edges(), "DL4_adPN", resamples=200)
    assert result["n_pn"] == 1
    assert result["total_out"] == 100
    assert result["LH_syn"] == 60 and result["KC_syn"] == 20
    assert result["lh_share"] == pytest.approx(0.6)
    assert result["kc_share"] == pytest.approx(0.2)


def test_banc_population_ranks_the_two_channels():
    population = banc_population(_meta(), _edges())
    assert set(population.index) == {"DL4_adPN", "DM2_lPN", "DA1_adPN"}
    assert population.loc["DA1_adPN", "lh_share"] == pytest.approx(1.0)
    assert int(population.loc["DL4_adPN", "rank_lh_share"]) == 2
    assert int(population.loc["DM2_lPN", "rank_lh_share"]) == 3
    # Neuron counts come from the metadata even when a type has no edges.
    assert population["n_pn"].sum() == 3


def test_banc_metric4_reports_missing_edges_instead_of_zero():
    meta = _meta()
    empty = pd.DataFrame({"pre": [999], "post": [10], "syn": [1]})
    result = banc_metric4(meta, empty, "DM2_lPN", resamples=10)
    assert result["total_out"] == 0
    assert np.isnan(result["lh_share"])
    assert "no outgoing edges" in result["note"]
