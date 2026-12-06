"""§12: read-out exclusion, convergence statistics and dormancy percentiles."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.protection import (
    dormancy_summary,
    dormancy_table,
    lh_response_change,
    lh_target_ids,
    pn_cost_table,
)


def _annotations() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "root_id": [1, 2, 3, 4, 5, 6],
            "cell_type": ["DL4_adPN", "DM2_lPN", "LHAV1a1", "LHAV2b10", "KCab", "ORN_DL4"],
            "cell_class": ["ALPN", "ALPN", "", "", "Kenyon_Cell", "ALON"],
        }
    ).set_index("root_id", drop=False)


def _connections() -> pd.DataFrame:
    return pd.DataFrame(
        [
            (1, 3, 100),
            (1, 4, 50),
            (1, 5, 50),
            (2, 5, 100),
            (2, 3, 10),
            (6, 1, 400),
        ],
        columns=["pre", "post", "syn"],
    )


def _rates(values: dict[int, float]) -> pd.DataFrame:
    rows = [{"root_id": k, "population": "LH", "rate_hz": v} for k, v in values.items()]
    rows.append({"root_id": 99, "population": "PN", "rate_hz": 10.0})
    return pd.DataFrame(rows)


def test_lh_target_ids_returns_only_named_types():
    assert lh_target_ids(_annotations()).tolist() == [3, 4]


def test_lh_response_change_ignores_silenced_cells():
    # Silenced cells drop to zero trivially; excluding them leaves the rest unchanged.
    baseline = _rates({3: 20.0, 4: 10.0, 5: 10.0})
    ablated = _rates({3: 0.0, 4: 0.0, 5: 10.0})
    assert lh_response_change(baseline, ablated, exclude=[3, 4]) == pytest.approx(0.0)
    # Without the exclusion the same ablation looks dramatic.
    assert lh_response_change(baseline, ablated) == pytest.approx(0.75)


def test_pn_cost_table_counts_every_partner():
    table = pn_cost_table(_annotations(), _connections())
    assert table.loc["DL4_adPN", "total_out"] == 200
    assert table.loc["DM2_lPN", "total_out"] == 110
    assert int(table.loc["DL4_adPN", "rank_total_out"]) == 1
    # Only PN types appear; ORN_DL4 must not.
    assert "ORN_DL4" not in table.index


def test_dormancy_percentiles_run_low_to_high():
    cost = pn_cost_table(_annotations(), _connections())
    basal = pd.Series({"DL4_adPN": 40.0, "DM2_lPN": 45.0})
    table = dormancy_table(_annotations(), _connections(), basal_hz=basal)
    summary = dormancy_summary(table, "DM2_lPN")
    assert summary["percentile_total_out"] == pytest.approx(0.0)  # lowest volume
    assert summary["percentile_basal_hz"] == pytest.approx(1.0)  # highest basal rate
    assert summary["total_out"] == cost.loc["DM2_lPN", "total_out"]
