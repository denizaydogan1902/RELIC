"""Sprint 5: larval metric 4 arithmetic on a synthetic connectome."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.larva_adult import larva_compartments, larva_metric4


def _neurons() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "id": [1, 2, 3, 4, 5],
            "celltype": ["PN", "KC", "LHN", "PN", ""],
            "annotation": [
                "1a PN; uPN; olfactory 2nd_order PN",
                "KC",
                "LHN",
                "gustatory-external 2nd_order PN",
                "olfactory",
            ],
        }
    ).set_index("id")


def _matrix() -> pd.DataFrame:
    # rows = presynaptic, columns = postsynaptic
    return pd.DataFrame(
        [[20.0, 60.0, 20.0, 0.0], [100.0, 0.0, 0.0, 0.0]],
        index=pd.Index([1, 4], name="pre"),
        columns=[2, 3, 4, 5],
    )


def test_compartments_map_larval_celltypes():
    labels = larva_compartments(_neurons(), pd.Series([2, 3, 4, 5]))
    assert list(labels) == ["KC", "LH", "PN", "other"]


def test_larva_metric4_uses_olfactory_pns_only_by_default():
    result = larva_metric4(_neurons(), _matrix())
    assert result["n_pn"] == 1
    # 60 LH / (60 LH + 20 KC + 0 other); the PN->PN 20 is excluded from the denominator
    assert result["lh_share"] == pytest.approx(60 / 80)
    assert result["kc_share"] == pytest.approx(20 / 80)
    assert result["PN_syn"] == 20
    assert result["lh_kc_ratio"] == pytest.approx(3.0)


def test_larva_metric4_can_include_all_second_order_neurons():
    result = larva_metric4(_neurons(), _matrix(), olfactory_only=False)
    assert result["n_pn"] == 2
    # adding the gustatory PN (100 KC, no LH) drags the LH share down sharply
    assert result["lh_share"] == pytest.approx(60 / 180)


def test_larva_metric4_reports_annotation_coverage():
    result = larva_metric4(_neurons(), _matrix())
    assert result["n_targets"] == 4
    assert result["n_annotated_targets"] == 3  # id 5 has no celltype and lands in 'other'
    assert np.isfinite(result["other_share"])
