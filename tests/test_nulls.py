from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.nulls import (
    clears_all_nulls,
    lh_share,
    null_metric4,
    null_orn_rewire,
    null_stimulus_labels,
    orn_output_matrix,
    pvalue,
)


@pytest.fixture
def edges():
    return pd.DataFrame(
        {
            "pre_type": ["DL4_adPN"] * 4 + ["DM2_lPN"] * 4,
            "post": list(range(8)),
            "syn": [100, 50, 10, 40, 20, 30, 40, 10],
            "compartment": ["LH", "LH", "KC", "other", "KC", "KC", "LH", "other"],
        }
    )


def test_lh_share_excludes_pn_outputs(edges):
    # DL4: LH = 150, total third-order = 150 + 10 + 40 = 200.
    assert lh_share(edges, "DL4_adPN") == pytest.approx(150 / 200)


def test_pvalue_counts_observed():
    null = np.array([1.0, 2.0, 3.0])
    assert pvalue(5.0, null) == pytest.approx(1 / 4)
    assert pvalue(0.0, null) == pytest.approx(1.0)


def test_clears_all_nulls_requires_every_null():
    strong = np.zeros(100)
    weak = np.full(100, 10.0)
    assert clears_all_nulls(5.0, {"a": strong, "b": strong})["clears_all"]
    verdict = clears_all_nulls(5.0, {"a": strong, "b": weak})
    assert verdict["clears_all"] is False
    assert verdict["a"]["passes"] and not verdict["b"]["passes"]


def test_label_shuffle_reproducible():
    values = np.arange(10, dtype="float64")
    a = null_stimulus_labels(values, n_target=3, n_control=2, reps=50, seed=3)
    b = null_stimulus_labels(values, n_target=3, n_control=2, reps=50, seed=3)
    assert np.allclose(a, b)
    assert a.shape == (50,)


def test_label_shuffle_rejects_oversized_sets():
    with pytest.raises(ValueError, match="exceed"):
        null_stimulus_labels(np.zeros(3), n_target=2, n_control=2)


def test_orn_output_matrix(annotations, connections):
    from flywire_atavism.annotations import assign_neurotransmitter

    ann = assign_neurotransmitter(annotations)
    table = orn_output_matrix(ann, connections)
    dl4 = table[table["post_type"] == "DL4_adPN"].set_index("pre_type")["syn"]
    assert dl4["ORN_DL4"] == 50  # 101 -> 201 (30) + 102 -> 201 (20)


def test_orn_rewire_returns_fraction(annotations, connections):
    from flywire_atavism.annotations import assign_neurotransmitter

    ann = assign_neurotransmitter(annotations)
    draws = null_orn_rewire(ann, connections, pn_type="DL4_adPN", reps=5, n_swaps_factor=2)
    assert draws.shape == (5,)
    assert np.all((draws >= -0.001) & (draws <= 1.001))
