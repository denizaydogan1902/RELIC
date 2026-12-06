from __future__ import annotations

import numpy as np
import pytest

from flywire_atavism.connectivity import (
    aggregate_connections,
    edge_weights,
    induced_edges,
    matrix_report,
    to_sparse,
)


def test_aggregate_sums_neuropil_rows(connections):
    agg = aggregate_connections(connections)
    pair = agg[(agg["pre"] == 101) & (agg["post"] == 201)]
    assert len(pair) == 1
    assert int(pair["syn"].iloc[0]) == 30


def test_edge_weights_are_log1p(connections):
    agg = aggregate_connections(connections)
    weighted = edge_weights(agg)
    assert weighted.loc[weighted["syn"] == 30, "w"].iloc[0] == pytest.approx(np.log1p(30))


def test_presynaptic_normalisation_keeps_row_sums_at_one(connections):
    weighted = edge_weights(aggregate_connections(connections), normalise="presynaptic")
    totals = weighted.groupby("pre")["w"].sum()
    assert np.allclose(totals.to_numpy(), 1.0)


def test_unknown_normalisation_mode_raises(connections):
    with pytest.raises(ValueError):
        edge_weights(connections, normalise="l2")


def test_to_sparse_applies_presynaptic_sign(connections):
    agg = edge_weights(aggregate_connections(connections))
    ids = np.array([101, 201, 401])
    sign = __import__("pandas").Series({101: 1, 201: -1, 401: 0})
    matrix = to_sparse(induced_edges(agg, ids), ids, sign_by_pre=sign)
    assert matrix[0, 1] > 0  # 101 -> 201, presynaptic +
    assert matrix[1, 2] < 0  # 201 -> 401, presynaptic -
    assert matrix[2, 0] == 0  # 401 has sign 0, edge absent anyway


def test_to_sparse_rejects_outside_ids(connections):
    agg = edge_weights(aggregate_connections(connections))
    with pytest.raises(ValueError, match="outside the supplied id set"):
        to_sparse(agg, np.array([101, 201]))


def test_induced_edges_keeps_both_endpoints(connections):
    keep = induced_edges(connections, np.array([101, 201]))
    assert set(keep["pre"]).issubset({101, 201})
    assert set(keep["post"]).issubset({101, 201})
    # the two neuropil-split 101->201 rows survive unaggregated
    assert len(keep) == 2


def test_matrix_report_counts(connections):
    agg = edge_weights(aggregate_connections(connections))
    ids = np.array([101, 102, 201, 401])
    report = matrix_report(to_sparse(induced_edges(agg, ids), ids))
    assert report["n"] == 4
    assert report["nnz"] == 3
    # without sign_by_pre every stored weight is positive
    assert report["n_excitatory"] == 3
    assert report["n_inhibitory"] == 0
