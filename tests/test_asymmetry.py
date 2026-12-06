from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.annotations import assign_neurotransmitter
from flywire_atavism.circuits import (
    add_population_ranks,
    bootstrap_compartment_shares,
    compartment_partners,
    extract_circuit,
    label_compartments,
    pn_output_edges,
    pn_output_table,
)
from flywire_atavism.config import CIRCUITS
from flywire_atavism.connectivity import aggregate_connections


@pytest.fixture
def prepared(annotations, connections):
    ann = assign_neurotransmitter(annotations)
    conn = aggregate_connections(connections)
    return ann, conn


def test_label_compartments_by_type_and_class(prepared):
    ann, _ = prepared
    labels = label_compartments(ann["cell_type"], ann["cell_class"])
    assert labels.loc[401] == "LH"  # LHN, no LH cell_class
    assert labels.loc[402] == "LH"  # LHAV1a1
    assert labels.loc[403] == "KC"  # Kenyon_Cell class
    assert labels.loc[201] == "PN"
    assert labels.loc[101] == "ORN"


def test_pn_output_table_dl4_shares(prepared):
    ann, conn = prepared
    table = pn_output_table(ann, conn)
    row = table.loc["DL4_adPN"]
    # 201 -> LHAV1a1 20 + LHN 10; 201 -> KCab 8.
    assert int(row["LH"]) == 30
    assert int(row["KC"]) == 8
    assert int(row["total_out"]) == 38
    assert int(row["PN"]) == 0 and int(row["ORN"]) == 0
    assert row["lh_share"] == pytest.approx(30 / 38)
    assert row["kc_share"] == pytest.approx(8 / 38)
    assert row["delta_lh_kc"] == pytest.approx(22 / 38)
    assert int(row["n_lh_types"]) == 2
    assert int(row["n_kc_types"]) == 1
    assert int(row["n_pn"]) == 1


def test_population_ranks_place_dl4_first(prepared):
    ann, conn = prepared
    table = add_population_ranks(pn_output_table(ann, conn))
    assert int(table.loc["DL4_adPN", "rank_lh_share"]) == 1
    assert int(table.loc["DA1_adPN", "rank_lh_share"]) == 2
    assert table.loc["DL4_adPN", "percentile_lh_share"] == pytest.approx(1.0)
    assert table.loc["DM2_lPN", "percentile_lh_share"] == pytest.approx(0.0)


def test_bootstrap_interval_brackets_estimate_and_is_seeded(prepared):
    ann, conn = prepared
    edges = pn_output_edges(ann, conn)
    sub = edges[edges["pre_type"] == "DL4_adPN"]
    first = bootstrap_compartment_shares(sub, resamples=200, seed=7)
    second = bootstrap_compartment_shares(sub, resamples=200, seed=7)
    assert first["lh_share"] == second["lh_share"]
    assert first["lh_share"]["estimate"] == pytest.approx(30 / 38)
    assert first["lh_share"]["lo"] <= first["lh_share"]["estimate"] <= first["lh_share"]["hi"]
    assert first["lh_share"]["hi"] <= 1.0
    assert first["n_synapses"] == 38


def test_bootstrap_rejects_empty_output(prepared):
    ann, conn = prepared
    edges = pn_output_edges(ann, conn)
    with pytest.raises(ValueError, match="no third-order output"):
        bootstrap_compartment_shares(edges.iloc[0:0])


def test_compartment_partners_threshold(prepared):
    ann, conn = prepared
    partners = compartment_partners(ann, conn, ("DL4_adPN",), compartment="LH", min_synapses=5)
    assert list(partners["post_type"]) == ["LHAV1a1", "LHN"]
    assert list(partners["syn"]) == [20, 10]
    strict = compartment_partners(ann, conn, ("DL4_adPN",), compartment="LH", min_synapses=15)
    assert list(strict["post_type"]) == ["LHAV1a1"]


def test_dm2_circuit_spec_resolves_without_adpn(prepared):
    ann, conn = prepared
    spec = CIRCUITS["dm2_food"]
    assert spec.source == ("ORN_DM2",)
    assert spec.targets == ("DM2_lPN",)
    circuit = extract_circuit(spec, ann, conn, normalise=None)
    assert list(circuit.groups["source"]) == [404]
    assert list(circuit.groups["target"]) == [405]
    assert circuit.matrix.nnz == 1
    assert circuit.matrix.data[0] > 0
