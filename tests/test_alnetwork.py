from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.alnetwork import (
    ALNetwork,
    build_al_network,
    run_lif,
    select_readout_types,
    stimulus_rates,
)
from flywire_atavism.annotations import assign_neurotransmitter
from flywire_atavism.connectivity import aggregate_connections


@pytest.fixture
def prepared(annotations, connections):
    ann = assign_neurotransmitter(annotations)
    return ann, aggregate_connections(connections)


@pytest.fixture
def network(prepared):
    ann, conn = prepared
    return build_al_network(
        ann,
        conn,
        lh_types=["LHAV1a1", "LHN"],
        kc_ids=np.array([403], dtype="int64"),
        min_synapses=5,
        weight_scale=1.0,  # Shiu's literal 0.275 mV per synapse
    )


def test_populations_and_indices(network):
    assert network.n_neurons == 9
    assert network.populations == {"ORN": 3, "PN": 3, "LH": 2, "KC": 1}
    assert set(network.indices("ORN")) == {0, 1, 7}
    assert list(network.type_indices("LHAV1a1")) == [5]


def test_edges_carry_shiu_weights(network):
    edge = network.edges[
        (network.edges["pre_index"] == 0) & (network.edges["post_population"] == "PN")
    ].iloc[0]
    assert edge["syn"] == 30
    assert edge["w"] == pytest.approx(30 * 0.275)


def test_modulatory_presynaptic_neurons_are_dropped(network):
    # 102 has no known transmitter and a modulatory prediction -> sign 0 -> no edge.
    root_by_index = network.neurons.set_index("index")["root_id"]
    pre_roots = set(root_by_index.reindex(network.edges["pre_index"]).dropna())
    assert 102 not in pre_roots


def test_orns_are_never_postsynaptic(network):
    assert "ORN" not in set(network.edges["post_population"])


def test_stimulus_rates_only_fill_orns(network):
    rates = stimulus_rates(network, pd.Series({"DL4": 150.0, "DM2": 75.0}))
    assert rates[network.indices("ORN")].tolist() == [150.0, 150.0, 75.0]
    assert rates[network.indices("PN")].sum() == 0


def test_lif_runs_and_responds_to_drive(network):
    rates = stimulus_rates(network, pd.Series({"DL4": 150.0}))
    result = run_lif(
        network, rates, duration_ms=120.0, drive_start_ms=10.0, drive_stop_ms=80.0, seed=1
    )
    assert len(result) == network.n_neurons - 3
    assert (result["n_spikes"] >= 0).all()
    pn = result[result["population"] == "PN"]
    assert pn["rate_hz"].max() > 0


def test_lif_is_silent_without_drive(network):
    rates = np.zeros(network.n_neurons)
    result = run_lif(
        network, rates, duration_ms=80.0, drive_start_ms=10.0, drive_stop_ms=60.0, seed=1
    )
    assert result["n_spikes"].sum() == 0


def test_select_readout_types_returns_lh_and_kc(prepared):
    ann, conn = prepared
    lh, kc = select_readout_types(ann, conn, lh_types_per_circuit=5, kc_neurons=5)
    assert "LHAV1a1" in lh and "LHN" in lh
    assert 403 in set(int(i) for i in kc)


def test_rate_length_is_validated(network):
    with pytest.raises(ValueError, match="one entry per neuron"):
        run_lif(network, np.zeros(3), duration_ms=20.0)
