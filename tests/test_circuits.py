from __future__ import annotations

import pytest

from flywire_atavism.annotations import assign_neurotransmitter
from flywire_atavism.circuits import circuit_summary, downstream_partners, extract_circuit
from flywire_atavism.config import CircuitSpec
from flywire_atavism.connectivity import aggregate_connections


@pytest.fixture
def spec() -> CircuitSpec:
    return CircuitSpec(name="test", source=("ORN_DL4",), targets=("DL4_adPN",))


@pytest.fixture
def circuit(annotations, connections, spec):
    ann = assign_neurotransmitter(annotations)
    return extract_circuit(spec, ann, aggregate_connections(connections)), ann


def test_circuit_groups_resolved(circuit):
    data, _ = circuit
    assert list(data.groups["source"]) == [101, 102]
    assert list(data.groups["target"]) == [201]
    assert list(data.ids) == [101, 102, 201]


def test_block_is_2x1_and_signed(circuit):
    data, _ = circuit
    block = data.block("source", "target").toarray().ravel()
    assert block.shape == (2,)
    # 101 is known cholinergic -> positive drive; 102 has a modulatory prediction and is
    # excluded from the fast pathway by the pre-registered sign policy.
    assert block[0] > 0
    assert block[1] == 0


def test_downstream_threshold_and_ranking(circuit, connections):
    data, _ = circuit
    partners = downstream_partners(data, connections, min_synapses=5)
    assert list(partners["root_id"]) == [402, 401, 403]
    assert list(partners["syn"]) == [20, 10, 8]


def test_downstream_threshold_excludes_weak_edges(circuit, connections):
    data, _ = circuit
    partners = downstream_partners(data, connections, min_synapses=21)
    assert partners.empty


def test_circuit_summary_flags_unresolved_nt(circuit):
    data, _ = circuit
    summary = circuit_summary(data).set_index("group")
    # 102 has no known_nt and a modulatory top_nt prediction -> unresolved for the fast path
    assert summary.loc["source", "n_neurons"] == 2
    assert "serotonin" in summary.loc["source", "nt_composition"]
