from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.ablation import (
    pn_response_change,
    random_module,
    shared_ln_partners,
    silence,
)
from flywire_atavism.alnetwork import build_al_network, run_lif, stimulus_rates


@pytest.fixture
def ln_circuit():
    """Two ORN channels, three PNs, three LNs, and one LH + one KC target.

    LN 900 is shared (innervated by both ORN groups, innervates both PN types); 901 only
    sees channel A, 902 only projects to one PN.
    """
    rows = [
        (1, "ORN_A", "sensory"),
        (2, "ORN_B", "sensory"),
        (11, "A_adPN", "central"),
        (12, "B_lPN", "central"),
        (13, "C_adPN", "central"),
        (900, "LN1", "central"),
        (901, "LN2", "central"),
        (902, "LN3", "central"),
        (500, "LHAV1a1", "central"),
        (600, "KCab", "central"),
    ]
    ann = pd.DataFrame(rows, columns=["root_id", "cell_type", "cell_class"])
    ann["cell_class"] = ["", "", "ALPN", "ALPN", "ALPN", "ALLN", "ALLN", "ALLN", "", "Kenyon_Cell"]
    for col in ("super_class", "cell_sub_class", "supertype", "hemibrain_type", "top_nt", "known_nt", "known_nt_source", "side", "status"):
        ann[col] = ""
    ann["top_nt"] = "acetylcholine"
    ann["top_nt_conf"] = 0.9
    # The ablation tests exercise wiring, not transmitter resolution: everything is ACh.
    ann["sign"] = np.int8(1)
    ann["nt"] = "acetylcholine"

    syn = [
        (1, 11, 400), (2, 12, 400), (1, 900, 20), (2, 900, 20), (1, 901, 20),
        (900, 11, 10), (900, 12, 10), (900, 13, 10), (901, 11, 10), (902, 13, 10),
        (11, 500, 20), (12, 600, 20), (13, 500, 20),
    ]
    conn = pd.DataFrame(syn, columns=["pre", "post", "syn"])
    return ann.set_index("root_id", drop=False).sort_index(), conn


def test_shared_ln_detection_is_strict(ln_circuit):
    ann, conn = ln_circuit
    shared = shared_ln_partners(
        ann, conn, pn_types=("A_adPN", "B_lPN"), orn_types=("ORN_A", "ORN_B")
    )
    assert shared.tolist() == [900]


def test_silence_removes_only_outgoing_edges(ln_circuit):
    ann, conn = ln_circuit
    network = build_al_network(
        ann, conn, lh_types=["LHAV1a1"], kc_ids=np.array([600]), min_synapses=5
    )
    before = len(network.edges)
    silenced = silence(network, [900])
    assert len(silenced.edges) < before
    assert 900 not in set(
        silenced.neurons.set_index("index")["root_id"].reindex(silenced.edges["pre_index"])
    )


def test_random_module_excludes_targets(ln_circuit):
    ann, conn = ln_circuit
    network = build_al_network(
        ann, conn, lh_types=["LHAV1a1"], kc_ids=np.array([600]), min_synapses=5
    )
    picked = random_module(network, size=2, exclude=[900], seed=1)
    assert 900 not in picked.tolist()
    assert len(picked) == 2


def test_pn_response_change_is_zero_for_identical_runs():
    table = pd.DataFrame(
        {"root_id": [1, 2], "population": ["PN", "PN"], "rate_hz": [10.0, 20.0]}
    )
    assert pn_response_change(table, table.copy()) == pytest.approx(0.0)


def test_ablation_reduces_pn_response(ln_circuit):
    ann, conn = ln_circuit
    network = build_al_network(
        ann, conn, lh_types=["LHAV1a1"], kc_ids=np.array([600]), min_synapses=5
    )
    rates = stimulus_rates(network, pd.Series({"A": 100.0, "B": 100.0}))
    base = run_lif(network, rates, duration_ms=120.0, drive_start_ms=10.0, drive_stop_ms=80.0)
    ablated = run_lif(
        silence(network, [11, 12]), rates, duration_ms=120.0, drive_start_ms=10.0, drive_stop_ms=80.0
    )
    # Silencing both channel PNs must change the PN population response.
    assert pn_response_change(base, ablated) > 0
