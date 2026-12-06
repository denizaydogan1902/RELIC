from __future__ import annotations

import pandas as pd
import pytest

from flywire_atavism.circuits import cognate_input_ranking


def _ann(rows):
    df = pd.DataFrame(rows, columns=["root_id", "cell_type"])
    df["super_class"] = "central"
    df["cell_class"] = ""
    df["cell_sub_class"] = ""
    df["supertype"] = ""
    df["hemibrain_type"] = ""
    df["top_nt"] = "acetylcholine"
    df["top_nt_conf"] = 0.9
    df["known_nt"] = "acetylcholine"
    df["known_nt_source"] = "test"
    df["side"] = "left"
    df["status"] = ""
    return df.set_index("root_id", drop=False).sort_index()


@pytest.fixture
def ranking_inputs():
    annotations = _ann(
        [
            (1, "ORN_DL4"),
            (2, "ORN_DA1"),
            (11, "DL4_adPN"),  # one PN
            (12, "DA1_adPN"),  # two PNs
            (13, "DA1_adPN"),
        ]
    )
    rows = [
        (1, 11, 10),
        (2, 12, 15),
        (2, 13, 15),
        # cross-glomerulus edge must be ignored by cognate pairing
        (1, 12, 500),
    ]
    connections = pd.DataFrame(rows, columns=["pre", "post", "syn"])
    return annotations, connections


def test_cognate_ranking_ignores_non_cognate_edges(ranking_inputs):
    annotations, connections = ranking_inputs
    ranking = cognate_input_ranking(annotations, connections).set_index("glomerulus")
    assert ranking.loc["DL4", "total_syn"] == 10
    assert ranking.loc["DA1", "total_syn"] == 30


def test_cognate_ranking_per_pn_normalisation(ranking_inputs):
    annotations, connections = ranking_inputs
    ranking = cognate_input_ranking(annotations, connections).set_index("glomerulus")
    assert ranking.loc["DL4", "n_pn"] == 1
    assert ranking.loc["DA1", "n_pn"] == 2
    assert ranking.loc["DL4", "syn_per_pn"] == pytest.approx(10)
    assert ranking.loc["DA1", "syn_per_pn"] == pytest.approx(15)


def test_cognate_ranking_orn_pn_metric(ranking_inputs):
    annotations, connections = ranking_inputs
    ranking = cognate_input_ranking(annotations, connections).set_index("glomerulus")
    # DL4: 1 ORN, 1 PN -> 10 per ORN-PN. DA1: 1 ORN, 2 PNs -> 15 per ORN-PN.
    assert ranking.loc["DL4", "n_orn"] == 1
    assert ranking.loc["DL4", "syn_per_orn_pn"] == pytest.approx(10)
    assert ranking.loc["DA1", "syn_per_orn_pn"] == pytest.approx(15)


def test_cognate_ranking_orders_strongest_first(ranking_inputs):
    annotations, connections = ranking_inputs
    ranking = cognate_input_ranking(annotations, connections)
    assert list(ranking["glomerulus"]) == ["DA1", "DL4"]
    assert list(ranking["rank_per_pn"]) == [1, 2]
    assert ranking.iloc[0]["percentile_per_pn"] == pytest.approx(1.0)
    assert ranking.iloc[1]["percentile_per_pn"] == pytest.approx(0.0)


def test_cognate_ranking_requires_orns():
    annotations = _ann([(11, "DL4_adPN")])
    with pytest.raises(LookupError, match="no ORN"):
        cognate_input_ranking(annotations, pd.DataFrame(columns=["pre", "post", "syn"]))
