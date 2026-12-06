"""Synthetic fixtures that mimic the release schema, so unit tests never need the 852 MB file."""

from __future__ import annotations

import pandas as pd
import pytest


@pytest.fixture
def annotations() -> pd.DataFrame:
    """A minimal antennal-lobe circuit plus one LH and one Kenyon cell target.

    The ORN rows carry a deliberately wrong ``top_nt`` (serotonin) with empty ``known_nt``
    in one case, mirroring the real release artefact described in PREREGISTRATION.md §4.
    ``405`` is the DM2 food-channel PN; ``403`` carries the Kenyon-cell class that metric 4
    needs for the MB branch.
    """
    rows = [
        # root_id, cell_type, class, supertype, top_nt, top_nt_conf, known_nt, side
        (101, "ORN_DL4", "sensory", "ORN_DL4", "serotonin", 0.9, "acetylcholine", "left"),
        (102, "ORN_DL4", "sensory", "ORN_DL4", "serotonin", 0.8, "", "right"),
        (201, "DL4_adPN", "central", "DL4_adPN", "acetylcholine", 0.95, "", "left"),
        (301, "DA1_adPN", "central", "DA1_adPN", "acetylcholine", 0.99, "acetylcholine", "left"),
        (401, "LHN", "central", "LHN", "gaba", 0.7, "", "left"),
        (402, "LHAV1a1", "central", "LHAV1a1", "acetylcholine", 0.9, "", "left"),
        (403, "KCab", "central", "KCab", "acetylcholine", 0.9, "", "left"),
        (404, "ORN_DM2", "sensory", "ORN_DM2", "acetylcholine", 0.9, "", "left"),
        (405, "DM2_lPN", "central", "DM2_lPN", "acetylcholine", 0.9, "", "left"),
    ]
    df = pd.DataFrame(
        rows,
        columns=[
            "root_id",
            "cell_type",
            "cell_class",
            "supertype",
            "top_nt",
            "top_nt_conf",
            "known_nt",
            "side",
        ],
    )
    for column in ("super_class", "cell_sub_class", "hemibrain_type", "known_nt_source", "status"):
        df[column] = ""
    df.loc[
        df["cell_type"].isin(["ORN_DL4", "DL4_adPN", "DA1_adPN", "DM2_lPN"]), "hemibrain_type"
    ] = df["cell_type"]
    df.loc[df["cell_type"] == "KCab", "cell_class"] = "Kenyon_Cell"
    df.loc[df["cell_type"] == "KCab", "super_class"] = "central"
    df.loc[df["cell_type"] == "KCab", "cell_sub_class"] = "Kenyon_Cell"
    return df.set_index("root_id", drop=False).sort_index()


@pytest.fixture
def connections() -> pd.DataFrame:
    """Neuropil-split rows: (101->201) appears twice and must be summed to 30 synapses."""
    rows = [
        (101, 201, 12, "ACHE"),
        (101, 201, 18, "ACHE"),
        (102, 201, 20, "ACHE"),
        (201, 401, 7, "GABA"),
        (201, 401, 3, "GABA"),
        (201, 402, 20, "ACHE"),
        (201, 403, 8, "ACHE"),
        (301, 401, 100, "ACHE"),
        (301, 402, 6, "ACHE"),
        (301, 403, 40, "ACHE"),
        (404, 405, 20, "ACHE"),
        (405, 402, 5, "ACHE"),
        (405, 403, 30, "ACHE"),
    ]
    return pd.DataFrame(rows, columns=["pre", "post", "syn", "nt"])
