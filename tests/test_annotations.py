from __future__ import annotations

import numpy as np
import pytest

from flywire_atavism.annotations import assign_neurotransmitter, resolve_group


def test_known_nt_wins_over_top_nt(annotations):
    out = assign_neurotransmitter(annotations)
    assert out.loc[101, "nt"] == "acetylcholine"
    assert out.loc[101, "nt_source"] == "known_nt"
    assert out.loc[101, "sign"] == 1


def test_top_nt_used_when_known_missing(annotations):
    out = assign_neurotransmitter(annotations)
    # 102: no known_nt, top_nt is the (real-data) serotonin artefact -> modulatory, sign 0.
    assert out.loc[102, "nt_source"] == "top_nt"
    assert out.loc[102, "nt"] == "serotonin"
    assert out.loc[102, "sign"] == 0
    assert bool(out.loc[102, "modulatory"])
    assert out.loc[101, "nt_all"] == "acetylcholine"


def test_multi_transmitter_string_keeps_fast_transmitter(annotations):
    annotations = annotations.copy()
    annotations.loc[101, "known_nt"] = "acetylcholine, snpf"
    out = assign_neurotransmitter(annotations)
    assert out.loc[101, "nt"] == "acetylcholine"
    assert out.loc[101, "sign"] == 1
    assert out.loc[101, "nt_all"] == "acetylcholine, snpf"


def test_modulatory_only_string_stays_modulatory(annotations):
    annotations = annotations.copy()
    annotations.loc[301, "known_nt"] = "serotonin, octopamine"
    out = assign_neurotransmitter(annotations)
    assert out.loc[301, "nt"] == "serotonin"
    assert out.loc[301, "sign"] == 0


def test_inhibitory_sign(annotations):
    out = assign_neurotransmitter(annotations)
    assert out.loc[401, "sign"] == -1


def test_missing_transmitter_is_flagged_unresolved(annotations):
    annotations = annotations.copy()
    annotations.loc[401, "top_nt"] = ""
    out = assign_neurotransmitter(annotations)
    assert bool(out.loc[401, "nt_unresolved"])
    assert np.isnan(out.loc[401, "nt_conf"])
    assert out.loc[401, "sign"] == 0


def test_resolve_group_is_exact(annotations):
    ids = resolve_group(annotations, "ORN_DL4", column="cell_type")
    assert list(ids) == [101, 102]


def test_resolve_group_rejects_unknown_type(annotations):
    with pytest.raises(LookupError):
        resolve_group(annotations, "ORN_DL44", column="cell_type")


def test_resolve_group_can_be_non_strict(annotations):
    assert resolve_group(annotations, "nope", column="cell_type", strict=False).size == 0
