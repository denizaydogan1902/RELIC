"""Sprint 5: tree geometry, Fitch parsimony, GLS ancestral states, signal statistics."""

from __future__ import annotations

import numpy as np
import pytest

from flywire_atavism.config import DIVERGENCE_MY
from flywire_atavism.phylogeny import (
    ancestral_state,
    blomberg_k,
    build_tree,
    character_matrix,
    fitch_parsimony,
    ou_band,
    pagels_lambda,
    tree_geometry,
)


def test_tree_geometry_distances():
    tree = build_tree()
    root_dist, path, mrca = tree_geometry(tree)
    split = DIVERGENCE_MY["mel_sim_sech"]
    half = DIVERGENCE_MY["sim_sech"] / 2
    # All tips sit at the same height above the root.
    assert all(abs(d - split) < 1e-9 for d in root_dist.values())
    # Tips are ordered by SPECIES: mel, sim, sech. Path length is twice the split age
    # because both lineages have been accumulating change since the root.
    assert path[1, 2] == pytest.approx(2 * half)  # sim - sech
    assert path[0, 1] == pytest.approx(2 * split)  # mel - sim, through the root
    assert mrca[0, 0] == pytest.approx(split)  # own depth
    assert mrca[1, 2] == pytest.approx(split - half)  # sim/sech ancestor


def test_fitch_parsimony_one_change_at_the_ancestor():
    tree = build_tree()
    # mel and sim identical, sech different -> exactly one step, root unambiguous.
    result = fitch_parsimony(tree, {"mel": 0, "sim": 0, "sech": 1})
    assert result.steps == 1
    assert result.ancestral_state("root") == "0"


def test_fitch_parsimony_ambiguous_root_when_states_are_split():
    tree = build_tree()
    result = fitch_parsimony(tree, {"mel": 0, "sim": 1, "sech": 1})
    assert result.steps == 1
    assert "|" in result.ancestral_state("root")


def test_fitch_parsimony_tolerates_missing_tip():
    tree = build_tree()
    result = fitch_parsimony(tree, {"mel": 0, "sim": 0, "sech": np.nan})
    assert result.steps == 0
    assert result.ancestral_state("root") == "0"


def test_ancestral_state_is_precision_weighted_not_a_plain_mean():
    # The sisters' values are correlated, so their agreement carries less independent
    # information than the outgroup's value: BM-GLS therefore leans towards mel (10).
    est = ancestral_state(
        {"mel": 10.0, "sim": 20.0, "sech": 20.0},
        {"mel": 0.1, "sim": 0.1, "sech": 0.1},
        trait="toy",
        model="BM",
    )
    assert 10.0 < est.root < 16.67
    lo, hi = est.interval()
    assert lo < est.root < hi
    # As OU strength grows the phylogeny stops mattering and the estimate converges on the
    # plain mean, which is what makes the OU band a useful sensitivity check.
    flat = ancestral_state(
        {"mel": 10.0, "sim": 20.0, "sech": 20.0},
        {"mel": 0.1, "sim": 0.1, "sech": 0.1},
        trait="toy",
        model="OU",
        alpha=50.0,
    )
    assert flat.root == pytest.approx(16.67, abs=0.05)


def test_ancestral_state_needs_three_tips():
    with pytest.raises(ValueError, match="all three"):
        ancestral_state({"mel": 1.0, "sim": 2.0}, trait="toy")


def test_ou_band_is_bounded_by_the_tip_range():
    values = {"mel": 10.0, "sim": 20.0, "sech": 30.0}
    band = ou_band(values, {"mel": 1.0, "sim": 1.0, "sech": 1.0}, trait="toy")
    assert len(band) == 5
    assert band["root"].between(10, 30).all()


def test_signal_statistics_are_computed_and_flagged():
    values = {s: float(character_matrix().loc[s, "dm2_glomerulus_volume_um3"]) for s in ("mel", "sim", "sech")}
    lam = pagels_lambda(values, trait="dm2")
    assert 0.0 <= lam["lambda"] <= 1.0
    assert lam["interpretable"] is False
    assert len(lam["profile"]) == 51

    k = blomberg_k(values, trait="dm2", n_permutations=50, n_simulations=100)
    assert np.isfinite(k["k"])
    assert k["n_distinct_permutations"] >= 1
    assert k["interpretable"] is False


def test_character_matrix_keeps_missing_values_visible():
    matrix = character_matrix()
    assert list(matrix.index) == ["mel", "sim", "sech"]
    # The escape-channel receptor character has no cross-species data at all.
    assert matrix["or49a_or85f_osn_relative"].isna().all()
    # DM2 PN number is conserved and therefore has zero measurement spread.
    assert matrix["dm2_pn_count"].nunique() == 1
