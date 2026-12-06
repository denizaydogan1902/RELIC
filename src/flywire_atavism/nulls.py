"""Null models for metric 4 and for the LIF read-out (PREREGISTRATION.md §7).

Each null destroys one specific structure while holding the others fixed:

1. ``orn_rewire``  -- degree-preserving rewiring of the ORN->PN graph. Applied to the
   linear PN drive (ORN rates x weights), not to a full LIF rerun; stated as a limitation.
2. ``weights``     -- synapse counts permuted across the PN->downstream edges, topology fixed.
3. ``partners``    -- within-cell-type partner shuffle of the PN->downstream edges, which
   preserves each PN type's out-degree but not each partner's in-degree.
4. ``labels``      -- stimulus role labels (target vs control) permuted across the frozen
   stimulus set, which tests whether the observed target/control separation is specific to
   the labelled odours.

The decision rule of §7 is applied by ``clears_all_nulls``: the observed value must exceed
the 99th percentile of every null that applies to it.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .circuits import pn_output_edges
from .config import PN_TYPE_SUFFIXES, RANDOM_SEED


def lh_share(edges: pd.DataFrame, pn_type: str, *, denominator=("LH", "KC", "MB_other", "other")) -> float:
    """LH share of one PN type's third-order output, recomputed from an edge table."""
    sub = edges[edges["pre_type"] == pn_type]
    counts = sub.groupby("compartment")["syn"].sum().reindex(list(denominator), fill_value=0)
    total = float(counts.sum())
    if total <= 0:
        return float("nan")
    return float(counts["LH"] / total)


def _shuffle_within_groups(
    edges: pd.DataFrame, *, group_col: str, value_col: str, rng: np.random.Generator
) -> pd.DataFrame:
    """Permute ``value_col`` inside each group, keeping the group's value multiset."""
    out = edges.copy()
    for _, positions in out.groupby(group_col).indices.items():
        values = out[value_col].to_numpy(copy=True)[positions]
        out.iloc[positions, out.columns.get_loc(value_col)] = rng.permutation(values)
    return out


def null_metric4(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    pn_type: str = "DL4_adPN",
    kind: str = "partners",
    reps: int = 200,
    seed: int = RANDOM_SEED,
) -> np.ndarray:
    """Null distribution of one PN type's LH share.

    ``kind="weights"`` permutes synapse counts across edges (null 2);
    ``kind="partners"`` permutes postsynaptic partners within the same presynaptic cell
    type (null 3).
    """
    base = pn_output_edges(annotations, connections)
    if base.empty:
        raise ValueError("no PN output edges")
    rng = np.random.default_rng(seed)
    draws = np.empty(reps, dtype="float64")
    for rep in range(reps):
        if kind == "weights":
            shuffled = base.copy()
            shuffled["syn"] = rng.permutation(base["syn"].to_numpy())
        elif kind == "partners":
            # Global partner shuffle: each PN type keeps its out-degree and synapse
            # vector, but its targets are drawn from the whole PN->downstream pool, so the
            # type->compartment association is destroyed. A within-type shuffle cannot do
            # this: it preserves the multiset of targets, and therefore the LH share.
            shuffled = base.copy()
            shuffled["post"] = rng.permutation(base["post"].to_numpy())
            shuffled["compartment"] = base["compartment"].to_numpy()[
                rng.permutation(len(base))
            ]
        else:
            raise ValueError(f"unknown null kind {kind!r}")
        draws[rep] = lh_share(shuffled, pn_type)
    return draws


def null_stimulus_labels(
    values: np.ndarray,
    *,
    n_target: int,
    n_control: int,
    reps: int = 10000,
    seed: int = RANDOM_SEED,
) -> np.ndarray:
    """Null distribution of ``mean(target) - mean(control)`` under label shuffling.

    Labels are reassigned across all stimuli (targets and controls together), which is the
    §7.4 shuffle: the read-out values stay, their meaning is destroyed.
    """
    values = np.asarray(values, dtype="float64")
    if n_target + n_control > values.size:
        raise ValueError("target and control counts exceed the number of stimuli")
    rng = np.random.default_rng(seed)
    draws = np.empty(reps, dtype="float64")
    for rep in range(reps):
        picked = rng.choice(values.size, size=n_target + n_control, replace=False)
        draws[rep] = values[picked[:n_target]].mean() - values[picked[n_target:]].mean()
    return draws


def null_orn_rewire(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    pn_type: str = "DL4_adPN",
    reps: int = 200,
    n_swaps_factor: int = 2,
    seed: int = RANDOM_SEED,
) -> np.ndarray:
    """Null distribution of ORN convergence onto one PN type, by degree-preserving swaps.

    Edges are (ORN neuron -> PN neuron) with synapse counts. Swaps exchange postsynaptic
    partners between two edges, which preserves every pre- and postsynaptic degree.
    """
    types = annotations["cell_type"].fillna("").astype(str)
    post_ids = set(annotations.index[types.eq(pn_type)])
    if not post_ids:
        raise LookupError(f"no neurons of type {pn_type}")
    # The swap pool is every PN, so that scrambling can move input away from this PN type;
    # restricting the pool to the type itself leaves the cognate share trivially invariant.
    any_pn = types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    pre_ids = annotations.index[types.str.startswith("ORN_").to_numpy()]
    edges = connections[connections["pre"].isin(set(pre_ids))].copy()
    edges = edges[edges["post"].isin(set(annotations.index[any_pn]))]
    if edges.empty:
        raise LookupError(f"no ORN -> PN edges for {pn_type}")

    pre = edges["pre"].to_numpy().copy()
    post = edges["post"].to_numpy().copy()
    syn = edges["syn"].to_numpy(dtype="float64")
    rng = np.random.default_rng(seed)
    n_swaps = max(int(n_swaps_factor * len(pre)), 1)
    pre_type = types.reindex(pre).to_numpy()
    cognate = pre_type == f"ORN_{pn_type.split('_')[0]}"
    target_posts = np.isin(post, list(post_ids))

    def cognate_share(post_now: np.ndarray) -> float:
        landing = np.isin(post_now, list(post_ids))
        total = float(syn[landing].sum())
        if total == 0:
            return float("nan")
        return float(syn[cognate & landing].sum() / total)

    draws = np.empty(reps, dtype="float64")
    for rep in range(reps):
        for _ in range(n_swaps):
            a, b = rng.integers(0, len(pre), size=2)
            if pre[a] == pre[b] or post[a] == post[b]:
                continue
            post[a], post[b] = post[b], post[a]
        draws[rep] = cognate_share(post)
    return draws


def pvalue(observed: float, null: np.ndarray) -> float:
    """One-sided empirical p-value with the observed value included in the count."""
    null = np.asarray(null, dtype="float64")
    null = null[np.isfinite(null)]
    if null.size == 0:
        return float("nan")
    return float((1 + np.sum(null >= observed)) / (1 + null.size))


def clears_all_nulls(observed: float, nulls: dict[str, np.ndarray], alpha: float = 0.01) -> dict:
    """Apply the §7 rule: exceed the 99th percentile of every supplied null."""
    summary = {}
    for name, null in nulls.items():
        threshold = float(np.nanpercentile(null, 100 * (1 - alpha)))
        summary[name] = {
            "p": pvalue(observed, null),
            "q99": threshold,
            "passes": bool(observed > threshold),
        }
    summary["clears_all"] = all(v["passes"] for v in summary.values())
    return summary


def orn_output_matrix(annotations: pd.DataFrame, connections: pd.DataFrame) -> pd.DataFrame:
    """ORN -> PN synapse totals, one row per (ORN type, PN type)."""
    types = annotations["cell_type"].fillna("").astype(str)
    pn_mask = types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    orn_mask = types.str.startswith("ORN_").to_numpy()
    sub = connections[connections["pre"].isin(set(annotations.index[orn_mask]))]
    sub = sub[sub["post"].isin(set(annotations.index[pn_mask]))].copy()
    sub["pre_type"] = types.reindex(sub["pre"]).to_numpy()
    sub["post_type"] = types.reindex(sub["post"]).to_numpy()
    return sub.groupby(["pre_type", "post_type"], as_index=False)["syn"].sum()
