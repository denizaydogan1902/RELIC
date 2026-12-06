"""In-silico ablation of the two channels and their shared local interneurons.

The ablation target is a *module*: the DL4 and DM2 projection neurons plus the antennal-lobe
local neurons that both channels share. Effects are read out as the change in the PN
population response to an odour, and compared against random modules of the same size
(random LNs, same count) so that "the module matters" is tested against "any equally large
piece of the AL matters".
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd

from .alnetwork import ALNetwork
from .config import RANDOM_SEED


def shared_ln_partners(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    pn_types: tuple[str, ...] = ("DL4_adPN", "DM2_lPN"),
    orn_types: tuple[str, ...] = ("ORN_DL4", "ORN_DM2"),
    min_synapses: int = 5,
) -> np.ndarray:
    """LNs that receive from both channels' ORNs and project to both channels' PNs.

    "Shared" is deliberately strict: an LN must be innervated by both ORN groups *and*
    innervate both PN types, so the ablation removes a genuinely common element rather than
    a generic AL neuron.
    """
    types = annotations["cell_type"].fillna("").astype(str)
    classes = annotations["cell_class"].fillna("").astype(str)
    ln_ids = set(annotations.index[classes.isin(["ALLN", "ALIN"])])
    if not ln_ids:
        return np.array([], dtype="int64")

    pn_ids = set(annotations.index[types.isin(list(pn_types))])
    orn_ids = set(annotations.index[types.isin(list(orn_types))])
    conn = connections[connections["syn"] >= min_synapses]

    from_orn = conn[conn["pre"].isin(orn_ids) & conn["post"].isin(ln_ids)].copy()
    from_orn["pre_type"] = types.reindex(from_orn["pre"]).to_numpy()
    innervated_by = from_orn.groupby("post")["pre_type"].agg(lambda s: set(s))
    shared_in = {ln for ln, seen in innervated_by.items() if len(seen) >= 2}

    to_pn = conn[conn["pre"].isin(ln_ids) & conn["post"].isin(pn_ids)].copy()
    to_pn["post_type"] = types.reindex(to_pn["post"]).to_numpy()
    innervates = to_pn.groupby("pre")["post_type"].agg(lambda s: set(s))
    shared_out = {ln for ln, seen in innervates.items() if len(seen) >= 2}

    return np.array(sorted(shared_in & shared_out), dtype="int64")


def silence(network: ALNetwork, root_ids: np.ndarray | list[int]) -> ALNetwork:
    """Return a copy of the network with every outgoing edge of ``root_ids`` removed."""
    silenced = {int(i) for i in root_ids}
    if not silenced:
        return replace(network, edges=network.edges.copy(), silenced=np.array([], dtype="int64"))
    roots = network.neurons.set_index("index")["root_id"]
    pre_roots = roots.reindex(network.edges["pre_index"]).to_numpy()
    keep = ~np.isin(pre_roots, list(silenced))
    previous = np.asarray(network.silenced if network.silenced is not None else [], dtype="int64")
    return replace(
        network,
        edges=network.edges.loc[keep].reset_index(drop=True),
        silenced=np.unique(np.concatenate([previous, np.fromiter(silenced, dtype="int64")])),
    )


def pn_response_change(baseline: pd.DataFrame, ablated: pd.DataFrame) -> float:
    """Relative L1 change of the PN population rate vector (0 = no change)."""
    left = baseline[baseline["population"] == "PN"].set_index("root_id")["rate_hz"]
    right = ablated[ablated["population"] == "PN"].set_index("root_id")["rate_hz"]
    aligned = pd.concat([left, right], axis=1, keys=["base", "ablated"]).fillna(0.0)
    total = float(aligned["base"].sum())
    if total <= 0:
        return 0.0
    return float((aligned["base"] - aligned["ablated"]).abs().sum() / total)


def random_module(
    network: ALNetwork,
    size: int,
    *,
    exclude: np.ndarray | list[int] = (),
    population: str = "LN",
    seed: int = RANDOM_SEED,
) -> np.ndarray:
    """Choose ``size`` random neurons of one population, excluding ``exclude``."""
    ln_roots = network.neurons.loc[
        network.neurons["population"] == population, "root_id"
    ].to_numpy()
    blocked = set(int(i) for i in exclude)
    pool = np.array([i for i in ln_roots if int(i) not in blocked], dtype="int64")
    if pool.size == 0:
        return np.array([], dtype="int64")
    rng = np.random.default_rng(seed)
    return rng.choice(pool, size=min(size, pool.size), replace=False)
