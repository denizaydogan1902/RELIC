"""§12: two alternative protection mechanisms for the escape channel.

Sprint 3 rejected the input-layer hypothesis: the antennal-lobe local neurons shared by the
two channels (5 cells, 3 ACh + 2 GABA) change the PN response no more than random LN
modules of the same size. Two downstream alternatives are tested here.

A. Downstream convergence (``convergence_test``)
   DL4_adPN sends ~46% of its lateral-horn output to three types (LHAV1a1, LHAV2b10,
   LHAV6b4). If the escape channel is protected by a narrow output bottleneck, silencing
   exactly those three types must damage the LH response to escape/aversive odours more
   than silencing randomly chosen LH neurons, same count. The read-out therefore excludes
   the silenced cells themselves (a silenced neuron's own rate is trivially zero).

B. Low-cost dormancy (``dormancy_table``)
   A channel can be preserved by being cheap: low total output volume and low basal
   (generalist-odour) firing. Both quantities are ranked across the 51 PN cell types, so
   the claim is a percentile position, not a selective argument.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd

from .ablation import random_module, silence
from .alnetwork import ALNetwork, run_lif
from .config import (
    CONVERGENCE_DURATION_MS,
    CONVERGENCE_REPS,
    PN_TYPE_SUFFIXES,
    POINT_LH_TARGETS,
    RANDOM_SEED,
)
from .nulls import pvalue


def lh_target_ids(annotations: pd.DataFrame, types: tuple[str, ...] = POINT_LH_TARGETS) -> np.ndarray:
    """Root IDs of the named LH convergence types."""
    values = annotations["cell_type"].fillna("").astype(str)
    return np.sort(annotations.index[values.isin(list(types)).to_numpy()].to_numpy())


def lh_response_change(
    baseline: pd.DataFrame,
    ablated: pd.DataFrame,
    *,
    exclude: np.ndarray | list[int] = (),
) -> float:
    """Relative L1 change of the LH population rate vector, excluding ``exclude``.

    Excluding the ablated cells is what makes this a test of the *rest* of the lateral horn:
    including them would guarantee a large change for any ablation that works at all.
    """
    blocked = set(int(i) for i in exclude)

    def vector(frame: pd.DataFrame) -> pd.Series:
        sub = frame[(frame["population"] == "LH") & (~frame["root_id"].isin(blocked))]
        return sub.set_index("root_id")["rate_hz"]

    left, right = vector(baseline), vector(ablated)
    aligned = pd.concat([left, right], axis=1, keys=["base", "ablated"]).fillna(0.0)
    total = float(aligned["base"].sum())
    if total <= 0:
        return 0.0
    return float((aligned["base"] - aligned["ablated"]).abs().sum() / total)


def convergence_test(
    network: ALNetwork,
    rate_vectors: dict[str, np.ndarray],
    *,
    target_ids: np.ndarray | None = None,
    reps: int = CONVERGENCE_REPS,
    duration_ms: float = CONVERGENCE_DURATION_MS,
    seed: int = RANDOM_SEED,
) -> dict[str, object]:
    """Silence the LH convergence targets and compare against random LH modules.

    ``rate_vectors`` maps stimulus label -> per-neuron rate vector, so the test can pool
    several odours without re-deriving them.
    """
    targets = (
        np.asarray(target_ids, dtype="int64")
        if target_ids is not None
        else lh_target_ids_from_network(network)
    )
    in_network = network.neurons.loc[
        network.neurons["population"] == "LH", "root_id"
    ].to_numpy()
    targets = np.intersect1d(targets, in_network)
    if targets.size == 0:
        raise LookupError("none of the convergence targets are in the LIF sub-network")

    def pooled_change(module: np.ndarray) -> float:
        # Baselines are simulated once per stimulus and reused; only the ablated run
        # depends on the module.
        changes = []
        for label, rates in rate_vectors.items():
            baseline = baselines[label]
            ablated = run_lif(silence(network, module), rates, duration_ms=duration_ms, seed=seed)
            changes.append(lh_response_change(baseline, ablated, exclude=module))
        return float(np.mean(changes))

    baselines = {
        label: run_lif(network, rates, duration_ms=duration_ms, seed=seed)
        for label, rates in rate_vectors.items()
    }
    observed = pooled_change(targets)
    draws = np.empty(reps, dtype="float64")
    for rep in range(reps):
        decoy = random_module(
            network, size=int(targets.size), exclude=targets, population="LH", seed=seed + rep + 1
        )
        draws[rep] = pooled_change(decoy) if decoy.size else np.nan

    finite = draws[np.isfinite(draws)]
    return {
        "n_targets": int(targets.size),
        "observed": observed,
        "null_mean": float(finite.mean()) if finite.size else float("nan"),
        "null_max": float(finite.max()) if finite.size else float("nan"),
        "percentile": float((finite < observed).mean() * 100) if finite.size else float("nan"),
        "p": pvalue(observed, finite),
        "n_reps": int(finite.size),
    }


def lh_target_ids_from_network(network: ALNetwork) -> np.ndarray:
    """Convergence targets present in the model, by cell type."""
    values = network.neurons["cell_type"].astype(str)
    return network.neurons.loc[values.isin(list(POINT_LH_TARGETS)), "root_id"].to_numpy()


def pn_cost_table(annotations: pd.DataFrame, connections: pd.DataFrame) -> pd.DataFrame:
    """Per PN cell type: outgoing synapses and rank/percentile across the PN population.

    ``total_out`` is the summed raw synapse count onto *every* partner (not just the
    third-order denominator), because the cost argument is about volume, not routing.
    """
    types = annotations["cell_type"].fillna("").astype(str)
    pn_mask = types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    pn_ids = set(int(i) for i in annotations.index[pn_mask])

    out = connections[connections["pre"].isin(pn_ids)]
    table = (
        out.groupby("pre", as_index=False)["syn"]
        .sum()
        .assign(cell_type=lambda d: types.reindex(d["pre"]).to_numpy())
        .groupby("cell_type")["syn"]
        .sum()
        .rename("total_out")
        .to_frame()
    )
    pn_counts = types[types.str.endswith(PN_TYPE_SUFFIXES)].value_counts()
    table["n_pn"] = table.index.map(pn_counts).fillna(0).astype(int)
    table["total_out_per_pn"] = table["total_out"] / table["n_pn"].replace(0, np.nan)

    for column in ("total_out", "total_out_per_pn"):
        table[f"rank_{column}"] = table[column].rank(ascending=False, method="min")
        table[f"percentile_{column}"] = 1.0 - (table[f"rank_{column}"] - 1) / max(
            len(table) - 1, 1
        )
    return table.sort_values("total_out", ascending=False)


def basal_pn_rates(
    network: ALNetwork,
    rate_vectors: list[np.ndarray],
    *,
    duration_ms: float = CONVERGENCE_DURATION_MS,
    seed: int = RANDOM_SEED,
) -> pd.Series:
    """Mean firing rate per PN cell type across the generalist odours (basal state)."""
    accumulator: dict[str, list[float]] = {}
    for rates in rate_vectors:
        result = run_lif(network, rates, duration_ms=duration_ms, seed=seed)
        sub = result[result["population"] == "PN"]
        for cell_type, value in sub.groupby("cell_type")["rate_hz"].mean().items():
            accumulator.setdefault(str(cell_type), []).append(float(value))
    return pd.Series({k: float(np.mean(v)) for k, v in accumulator.items()}, name="basal_hz").sort_values(
        ascending=False
    )


def dormancy_table(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    basal_hz: pd.Series | None = None,
) -> pd.DataFrame:
    """Combine volume cost and basal firing into one percentile table.

    ``basal_hz`` is optional so the table can be built (and tested) without a simulation.
    """
    table = pn_cost_table(annotations, connections)
    if basal_hz is not None:
        table["basal_hz"] = basal_hz.reindex(table.index)
        rank = table["basal_hz"].rank(ascending=False, method="min")
        table["rank_basal_hz"] = rank
        table["percentile_basal_hz"] = 1.0 - (rank - 1) / max(len(table) - 1, 1)
    return table


def dormancy_summary(table: pd.DataFrame, cell_type: str) -> dict[str, float]:
    """The percentile pair for one channel, the quantity quoted in RESULTS.md §12."""
    if cell_type not in table.index:
        raise LookupError(f"{cell_type} is not in the PN table")
    row = table.loc[cell_type]
    out = {
        "total_out": float(row["total_out"]),
        "percentile_total_out": float(row["percentile_total_out"]),
    }
    if "percentile_basal_hz" in table.columns:
        out["basal_hz"] = float(row["basal_hz"])
        out["percentile_basal_hz"] = float(row["percentile_basal_hz"])
    return out


def gain_sensitivity(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    gains: tuple[float, ...] = (0.25, 0.5, 1.0),
    min_synapses: int = 5,
    kc_neurons: int = 200,
    rate: float = 50.0,
    duration_ms: float = CONVERGENCE_DURATION_MS,
    seed: int = RANDOM_SEED,
) -> pd.DataFrame:
    """Basal-firing sensitivity of the dormancy rejection across weight gains.

    The absolute PN rate is a nuisance parameter (the connectome supplies weights but
    not their absolute scale). Re-running the generalist read-out at several gains shows
    whether the dormancy rejection (DL4 is a low-basal channel) is a property of the
    wiring or of one arbitrary scale choice.
    """
    from .alnetwork import build_al_network, select_readout_types, stimulus_rates
    from .door import load_door_matrix, load_receptor_glomerulus, receptor_rates
    from .config import DOOR_GENERALISTS

    matrix = load_door_matrix()
    mapping = load_receptor_glomerulus()
    rows = []
    for gain in gains:
        lh_types, kc_ids = select_readout_types(annotations, connections, kc_neurons=kc_neurons)
        network = build_al_network(
            annotations,
            connections,
            lh_types=lh_types,
            kc_ids=kc_ids,
            min_synapses=min_synapses,
            weight_scale=gain,
        )
        generalist_vectors = [
            stimulus_rates(network, receptor_rates(matrix, mapping, key, max_rate_hz=rate))
            for key in DOOR_GENERALISTS.values()
        ]
        basal = basal_pn_rates(network, generalist_vectors, duration_ms=duration_ms, seed=seed)
        table = dormancy_table(annotations, connections, basal_hz=basal)
        for pn_type in ("DL4_adPN", "DM2_lPN"):
            if pn_type not in table.index:
                continue
            summary = dormancy_summary(table, pn_type)
            rows.append(
                {
                    "gain": gain,
                    "cell_type": pn_type,
                    "basal_hz": summary.get("basal_hz", float("nan")),
                    "percentile_basal_hz": summary.get("percentile_basal_hz", float("nan")),
                    "percentile_total_out": summary["percentile_total_out"],
                }
            )
    return pd.DataFrame(rows)


__all__ = [
    "basal_pn_rates",
    "convergence_test",
    "dormancy_summary",
    "dormancy_table",
    "gain_sensitivity",
    "lh_response_change",
    "lh_target_ids",
    "pn_cost_table",
]
