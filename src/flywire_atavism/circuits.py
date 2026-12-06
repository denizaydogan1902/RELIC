"""Circuit extraction: cell-type groups -> signed connectivity -> downstream ranking."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .annotations import resolve_group
from .config import (
    BOOTSTRAP_RESAMPLES,
    COMPARTMENT_LABELS,
    KC_CELL_CLASS,
    KC_PREFIX,
    LH_PREFIX,
    MB_CELL_CLASSES,
    MIN_DOWNSTREAM_SYNAPSES,
    ORN_PREFIX,
    PN_TYPE_SUFFIXES,
    RANDOM_SEED,
    SHARE_DENOMINATOR,
    TOP_DOWNSTREAM_N,
    CircuitSpec,
)
from .connectivity import aggregate_connections, edge_weights, induced_edges, to_sparse


@dataclass
class CircuitData:
    """Everything downstream analysis needs about one circuit."""

    spec: CircuitSpec
    groups: dict[str, np.ndarray]
    ids: np.ndarray
    matrix: sp.csr_matrix
    edges: pd.DataFrame
    annotations: pd.DataFrame

    def group_slice(self, group: str) -> slice | np.ndarray:
        """Positions of one group inside ``ids``."""
        members = set(int(i) for i in self.groups[group])
        return np.array([p for p, i in enumerate(self.ids) if int(i) in members], dtype="int64")

    def block(self, pre_group: str, post_group: str) -> sp.csr_matrix:
        """Sub-matrix from ``pre_group`` rows to ``post_group`` columns."""
        rows = self.group_slice(pre_group)
        cols = self.group_slice(post_group)
        return self.matrix[rows][:, cols]


def extract_circuit(
    spec: CircuitSpec,
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    normalise: str | None = None,
) -> CircuitData:
    """Resolve the spec against annotations and build the signed weight matrix.

    Only the neurons named by the spec are included, so the matrix is a local circuit,
    not the whole brain.
    """
    groups: dict[str, np.ndarray] = {}
    groups["source"] = resolve_group(annotations, *spec.source)
    target_ids = []
    for target in spec.targets:
        found = resolve_group(annotations, target)
        target_ids.append(found)
        groups[target] = found
    groups["target"] = np.unique(np.concatenate(target_ids)) if target_ids else np.array([], "int64")

    ids = np.unique(np.concatenate([groups["source"], groups["target"]]))
    edges = induced_edges(aggregate_connections(connections), ids)
    edges = edge_weights(edges, normalise=normalise)

    sign_by_pre = (
        annotations["sign"].reindex(edges["pre"].to_numpy()).fillna(1) if "sign" in annotations else None
    )
    matrix = to_sparse(edges, ids, sign_by_pre=sign_by_pre)

    return CircuitData(
        spec=spec,
        groups=groups,
        ids=ids,
        matrix=matrix,
        edges=edges,
        annotations=annotations,
    )


def downstream_partners(
    circuit: CircuitData,
    connections: pd.DataFrame,
    *,
    source_group: str = "target",
    min_synapses: int = MIN_DOWNSTREAM_SYNAPSES,
    top_n: int = TOP_DOWNSTREAM_N,
) -> pd.DataFrame:
    """Neurons receiving >= ``min_synapses`` from the source group, ranked by strength.

    ``downstream`` is the summed raw synapse count (not the log weight) so the threshold
    in PREREGISTRATION.md §2 ("≥ 5 synapses") is applied on the quantity it names.
    """
    sources = set(int(i) for i in circuit.groups[source_group])
    out = connections[connections["pre"].isin(sources).to_numpy()]
    if out.empty:
        return pd.DataFrame(columns=["root_id", "syn", "cell_type", "cell_class", "supertype"])

    ranked = (
        out.groupby("post", as_index=False)["syn"].sum().rename(columns={"post": "root_id"})
    )
    ranked = ranked[ranked["syn"] >= min_synapses].sort_values("syn", ascending=False)

    labels = circuit.annotations.reindex(ranked["root_id"].to_numpy())
    ranked["cell_type"] = labels["cell_type"].to_numpy()
    ranked["cell_class"] = labels["cell_class"].to_numpy()
    ranked["supertype"] = labels["supertype"].to_numpy()
    ranked["sign_from_pre"] = labels["sign"].to_numpy() if "sign" in labels else 1
    return ranked.head(top_n).reset_index(drop=True)


def cognate_input_ranking(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
) -> pd.DataFrame:
    """Rank every PN cell type by the input it receives from its cognate ORN group.

    Pre-registered positive control (PREREGISTRATION.md §6 metric 3). Cognate pairing is
    by glomerulus name: ``ORN_DL4`` -> ``DL4_adPN``. Both the raw total and the per-PN
    mean are reported, because PN types differ in how many neurons they contain and the
    total is therefore biased toward large types.
    """
    cell_type = annotations["cell_type"].fillna("").astype(str)
    orn_mask = cell_type.str.startswith("ORN_")
    if not orn_mask.any():
        raise LookupError("no ORN_* cell types in the annotation table")

    orn_ids = set(annotations.index[orn_mask])
    edges = connections[connections["pre"].isin(orn_ids)]
    if edges.empty:
        raise LookupError("no synapses with an ORN presynaptic partner")

    pre_glom = cell_type.reindex(edges["pre"]).to_numpy()
    post_type = cell_type.reindex(edges["post"]).to_numpy()
    pre_glom = np.array([str(t).removeprefix("ORN_") for t in pre_glom], dtype=object)
    post_glom = np.array([str(t).rsplit("_", 1)[0] if str(t).endswith(("_adPN", "_lPN")) else "" for t in post_type], dtype=object)

    cognate = (pre_glom == post_glom) & (post_glom != "")
    if not cognate.any():
        raise LookupError("no cognate ORN -> PN edges found; check cell-type naming")

    paired = edges.loc[cognate, ["post", "syn"]].assign(
        glomerulus=post_glom[cognate],
        pn_type=post_type[cognate],
    )
    grouped = (
        paired.groupby(["glomerulus", "pn_type"])
        .agg(total_syn=("syn", "sum"), n_innervated=("post", "nunique"))
        .reset_index()
    )

    pn_counts = cell_type[cell_type.str.endswith(("_adPN", "_lPN"))].value_counts()
    orn_counts = cell_type[cell_type.str.startswith("ORN_")].value_counts()
    orn_counts.index = [name.removeprefix("ORN_") for name in orn_counts.index]

    grouped["n_pn"] = grouped["pn_type"].map(pn_counts).astype(int)
    grouped["n_orn"] = grouped["glomerulus"].map(orn_counts).astype(int)
    grouped["syn_per_pn"] = grouped["total_syn"] / grouped["n_pn"]
    # Companion metric (amendment A1): controls for ORN number as well as PN number, since
    # a glomerulus with more sensory neurons trivially accumulates more synapses.
    grouped["syn_per_orn_pn"] = grouped["total_syn"] / (grouped["n_orn"] * grouped["n_pn"])

    rank_columns = {
        "total_syn": "rank_total",
        "syn_per_pn": "rank_per_pn",
        "syn_per_orn_pn": "rank_per_orn_pn",
    }
    for metric, rank_col in rank_columns.items():
        grouped[rank_col] = grouped[metric].rank(ascending=False, method="min").astype(int)
    grouped["percentile_per_pn"] = 1.0 - (grouped["rank_per_pn"] - 1) / max(len(grouped) - 1, 1)
    grouped["percentile_per_orn_pn"] = 1.0 - (grouped["rank_per_orn_pn"] - 1) / max(len(grouped) - 1, 1)
    return grouped.sort_values("syn_per_orn_pn", ascending=False).reset_index(drop=True)


# ------------------------------------------------------- metric 4: output asymmetry


def label_compartments(cell_type: pd.Series, cell_class: pd.Series) -> pd.Series:
    """Assign each neuron to LH / KC / MB_other / PN / ORN / other.

    Cell-type name takes precedence over ``cell_class`` because the release leaves that
    column empty for most lateral-horn types. Rules are frozen in PREREGISTRATION.md A2.
    """
    types = cell_type.fillna("").astype(str)
    classes = cell_class.fillna("").astype(str)
    out = pd.Series("other", index=types.index, dtype=object)
    out[classes.isin(MB_CELL_CLASSES).to_numpy()] = "MB_other"
    out[types.isin(MB_CELL_CLASSES).to_numpy()] = "MB_other"
    out[classes.eq(KC_CELL_CLASS).to_numpy()] = "KC"
    out[types.str.startswith(KC_PREFIX).to_numpy()] = "KC"
    out[types.str.startswith(LH_PREFIX).to_numpy()] = "LH"
    out[types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()] = "PN"
    out[types.str.startswith(ORN_PREFIX).to_numpy()] = "ORN"
    return out


def pn_output_edges(annotations: pd.DataFrame, connections: pd.DataFrame) -> pd.DataFrame:
    """Every outgoing edge of every PN, labelled with the presynaptic cell type and the
    postsynaptic partner's compartment."""
    types = annotations["cell_type"].fillna("").astype(str)
    pn_mask = types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    pn_ids = set(int(i) for i in annotations.index[pn_mask])

    out = connections[connections["pre"].isin(pn_ids)].copy()
    if out.empty:
        return pd.DataFrame(columns=["pre", "post", "syn", "pre_type", "post_type", "compartment"])

    post = out["post"]
    out["pre_type"] = types.reindex(out["pre"]).fillna("").astype(str).to_numpy()
    out["post_type"] = types.reindex(post).fillna("").astype(str).to_numpy()
    out["compartment"] = label_compartments(
        types.reindex(post), annotations["cell_class"].reindex(post)
    ).to_numpy()
    return out


def pn_output_table(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    min_partner_synapses: int = MIN_DOWNSTREAM_SYNAPSES,
) -> pd.DataFrame:
    """Metric 4 per PN cell type: where its output lands (PREREGISTRATION.md §6.4).

    One row per PN cell type with raw synapse counts per compartment, the LH and KC
    shares of third-order output, their difference, and the number of distinct LH / KC
    cell types innervated with >= ``min_partner_synapses`` synapses.
    """
    edges = pn_output_edges(annotations, connections)
    if edges.empty:
        return pd.DataFrame(columns=["n_pn", "total_out", *COMPARTMENT_LABELS])

    counts = (
        edges.groupby(["pre_type", "compartment"])["syn"].sum().unstack(fill_value=0)
    ).reindex(columns=list(COMPARTMENT_LABELS), fill_value=0)

    table = counts.astype("int64")
    table["total_out"] = table[list(COMPARTMENT_LABELS)].sum(axis=1)
    table["non_pn_total"] = table[list(SHARE_DENOMINATOR)].sum(axis=1)
    table["lh_share"] = table["LH"] / table["non_pn_total"].replace(0, np.nan)
    table["kc_share"] = table["KC"] / table["non_pn_total"].replace(0, np.nan)
    table["mb_other_share"] = table["MB_other"] / table["non_pn_total"].replace(0, np.nan)
    table["delta_lh_kc"] = table["lh_share"] - table["kc_share"]
    table["lh_kc_ratio"] = table["LH"] / table["KC"].replace(0, np.nan)

    pn_counts = annotations["cell_type"].fillna("").astype(str).value_counts()
    table["n_pn"] = table.index.map(pn_counts).astype(int)

    strong = edges[edges["syn"] >= min_partner_synapses]
    for compartment, column in (("LH", "n_lh_types"), ("KC", "n_kc_types")):
        per_type = (
            strong[strong["compartment"] == compartment]
            .groupby("pre_type")["post_type"]
            .nunique()
        )
        table[column] = table.index.map(per_type).fillna(0).astype(int)

    return table.sort_values("delta_lh_kc", ascending=False)


def add_population_ranks(table: pd.DataFrame) -> pd.DataFrame:
    """Rank each PN type within the population on LH share, KC share and their difference."""
    out = table.copy()
    n = len(out)
    for metric in ("lh_share", "kc_share", "delta_lh_kc"):
        out[f"rank_{metric}"] = out[metric].rank(ascending=False, method="min").astype("Int64")
        out[f"percentile_{metric}"] = 1.0 - (out[f"rank_{metric}"] - 1) / max(n - 1, 1)
    return out


def bootstrap_compartment_shares(
    edges: pd.DataFrame,
    *,
    resamples: int = BOOTSTRAP_RESAMPLES,
    seed: int = RANDOM_SEED,
) -> dict[str, dict[str, float]]:
    """Pre-registered 95% CI for one PN group's LH/KC output shares.

    Resampling is over individual synapses (multinomial counts over edges), as
    PREREGISTRATION.md §6 specifies; ``edges`` must be that group's edges with a
    ``compartment`` column.
    """
    counts = (
        edges.groupby("compartment")["syn"].sum().reindex(list(SHARE_DENOMINATOR), fill_value=0)
    ).astype("float64")
    total = float(counts.sum())
    if total <= 0:
        raise ValueError("no third-order output to bootstrap")

    observed = counts / total
    rng = np.random.default_rng(seed)
    draws = rng.multinomial(int(round(total)), (counts / total).to_numpy(), size=resamples)
    shares = draws / draws.sum(axis=1, keepdims=True)
    lh = shares[:, list(SHARE_DENOMINATOR).index("LH")]
    kc = shares[:, list(SHARE_DENOMINATOR).index("KC")]

    def interval(values: np.ndarray, point: float) -> dict[str, float]:
        lo, hi = np.percentile(values, [2.5, 97.5])
        return {"estimate": float(point), "lo": float(lo), "hi": float(hi)}

    return {
        "lh_share": interval(lh, observed["LH"]),
        "kc_share": interval(kc, observed["KC"]),
        "delta_lh_kc": interval(lh - kc, observed["LH"] - observed["KC"]),
        "n_synapses": total,
    }


def compartment_partners(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    pn_types: tuple[str, ...] | list[str],
    *,
    compartment: str,
    min_synapses: int = MIN_DOWNSTREAM_SYNAPSES,
    top_n: int = TOP_DOWNSTREAM_N,
) -> pd.DataFrame:
    """Aggregated downstream partners of ``pn_types`` inside one compartment."""
    edges = pn_output_edges(annotations, connections)
    sub = edges[edges["pre_type"].isin(list(pn_types)) & (edges["compartment"] == compartment)]
    if sub.empty:
        return pd.DataFrame(columns=["post_type", "n_neurons", "syn"])
    ranked = (
        sub.groupby("post_type")
        .agg(syn=("syn", "sum"), n_neurons=("post", "nunique"))
        .reset_index()
    )
    ranked = ranked[ranked["syn"] >= min_synapses].sort_values("syn", ascending=False)
    return ranked.head(top_n).reset_index(drop=True)


def circuit_summary(circuit: CircuitData) -> pd.DataFrame:
    """Per-group counts and transmitter composition, for the run log."""
    rows = []
    for group in ("source", "target"):
        members = circuit.groups[group]
        sub = circuit.annotations.reindex(members)
        nt_counts = sub["nt"].fillna("unresolved").value_counts() if "nt" in sub else pd.Series(dtype=int)
        rows.append(
            {
                "group": group,
                "n_neurons": int(members.size),
                "n_edges": int(circuit.edges["pre"].isin(set(members)).sum()) if members.size else 0,
                "n_unresolved_nt": int(sub["nt_unresolved"].sum()) if "nt_unresolved" in sub else 0,
                "nt_composition": "; ".join(f"{k}:{v}" for k, v in nt_counts.items()),
            }
        )
    return pd.DataFrame(rows)
