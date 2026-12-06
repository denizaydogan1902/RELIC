"""Metric 4 replication in a second individual (BANC v888), and the optional third.

The point is not a new metric but the *same* metric on different wiring: for one PN cell
type, the LH share of its third-order output (PREREGISTRATION.md §6.4, A2). The BANC meta
table carries ``fafb_cell_type`` / ``fafb_match``, so cell types are matched by the
depositors' own cross-dataset annotation rather than by name guessing.

Two thresholds are reported because the BANC deposit ships two synapse tables: v2 (>= 5)
is the one the BANC paper uses, v3 (>= 10) is the newer detector. Neither threshold is
re-applied here -- it is baked into the file, which is why the threshold is named in every
row of the output table.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .circuits import bootstrap_compartment_shares, label_compartments, pn_output_table
from .config import (
    BANC_EDGES_V2_PATH,
    BANC_EDGES_V3_PATH,
    BANC_EDGE_THRESHOLDS,
    BANC_META_PATH,
    KC_PREFIX,
    LH_PREFIX,
    MALECNS_DATASET,
    PN_TYPE_SUFFIXES,
    RANDOM_SEED,
    SHARE_DENOMINATOR,
)

#: BANC LH types are named ``LHAV1a1``, ``LHPV2a1_c`` ... i.e. the same prefix as FAFB.
SUPER_CLASS_LH_PREFIX = LH_PREFIX

#: Columns consulted, in order, when mapping a FlyWire cell type onto BANC neurons.
BANC_TYPE_COLUMNS: tuple[str, ...] = ("fafb_cell_type", "cell_type")


def load_banc_meta(path: Path | str = BANC_META_PATH) -> pd.DataFrame:
    """Load the BANC v888 per-neuron metadata, indexed by BANC root ID."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"BANC meta not found at {path}. Fetch it from "
            "gs://lee-lab_brain-and-nerve-cord-fly-connectome/compiled_data/banc_888/."
        )
    meta = pd.read_feather(path)
    # ``root_id`` ships as text while the edgelists use int64; joining the two without
    # normalising silently yields an all-empty cell type, so the dtype is fixed once here.
    meta["root_id"] = pd.to_numeric(meta["root_id"], errors="raise").astype("int64")
    meta = meta.drop_duplicates(subset="root_id").set_index("root_id", drop=False)
    return meta.sort_index()


def load_banc_edges(path: Path | str = BANC_EDGES_V2_PATH) -> pd.DataFrame:
    """Load a BANC neuron-to-neuron edgelist as ``pre, post, syn``."""
    edges = pd.read_feather(path, columns=["pre", "post", "count"])
    return edges.rename(columns={"count": "syn"}).astype({"pre": "int64", "post": "int64"})


def resolve_banc_type(meta: pd.DataFrame, cell_type: str) -> tuple[np.ndarray, str]:
    """BANC root IDs annotated as ``cell_type``, and which column matched.

    Preference is the depositors' FlyWire mapping (``fafb_cell_type``); BANC's own
    ``cell_type`` is the fallback. If neither matches, the arrays are empty and the caller
    reports a missing type rather than silently contributing zero synapses.
    """
    for column in BANC_TYPE_COLUMNS:
        if column not in meta.columns:
            continue
        values = meta[column].fillna("").astype(str)
        found = meta.index[values.eq(cell_type).to_numpy()].to_numpy()
        if found.size:
            return np.sort(found), column
    return np.array([], dtype="int64"), ""


#: BANC annotates classes in snake_case, so the FAFB label rules (``Kenyon_Cell``,
#: ``MBON``) do not fire. These maps translate the BANC vocabulary into metric 4's
#: compartments; a type that matches nothing stays ``other`` and is counted, not dropped.
BANC_LH_CLASSES: tuple[str, ...] = (
    "lateral_horn_output_neuron",
    "lateral_horn_local_neuron",
    "lateral_horn_intrinsic",
)
BANC_KC_CLASS = "kenyon_cell"
BANC_PN_CLASS = "antennal_lobe_projection_neuron"
BANC_MB_CLASSES: tuple[str, ...] = ("mbon", "dan", "mbin", "mushroom_body_output_neuron")


def banc_compartments(meta: pd.DataFrame) -> pd.Series:
    """Metric-4 compartment for every BANC neuron (same partition as FAFB, A2)."""
    types = meta["cell_type"].fillna("").astype(str)
    classes = meta["cell_class"].fillna("").astype(str).str.lower()
    out = pd.Series("other", index=meta.index, dtype=object)
    out[classes.isin(BANC_MB_CLASSES).to_numpy()] = "MB_other"
    out[classes.eq(BANC_KC_CLASS).to_numpy()] = "KC"
    out[classes.isin(BANC_LH_CLASSES).to_numpy()] = "LH"
    out[types.str.startswith(SUPER_CLASS_LH_PREFIX).to_numpy()] = "LH"
    out[types.str.startswith(KC_PREFIX).to_numpy()] = "KC"
    out[types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()] = "PN"
    return out


def banc_pn_ids(meta: pd.DataFrame) -> np.ndarray:
    """BANC root IDs of every projection neuron (class first, type suffix as fallback)."""
    types = meta["cell_type"].fillna("").astype(str)
    classes = meta["cell_class"].fillna("").astype(str).str.lower()
    mask = classes.eq(BANC_PN_CLASS).to_numpy() | types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    ids = np.sort(meta.index[mask].to_numpy().astype("int64"))
    if ids.size == 0:
        raise LookupError("no projection neurons in the BANC metadata")
    return ids


def banc_pn_edges(meta: pd.DataFrame, edges: pd.DataFrame) -> pd.DataFrame:
    """Every outgoing edge of every BANC PN, labelled with the postsynaptic compartment."""
    types = meta["cell_type"].fillna("").astype(str)
    pn_ids = set(int(i) for i in banc_pn_ids(meta))
    compartment = banc_compartments(meta)

    out = edges[edges["pre"].isin(pn_ids)].copy()
    out["pre_type"] = types.reindex(out["pre"]).fillna("").astype(str).to_numpy()
    out["post_type"] = types.reindex(out["post"]).fillna("").astype(str).to_numpy()
    out["compartment"] = compartment.reindex(out["post"]).fillna("other").to_numpy()
    return out


def banc_population(meta: pd.DataFrame, edges: pd.DataFrame) -> pd.DataFrame:
    """Metric 4 for every BANC PN type, ranked like the FAFB table."""
    pn_edges = banc_pn_edges(meta, edges)
    counts = (
        pn_edges.groupby(["pre_type", "compartment"])["syn"]
        .sum()
        .unstack(fill_value=0)
        .reindex(columns=list(SHARE_DENOMINATOR), fill_value=0)
    )
    table = counts.astype("int64")
    table["non_pn_total"] = table[list(SHARE_DENOMINATOR)].sum(axis=1)
    table["lh_share"] = table["LH"] / table["non_pn_total"].replace(0, np.nan)
    table["kc_share"] = table["KC"] / table["non_pn_total"].replace(0, np.nan)
    table["delta_lh_kc"] = table["lh_share"] - table["kc_share"]

    # Neuron counts come from the metadata, not from the edgelist (a PN with no edges still
    # exists and its count matters for interpreting a missing value).
    types = meta["cell_type"].fillna("").astype(str)
    pn_counts = types.reindex(banc_pn_ids(meta)).value_counts()
    table["n_pn"] = table.index.map(pn_counts).fillna(0).astype(int)

    for metric in ("lh_share", "kc_share", "delta_lh_kc"):
        table[f"rank_{metric}"] = table[metric].rank(ascending=False, method="min")
        table[f"percentile_{metric}"] = 1.0 - (table[f"rank_{metric}"] - 1) / max(
            len(table) - 1, 1
        )
    return table.sort_values("lh_share", ascending=False)


def banc_metric4(
    meta: pd.DataFrame,
    edges: pd.DataFrame,
    pn_type: str,
    *,
    resamples: int = 1000,
    seed: int = RANDOM_SEED,
) -> dict[str, object]:
    """Metric 4 for one PN type in BANC, with the same synapse-level bootstrap CI."""
    ids, column = resolve_banc_type(meta, pn_type)
    pn_edges = banc_pn_edges(meta, edges)
    sub = pn_edges[pn_edges["pre"].isin(set(int(i) for i in ids))]
    if sub.empty:
        return {
            "cell_type": pn_type,
            "matched_column": column,
            "n_pn": int(ids.size),
            "total_out": 0,
            "lh_share": float("nan"),
            "note": "no outgoing edges for this type",
        }
    boot = bootstrap_compartment_shares(sub, resamples=resamples, seed=seed)
    counts = sub.groupby("compartment")["syn"].sum()

    # Data-quality decomposition (D4): BANC is only partially proofread, so the absolute
    # LH share must be read together with (a) how many target sites are unproofread and
    # (b) the LH share recomputed over annotated targets only.
    post_meta = meta.reindex(sub["post"])
    if "proofread" in post_meta.columns or "roughly_proofread" in post_meta.columns:
        proofread_like = np.zeros(len(post_meta), dtype=bool)
        if "proofread" in post_meta.columns:
            proofread_like = proofread_like | post_meta["proofread"].fillna("").astype(str).str.upper().eq("TRUE").to_numpy()
        if "roughly_proofread" in post_meta.columns:
            proofread_like = proofread_like | post_meta["roughly_proofread"].fillna("").astype(str).str.upper().eq("TRUE").to_numpy()
        unproofread_share = float((~proofread_like).mean()) if proofread_like.size else float("nan")
    else:
        unproofread_share = float("nan")
        proofread_like = np.ones(len(post_meta), dtype=bool)

    if "cell_type" in post_meta.columns or "fafb_cell_type" in post_meta.columns:
        parts = []
        if "cell_type" in post_meta.columns:
            parts.append(post_meta["cell_type"].fillna("").astype(str).str.strip().ne("").to_numpy())
        if "fafb_cell_type" in post_meta.columns:
            parts.append(post_meta["fafb_cell_type"].fillna("").astype(str).str.strip().ne("").to_numpy())
        annotated_mask = np.logical_or.reduce(parts) if parts else np.ones(len(post_meta), dtype=bool)
    else:
        annotated_mask = np.ones(len(post_meta), dtype=bool)
    if annotated_mask.any():
        ann_counts = sub.loc[annotated_mask].groupby("compartment")["syn"].sum()
        ann_total = float(ann_counts.reindex(list(SHARE_DENOMINATOR), fill_value=0).sum())
        lh_share_annotated = (
            float(ann_counts.get("LH", 0)) / ann_total if ann_total > 0 else float("nan")
        )
    else:
        lh_share_annotated = float("nan")

    return {
        "cell_type": pn_type,
        "matched_column": column,
        "n_pn": int(ids.size),
        "total_out": int(sub["syn"].sum()),
        "LH_syn": int(counts.get("LH", 0)),
        "KC_syn": int(counts.get("KC", 0)),
        "lh_share": boot["lh_share"]["estimate"],
        "lh_ci": (boot["lh_share"]["lo"], boot["lh_share"]["hi"]),
        "kc_share": boot["kc_share"]["estimate"],
        "delta_lh_kc": boot["delta_lh_kc"]["estimate"],
        "unproofread_target_share": unproofread_share,
        "lh_share_of_annotated": lh_share_annotated,
    }


def replicate_table(
    pn_types: tuple[str, ...] = ("DL4_adPN", "DM2_lPN"),
    *,
    resamples: int = 1000,
) -> pd.DataFrame:
    """FAFB vs BANC v2 vs BANC v3 for the focus channels.

    The FAFB row is recomputed here with the same code path as the other two, so the
    comparison is not between two different implementations.
    """
    from .annotations import assign_neurotransmitter, load_annotations
    from .connectivity import aggregate_connections, load_connections

    annotations = assign_neurotransmitter(load_annotations())
    connections = aggregate_connections(load_connections())
    fafb = pn_output_table(annotations, connections)

    rows: list[dict[str, object]] = []
    for pn_type in pn_types:
        if pn_type in fafb.index:
            row = fafb.loc[pn_type]
            rows.append(
                {
                    "dataset": "FAFB v783",
                    "threshold": 5,
                    "cell_type": pn_type,
                    "n_pn": int(row["n_pn"]),
                    "total_out": int(row["total_out"]),
                    "lh_share": float(row["lh_share"]),
                    "kc_share": float(row["kc_share"]),
                    "delta_lh_kc": float(row["delta_lh_kc"]),
                    "unproofread_target_share": float("nan"),
                    "lh_share_of_annotated": float("nan"),
                }
            )

    meta = load_banc_meta()
    for label, path in (("BANC v888", BANC_EDGES_V2_PATH), ("BANC v888", BANC_EDGES_V3_PATH)):
        version = "v2" if path == BANC_EDGES_V2_PATH else "v3"
        edges = load_banc_edges(path)
        for pn_type in pn_types:
            result = banc_metric4(meta, edges, pn_type, resamples=resamples)
            rows.append(
                {
                    "dataset": f"{label} {version}",
                    "threshold": BANC_EDGE_THRESHOLDS[version],
                    "cell_type": pn_type,
                    "n_pn": result["n_pn"],
                    "total_out": result["total_out"],
                    "lh_share": result.get("lh_share", float("nan")),
                    "kc_share": result.get("kc_share", float("nan")),
                    "delta_lh_kc": result.get("delta_lh_kc", float("nan")),
                    "unproofread_target_share": result.get("unproofread_target_share", float("nan")),
                    "lh_share_of_annotated": result.get("lh_share_of_annotated", float("nan")),
                }
            )
    return pd.DataFrame(rows)


def granularity_check(
    pn_types: tuple[str, ...] = ("DL4_adPN", "DM2_lPN"),
) -> pd.DataFrame:
    """Does the FAFB-BANC gap come from what each dataset puts in the LH numerator?

    FAFB's LH pool (every ``LH*`` cell type) contains 130 ``LHLN`` and 42 ``LHCENT`` neurons;
    BANC's lateral-horn classes are separated into output (1074), local (571) and
    centrifugal (42). This recomputes metric 4 under both conventions for both datasets, so
    the comparison is like-for-like in either direction.
    """
    from .annotations import assign_neurotransmitter, load_annotations
    from .circuits import pn_output_edges
    from .connectivity import aggregate_connections, load_connections

    annotations = assign_neurotransmitter(load_annotations())
    connections = aggregate_connections(load_connections())
    edges = pn_output_edges(annotations, connections)
    edges["post_class"] = (
        annotations["cell_class"].reindex(edges["post"]).fillna("").astype(str).to_numpy()
    )

    def share(sub: pd.DataFrame, lh_mask: np.ndarray) -> tuple[float, float]:
        # LH cells that the rule excludes must leave the numerator *and* fall into 'other';
        # keeping the stored 'LH' label for them would make every rule identical.
        base = sub["compartment"].where(~sub["compartment"].eq("LH"), "other")
        compartment = np.where(lh_mask, "LH", base)
        counts = (
            sub.assign(compartment=compartment)
            .groupby("compartment")["syn"]
            .sum()
            .reindex(list(SHARE_DENOMINATOR), fill_value=0)
        )
        total = float(counts.sum())
        return (
            float(counts["LH"] / total) if total else float("nan"),
            float(counts["KC"] / total) if total else float("nan"),
        )

    rows: list[dict[str, object]] = []
    for pn_type in pn_types:
        sub = edges[edges["pre_type"] == pn_type]
        if sub.empty:
            continue
        rows.append(
            {
                "dataset": "FAFB v783",
                "cell_type": pn_type,
                "lh_rule": "all LH* types",
                "lh_share": share(sub, sub["compartment"].eq("LH").to_numpy())[0],
                "lh_synapses": int(sub.loc[sub["compartment"].eq("LH"), "syn"].sum()),
            }
        )
        rows.append(
            {
                "dataset": "FAFB v783",
                "cell_type": pn_type,
                "lh_rule": "LH output only",
                "lh_share": share(
                    sub,
                    (
                        sub["compartment"].eq("LH")
                        & ~sub["post_class"].isin(["LHLN", "LHCENT"])
                    ).to_numpy(),
                )[0],
                "lh_synapses": int(
                    sub.loc[
                        sub["compartment"].eq("LH")
                        & ~sub["post_class"].isin(["LHLN", "LHCENT"]),
                        "syn",
                    ].sum()
                ),
            }
        )

    meta = load_banc_meta()
    banc_edges = banc_pn_edges(meta, load_banc_edges(BANC_EDGES_V2_PATH))
    banc_edges["post_class"] = (
        meta["cell_class"].reindex(banc_edges["post"]).fillna("").astype(str).str.lower().to_numpy()
    )
    for pn_type in pn_types:
        ids, _ = resolve_banc_type(meta, pn_type)
        sub = banc_edges[banc_edges["pre"].isin(set(int(i) for i in ids))]
        if sub.empty:
            continue
        output_only = sub["post_class"].eq("lateral_horn_output_neuron").to_numpy()
        all_lh = sub["post_class"].isin(
            [
                "lateral_horn_output_neuron",
                "lateral_horn_local_neuron",
                "lateral_horn_centrifugal_neuron",
            ]
        ).to_numpy()
        rows.append(
            {
                "dataset": "BANC v888",
                "cell_type": pn_type,
                "lh_rule": "LH output only",
                "lh_share": share(sub, output_only)[0],
                "lh_synapses": int(sub.loc[output_only, "syn"].sum()),
            }
        )
        rows.append(
            {
                "dataset": "BANC v888",
                "cell_type": pn_type,
                "lh_rule": "LH output + local + centrifugal",
                "lh_share": share(sub, all_lh)[0],
                "lh_synapses": int(sub.loc[all_lh, "syn"].sum()),
            }
        )
    return pd.DataFrame(rows)


def malecns_metric4(
    pn_types: tuple[str, ...] = ("DL4_adPN", "DM2_lPN"),
    *,
    token: str | None = None,
) -> pd.DataFrame:
    """Metric 4 in the male CNS (``male-cns:v1.0``) via neuPrint. Untested here.

    Requires a free neuPrint token and ``neuprint-python``; without either this raises
    with the reason instead of returning fabricated numbers. The male dataset has very few
    cells per PN type (DM2_lPN: 4 neurons at the time of writing), so the result is a
    consistency check, not a powered replication -- n_pn is carried in the output for that
    reason.
    """
    if not token:
        raise RuntimeError(
            "male-cns replication needs a neuPrint token "
            "(https://neuprint.janelia.org -> account -> auth token). "
            "Pass it with --malecns-token / FWA_MALECNS_TOKEN; skipped otherwise."
        )
    try:
        from neuprint import Client, NeuronCriteria, fetch_adjacencies, fetch_neurons  # noqa: PLC0415
    except ImportError as error:  # pragma: no cover - optional dependency
        raise RuntimeError("install neuprint-python to run the male-cns replication") from error

    client = Client("neuprint.janelia.org", dataset=MALECNS_DATASET, token=token)
    rows: list[dict[str, object]] = []
    for pn_type in pn_types:
        pn_neurons, _ = fetch_neurons(NeuronCriteria(type=pn_type), client=client)
        if pn_neurons is None or len(pn_neurons) == 0:
            rows.append({"dataset": "MaleCNS v1.0", "cell_type": pn_type, "n_pn": 0})
            continue
        _, edges = fetch_adjacencies(
            pn_neurons["bodyId"].to_numpy(), None, client=client, min_total_weight=1
        )
        if edges is None or len(edges) == 0:
            rows.append({"dataset": "MaleCNS v1.0", "cell_type": pn_type, "n_pn": len(pn_neurons)})
            continue
        partners, _ = fetch_neurons(
            NeuronCriteria(bodyId=edges["bodyId_post"].unique().tolist()), client=client
        )
        labels = partners.set_index("bodyId")
        post_type = labels["type"].reindex(edges["bodyId_post"]).fillna("").astype(str)
        post_class = labels.get("class", pd.Series(dtype=object)).reindex(
            edges["bodyId_post"]
        ).fillna("").astype(str)
        compartment = label_compartments(post_type, post_class)
        counts = edges.assign(compartment=compartment.to_numpy()).groupby("compartment")[
            "weight"
        ].sum()
        counts = counts.reindex(list(SHARE_DENOMINATOR), fill_value=0)
        total = float(counts.sum())
        boot_edges = pd.DataFrame({"compartment": counts.index, "syn": counts.to_numpy()})
        try:
            boot = bootstrap_compartment_shares(boot_edges, resamples=1000, seed=RANDOM_SEED)
            lh_ci = (boot["lh_share"]["lo"], boot["lh_share"]["hi"])
        except ValueError:
            lh_ci = (float("nan"), float("nan"))
        rows.append(
            {
                "dataset": "MaleCNS v1.0",
                "cell_type": pn_type,
                "n_pn": int(len(pn_neurons)),
                "total_out": int(total),
                "lh_share": float(counts["LH"] / total) if total else float("nan"),
                "lh_ci": lh_ci,
                "kc_share": float(counts["KC"] / total) if total else float("nan"),
            }
        )
    return pd.DataFrame(rows)


__all__ = [
    "banc_metric4",
    "banc_pn_edges",
    "banc_population",
    "granularity_check",
    "load_banc_edges",
    "load_banc_meta",
    "malecns_metric4",
    "replicate_table",
    "resolve_banc_type",
]
