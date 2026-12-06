"""Sprint 5: larval vs adult olfactory architecture (Winding et al. 2023).

The larval brain is the same circuit at ~1/50 the cell count: 21 olfactory receptor types
(one pair of ORNs each), 21 uniglomerular plus a handful of multiglomerular projection
neurons, ~150 Kenyon cells and ~200 lateral-horn neurons. That makes it the only place
where the *same* LH-vs-KC partition can be measured with the metric used on the adult.

Data: Supplementary Data S1 of Winding et al. 2023, mirrored at
github.com/brain-networks/larval-drosophila-connectome — an annotation table (one row per
homologous left/right pair) and square all-all connectivity matrices in synapse counts.

Two honest limits, both reported rather than smoothed over:

* The annotation table covers 2610 of the 2952 neurons in the matrix; synapses onto the
  unannotated remainder land in ``other``. The adult tables have the same issue, so the
  ``other`` column is compared, never ignored.
* Larval cell types are coarse (``PN``, ``KC``, ``LHN``); there is no larval analogue of an
  identified glomerulus-to-LH type, so the comparison is at the compartment level only.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    LARVA_ANNOTATIONS_PATH,
    LARVA_MATRIX_PATH,
    LARVA_OLFACTORY_PN_LABEL,
    SHARE_DENOMINATOR,
)


def load_larva_annotations(path: Path | str = LARVA_ANNOTATIONS_PATH) -> pd.DataFrame:
    """One row per neuron, expanded from the left/right homologous pairs."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"larval annotations not found at {path}")
    raw = pd.read_csv(path)
    rows = []
    for _, record in raw.iterrows():
        for side, value in (("L", record["left_id"]), ("R", record["right_id"])):
            if isinstance(value, str) and value.strip().lower() == "no pair":
                continue
            rows.append(
                {
                    "id": int(value),
                    "celltype": record["celltype"],
                    "annotation": record["additional_annotations"]
                    if isinstance(record["additional_annotations"], str)
                    else "",
                    "side": side,
                }
            )
    return pd.DataFrame(rows).drop_duplicates("id").set_index("id")


def load_larva_matrix(path: Path | str = LARVA_MATRIX_PATH) -> pd.DataFrame:
    """All-all synapse-count matrix (pre rows, post columns), integer IDs."""
    matrix = pd.read_csv(path, index_col=0)
    matrix.index = matrix.index.astype("int64")
    matrix.columns = matrix.columns.astype("int64")
    return matrix


def larva_compartments(
    neurons: pd.DataFrame, ids: pd.Series | np.ndarray
) -> np.ndarray:
    """KC / LH / PN / other for the given neuron IDs, from the larval annotation."""
    celltype = neurons["celltype"].reindex(ids).fillna("").astype(str).to_numpy()
    return np.where(
        celltype == "KC",
        "KC",
        np.where(celltype == "LHN", "LH", np.where(celltype == "PN", "PN", "other")),
    )


def larva_metric4(
    neurons: pd.DataFrame | None = None,
    matrix: pd.DataFrame | None = None,
    *,
    olfactory_only: bool = True,
    return_edges: bool = False,
) -> dict[str, object]:
    """Metric 4 in the larva: where olfactory PN output lands (LH vs KC).

    ``olfactory_only`` restricts the source to PNs annotated as carrying olfactory input;
    the broader set also contains gustatory, mechanosensory and nociceptive second-order
    neurons, which have nothing to do with this figure.
    """
    if neurons is None or matrix is None:
        neurons = load_larva_annotations() if neurons is None else neurons
        matrix = load_larva_matrix() if matrix is None else matrix

    annotation = neurons["annotation"].reindex(matrix.index).fillna("").astype(str)
    celltype = neurons["celltype"].reindex(matrix.index).fillna("").astype(str)
    is_pn = celltype.eq("PN")
    if olfactory_only:
        is_pn &= annotation.str.contains(LARVA_OLFACTORY_PN_LABEL, regex=False)

    pn_ids = matrix.index[is_pn.to_numpy()]
    if pn_ids.size == 0:
        raise LookupError("no larval projection neurons matched the annotation filter")

    target = larva_compartments(neurons, matrix.columns)
    out = matrix.loc[pn_ids]
    raw_counts = (
        pd.Series(out.to_numpy().sum(axis=0), index=matrix.columns).groupby(target).sum()
    )
    pn_synapses = int(raw_counts.get("PN", 0))
    by_compartment = raw_counts.reindex(list(SHARE_DENOMINATOR), fill_value=0)
    denominator = float(by_compartment[list(SHARE_DENOMINATOR)].sum())
    labels = neurons["celltype"].reindex(matrix.columns)
    # An empty string is an unlabelled neuron in the larval table; counting it as annotated
    # would overstate coverage, which is the one number this function must not inflate.
    annotated = int(labels.fillna("").astype(str).str.strip().ne("").sum())

    result: dict[str, object] = {
        "n_pn": int(pn_ids.size),
        "n_targets": int(matrix.shape[1]),
        "n_annotated_targets": annotated,
        "total_out": int(denominator),
        "PN_syn": pn_synapses,
        "lh_share": float(by_compartment["LH"] / denominator) if denominator else float("nan"),
        "kc_share": float(by_compartment["KC"] / denominator) if denominator else float("nan"),
        "other_share": float(by_compartment["other"] / denominator) if denominator else float("nan"),
        "lh_kc_ratio": float(by_compartment["LH"] / by_compartment["KC"])
        if by_compartment.get("KC", 0)
        else float("inf"),
    }
    if return_edges:
        result["counts"] = by_compartment
    return result


def adult_reference() -> pd.DataFrame:
    """The adult tables this is compared against: FAFB v783 and BANC v888."""
    from .annotations import assign_neurotransmitter, load_annotations
    from .circuits import pn_output_table
    from .config import BANC_EDGES_V2_PATH
    from .connectivity import aggregate_connections, load_connections
    from .replicate import banc_metric4, load_banc_edges, load_banc_meta

    annotations = assign_neurotransmitter(load_annotations())
    connections = aggregate_connections(load_connections())
    fafb = pn_output_table(annotations, connections)
    meta = load_banc_meta()
    edges = load_banc_edges(BANC_EDGES_V2_PATH)

    rows = []
    for pn_type in ("DL4_adPN", "DM2_lPN"):
        if pn_type in fafb.index:
            row = fafb.loc[pn_type]
            rows.append(
                {
                    "dataset": "FAFB v783 (adult)",
                    "channel": pn_type,
                    "lh_share": float(row["lh_share"]),
                    "kc_share": float(row["kc_share"]),
                }
            )
        banc = banc_metric4(meta, edges, pn_type, resamples=200)
        rows.append(
            {
                "dataset": "BANC v888 (adult)",
                "channel": pn_type,
                "lh_share": float(banc.get("lh_share", np.nan)),
                "kc_share": float(banc.get("kc_share", np.nan)),
            }
        )
    return pd.DataFrame(rows)


def comparison(larva: dict[str, object] | None = None) -> pd.DataFrame:
    """Larva vs both adult individuals, one row per measurement."""
    larva = larva_metric4() if larva is None else larva
    rows = [
        {
            "dataset": "L1 larva (Winding 2023)",
            "channel": "all olfactory PNs",
            "lh_share": larva["lh_share"],
            "kc_share": larva["kc_share"],
        }
    ]
    table = pd.DataFrame(rows)
    table = pd.concat([table, adult_reference()], ignore_index=True)
    table["lh_kc_ratio"] = table["lh_share"] / table["kc_share"].replace(0, np.nan)
    return table


__all__ = [
    "adult_reference",
    "comparison",
    "larva_compartments",
    "larva_metric4",
    "load_larva_annotations",
    "load_larva_matrix",
]
