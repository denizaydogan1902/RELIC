"""Connection-table loading and conversion to signed sparse matrices."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .config import COLUMN_ALIASES, CONNECTIONS_PATH


def _resolve_columns(columns: list[str]) -> dict[str, str]:
    """Map logical names (pre/post/syn/nt) onto the table's actual column names."""
    lookup = {c.lower(): c for c in columns}
    resolved: dict[str, str] = {}
    for logical, aliases in COLUMN_ALIASES.items():
        for alias in aliases:
            if alias.lower() in lookup:
                resolved[logical] = lookup[alias.lower()]
                break
        else:
            if logical == "nt":
                continue  # optional
            raise KeyError(
                f"connection table has no column for {logical!r}; looked for {aliases}; "
                f"available: {sorted(columns)}"
            )
    return resolved


def load_connections(
    path: Path | str = CONNECTIONS_PATH,
    *,
    min_synapses: int = 1,
) -> pd.DataFrame:
    """Load the proofread connection table as ``[pre, post, syn]`` (plus ``nt`` if present).

    The release is split by neuropil, so several rows can describe the same neuron pair;
    ``aggregate_connections`` is what sums them. Loading does not aggregate, so that
    neuropil-resolved analyses stay possible.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"Connection table not found at {path}. Run `fwa data-status` for setup hints."
        )
    raw = pd.read_feather(path)
    cols = _resolve_columns(list(raw.columns))

    keep = pd.DataFrame(
        {
            "pre": raw[cols["pre"]].astype("int64"),
            "post": raw[cols["post"]].astype("int64"),
            "syn": pd.to_numeric(raw[cols["syn"]]).astype("int64"),
        }
    )
    if "nt" in cols:
        keep["nt"] = raw[cols["nt"]].fillna("").astype(str).str.strip().str.lower()

    if min_synapses > 1:
        keep = keep[keep["syn"] >= min_synapses].reset_index(drop=True)
    return keep


def aggregate_connections(connections: pd.DataFrame) -> pd.DataFrame:
    """Collapse neuropil-split rows into one row per (pre, post)."""
    return (
        connections.groupby(["pre", "post"], as_index=False)["syn"]
        .sum()
        .sort_values(["pre", "post"])
        .reset_index(drop=True)
    )


def edge_weights(
    connections: pd.DataFrame, *, normalise: str | None = None
) -> pd.DataFrame:
    """Add the pre-registered weight column ``w = log1p(syn)``.

    ``normalise="presynaptic"`` divides each row by its total absolute weight
    (sensitivity analysis only; the primary analysis is unnormalised).
    """
    out = connections.copy()
    out["w"] = np.log1p(out["syn"].astype("float64"))
    if normalise == "presynaptic":
        totals = out.groupby("pre")["w"].transform("sum")
        out["w"] = out["w"] / totals.replace(0.0, np.nan)
        out["w"] = out["w"].fillna(0.0)
    elif normalise is not None:
        raise ValueError(f"unknown normalise mode {normalise!r}")
    return out


def to_sparse(
    edges: pd.DataFrame,
    ids: np.ndarray,
    *,
    sign_by_pre: pd.Series | None = None,
    weight_col: str = "w",
) -> sp.csr_matrix:
    """Build a square ``(n, n)`` CSR matrix over ``ids``; entries are ``w`` * presign.

    ``sign_by_pre`` is indexed by ``root_id``; missing presynaptic neurons default to +1
    with a warning-worthy count returned by ``matrix_report``.
    """
    ids = np.asarray(ids, dtype="int64")
    n = ids.size
    if n == 0:
        return sp.csr_matrix((0, 0), dtype="float64")
    index = pd.Index(ids)
    pre_pos = index.get_indexer(edges["pre"].to_numpy())
    post_pos = index.get_indexer(edges["post"].to_numpy())

    valid = (pre_pos >= 0) & (post_pos >= 0)
    if not valid.all():
        raise ValueError(
            "edges reference neurons outside the supplied id set; "
            f"{int((~valid).sum())} such edges. Filter first with `induced_edges`."
        )

    values = edges[weight_col].to_numpy(dtype="float64")
    if sign_by_pre is not None:
        signs = sign_by_pre.reindex(edges["pre"].to_numpy()).fillna(1).to_numpy(dtype="float64")
        values = values * signs

    matrix = sp.coo_matrix((values, (pre_pos, post_pos)), shape=(n, n)).tocsr()
    matrix.sum_duplicates()
    return matrix


def induced_edges(edges: pd.DataFrame, ids: np.ndarray) -> pd.DataFrame:
    """Edges with both endpoints inside ``ids``."""
    keep = set(int(i) for i in np.asarray(ids))
    mask = edges["pre"].isin(keep).to_numpy() & edges["post"].isin(keep).to_numpy()
    return edges.loc[mask].reset_index(drop=True)


def matrix_report(matrix: sp.csr_matrix) -> dict[str, float | int]:
    """Basic sanity statistics for a signed weight matrix."""
    dense_abs = np.abs(matrix.data)
    return {
        "n": int(matrix.shape[0]),
        "nnz": int(matrix.nnz),
        "total_weight": float(matrix.data.sum()),
        "total_abs_weight": float(dense_abs.sum()),
        "n_excitatory": int((matrix.data > 0).sum()),
        "n_inhibitory": int((matrix.data < 0).sum()),
        "n_zero": int((matrix.data == 0).sum()),
    }
