"""Cell-type annotation loading and neurotransmitter/sign assignment."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

from .config import ANNOTATIONS_PATH, MODULATORY_SIGN, NT_SIGN

#: Columns we keep from the annotation release; the rest is dropped to keep joins cheap.
_ANNOTATION_COLUMNS = (
    "root_id",
    "super_class",
    "cell_class",
    "cell_sub_class",
    "supertype",
    "cell_type",
    "hemibrain_type",
    "top_nt",
    "top_nt_conf",
    "known_nt",
    "known_nt_source",
    "side",
    "status",
)


def load_annotations(path: Path | str = ANNOTATIONS_PATH) -> pd.DataFrame:
    """Load the v783 neuron annotation table, indexed by ``root_id``.

    Only neurons are in this file (non-neuron annotations ship separately), and the file
    is one row per neuron, so a duplicate ``root_id`` means the release changed shape and
    is treated as an error rather than silently de-duplicated.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"Annotation table not found at {path}. Run `fwa data-status` for setup hints."
        )
    df = pd.read_csv(
        path,
        sep="\t",
        usecols=list(_ANNOTATION_COLUMNS),
        dtype={"root_id": "int64", "hemibrain_type": "object", "status": "object"},
        low_memory=False,
    )
    if df["root_id"].duplicated().any():
        n_dup = int(df["root_id"].duplicated().sum())
        raise ValueError(f"{n_dup} duplicated root_id values in {path}; refusing to join")
    return df.set_index("root_id", drop=False).sort_index()


def _clean_str(series: pd.Series) -> pd.Series:
    """Normalise a string column: NaN -> "", strip, lowercase for NT names only later."""
    return series.fillna("").astype(str).str.strip()


#: Co-transmitters are recorded as one comma-separated field (e.g. "acetylcholine, snpf").
_NT_SEPARATOR = re.compile(r"[,;/&+]|\band\b", re.IGNORECASE)


def _canonical_nt(values: pd.Series) -> tuple[pd.Series, pd.Series]:
    """Collapse multi-transmitter strings to one canonical name.

    Returns ``(canonical, all_tokens)``. The canonical name is the first token that is a
    known fast transmitter; if none is, it is the first token (so a purely modulatory
    annotation stays modulatory rather than being silently dropped). Co-transmitters are
    kept verbatim in ``all_tokens`` for the run log.
    """

    def tokens(value: object) -> list[str]:
        if not isinstance(value, str):
            return []
        return [t.strip() for t in _NT_SEPARATOR.split(value.lower()) if t and t.strip()]

    split = values.map(tokens)
    canonical = split.map(lambda ts: next((t for t in ts if t in NT_SIGN), ts[0] if ts else None))
    canonical = canonical.astype(object).where(canonical.notna(), np.nan)
    all_tokens = split.map(lambda ts: ", ".join(ts))
    return canonical, all_tokens


def assign_neurotransmitter(annotations: pd.DataFrame) -> pd.DataFrame:
    """Resolve a transmitter and a fast-pathway sign for every neuron.

    Policy (PREREGISTRATION.md §4): ``known_nt`` wins over ``top_nt``. Neurons where no
    value is available, and neurons whose transmitter is modulatory, get sign 0 and are
    excluded from the v1 fast pathway.

    Returns a new frame with columns ``nt``, ``nt_source``, ``nt_conf``, ``sign``,
    ``modulatory``, ``nt_unresolved``.
    """
    out = annotations.copy()
    known = _clean_str(out["known_nt"])
    top = _clean_str(out["top_nt"])
    conf = pd.to_numeric(out.get("top_nt_conf"), errors="coerce")

    known_nt, known_all = _canonical_nt(known)
    top_nt, top_all = _canonical_nt(top)
    use_known = known_nt.notna()

    out["nt"] = known_nt.where(use_known, top_nt)
    out["nt_all"] = known_all.where(use_known, top_all)
    out["nt_source"] = np.where(use_known, "known_nt", "top_nt")
    out["nt_conf"] = conf
    out["nt_unresolved"] = out["nt"].isna()
    # A prediction without a resolved transmitter carries no usable confidence.
    out.loc[out["nt_unresolved"], "nt_conf"] = np.nan

    out["sign"] = out["nt"].map(NT_SIGN).astype("Int64").fillna(MODULATORY_SIGN).astype("int8")
    out["modulatory"] = out["sign"] == MODULATORY_SIGN
    return out


def resolve_group(
    annotations: pd.DataFrame,
    *names: str,
    column: str = "cell_type",
    strict: bool = True,
) -> np.ndarray:
    """Return sorted ``root_id`` values whose ``column`` equals any of ``names``.

    Matching is exact on the normalised column; prefixes would silently pull in the wrong
    cells (``ORN_DL4`` vs ``ORN_DL4x``), so callers must name the type precisely.
    """
    if column not in annotations.columns:
        raise KeyError(f"{column!r} is not an annotation column")
    if not names:
        raise ValueError("resolve_group needs at least one cell-type name")
    values = _clean_str(annotations[column])
    mask = values.isin(names).to_numpy()
    ids = np.sort(annotations.index.to_numpy()[mask])
    if strict and ids.size == 0:
        raise LookupError(f"no neurons match {names!r} in column {column!r}")
    return ids


def describe_group(annotations: pd.DataFrame, names: tuple[str, ...] | list[str]) -> pd.DataFrame:
    """Per-side, per-transmitter breakdown of a cell-type group (used by CHECKPOINTs)."""
    values = _clean_str(annotations["cell_type"])
    sub = annotations[values.isin(names).to_numpy()].copy()
    labelled = sub.assign(
        nt=sub["nt"] if "nt" in sub.columns else _clean_str(sub["known_nt"]),
        side=_clean_str(sub["side"]).replace("", "unassigned"),
    )
    return (
        labelled.groupby(["cell_type", "side", "nt"], dropna=False)
        .size()
        .rename("n")
        .reset_index()
        .sort_values(["cell_type", "side", "nt"])
    )
