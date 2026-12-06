"""DoOR 2.0 stimulus layer: response matrix, receptor tuning, matched controls.

DoOR ships as an R data package whose ``data/`` directory holds plain (semicolon
separated) CSVs, so no R runtime is needed. Everything here is deterministic: the
control-selection rule is frozen in PREREGISTRATION.md A3 and unit tested.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    CONTROL_MAX_TARGET_ACTIVATION,
    CONTROL_MIN_MEASURED_RECEPTORS,
    CONTROL_N,
    DOOR_GENERALISTS,
    DOOR_JUNK_NAMES,
    DOOR_MAPPINGS_PATH,
    DOOR_MATRIX_PATH,
    DOOR_ODOR_PATH,
    DOOR_PLACEHOLDER_ROWS,
    DOOR_SEPARATOR,
    DOOR_STIMULI,
)


def load_door_matrix(path: Path | str = DOOR_MATRIX_PATH) -> pd.DataFrame:
    """Load the DoOR consensus matrix: rows are odorants (InChIKey), columns receptors.

    Measured values are kept as ``NaN`` rather than zero: "not measured" and "measured
    zero" are different claims and the control rule depends on the distinction.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"DoOR matrix not found at {path}. Run `fwa door-status` for the download command."
        )
    matrix = pd.read_csv(path, sep=DOOR_SEPARATOR, index_col=0)
    matrix = matrix.drop(index=[i for i in matrix.index if str(i).lower() in DOOR_PLACEHOLDER_ROWS])
    return matrix.astype("float64")


def load_odor_names(path: Path | str = DOOR_ODOR_PATH) -> pd.Series:
    """Map InChIKey -> odorant name.

    ``odor.csv.gz`` starts with an unnamed integer column, so the file must be read without
    ``index_col`` and indexed on ``InChIKey`` explicitly.
    """
    odors = pd.read_csv(path, sep=DOOR_SEPARATOR)
    odors = odors.dropna(subset=["Name", "InChIKey"])
    odors = odors.drop_duplicates(subset="InChIKey", keep="first")
    return odors.set_index("InChIKey")["Name"].astype(str)


def load_receptor_glomerulus(path: Path | str = DOOR_MAPPINGS_PATH) -> pd.Series:
    """Map receptor gene -> antennal-lobe glomerulus (DoOR's own mapping table)."""
    mapping = pd.read_csv(path, sep=DOOR_SEPARATOR, index_col=0)
    mapping = mapping[["receptor", "glomerulus"]].dropna()
    mapping = mapping[mapping["glomerulus"].astype(str).str.match(r"^[A-Za-z]+\d")]
    mapping = mapping.drop_duplicates(subset="receptor", keep="first")
    mapping = mapping.set_index("receptor")
    if mapping.index.has_duplicates:  # defensive: .get must return a scalar
        raise ValueError("duplicated receptor rows in the DoOR receptor->glomerulus map")
    return mapping["glomerulus"].astype(str)


@dataclass(frozen=True)
class Stimulus:
    """One odour: its DoOR key, the receptor activation vector and derived summaries."""

    name: str
    key: str
    receptors: pd.Series  # index = receptor, value = normalised activation (NaN kept)
    intensity: float  # mean activation over measured receptors
    n_measured: int

    def activation(self, receptors: tuple[str, ...] | list[str]) -> float:
        values = [self.receptors.get(r, np.nan) for r in receptors]
        finite = [v for v in values if np.isfinite(v)]
        return float(max(finite)) if finite else float("nan")


def build_stimulus(matrix: pd.DataFrame, key: str, name: str) -> Stimulus:
    """Extract one odour's profile from the matrix."""
    if key not in matrix.index:
        raise KeyError(f"{name!r} ({key}) is not a row of the DoOR matrix")
    row = matrix.loc[key]
    measured = row.dropna()
    return Stimulus(
        name=name,
        key=key,
        receptors=row,
        intensity=float(measured.mean()) if len(measured) else float("nan"),
        n_measured=int(len(measured)),
    )


def matched_controls(
    matrix: pd.DataFrame,
    target: Stimulus,
    receptors: tuple[str, ...] | list[str],
    *,
    names: pd.Series | None = None,
    n: int = CONTROL_N,
    ceiling: float = CONTROL_MAX_TARGET_ACTIVATION,
    min_measured: int = CONTROL_MIN_MEASURED_RECEPTORS,
    exclude: tuple[str, ...] | list[str] = (),
) -> pd.DataFrame:
    """Odours that drive the rest of the antenna like ``target`` but not its receptor.

    Rule (frozen, A3): the target's receptor columns are zeroed; every other odour is
    ranked by cosine similarity of its activation vector to that masked target vector.
    A candidate qualifies only if

    * every target receptor is **measured** for it (otherwise "no activation" is an
      untested claim, not an observation),
    * its maximum target-receptor activation is below ``ceiling``,
    * at least ``min_measured`` receptors were measured overall,
    * it is not a solvent/placeholder entry and not in ``exclude``.

    Returns the top ``n`` qualifying odours with their similarity and target activation.
    """
    if matrix.columns.has_duplicates:
        raise ValueError("DoOR matrix has duplicated receptor columns")
    values = matrix.fillna(0.0).to_numpy(dtype="float64")
    missing = matrix.isna().to_numpy()
    measured_total = (~missing).sum(axis=1)

    mask = np.zeros(values.shape[1], dtype=bool)
    for receptor in receptors:
        if receptor not in matrix.columns:
            raise KeyError(f"receptor {receptor!r} is not a DoOR column")
        mask[matrix.columns.get_loc(receptor)] = True

    target_vec = values[matrix.index.get_loc(target.key)].copy()
    target_vec[mask] = 0.0
    norm = np.linalg.norm(target_vec)
    if norm == 0:
        raise ValueError(f"target {target.name!r} has no activation outside its own receptors")
    similarity = values @ target_vec / (np.linalg.norm(values, axis=1) * norm + 1e-12)

    target_activation = np.nanmax(
        np.where(missing[:, mask], np.nan, values[:, mask]), axis=1
    )
    labels = names.reindex(matrix.index) if names is not None else pd.Series("", index=matrix.index)

    candidates = pd.DataFrame(
        {
            "name": labels.to_numpy(),
            "key": matrix.index.to_numpy(),
            "similarity": similarity,
            "target_activation": target_activation,
            "n_measured": measured_total,
            "measured_target": (~missing[:, mask]).all(axis=1),
        }
    )
    keep = (
        candidates["measured_target"]
        & (candidates["target_activation"] < ceiling)
        & (candidates["n_measured"] >= min_measured)
        & (~candidates["name"].isin(DOOR_JUNK_NAMES))
        & (~candidates["key"].isin(list(exclude)))
    )
    candidates = candidates.loc[keep]
    candidates = candidates.sort_values(["similarity", "name"], ascending=[False, True])
    return candidates.head(n)[
        ["name", "key", "similarity", "target_activation", "n_measured"]
    ].reset_index(drop=True)


def stimulus_sets(matrix: pd.DataFrame, names: pd.Series | None = None) -> pd.DataFrame:
    """One row per frozen stimulus (targets, controls, generalists) with its summaries."""
    rows = []
    for group, spec in DOOR_STIMULI.items():
        receptors = tuple(spec["receptors"])
        for role, mapping in (("target", spec["targets"]), ("control", spec["controls"])):
            for name, key in mapping.items():  # type: ignore[union-attr]
                stimulus = build_stimulus(matrix, key, name)
                rows.append(
                    {
                        "group": group,
                        "role": role,
                        "name": name,
                        "key": key,
                        "receptors": ",".join(receptors),
                        "intensity": stimulus.intensity,
                        "n_measured": stimulus.n_measured,
                        "target_activation": stimulus.activation(receptors),
                        "n_driven_receptors": int((stimulus.receptors.dropna() >= 0.5).sum()),
                    }
                )
    for name, key in DOOR_GENERALISTS.items():
        stimulus = build_stimulus(matrix, key, name)
        rows.append(
            {
                "group": "generalist",
                "role": "generalist",
                "name": name,
                "key": key,
                "receptors": "",
                "intensity": stimulus.intensity,
                "n_measured": stimulus.n_measured,
                "target_activation": np.nan,
                "n_driven_receptors": int((stimulus.receptors.dropna() >= 0.5).sum()),
            }
        )
    return pd.DataFrame(rows)


def receptor_rates(
    matrix: pd.DataFrame,
    glomerulus_by_receptor: pd.Series,
    key: str,
    *,
    max_rate_hz: float,
) -> pd.Series:
    """ORN firing rate per glomerulus for one odour.

    Co-expressing receptors are combined with ``max`` (an ORN type fires according to its
    strongest expressed receptor), missing measurements contribute nothing, and the DoOR
    activation in [0, 1] is scaled to ``max_rate_hz``.
    """
    row = matrix.loc[key]
    if isinstance(row, pd.DataFrame):  # duplicated odour key in the matrix
        row = row.iloc[0]
    rates: dict[str, float] = {}
    for receptor, value in row.items():
        if isinstance(value, pd.Series):  # duplicated receptor column
            value = value.max()
        glomerulus = glomerulus_by_receptor.get(receptor)
        if glomerulus is None or not np.isfinite(value):
            continue
        rates[glomerulus] = max(rates.get(glomerulus, 0.0), float(value) * max_rate_hz)
    return pd.Series(rates, dtype="float64").sort_index()
