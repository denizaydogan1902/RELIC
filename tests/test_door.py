from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from flywire_atavism.door import (
    build_stimulus,
    load_door_matrix,
    matched_controls,
    receptor_rates,
)


def _write_matrix(tmp_path, rows, receptors):
    """Write a DoOR-style semicolon CSV with an InChIKey row index and an sfr row."""
    header = ";" + ";".join(f'"{r}"' for r in receptors)
    lines = [header, "sfr" + ";0" * len(receptors)]
    for key, values in rows.items():
        cells = ["NA" if v is None else f"{v:.4f}" for v in values]
        lines.append(key + ";" + ";".join(cells))
    path = tmp_path / "matrix.csv"
    path.write_text("\n".join(lines) + "\n")
    return path


RECEPTORS = ["Or49a", "Or85f", "Or22a"]

# Two odorants share almost the whole tuning profile; one of them additionally drives
# Or49a/Or85f strongly, the other does not. A third drives Or49a but has a very
# different profile, and a fourth was never measured for Or85f.
ROWS = {
    "TARGET": [0.60, 0.50, 0.00, 0.10, 0.20, 0.00],
    "CONTROL": [0.02, 0.01, 0.00, 0.11, 0.19, 0.01],
    "OFFPROFILE": [0.70, 0.65, 0.00, 0.90, 0.80, 0.70],
    "UNMEASURED": [0.01, None, 0.00, 0.10, 0.18, 0.00],
}
ALL_RECEPTORS = RECEPTORS + ["Or1a", "Or7a", "Or22b"]


@pytest.fixture
def matrix(tmp_path):
    return load_door_matrix(_write_matrix(tmp_path, ROWS, ALL_RECEPTORS))


def test_placeholder_row_is_dropped(matrix):
    assert "sfr" not in matrix.index
    assert len(matrix) == len(ROWS)


def test_missing_measurements_stay_nan(matrix):
    assert np.isnan(matrix.loc["UNMEASURED", "Or85f"])
    assert matrix.loc["TARGET", "Or49a"] == pytest.approx(0.60)


def test_build_stimulus_summaries(matrix):
    stimulus = build_stimulus(matrix, "TARGET", "target")
    assert stimulus.intensity == pytest.approx(1.40 / 6)
    assert stimulus.n_measured == 6
    assert stimulus.activation(("Or49a", "Or85f")) == pytest.approx(0.60)


def test_matched_controls_require_measured_target(matrix):
    target = build_stimulus(matrix, "TARGET", "target")
    controls = matched_controls(matrix, target, ("Or49a", "Or85f"), n=5, min_measured=5)
    names = list(controls["key"])
    # UNMEASURED never qualifies: its "no activation" is untested, not observed.
    assert "UNMEASURED" not in names
    # OFFPROFILE disqualifies on activation, TARGET on activation too.
    assert names == ["CONTROL"]
    assert controls["target_activation"].iloc[0] == pytest.approx(0.02)


def test_matched_controls_rank_by_tuning_similarity(matrix):
    target = build_stimulus(matrix, "TARGET", "target")
    controls = matched_controls(
        matrix, target, ("Or49a", "Or85f"), n=5, ceiling=0.75, exclude=(target.key,), min_measured=5
    )
    assert list(controls["key"])[:2] == ["CONTROL", "OFFPROFILE"]
    assert controls["similarity"].is_monotonic_decreasing


def test_matched_controls_exclude_list(matrix):
    target = build_stimulus(matrix, "TARGET", "target")
    controls = matched_controls(
        matrix, target, ("Or49a", "Or85f"), n=5, ceiling=0.75, exclude=("CONTROL",), min_measured=5
    )
    assert "CONTROL" not in list(controls["key"])


def test_receptor_rates_use_max_for_coexpressed_receptors(matrix):
    glomerulus = pd.Series({"Or49a": "DL4", "Or85f": "DL4", "Or22a": "DM2"})
    rates = receptor_rates(matrix, glomerulus, "TARGET", max_rate_hz=100.0)
    assert rates["DL4"] == pytest.approx(60.0)  # max(0.60, 0.50) * 100
    assert rates["DM2"] == pytest.approx(0.0)
