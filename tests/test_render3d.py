"""Figure 1: cell selection and skeleton-to-segment conversion (no network)."""

from __future__ import annotations

import numpy as np
import pandas as pd

from flywire_atavism.render3d import _segments, select_targets


def _annotations() -> pd.DataFrame:
    rows = []
    root = 100
    for cell_type, count in [
        ("ORN_DL4", 12),
        ("DL4_adPN", 2),
        ("LHAV1a1", 3),
        ("ORN_DM2", 10),
        ("DM2_lPN", 4),
        ("KCab", 30),
        ("ORN_DA1", 5),
    ]:
        for _ in range(count):
            rows.append({"root_id": root, "cell_type": cell_type})
            root += 1
    return pd.DataFrame(rows).set_index("root_id", drop=False)


def test_select_targets_caps_orns_but_keeps_all_pns_and_lh():
    groups = select_targets(_annotations(), max_orn=3, kc_sample=5)
    escape = groups["escape"].root_ids
    feeding = groups["feeding"].root_ids
    assert escape.size == 3 + 2 + 3  # capped ORNs + PNs + every LH target
    assert feeding.size == 3 + 4
    assert groups["kc"].root_ids.size == 5
    # The competing glomerulus must never leak into either channel.
    leaked = set(escape.tolist()) | set(feeding.tolist())
    assert not leaked & set(_annotations().index[_annotations()["cell_type"].eq("ORN_DA1")])


def test_segments_are_nan_separated_pairs():
    nodes = pd.DataFrame(
        {
            "node_id": [1, 2, 3],
            "parent_id": [-1, 1, 2],
            "x": [0.0, 1.0, 2.0],
            "y": [0.0, 0.0, 0.0],
            "z": [0.0, 0.0, 0.0],
        }
    )
    x, y, z = _segments(nodes, stride=1)
    assert len(x) == 6  # two edges, each padded with a NaN row
    assert np.isnan(x[2]) and np.isnan(z[5])
    assert x[0] == 0.0 and x[1] == 1.0  # root edge goes parent -> child
