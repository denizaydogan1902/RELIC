"""Figure 4: evolutionary trajectory — ancestral states on the tree, larva vs adult.

Left panel: the melanogaster-subgroup tree with branch lengths in My, the measured tip
values, and the BM ancestral estimates at the root (DM2 glomerular volume, Or22a OSN number,
ab3a tuning state from parsimony).

Right panel: the LH vs KC split of PN output, larval olfactory PNs against both adult
individuals. This is the one panel where the paper's own metric is repeated across a
metamorphosis rather than across species, so the values are the computed ones, not
literature proxies.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .config import DIVERGENCE_MY, FIGURE4_PATH, SPECIES_LABELS

LH_COLOR = "#D62728"
KC_COLOR = "#1F77B4"
TREE_COLOR = "#333333"


def _tree_panel(
    ax, bm: pd.DataFrame, parsimony: pd.DataFrame, band: pd.DataFrame | None = None
) -> None:
    split = DIVERGENCE_MY["mel_sim_sech"]
    half = DIVERGENCE_MY["sim_sech"] / 2.0
    node_x = split - half
    y = {"mel": 2.25, "sech": 1.20, "sim": 0.15}
    root_y = 1.20

    ax.plot([0, split], [y["mel"], y["mel"]], color=TREE_COLOR, lw=2.2)
    ax.plot([0, 0], [root_y, y["mel"]], color=TREE_COLOR, lw=2.2)
    ax.plot([0, node_x], [root_y, root_y], color=TREE_COLOR, lw=2.2)
    ax.plot([node_x, split], [root_y, y["sech"]], color=TREE_COLOR, lw=2.2)
    ax.plot([node_x, split], [root_y, y["sim"]], color=TREE_COLOR, lw=2.2)

    volume = bm.set_index("trait").loc["dm2_glomerulus_volume_um3"]
    osn = bm.set_index("trait").loc["or22a_osn_relative"]

    for species, yy in y.items():
        label = SPECIES_LABELS[species]
        detail = (
            f"{volume[species]:,.0f} um$^3$ DM2\n"
            f"Or22a {osn[species]:.2f}x"
            if species != "mel"
            else f"{volume[species]:,.0f} um$^3$ DM2\nOr22a 1.00x (reference)"
        )
        offset = 0.06 if species != "sim" else 0.10
        ax.text(split + offset, yy, f"{label}\n{detail}", va="center", fontsize=9)

    state = parsimony.iloc[0]["root"] if len(parsimony) else "?"
    ou_text = ""
    if band is not None and len(band):
        row = band.set_index("trait").loc["dm2_glomerulus_volume_um3"]
        ou_text = f"\nOU band {row['ou_root_min']:,.0f}-{row['ou_root_max']:,.0f}"

    ax.scatter([0], [root_y], s=70, marker="D", color="#999999", zorder=5, alpha=0.7)
    ax.text(
        0.06,
        root_y + 0.34,
        "model-based extrapolation (n=3 taxa)\n"
        f"BM root DM2 {volume['root']:,.0f} um$^3$\n"
        f"BM CI [{volume['ci_low']:,.0f}-{volume['ci_high']:,.0f}] (not informative)\n"
        f"Or22a {osn['root']:.2f}x{ou_text}\n"
        f"ab3a state {state}\n"
        "load-bearing comparison is descriptive (sister pair)",
        fontsize=8.5,
        va="bottom",
        bbox={"boxstyle": "round,pad=0.35", "fc": "#F2F2F2", "ec": "#999999", "lw": 0.8, "alpha": 0.9},
    )
    ax.text(
        split / 2,
        -0.28,
        f"~{DIVERGENCE_MY['mel_sim_sech']:.2f} My (mel vs sim/sech)   "
        f"~{DIVERGENCE_MY['sim_sech']:.3f} My (sim vs sech)",
        fontsize=8,
        color="#555555",
        ha="center",
    )
    ax.set_xlim(-0.12, split + 1.35)
    ax.set_ylim(-0.45, 2.95)
    ax.set_xlabel("time from the melanogaster-subgroup ancestor (My)")
    ax.set_yticks([])
    ax.set_title("A  ancestral reconstruction of the DM2 (feeding) channel", fontsize=11, loc="left")
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)


def _larva_panel(ax, table: pd.DataFrame) -> None:
    labels = [
        f"{row.dataset.split(' (')[0]}\n{row.channel}"
        for row in table.itertuples(index=False)
    ]
    positions = np.arange(len(table))
    height = 0.36
    ax.barh(positions - height / 2, table["lh_share"], height, color=LH_COLOR, label="LH share")
    ax.barh(positions + height / 2, table["kc_share"], height, color=KC_COLOR, label="KC share")

    for pos, (_, row) in zip(positions, table.iterrows()):
        ax.text(
            max(row["lh_share"], row["kc_share"]) + 0.012,
            pos,
            f"LH/KC {row['lh_kc_ratio']:.2f}",
            va="center",
            fontsize=8.5,
            color="#333333",
        )
    ax.set_yticks(positions)
    ax.set_yticklabels(labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.72)
    ax.set_xlabel("share of third-order PN output")
    ax.set_title("B  LH vs KC routing: larva to adult", fontsize=11, loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower right")
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", color="#DDDDDD", lw=0.6)
    ax.set_axisbelow(True)


def render_figure4(
    table: pd.DataFrame,
    bm: pd.DataFrame,
    parsimony: pd.DataFrame,
    path: Path | str = FIGURE4_PATH,
    *,
    band: pd.DataFrame | None = None,
    dpi: int = 300,
) -> Path:
    """Write the two-panel figure at 300 dpi."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig, (left, right) = plt.subplots(
        1, 2, figsize=(13.0, 6.2), gridspec_kw={"width_ratios": [1.0, 1.1]}
    )
    _tree_panel(left, bm, parsimony, band)
    _larva_panel(right, table)
    fig.tight_layout()
    fig.savefig(path, dpi=dpi)
    plt.close(fig)
    return path


__all__ = ["render_figure4"]
