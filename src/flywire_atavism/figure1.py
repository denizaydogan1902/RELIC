"""Figure 1: three orthogonal views of the two olfactory channels.

The three source images (``önden``, ``üstten``, ``yandan``) are screenshots of the
interactive Plotly export. They carry the viewer chrome (title bar, modebar) and the
built-in legend, and the lateral capture additionally carries an OS screenshot
notification. This module crops the chrome away, trims each view to its neural content,
and stacks the three views into one journal figure with a single shared legend.

Run::

    python -m flywire_atavism.figure1
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from PIL import Image

from .config import FIGURES_DIR

#: Source views, in panel order. ``top_skip`` removes the viewer title/modebar; the lateral
#: capture needs a deeper crop because of the screenshot notification overlay.
VIEWS = (
    ("A", "Frontal", "önden.png", 112),
    ("B", "Dorsal", "üstten.png", 112),
    ("C", "Lateral", "yandan.png", 118),
)

#: Bottom band that holds the viewer's own legend, removed from every source.
BOTTOM_SKIP = 150

#: Final figure width in inches (180 mm, a full-width journal figure).
WIDTH_IN = 7.0

ESCAPE = "#D62728"
FEEDING = "#1F77B4"
SHELL = "#D9D9D9"
KC = "#BFBFBF"


def content_box(image: Image.Image, pad: int = 8) -> Image.Image:
    """Trim a screenshot to its neural content, with ``pad`` pixels of margin.

    Screenshots carry a one-pixel frame at the image edge, which a plain non-white
    bounding box would keep and which would defeat the trim. The four outermost pixels
    are therefore ignored, and a row or column counts as content only if it holds at
    least a handful of non-white pixels.
    """
    rgb = image.convert("RGB")
    array = np.asarray(rgb).astype(int)
    # The neuropil shell is very light grey, so the threshold has to be generous.
    mask = array.min(axis=2) < 244
    mask[:4, :] = False
    mask[-4:, :] = False
    mask[:, :4] = False
    mask[:, -4:] = False

    rows = np.where(mask.sum(axis=1) >= 8)[0]
    cols = np.where(mask.sum(axis=0) >= 8)[0]
    if rows.size == 0 or cols.size == 0:
        return rgb
    top, bottom = int(rows.min()), int(rows.max())
    left, right = int(cols.min()), int(cols.max())
    width, height = rgb.size
    return rgb.crop(
        (
            max(left - pad, 0),
            max(top - pad, 0),
            min(right + pad, width),
            min(bottom + pad, height),
        )
    )


def load_view(name: str, top_skip: int) -> Image.Image:
    path = FIGURES_DIR / name
    if not path.exists():
        raise FileNotFoundError(
            f"{path} is missing. The three view captures (önden/üstten/yandan) are inputs, "
            "not generated outputs; place them in outputs/figures/."
        )
    image = Image.open(path)
    width, height = image.size
    cropped = image.crop((0, top_skip, width, height - BOTTOM_SKIP))
    return content_box(cropped)


def compose(out: Path | None = None) -> Path:
    views = [(letter, title, load_view(name, skip)) for letter, title, name, skip in VIEWS]

    label_in = 0.30
    legend_in = 0.45
    gap_in = 0.06
    heights = [WIDTH_IN * 0.98 * image.size[1] / image.size[0] for _, _, image in views]
    for (letter, _, image), height in zip(views, heights):
        print(f"panel {letter}: source {image.size[0]}x{image.size[1]} px, drawn {WIDTH_IN * 0.98:.2f}x{height:.2f} in")
    total_in = sum(heights) + 3 * label_in + 2 * gap_in + legend_in

    ratios = [label_in, heights[0], gap_in, label_in, heights[1], gap_in, label_in, heights[2], legend_in]
    fig = plt.figure(figsize=(WIDTH_IN, total_in))
    grid = fig.add_gridspec(len(ratios), 1, height_ratios=ratios, hspace=0.0, wspace=0.0)

    row = 0
    for (letter, title, image), height in zip(views, heights):
        label_ax = fig.add_subplot(grid[row, 0])
        label_ax.set_axis_off()
        label_ax.text(
            0.0,
            0.15,
            f"{letter}   {title}",
            transform=label_ax.transAxes,
            ha="left",
            va="bottom",
            fontsize=14,
            fontweight="bold",
            color="#1a1a1a",
        )
        row += 1

        ax = fig.add_subplot(grid[row, 0])
        ax.imshow(image, interpolation="lanczos", aspect="auto")
        ax.set_frame_on(False)
        ax.set_axis_off()
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
        row += 2 if letter != "C" else 1

    legend_ax = fig.add_subplot(grid[-1, 0])
    legend_ax.set_axis_off()
    handles = [
        Line2D([], [], color=SHELL, lw=7, label="FAFB brain (neuropil shell)"),
        Line2D([], [], color=KC, lw=3, label="Kenyon cells (context)"),
        Line2D([], [], color=ESCAPE, lw=2.5, label="escape channel (DL4)"),
        Line2D([], [], color=FEEDING, lw=2.5, label="feeding channel (DM2)"),
    ]
    legend_ax.legend(
        handles=handles,
        loc="upper center",
        ncol=2,
        frameon=False,
        fontsize=10,
        handlelength=2.2,
        columnspacing=2.0,
        borderaxespad=0.2,
    )

    fig.subplots_adjust(left=0.01, right=0.99, top=0.995, bottom=0.005)
    out = FIGURES_DIR / "fig1_three_views.png" if out is None else out
    fig.savefig(out, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    return out


def main() -> int:
    path = compose()
    with Image.open(path) as image:
        print(f"wrote {path} ({image.size[0]}x{image.size[1]} px, 300 dpi)")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
