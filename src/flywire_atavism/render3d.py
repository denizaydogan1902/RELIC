"""Figure 1: the two channels as 3D skeletons inside a translucent FAFB brain frame.

Design notes
------------
* Skeletons are the v783 *precomputed* skeletons, fetched one root ID at a time through
  ``fafbseg.flywire.get_skeletons`` and cached as SWC. The 5.4 GB Zenodo skeleton archive
  is never downloaded, and nothing outside the requested cells touches the disk.
* The brain frame is the union of the FAFB neuropil meshes (``get_neuropil_volumes``),
  merged into a single translucent mesh. If that service is unreachable the frame is
  omitted rather than replaced by a convex hull pretending to be the neuropil boundary.
* Colours are the reference-set pair: escape ``#D62728``, feeding ``#1F77B4``.
* Plotting is raw plotly (line segments per skeleton) rather than ``navis.plot3d`` so the
  camera, legend and raster scale are explicit and reproducible.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    ESCAPE_COLOR,
    FEEDING_COLOR,
    FIGURE_ESCAPE_TYPES,
    FIGURE_FEEDING_TYPES,
    FIGURE_HEIGHT_PX,
    FIGURE_PNG_SCALE,
    FIGURE_WIDTH_PX,
    FIGURES_DIR,
    FRAME_COLOR,
    KC_COLOR,
    KC_PREFIX,
    SKELETON_CACHE,
    SKELETON_MAX_ORN,
)


@dataclass
class ChannelGroup:
    """One colour-coded group of neurons in figure 1."""

    name: str
    color: str
    root_ids: np.ndarray
    types: tuple[str, ...]

    @property
    def n(self) -> int:
        return int(self.root_ids.size)


def select_targets(
    annotations: pd.DataFrame,
    *,
    max_orn: int = SKELETON_MAX_ORN,
    kc_sample: int = 12,
    seed: int = 0,
) -> dict[str, ChannelGroup]:
    """Resolve the cells to draw.

    ORN types contain ~50 neurons each; drawing all of them makes a 30 MB HTML file
    without adding information, so ``max_orn`` cells per sensory type are kept
    (deterministic: sorted root IDs). PNs and LH targets are always complete, because they
    are the point of the figure. Kenyon cells are a fixed random sample, drawn grey for
    context only.
    """
    types = annotations["cell_type"].fillna("").astype(str)
    rng = np.random.default_rng(seed)

    def ids_for(names: tuple[str, ...], *, cap: int | None = None) -> np.ndarray:
        found = np.sort(annotations.index[types.isin(list(names)).to_numpy()].to_numpy())
        return found[:cap] if cap and found.size > cap else found

    # Cap only the ORN memberships inside each channel, keeping every PN and LH cell.
    orn_names = tuple(t for t in FIGURE_ESCAPE_TYPES if t.startswith("ORN_"))
    escape = np.sort(
        np.concatenate(
            [
                ids_for(tuple(t for t in FIGURE_ESCAPE_TYPES if t not in orn_names)),
                ids_for(orn_names, cap=max_orn) if orn_names else np.array([], dtype="int64"),
            ]
        )
    )

    feeding_orn = tuple(t for t in FIGURE_FEEDING_TYPES if t.startswith("ORN_"))
    feeding = np.sort(
        np.concatenate(
            [
                ids_for(tuple(t for t in FIGURE_FEEDING_TYPES if t not in feeding_orn)),
                ids_for(feeding_orn, cap=max_orn) if feeding_orn else np.array([], dtype="int64"),
            ]
        )
    )

    kc_ids = annotations.index[types.str.startswith(KC_PREFIX).to_numpy()].to_numpy()
    if kc_ids.size > kc_sample:
        kc_ids = np.sort(rng.choice(kc_ids, size=kc_sample, replace=False))

    return {
        "escape": ChannelGroup(
            name="escape (DL4)", color=ESCAPE_COLOR, root_ids=escape, types=FIGURE_ESCAPE_TYPES
        ),
        "feeding": ChannelGroup(
            name="feeding (DM2)", color=FEEDING_COLOR, root_ids=feeding, types=FIGURE_FEEDING_TYPES
        ),
        "kc": ChannelGroup(name="Kenyon cells (context)", color=KC_COLOR, root_ids=kc_ids, types=()),
    }


def fetch_skeletons(
    root_ids: np.ndarray,
    *,
    cache_dir: Path = SKELETON_CACHE,
    dataset: str = "783",
) -> "navis.NeuronList":  # noqa: F821 - typed lazily to keep navis optional
    """Fetch (and cache) precomputed skeletons for ``root_ids``.

    Cache hits are read back with ``navis.read_swc``; misses call FlyWire once per neuron
    and write the SWC. A neuron with no precomputed skeleton is skipped with a warning and
    reported to the caller, never synthesised.
    """
    import navis  # noqa: PLC0415 - optional heavy dependency

    cache_dir.mkdir(parents=True, exist_ok=True)
    from fafbseg import flywire  # noqa: PLC0415

    neurons = navis.NeuronList([])
    missing: list[int] = []
    for root_id in (int(r) for r in root_ids):
        cached = cache_dir / f"{root_id}.swc"
        if cached.exists():
            neurons.append(navis.read_swc(cached))
            continue
        try:
            fetched = flywire.get_skeletons(root_id, dataset=dataset)
        except Exception:  # noqa: BLE001 - HTTP 404 and friends mean "no skeleton"
            missing.append(root_id)
            continue
        if fetched is None:
            missing.append(root_id)
            continue
        # A single-ID request returns a TreeNeuron, not a NeuronList.
        neuron = fetched[0] if isinstance(fetched, navis.NeuronList) else fetched
        if neuron is None or not hasattr(neuron, "nodes") or len(neuron.nodes) == 0:
            missing.append(root_id)
            continue
        navis.write_swc(neuron, cached)
        neurons.append(neuron)
    if missing:
        print(f"warning: {len(missing)} neurons have no precomputed skeleton: {missing[:6]}")
    return neurons


def brain_frame() -> "navis.Volume | None":  # noqa: F821 - typed lazily
    """Merged FAFB neuropil meshes, used as the translucent brain frame.

    Returns ``None`` when the neuropil service cannot be reached, so the figure is produced
    without a frame instead of with a fabricated one.
    """
    import navis  # noqa: PLC0415

    try:
        from fafbseg import flywire  # noqa: PLC0415

        # ``neuropils=None`` lists the available names; passing them all back returns the
        # full set of FAFB neuropil meshes used as the frame.
        names = flywire.get_neuropil_volumes(None)
        volumes = flywire.get_neuropil_volumes(list(names))
    except Exception as error:  # noqa: BLE001 - offline / service down
        print(f"warning: brain frame unavailable ({error}); rendering without it")
        return None

    if isinstance(volumes, navis.Volume):
        volumes = [volumes]
    elif isinstance(volumes, dict):
        volumes = list(volumes.values())
    meshes = [v for v in volumes if isinstance(v, navis.Volume)]
    if not meshes:
        return None
    vertices = np.vstack([np.asarray(m.vertices, dtype=float) for m in meshes])
    faces = []
    offset = 0
    for mesh in meshes:
        faces.append(np.asarray(mesh.faces, dtype="int64") + offset)
        offset += len(mesh.vertices)
    return navis.Volume(vertices=vertices, faces=np.vstack(faces), name="FAFB neuropil")


def _segments(nodes: pd.DataFrame, stride: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Line-segment coordinates for one skeleton, NaN-separated for a single trace."""
    ids = nodes["node_id"].to_numpy()
    parent = nodes["parent_id"].to_numpy()
    index = pd.Series(np.arange(len(ids)), index=ids)
    child_pos = index.reindex(ids).to_numpy()
    parent_pos = index.reindex(parent).to_numpy()
    valid = ~np.isnan(parent_pos)
    child_pos, parent_pos = child_pos[valid], parent_pos[valid]
    if stride > 1:
        child_pos, parent_pos = child_pos[::stride], parent_pos[::stride]

    coords = nodes[["x", "y", "z"]].to_numpy(dtype=float)
    start, end = coords[parent_pos.astype(int)], coords[child_pos.astype(int)]
    stacked = np.empty((len(start) * 3, 3), dtype=float)
    stacked[0::3] = start
    stacked[1::3] = end
    stacked[2::3] = np.nan
    return stacked[:, 0], stacked[:, 1], stacked[:, 2]


def build_figure(
    groups: dict[str, "navis.NeuronList"],  # noqa: F821
    *,
    frame: "navis.Volume | None" = None,  # noqa: F821
    stride: int = 2,
    width: int = FIGURE_WIDTH_PX,
    height: int = FIGURE_HEIGHT_PX,
):
    """Build the plotly figure: translucent frame plus one line trace per channel."""
    import plotly.graph_objects as go  # noqa: PLC0415

    fig = go.Figure()
    if frame is not None:
        vertices, faces = np.asarray(frame.vertices, float), np.asarray(frame.faces, int)
        fig.add_trace(
            go.Mesh3d(
                x=vertices[:, 0],
                y=vertices[:, 1],
                z=vertices[:, 2],
                i=faces[:, 0],
                j=faces[:, 1],
                k=faces[:, 2],
                color=FRAME_COLOR,
                opacity=0.07,
                flatshading=True,
                hoverinfo="skip",
                name="FAFB brain (neuropil shell)",
                showlegend=True,
            )
        )

        extent: list[np.ndarray] = []
    for key in ("kc", "escape", "feeding"):
        if key not in groups:
            continue
        neurons = groups[key]
        xs: list[np.ndarray] = []
        ys: list[np.ndarray] = []
        zs: list[np.ndarray] = []
        for neuron in neurons:
            nodes = neuron.nodes[['x', 'y', 'z']].to_numpy(dtype=float)
            extent.append(nodes)
            x, y, z = _segments(neuron.nodes, stride)
            xs.append(x)
            ys.append(y)
            zs.append(z)
        if not xs:
            continue
        group = _GROUP_META[key]
        fig.add_trace(
            go.Scatter3d(
                x=np.concatenate(xs),
                y=np.concatenate(ys),
                z=np.concatenate(zs),
                mode="lines",
                line={"color": group["color"], "width": group["width"]},
                opacity=group["opacity"],
                name=group["name"],
                hoverinfo="skip",
            )
        )

    # Frame the camera on the drawn cells (plus the shell when present) instead of leaving
    # plotly's default padding, which shrinks the anatomy to the middle of the canvas.
    ranges = {}
    if extent:
        points = np.vstack(extent)
        for column, values in enumerate(points.T):
            low, high = float(values.min()), float(values.max())
            pad = 0.05 * max(high - low, 1.0)
            ranges[("x", "y", "z")[column]] = [low - pad, high + pad]

    fig.update_layout(
        width=width,
        height=height,
        template="plotly_white",
        margin={"l": 0, "r": 0, "t": 40, "b": 0},
        title=(
            "Two olfactory channels in the FAFB connectome "
            "(escape #D62728, feeding #1F77B4)"
        ),
        legend={"orientation": "h", "x": 0.02, "y": 0.02, "bgcolor": "rgba(255,255,255,0.7)"},
        scene={
            "aspectmode": "data",
            "xaxis": {"visible": False, "range": ranges.get("x")},
            "yaxis": {"visible": False, "range": ranges.get("y")},
            "zaxis": {"visible": False, "range": ranges.get("z")},
            "camera": {"eye": {"x": 0.85, "y": -1.15, "z": 0.7}},
        },
    )
    return fig


_GROUP_META: dict[str, dict[str, object]] = {
    "kc": {"name": "Kenyon cells (context)", "color": KC_COLOR, "width": 1, "opacity": 0.25},
    "escape": {"name": "escape channel (DL4)", "color": ESCAPE_COLOR, "width": 3, "opacity": 0.9},
    "feeding": {"name": "feeding channel (DM2)", "color": FEEDING_COLOR, "width": 3, "opacity": 0.9},
}


def render(
    annotations: pd.DataFrame,
    *,
    out_html: Path = FIGURES_DIR / "fig1_circuit_mirror_3d.html",
    out_png: Path = FIGURES_DIR / "fig1_circuit_mirror_3d.png",
    max_orn: int = SKELETON_MAX_ORN,
    stride: int = 2,
    png_scale: int = FIGURE_PNG_SCALE,
    cache_dir: Path = SKELETON_CACHE,
) -> dict[str, object]:
    """Fetch the cells, build the figure and write both outputs.

    Returns a small report (counts, cache location, output sizes) for the run log.
    """
    groups = select_targets(annotations, max_orn=max_orn)
    skeletons: dict[str, "navis.NeuronList"] = {}  # noqa: F821
    report: dict[str, object] = {}
    for key, group in groups.items():
        fetched = fetch_skeletons(group.root_ids, cache_dir=cache_dir)
        skeletons[key] = fetched
        report[key] = {"requested": group.n, "drawn": len(fetched)}

    frame = brain_frame()
    report["frame"] = "neuropil shell" if frame is not None else "none"

    fig = build_figure(skeletons, frame=frame, stride=stride)
    out_html.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(out_html, include_plotlyjs="cdn", auto_open=False)
    fig.write_image(out_png, scale=png_scale)
    report["html"] = str(out_html)
    report["png"] = str(out_png)
    report["html_mb"] = round(out_html.stat().st_size / 1e6, 1)
    report["png_px"] = (FIGURE_WIDTH_PX * png_scale, FIGURE_HEIGHT_PX * png_scale)
    return report


__all__ = [
    "ChannelGroup",
    "brain_frame",
    "build_figure",
    "fetch_skeletons",
    "render",
    "select_targets",
]
