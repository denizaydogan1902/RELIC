"""Sprint 5: phylogenetic character mapping across the melanogaster subgroup.

What this module can and cannot do is the point of it:

* Three species, two of them sisters ((sim, sech), mel), with published *peripheral*
  measurements: DM2 glomerular volume, Or22a OSN number, DM2 PN number, MB bouton volume,
  ab3A tuning class. These are complete and are reconstructed under Fitch parsimony
  (discrete) and BM/OU GLS (continuous).
* The *circuit* character the paper is about — the LH vs KC split of PN output — exists in
  one species (D. melanogaster) in two individuals (FAFB v783, BANC v888). A three-species
  ancestor cannot be estimated from it, so the module refuses and reports the melanogaster
  interval plus the individual noise floor instead.
* With three tips, Pagel's lambda and Blomberg's K are computed but flagged as not
  statistically interpretable; no p-value here is presented as a test.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from .config import DIVERGENCE_MY, OU_ALPHA_GRID, SPECIES

# --------------------------------------------------------------------------- the tree
# Rooted on the melanogaster branch: ((sim, sech), mel). Branch lengths in My.


def build_tree(
    split_my: float | None = None, sister_my: float | None = None
) -> dict[str, dict[str, object]]:
    """Three-tip tree with branch lengths in My."""
    split = DIVERGENCE_MY["mel_sim_sech"] if split_my is None else split_my
    sister = DIVERGENCE_MY["sim_sech"] if sister_my is None else sister_my
    half = sister / 2.0
    return {
        "root": {"children": ("mel", "sim_sech"), "length": 0.0},
        "mel": {"children": (), "length": split},
        "sim_sech": {"children": ("sim", "sech"), "length": split - half},
        "sim": {"children": (), "length": half},
        "sech": {"children": (), "length": half},
    }


def _parents(tree: dict[str, dict[str, object]]) -> dict[str, str]:
    return {child: name for name, node in tree.items() for child in node["children"]}


def tips(tree: dict[str, dict[str, object]]) -> list[str]:
    return [n for n, node in tree.items() if not node["children"]]


def node_depth(tree: dict[str, dict[str, object]]) -> dict[str, float]:
    """Distance from the root to every node, in My."""
    parents = _parents(tree)
    depth = {"root": 0.0}
    for name in tree:
        chain, node = [], name
        while node != "root" and node not in depth:
            chain.append(node)
            node = parents[node]
        acc = depth[node]
        for step in reversed(chain):
            acc += float(tree[step]["length"])
            depth[step] = acc
    return depth


def tree_geometry(
    tree: dict[str, dict[str, object]] | None = None,
) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    """Root-to-tip distances, tip-to-tip path lengths and MRCA depths.

    All three are needed for the covariance: under BM, Cov(i, j) is the depth of the MRCA
    of i and j (which equals the root-to-tip distance when i == j).
    """
    tree = build_tree() if tree is None else tree
    order = tips(tree)
    depth = node_depth(tree)
    ancestors: dict[str, list[str]] = {}
    parents = _parents(tree)
    for tip in order:
        chain, node = [tip], tip
        while node != "root":
            node = parents[node]
            chain.append(node)
        ancestors[tip] = chain[::-1]  # root ... tip

    n = len(order)
    path = np.zeros((n, n))
    mrca = np.zeros((n, n))
    for i, a in enumerate(order):
        for j, b in enumerate(order):
            chain_a = ancestors[a][::-1]  # tip ... root
            chain_b = ancestors[b][::-1]
            common = None
            for node in chain_a:
                if node in chain_b:
                    common = node
                    break
            path[i, j] = depth[a] + depth[b] - 2 * depth[common]
            mrca[i, j] = depth[common]
    return ({tip: depth[tip] for tip in order}, path, mrca)


# ------------------------------------------------------------------ Fitch parsimony


@dataclass
class ParsimonyResult:
    steps: int
    states: dict[str, set[object]]

    def ancestral_state(self, node: str = "root") -> str:
        values = sorted(self.states.get(node, set()), key=str)
        if not values:
            return "unknown"
        return "|".join(str(v) for v in values)

    def as_dict(self) -> dict[str, object]:
        return {
            "steps": self.steps,
            "root": self.ancestral_state("root"),
            "sim_sech": self.ancestral_state("sim_sech"),
        }


def fitch_parsimony(
    tree: dict[str, dict[str, object]], states: dict[str, object]
) -> ParsimonyResult:
    """Fitch (1971) unordered parsimony; missing tips are allowed (empty state sets)."""
    sets: dict[str, set[object]] = {}
    for name, node in tree.items():
        if node["children"]:
            continue
        value = states.get(name)
        missing = value is None or (isinstance(value, float) and np.isnan(value))
        sets[name] = set() if missing else {value}

    steps = 0

    def post(node: str) -> set[object]:
        nonlocal steps
        children = tree[node]["children"]
        if not children:
            return sets[node]
        acc: set[object] = set()
        for child in children:
            other = post(child)
            if not other:  # missing tip: contributes nothing, never costs a step
                continue
            if not acc:
                acc = set(other)
            elif acc & other:
                acc = acc & other
            else:
                steps += 1
                acc = acc | other
        sets[node] = acc
        return acc

    post("root")
    return ParsimonyResult(steps=steps, states=sets)


# ------------------------------------------------------------------- continuous GLS


@dataclass
class AncestralEstimate:
    trait: str
    model: str
    alpha: float | None
    root: float
    root_sd: float
    sigma2: float
    tip_values: dict[str, float] = field(default_factory=dict)

    def interval(self, z: float = 1.96) -> tuple[float, float]:
        return (self.root - z * self.root_sd, self.root + z * self.root_sd)


def _covariance(
    mrca: np.ndarray, path: np.ndarray, *, alpha: float | None, lam: float = 1.0
) -> np.ndarray:
    """BM (alpha None) or OU covariance; ``lam`` scales off-diagonals (Pagel's lambda)."""
    if alpha is None:
        cov = mrca.astype(float).copy()
    else:
        cov = (1.0 / (2 * alpha)) * np.exp(-alpha * path) * (1.0 - np.exp(-2 * alpha * mrca))
    if lam != 1.0:
        off = ~np.eye(mrca.shape[0], dtype=bool)
        cov[off] *= lam
    return cov


def _gls_root(
    y: np.ndarray,
    sd: np.ndarray,
    mrca: np.ndarray,
    path: np.ndarray,
    *,
    alpha: float | None,
    lam: float = 1.0,
) -> tuple[float, float, float, float]:
    """GLS root state with measurement error; sigma2 profiled by ML.

    Returns (root, root_sd, sigma2, loglik).
    """
    base = _covariance(mrca, path, alpha=alpha, lam=lam)
    meas = np.diag(np.asarray(sd, dtype=float) ** 2)

    def components(sigma2: float) -> tuple[float, np.ndarray]:
        total = sigma2 * base + meas
        sign, logdet = np.linalg.slogdet(total)
        if sign <= 0:
            return np.inf, total
        return float(logdet), total

    def neg_loglik(log_sigma2: float) -> float:
        logdet, total = components(float(np.exp(log_sigma2)))
        if not np.isfinite(logdet):
            return np.inf
        inv = np.linalg.inv(total)
        ones = np.ones(len(y))
        mean = float((ones @ inv @ y) / (ones @ inv @ ones))
        resid = y - mean
        return 0.5 * (len(y) * np.log(2 * np.pi) + logdet + float(resid @ inv @ resid))

    scale = float(np.nanvar(y)) or 1.0
    best = minimize_scalar(
        neg_loglik,
        bounds=(np.log(scale * 1e-6), np.log(scale * 1e6)),
        method="bounded",
        options={"xatol": 1e-10},
    )
    sigma2 = float(np.exp(best.x))
    logdet, total = components(sigma2)
    inv = np.linalg.inv(total)
    ones = np.ones(len(y))
    root = float((ones @ inv @ y) / (ones @ inv @ ones))
    root_sd = float(np.sqrt(1.0 / (ones @ inv @ ones)))
    loglik = -0.5 * (len(y) * np.log(2 * np.pi) + logdet + float((y - root) @ inv @ (y - root)))
    return root, root_sd, sigma2, float(loglik)


def _complete(values: dict[str, float]) -> list[str]:
    return [
        s
        for s in SPECIES
        if values.get(s) is not None and not (isinstance(values[s], float) and np.isnan(values[s]))
    ]


def ancestral_state(
    values: dict[str, float],
    sds: dict[str, float] | None = None,
    *,
    trait: str = "",
    model: str = "BM",
    alpha: float | None = None,
    lam: float = 1.0,
) -> AncestralEstimate:
    """Root state of one continuous character on the three-tip tree."""
    present = _complete(values)
    if len(present) < 3:
        raise ValueError(
            f"{trait}: {len(present)} of 3 species have data; an ancestral state on this "
            "tree needs all three (two tips carry no phylogenetic information)"
        )
    root_dist, path, mrca = tree_geometry()
    idx = [SPECIES.index(s) for s in present]
    use_alpha = None if model.upper() == "BM" else alpha
    root, root_sd, sigma2, _ = _gls_root(
        np.array([values[s] for s in present], dtype=float),
        np.array([(sds or {}).get(s, 0.0) or 0.0 for s in present], dtype=float),
        mrca[np.ix_(idx, idx)],
        path[np.ix_(idx, idx)],
        alpha=use_alpha,
        lam=lam,
    )
    return AncestralEstimate(
        trait=trait,
        model="BM" if use_alpha is None else f"OU(alpha={use_alpha:g})",
        alpha=use_alpha,
        root=root,
        root_sd=root_sd,
        sigma2=sigma2,
        tip_values={s: float(values[s]) for s in present},
    )


def ou_band(
    values: dict[str, float],
    sds: dict[str, float] | None = None,
    *,
    trait: str = "",
    grid: tuple[float, ...] = OU_ALPHA_GRID,
) -> pd.DataFrame:
    """Root estimate across the OU strength grid; alpha is never fitted from three tips."""
    rows = []
    for alpha in grid:
        est = ancestral_state(values, sds, trait=trait, model="OU", alpha=alpha)
        lo, hi = est.interval()
        rows.append(
            {"alpha": alpha, "root": est.root, "root_sd": est.root_sd, "ci_low": lo, "ci_high": hi}
        )
    return pd.DataFrame(rows)


# ------------------------------------------------------------ phylogenetic signal


def pagels_lambda(
    values: dict[str, float],
    sds: dict[str, float] | None = None,
    *,
    trait: str = "",
    grid: np.ndarray | None = None,
) -> dict[str, object]:
    """ML Pagel's lambda with measurement error, profiled over [0, 1].

    ``interpretable`` is always False here: three tips cannot distinguish lambda from the
    measurement error, and the profile is reported so that is visible.
    """
    present = _complete(values)
    root_dist, path, mrca = tree_geometry()
    idx = [SPECIES.index(s) for s in present]
    y = np.array([values[s] for s in present], dtype=float)
    sd = np.array([(sds or {}).get(s, 0.0) or 0.0 for s in present], dtype=float)
    grid = np.linspace(0.0, 1.0, 51) if grid is None else np.asarray(grid)

    loglik = []
    for lam in grid:
        *_, value = _gls_root(
            y,
            sd,
            mrca[np.ix_(idx, idx)],
            path[np.ix_(idx, idx)],
            alpha=None,
            lam=float(lam),
        )
        loglik.append(value)
    loglik = np.array(loglik)
    best = float(grid[int(np.argmax(loglik))])
    return {
        "trait": trait,
        "lambda": best,
        "profile": pd.DataFrame({"lambda": grid, "loglik": loglik}),
        "interpretable": False,
        "note": "three tips: the profile is flat; lambda is not statistically identifiable",
    }


def blomberg_k(
    values: dict[str, float],
    *,
    trait: str = "",
    n_permutations: int = 999,
    n_simulations: int = 2000,
    seed: int = 0,
) -> dict[str, object]:
    """Blomberg's K, normalised by simulating BM on the same tree.

    The expectation under BM is obtained by simulation instead of a closed form, so the
    normalisation is explicit and checkable; with three tips K is crude and the permutation
    p-value has very few distinct arrangements.
    """
    present = _complete(values)
    if len(present) != 3:
        raise ValueError(f"{trait}: K needs all three tips")
    _, path, mrca = tree_geometry()
    idx = [SPECIES.index(s) for s in present]
    cov = _covariance(mrca[np.ix_(idx, idx)], path[np.ix_(idx, idx)], alpha=None)
    y = np.array([values[s] for s in present], dtype=float)
    inv = np.linalg.inv(cov)
    ones = np.ones(3)

    def ratio(vals: np.ndarray) -> float:
        mean = float((ones @ inv @ vals) / (ones @ inv @ ones))
        resid = vals - mean
        mse_phy = float(resid @ inv @ resid) / (len(vals) - 1)
        mse0 = float(((vals - vals.mean()) ** 2).sum()) / (len(vals) - 1)
        return mse0 / mse_phy if mse_phy > 0 else float("nan")

    if np.nanvar(y) == 0:
        # A character with zero variance has no signal to measure; K is undefined, not zero.
        return {
            "trait": trait,
            "k": float("nan"),
            "ratio": float("nan"),
            "expected_ratio_bm": float("nan"),
            "p_permutation": float("nan"),
            "n_distinct_permutations": 0,
            "interpretable": False,
            "note": "zero variance across tips: K is undefined",
        }

    rng = np.random.default_rng(seed)
    sims = np.array([ratio(rng.multivariate_normal(np.zeros(3), cov)) for _ in range(n_simulations)])
    expected = float(np.nanmean(sims))
    observed_ratio = ratio(y)
    k = observed_ratio / expected if expected else float("nan")

    perms = np.array([ratio(rng.permutation(y)) for _ in range(n_permutations)])
    return {
        "trait": trait,
        "k": float(k),
        "ratio": float(observed_ratio),
        "expected_ratio_bm": expected,
        "p_permutation": float((1 + np.sum(perms >= observed_ratio)) / (1 + n_permutations)),
        "n_distinct_permutations": int(np.unique(np.round(perms, 8)).size),
        "interpretable": False,
        "note": "three tips: report K as descriptive only; the permutation distribution is tiny",
    }


# ------------------------------------------------------------ the character matrix


def character_matrix() -> pd.DataFrame:
    """Published cross-species characters, measurement error and provenance.

    ``lh_kc_share`` is deliberately empty at species level: it is measured in two
    *individuals* of one species (see ``individual_noise_floor``) and is not a cross-species
    character. ``or49a_or85f_osn_relative`` is empty because no cross-species measurement
    exists — an explicit NaN, not an assumed zero.
    """
    rows = {
        "mel": {
            "dm2_glomerulus_volume_um3": 3139.0,
            "dm2_glomerulus_volume_sd": 227.0,
            "or22a_osn_relative": 1.0,
            "or22a_osn_relative_sd": 0.10,
            "dm2_pn_count": 2.0,
            "dm2_pn_count_sd": 0.0,
            "dm2_mb_bouton_volume_um3": 367.38,
            "dm2_mb_bouton_volume_sd": 54.87,
            "ab3a_tuning_state": 0,
            "or49a_or85f_osn_relative": np.nan,
            "lh_kc_share": np.nan,
        },
        "sim": {
            "dm2_glomerulus_volume_um3": 3169.0,
            "dm2_glomerulus_volume_sd": 227.0,
            "or22a_osn_relative": 1.0,
            "or22a_osn_relative_sd": 0.10,
            "dm2_pn_count": 2.0,
            "dm2_pn_count_sd": 0.0,
            "dm2_mb_bouton_volume_um3": 309.52,
            "dm2_mb_bouton_volume_sd": 89.42,
            "ab3a_tuning_state": 1,
            "or49a_or85f_osn_relative": np.nan,
            "lh_kc_share": np.nan,
        },
        "sech": {
            # Direct measurement in Auer et al. 2024 Table 1: 4594 +/- 127 um3 (n=3).
            # Dekker et al. 2006 reported a 2.9x volume increase; applying that ratio to the
            # melanogaster mean gives 9103, which is NOT an independent measurement and was
            # the value used in earlier drafts. The two laboratories disagree by ~2x; we use
            # the direct measurement and report the discrepancy, not a derived number.
            "dm2_glomerulus_volume_um3": 4594.0,
            "dm2_glomerulus_volume_sd": 127.0,
            "or22a_osn_relative": 2.75,
            "or22a_osn_relative_sd": 0.25,
            "dm2_pn_count": 2.0,
            "dm2_pn_count_sd": 0.0,
            "dm2_mb_bouton_volume_um3": 365.40,
            "dm2_mb_bouton_volume_sd": 52.39,
            "ab3a_tuning_state": 2,
            "or49a_or85f_osn_relative": np.nan,
            "lh_kc_share": np.nan,
        },
    }
    return pd.DataFrame(rows).T


CONTINUOUS_TRAITS: tuple[str, ...] = (
    "dm2_glomerulus_volume_um3",
    "or22a_osn_relative",
    "dm2_pn_count",
    "dm2_mb_bouton_volume_um3",
)

#: Trait -> its standard-deviation column. The SD columns are named after the measurement,
#: not after the trait key, so the mapping is explicit.
SD_COLUMNS: dict[str, str] = {
    "dm2_glomerulus_volume_um3": "dm2_glomerulus_volume_sd",
    "or22a_osn_relative": "or22a_osn_relative_sd",
    "dm2_pn_count": "dm2_pn_count_sd",
    "dm2_mb_bouton_volume_um3": "dm2_mb_bouton_volume_sd",
}

TRAIT_SOURCES: dict[str, str] = {
    "dm2_glomerulus_volume_um3": (
        "Auer et al. 2024 Nat Commun Table 1: mel 3139+/-227, sim 3169+/-227, "
        "sech 4594+/-127 (n=3 each). Dekker et al. 2006 reported a 2.9x increase; "
        "2.9 x 3139 = 9103 is NOT used (it is a derived, not a measured, value)"
    ),
    "or22a_osn_relative": "Dekker et al. 2006; Auer et al. 2021/2024 (2.5-3x, sech only)",
    "dm2_pn_count": "Auer et al. 2024 Table 1 (2 lPNs in all three species)",
    "dm2_mb_bouton_volume_um3": "Auer et al. 2024 Table 1 (no significant difference)",
    "ab3a_tuning_state": (
        "Stensmyr 2003; Dekker 2006; Auer 2019 - ordinal 0 ethyl-biased, 1 intermediate, "
        "2 methyl-specialist"
    ),
    "or49a_or85f_osn_relative": "no cross-species measurement - deliberately missing",
    "lh_kc_share": "two D. melanogaster individuals (FAFB, BANC) - not a species character",
}


def reconstruct_peripheral() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Parsimony, BM ancestral states and the OU sensitivity band for published traits."""
    matrix = character_matrix()
    tree = build_tree()

    parsimony = fitch_parsimony(
        tree, {s: int(matrix.loc[s, "ab3a_tuning_state"]) for s in SPECIES}
    )
    parsimony_table = pd.DataFrame([{"trait": "ab3a_tuning_state", **parsimony.as_dict()}])

    bm_rows = []
    band_rows = []
    for trait in CONTINUOUS_TRAITS:
        values = {s: float(matrix.loc[s, trait]) for s in SPECIES}
        sds = {s: float(matrix.loc[s, SD_COLUMNS[trait]]) for s in SPECIES}
        est = ancestral_state(values, sds, trait=trait, model="BM")
        lo, hi = est.interval()
        bm_rows.append(
            {
                "trait": trait,
                "root": est.root,
                "root_sd": est.root_sd,
                "ci_low": lo,
                "ci_high": hi,
                "mel": values["mel"],
                "sim": values["sim"],
                "sech": values["sech"],
                "sigma2": est.sigma2,
            }
        )
        band = ou_band(values, sds, trait=trait)
        band_rows.append(
            {
                "trait": trait,
                "ou_root_min": band["root"].min(),
                "ou_root_max": band["root"].max(),
            }
        )
    return parsimony_table, pd.DataFrame(bm_rows), pd.DataFrame(band_rows)


def individual_noise_floor() -> pd.DataFrame:
    """The circuit character in two D. melanogaster individuals (FAFB v783, BANC v888)."""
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
            rows.append(
                {
                    "cell_type": pn_type,
                    "individual": "FAFB v783",
                    "lh_share": float(fafb.loc[pn_type, "lh_share"]),
                    "kc_share": float(fafb.loc[pn_type, "kc_share"]),
                }
            )
        banc = banc_metric4(meta, edges, pn_type, resamples=200)
        rows.append(
            {
                "cell_type": pn_type,
                "individual": "BANC v888",
                "lh_share": banc.get("lh_share", float("nan")),
                "kc_share": banc.get("kc_share", float("nan")),
            }
        )
    table = pd.DataFrame(rows)
    table["spread"] = table.groupby("cell_type")["lh_share"].transform(lambda s: s.max() - s.min())
    return table


def signal_vs_noise() -> dict[str, object]:
    """Between-species peripheral spread vs within-species circuit spread.

    If one species disagrees with itself about the circuit character more than the species
    disagree about the peripheral characters, no phylogenetic signal can be claimed for the
    circuit. That comparison is the §13 result.
    """
    matrix = character_matrix()
    peripheral = {}
    for trait in CONTINUOUS_TRAITS:
        values = np.array([float(matrix.loc[s, trait]) for s in SPECIES])
        peripheral[trait] = float((values.max() - values.min()) / np.mean(values))

    noise = individual_noise_floor()
    per_type = noise.groupby("cell_type")["lh_share"].agg(["min", "max", "mean"])
    per_type["relative_spread"] = (per_type["max"] - per_type["min"]) / per_type["mean"]

    circuit_max = float(per_type["relative_spread"].max())
    return {
        "peripheral_relative_spread": peripheral,
        "circuit_relative_spread": per_type.to_dict(orient="index"),
        "circuit_max_relative_spread": circuit_max,
        "circuit_exceeds_all_peripheral": bool(circuit_max > max(peripheral.values())),
    }


def descriptive_outgroup(
    matrix: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Betimsel dış-grup karşılaştırması (n=3 takson için yük taşıyan analiz).

    BM/OU kestirimleri üç uçla aşırı parametrelendirilmiş (over-parameterized) olduğundan
    istatistiksel çıkarım için kullanılmaz; asıl karşılaştırma betimseldir: kız kardeş çifti
    (mel, sim) ile sech değerinin o çiftin aralığından ne kadar saptığı.
    """
    if matrix is None:
        matrix = character_matrix()
    rows = []
    for trait in CONTINUOUS_TRAITS:
        mel = float(matrix.loc["mel", trait])
        sim = float(matrix.loc["sim", trait])
        sech = float(matrix.loc["sech", trait])
        sister_mean = (mel + sim) / 2.0
        rows.append(
            {
                "trait": trait,
                "mel": mel,
                "sim": sim,
                "sech": sech,
                "sister_pair_mean": sister_mean,
                "sister_pair_half_range": abs(mel - sim) / 2.0,
                "sech_vs_sister_ratio": (sech / sister_mean) if sister_mean else float("nan"),
            }
        )
    return pd.DataFrame(rows)


__all__ = [
    "CONTINUOUS_TRAITS",
    "SD_COLUMNS",
    "TRAIT_SOURCES",
    "AncestralEstimate",
    "ParsimonyResult",
    "ancestral_state",
    "blomberg_k",
    "build_tree",
    "descriptive_outgroup",
    "character_matrix",
    "fitch_parsimony",
    "individual_noise_floor",
    "node_depth",
    "ou_band",
    "pagels_lambda",
    "reconstruct_peripheral",
    "signal_vs_noise",
    "tips",
    "tree_geometry",
]
