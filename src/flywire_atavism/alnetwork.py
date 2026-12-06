"""Antennal-lobe sub-network as a Brian2 LIF model (Shiu et al. 2024 parameters).

Design (PREREGISTRATION.md A3):

* ORN spike trains are Poisson processes whose rate is the DoOR-predicted activation of
  that glomerulus scaled to ``DOOR_MAX_RATE_HZ``. The connectome supplies the
  ORN->PN and ORN->LN weights, so the wiring is the data and the rate is the stimulus.
  ORNs are therefore sources, not LIF units: modelling them as LIF units would make the
  odour drive a current whose resulting rate is not the DoOR rate.
* LNs (``ALLN``/``ALIN``), every PN, plus the selected LH and KC read-out neurons are
  LIF units with the Shiu et al. 2024 constants.
* Connections are kept at >= 5 synapses, weight = synapses x 0.275 mV x transmitter sign,
  matching the published model's single free parameter.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .config import (
    AL_KC_NEURONS,
    AL_LH_TYPES_PER_CIRCUIT,
    DOOR_MAX_RATE_HZ,
    LIF_DELAY_MS,
    LIF_DT_MS,
    LIF_DRIVE_START_MS,
    LIF_DRIVE_STOP_MS,
    LIF_DURATION_MS,
    LIF_MIN_SYNAPSES,
    LIF_REFRACTORY_MS,
    LIF_TAU_MEMBRANE_MS,
    LIF_TAU_SYNAPSE_MS,
    LIF_V_RESET_MV,
    LIF_V_REST_MV,
    LIF_V_THRESHOLD_MV,
    LIF_W_SYN_MV,
    LIF_WEIGHT_SCALE,
    PN_TYPE_SUFFIXES,
    RANDOM_SEED,
)
from .circuits import compartment_partners

LIF_POPULATIONS = ("LN", "PN", "LH", "KC")


@dataclass
class ALNetwork:
    """Neuron table plus a weighted edge list, ready for Brian2."""

    neurons: pd.DataFrame  # root_id, population, cell_type, glomerulus, index
    edges: pd.DataFrame  # pre_index, post_index, pre_population, post_population, syn, sign, w
    silenced: np.ndarray = None  # root_ids forced silent (in-silico ablation)

    @property
    def n_neurons(self) -> int:
        return int(len(self.neurons))

    @property
    def populations(self) -> dict[str, int]:
        return self.neurons["population"].value_counts().to_dict()

    def indices(self, population: str) -> np.ndarray:
        return self.neurons.index[self.neurons["population"] == population].to_numpy()

    def type_indices(self, *cell_types: str) -> np.ndarray:
        mask = self.neurons["cell_type"].isin(list(cell_types))
        return self.neurons.index[mask].to_numpy()


def _glomerulus(cell_type: str) -> str:
    return str(cell_type).removeprefix("ORN_")


def select_readout_types(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    lh_types_per_circuit: int = AL_LH_TYPES_PER_CIRCUIT,
    kc_neurons: int = AL_KC_NEURONS,
) -> tuple[list[str], np.ndarray]:
    """Pick the LH cell types and KC neurons the AL model projects to.

    LH types are the strongest partners of ``DL4_adPN`` and ``DM2_lPN`` (the two focus
    channels); KCs are the neurons with the most input from all PNs, capped to fit RAM.
    """
    lh_types: list[str] = []
    for pn in ("DL4_adPN", "DM2_lPN"):
        partners = compartment_partners(
            annotations,
            connections,
            (pn,),
            compartment="LH",
            min_synapses=LIF_MIN_SYNAPSES,
            top_n=lh_types_per_circuit,
        )
        lh_types.extend(partners["post_type"].tolist())
    # Preserve order while dropping duplicates.
    lh_types = list(dict.fromkeys(lh_types))

    labels = annotations["cell_class"].fillna("").astype(str)
    types = annotations["cell_type"].fillna("").astype(str)
    is_kc = (labels == "Kenyon_Cell") | types.str.startswith("KC")
    kc_ids = annotations.index.to_numpy()[is_kc.to_numpy()]

    pn_ids = set(annotations.index[types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()])
    from_pn = connections[connections["pre"].isin(pn_ids)]
    inflow = (
        from_pn[from_pn["post"].isin(set(kc_ids))]
        .groupby("post")["syn"]
        .sum()
        .sort_values(ascending=False)
    )
    return lh_types, inflow.head(kc_neurons).index.to_numpy()


def build_al_network(
    annotations: pd.DataFrame,
    connections: pd.DataFrame,
    *,
    lh_types: list[str] | None = None,
    kc_ids: np.ndarray | None = None,
    min_synapses: int = LIF_MIN_SYNAPSES,
    lh_types_per_circuit: int = AL_LH_TYPES_PER_CIRCUIT,
    kc_neurons: int = AL_KC_NEURONS,
    weight_scale: float = LIF_WEIGHT_SCALE,
) -> ALNetwork:
    """Assemble the AL sub-network from the annotation table and connection list.

    ``connections`` must already be aggregated per neuron pair.
    """
    if lh_types is None or kc_ids is None:
        default_lh, default_kc = select_readout_types(
            annotations,
            connections,
            lh_types_per_circuit=lh_types_per_circuit,
            kc_neurons=kc_neurons,
        )
        lh_types = default_lh if lh_types is None else lh_types
        kc_ids = default_kc if kc_ids is None else kc_ids

    types = annotations["cell_type"].fillna("").astype(str)
    classes = annotations["cell_class"].fillna("").astype(str)
    is_orn = types.str.startswith("ORN_").to_numpy()
    is_ln = classes.isin(["ALLN", "ALIN"]).to_numpy()
    is_pn = types.str.endswith(PN_TYPE_SUFFIXES).to_numpy()
    is_lh = types.isin(list(lh_types)).to_numpy()
    is_kc = annotations.index.isin(list(kc_ids))

    population = np.select(
        [is_orn, is_ln, is_pn, is_lh, is_kc],
        ["ORN", "LN", "PN", "LH", "KC"],
        default="",
    )
    keep = population != ""
    neurons = pd.DataFrame(
        {
            "root_id": annotations.index.to_numpy()[keep],
            "population": population[keep],
            "cell_type": types.to_numpy()[keep],
            "glomerulus": np.where(
                is_orn[keep], [_glomerulus(t) for t in types.to_numpy()[keep]], ""
            ),
        }
    ).reset_index(drop=True)
    neurons["index"] = np.arange(len(neurons), dtype="int64")

    modelled = set(int(i) for i in neurons["root_id"])
    sign_by_neuron = annotations["sign"].reindex(neurons["root_id"].to_numpy()).fillna(1)
    sign_by_pre = pd.Series(sign_by_neuron.to_numpy(), index=neurons["root_id"].to_numpy())

    edges = connections[
        connections["pre"].isin(modelled).to_numpy()
        & connections["post"].isin(modelled).to_numpy()
        & (connections["syn"] >= min_synapses).to_numpy()
    ].copy()

    lookups = neurons.set_index("root_id")
    edges["pre_index"] = lookups["index"].reindex(edges["pre"]).to_numpy()
    edges["post_index"] = lookups["index"].reindex(edges["post"]).to_numpy()
    edges["pre_population"] = lookups["population"].reindex(edges["pre"]).to_numpy()
    edges["post_population"] = lookups["population"].reindex(edges["post"]).to_numpy()
    edges["sign"] = sign_by_pre.reindex(edges["pre"]).fillna(0).to_numpy().astype("int8")
    edges["w"] = edges["syn"].to_numpy(dtype="float64") * LIF_W_SYN_MV * weight_scale * edges["sign"]

    # Modulatory presynaptic neurons (sign 0) carry no fast-pathway weight in v1.
    edges = edges[edges["sign"] != 0].reset_index(drop=True)
    # ORNs are Poisson sources, so edges onto ORNs have no postsynaptic target.
    edges = edges[edges["post_population"] != "ORN"].reset_index(drop=True)
    return ALNetwork(neurons=neurons, edges=edges)


def stimulus_rates(
    network: ALNetwork,
    glomerulus_rates: pd.Series,
) -> np.ndarray:
    """Per-ORN firing rate (Hz) for one stimulus; 0 where the glomerulus has no DoOR value."""
    rates = network.neurons["glomerulus"].map(glomerulus_rates).fillna(0.0).to_numpy()
    return np.where(network.neurons["population"].to_numpy() == "ORN", rates, 0.0)


def run_lif(
    network: ALNetwork,
    rates_hz: np.ndarray,
    *,
    duration_ms: float = LIF_DURATION_MS,
    drive_start_ms: float = LIF_DRIVE_START_MS,
    drive_stop_ms: float = LIF_DRIVE_STOP_MS,
    seed: int = RANDOM_SEED,
) -> pd.DataFrame:
    """Simulate the network and return a per-neuron spike count and rate.

    Brian2 is imported lazily so the rest of the package works without it.
    """
    from brian2 import (  # noqa: PLC0415 - optional heavy dependency
        Hz,
        Network,
        NeuronGroup,
        PoissonGroup,
        SpikeMonitor,
        Synapses,
        defaultclock,
        ms,
        mV,
        seed as brian_seed,
    )

    brian_seed(seed)
    defaultclock.dt = LIF_DT_MS * ms

    rates_hz = np.asarray(rates_hz, dtype="float64")
    if rates_hz.shape != (network.n_neurons,):
        raise ValueError(
            f"rates_hz must have one entry per neuron ({network.n_neurons}), got {rates_hz.shape}"
        )
    lif = network.neurons["population"].isin(LIF_POPULATIONS).to_numpy()
    lif_index = network.neurons["index"].to_numpy()[lif]
    remap = -np.ones(network.n_neurons, dtype="int64")
    remap[lif_index] = np.arange(lif_index.size, dtype="int64")

    orn_mask = (network.neurons["population"] == "ORN").to_numpy()
    orn_local = np.arange(int(orn_mask.sum()), dtype="int64")

    namespace = {
        "v_rest": LIF_V_REST_MV * mV,
        "v_reset": LIF_V_RESET_MV * mV,
        "tau_m": LIF_TAU_MEMBRANE_MS * ms,
        "tau_syn": LIF_TAU_SYNAPSE_MS * ms,
    }
    eqs = """
    dv/dt = (v_rest - v + g) / tau_m : volt (unless refractory)
    dg/dt = -g / tau_syn : volt
    v_th : volt
    """
    neurons = NeuronGroup(
        lif_index.size,
        eqs,
        threshold="v > v_th",
        reset="v = v_reset; g = 0*mV",
        refractory=LIF_REFRACTORY_MS * ms,
        method="exact",
        namespace=namespace,
    )
    neurons.v = LIF_V_REST_MV * mV
    neurons.g = 0 * mV
    neurons.v_th = LIF_V_THRESHOLD_MV * mV
    if network.silenced is not None and len(network.silenced):
        silent_root = set(int(r) for r in network.silenced)
        local = remap[
            network.neurons.index[
                network.neurons["root_id"].isin(silent_root)
            ].to_numpy()
        ]
        local = local[local >= 0]
        if local.size:
            neurons.v_th[local] = 1e9 * mV

    syn = Synapses(neurons, neurons, "w : volt", on_pre="g_post += w", delay=LIF_DELAY_MS * ms)
    internal = network.edges[network.edges["post_population"] != "ORN"]
    i = remap[internal["pre_index"].to_numpy()]
    j = remap[internal["post_index"].to_numpy()]
    ok = (i >= 0) & (j >= 0)
    syn.connect(i=i[ok], j=j[ok])
    syn.w = internal["w"].to_numpy()[ok] * mV

    sources = PoissonGroup(int(orn_mask.sum()), rates=0 * Hz)
    orn_edges = network.edges[network.edges["pre_population"] == "ORN"]
    root_ids = network.neurons["root_id"].to_numpy()
    orn_local_of_root = pd.Series(
        np.arange(int(orn_mask.sum())), index=root_ids[orn_mask], dtype="int64"
    )
    orn_pre = (
        orn_local_of_root.reindex(root_ids[orn_edges["pre_index"].to_numpy()])
        .to_numpy(dtype="int64")
    )
    drive = Synapses(sources, neurons, "w : volt", on_pre="g_post += w", delay=LIF_DELAY_MS * ms)
    target = remap[orn_edges["post_index"].to_numpy()]
    good = target >= 0
    drive.connect(i=orn_pre[good], j=target[good])
    drive.w = orn_edges["w"].to_numpy()[good] * mV

    monitor = SpikeMonitor(neurons)
    net = Network(neurons, syn, sources, drive, monitor)

    rates_orn = rates_hz[orn_mask]
    net.run(drive_start_ms * ms)
    sources.rates = rates_orn * Hz
    net.run((drive_stop_ms - drive_start_ms) * ms)
    sources.rates = np.zeros_like(rates_orn) * Hz
    net.run((duration_ms - drive_stop_ms) * ms)

    spikes = np.bincount(monitor.i, minlength=lif_index.size).astype("int64")
    window_s = (duration_ms - drive_start_ms) / 1000.0
    out = network.neurons.iloc[lif_index].copy()
    out["n_spikes"] = spikes
    out["rate_hz"] = spikes / window_s if window_s > 0 else 0.0
    return out.reset_index(drop=True)


def population_rates(result: pd.DataFrame, population: str) -> pd.Series:
    """Mean firing rate per cell type inside one population."""
    sub = result[result["population"] == population]
    if sub.empty:
        return pd.Series(dtype="float64")
    return sub.groupby("cell_type")["rate_hz"].mean().sort_values(ascending=False)


def channel_readout(result: pd.DataFrame, cell_types: tuple[str, ...] | list[str]) -> pd.Series:
    """Mean rate of the named read-out neurons (missing types contribute nothing)."""
    sub = result[result["cell_type"].isin(list(cell_types))]
    return sub.groupby("cell_type")["rate_hz"].mean()
