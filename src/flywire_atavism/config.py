"""Frozen constants: paths, dataset identifiers, circuit definitions, seeds.

Everything that a reader would need in order to reproduce a number lives here or in
PREREGISTRATION.md. Do not derive paths ad hoc elsewhere.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

# --------------------------------------------------------------------------- paths

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_RAW = PROJECT_ROOT / "data" / "raw"
DATA_PROCESSED = PROJECT_ROOT / "data" / "processed"

CONNECTIONS_PATH = DATA_RAW / "proofread_connections_783.feather"
ROOT_IDS_PATH = DATA_RAW / "proofread_root_ids_783.npy"
ANNOTATIONS_PATH = (
    DATA_RAW
    / "annotations_repo"
    / "supplemental_files"
    / "Supplemental_file1_neuron_annotations.tsv"
)

# ------------------------------------------------------------------------ dataset

DATASET_NAME = "FAFB v783"
ZENODO_RECORD = 10676866

#: Column aliases accepted when reading the connection table. The release has changed
#: column spellings between materialisations, so readers resolve rather than assume.
COLUMN_ALIASES: dict[str, tuple[str, ...]] = {
    "pre": ("pre_pt_root_id", "pre_root_id", "pre", "source", "bodyId_pre"),
    "post": ("post_pt_root_id", "post_root_id", "post", "target", "bodyId_post"),
    "syn": ("syn_count", "synapses", "count", "weight"),
    "nt": ("nt_type", "top_nt", "neurotransmitter"),
}

#: Per-edge transmitter probabilities shipped with v783. Not used by the v1 sign policy
#: (which is annotation-level, PREREGISTRATION.md §4) but kept for the edge-level
#: sensitivity analysis.
EDGE_NT_PROBABILITY_COLUMNS: tuple[str, ...] = (
    "ach_avg",
    "gaba_avg",
    "glut_avg",
    "oct_avg",
    "ser_avg",
    "da_avg",
)

# ------------------------------------------------------------------ neurotransmitter

#: Fast-pathway sign map. Anything not listed is treated as modulatory and excluded from
#: the v1 fast pathway (see PREREGISTRATION.md §4).
NT_SIGN: dict[str, int] = {
    "acetylcholine": 1,
    "gaba": -1,
    "glutamate": -1,
}

#: Sign used when `known_nt` is empty and `top_nt` is a modulatory transmitter.
MODULATORY_SIGN = 0

# ------------------------------------------------------------------------ circuit v1

#: DL4 targets the parasitoid-wasp channel: Or49a + Or85f co-expressed in the ab10B
#: sensillum ORN type. Verified against the v783 annotation release: 52 ORN_DL4,
#: 2 DL4_adPN, no DL4_lPN.
DL4_ORN = "ORN_DL4"
DL4_PN = "DL4_adPN"

#: DM2 targets the food/oviposition channel: Or22a in the ab3A sensillum ORN type.
#: Verified against v783: 54 ORN_DM2, 4 DM2_lPN, and **no DM2_adPN** -- the opposite
#: adPN/lPN composition to DL4, which has no lPN.
DM2_ORN = "ORN_DM2"
DM2_PN = "DM2_lPN"

MIN_DOWNSTREAM_SYNAPSES = 5
TOP_DOWNSTREAM_N = 15

# ------------------------------------------------------- downstream compartments
#: Metric 4 (PREREGISTRATION.md §6, operationalised in amendment A2) partitions every
#: projection neuron's output by the compartment its postsynaptic partner belongs to.
#: Assignment is by cell-type name first and cell_class second, because the release
#: leaves cell_class empty for many lateral-horn types (302 distinct LH* cell types, but
#: only 172 of them carry an LH cell_class).
LH_PREFIX = "LH"
KC_PREFIX = "KC"
KC_CELL_CLASS = "Kenyon_Cell"
MB_CELL_CLASSES: tuple[str, ...] = ("MBON", "DAN", "MBIN")
PN_TYPE_SUFFIXES: tuple[str, ...] = ("_adPN", "_lPN")
ORN_PREFIX = "ORN_"

#: Exhaustive compartment labels produced by ``circuits.label_compartments``.
COMPARTMENT_LABELS: tuple[str, ...] = ("LH", "KC", "MB_other", "PN", "ORN", "other")

#: Compartments that form the denominator of the output-share metric. PN->PN and
#: PN->ORN synapses are counted and reported but excluded, so the share describes where
#: the third-order (non-antennal-lobe) output goes.
SHARE_DENOMINATOR: tuple[str, ...] = ("LH", "KC", "MB_other", "other")

# ---------------------------------------------------------------------------- DoOR

DOOR_DIR = DATA_RAW / "door" / "DoOR.data" / "data"
DOOR_MATRIX_PATH = DOOR_DIR / "door_response_matrix.csv.gz"
DOOR_ODOR_PATH = DOOR_DIR / "odor.csv.gz"
DOOR_MAPPINGS_PATH = DOOR_DIR / "door_mappings.csv.gz"

#: ``door_response_matrix.csv.gz`` is an R-style CSV: semicolon separated, row names in
#: the first column, one placeholder row named ``sfr`` that must be dropped.
DOOR_SEPARATOR = ";"
DOOR_PLACEHOLDER_ROWS: tuple[str, ...] = ("sfr",)

#: Entries in DoOR's odorant table that are solvents or non-odorants, never stimuli.
DOOR_JUNK_NAMES: tuple[str, ...] = (
    "oil",
    "solvent oil",
    "carbon dioxide",
    "sulfur",
    "water",
    "hexamine",
    "paraffin oil",
    "mineral oil",
    "air",
)

#: Frozen controllable definition of a matched control (PREREGISTRATION.md A3).
CONTROL_MAX_TARGET_ACTIVATION = 0.05
CONTROL_MIN_MEASURED_RECEPTORS = 20
CONTROL_N = 3

#: Frozen stimulus sets (A3). Keys are InChIKeys from DoOR's odorant table. The wasp
#: semiochemicals named in the literature (iridomyrmecin, actinidine, nepetalactol) are
#: **absent from DoOR 2.0**, so the wasp set is the best-measured Or49a/Or85f ligands
#: present in the database; ethyl isovalerate (marula) is in DoOR but unmeasured for Or22a.
DOOR_STIMULI: dict[str, dict[str, object]] = {
    "wasp": {
        "receptors": ("Or49a", "Or85f"),
        "glomerulus": "DL4",
        "targets": {
            "1-hexanol": "ZSIAUFGUXNUGDI-UHFFFAOYSA-N",
            "2-heptanone": "CATSNJVOTSVZJV-UHFFFAOYSA-N",
            "pentyl acetate": "PGMYKACGEOXYJE-UHFFFAOYSA-N",
        },
        "controls": {
            "geranyl acetate": "HIGQPQRQIQDZMP-DHZHZOJOSA-N",
        },
        "notes": (
            "Or49a is measured for 29 of 690 odorants, so only one control satisfies the "
            "frozen matching rule. Literature ligands are absent from DoOR."
        ),
    },
    "food": {
        "receptors": ("Or22a",),
        "glomerulus": "DM2",
        "targets": {
            "methyl hexanoate": "NUKZAGXMHTUAFE-UHFFFAOYSA-N",
            "ethyl hexanoate": "SHZIWNPUGXLXDT-UHFFFAOYSA-N",
        },
        "controls": {
            "phenylacetone": "QCCDLTOVEPVEJK-UHFFFAOYSA-N",
            "methyldiethanolamine": "CRVGTESFCCXCTH-UHFFFAOYSA-N",
            "nonanal": "GYHFUZHODSMOHU-UHFFFAOYSA-N",
            "pyrrolidine": "RWRDLPDLKQPQOW-UHFFFAOYSA-N",
        },
        "notes": (
            "Methyl hexanoate is the noni ester; ethyl isovalerate (marula) is unmeasured for "
            "Or22a. Controls are the union of each target's top-3, which is why there are four."
        ),
    },
}

#: Broad modern generalist odours (>=4 receptors above 0.5), frozen in A3.
DOOR_GENERALISTS: dict[str, str] = {
    "2,3-butanedione": "QSJXEFYPDANLFS-UHFFFAOYSA-N",
    "ethyl acetate": "XEKOWRVHYACXOJ-UHFFFAOYSA-N",
    "benzaldehyde": "HUMNYLRZRPPJDN-UHFFFAOYSA-N",
    "propanoic acid": "XBDQKXXYIPTUBI-UHFFFAOYSA-N",
}

# ------------------------------------------------------------ LIF model (Shiu 2024)
#: Parameters transcribed from Shiu et al. 2024, Nature, Methods ("Computational model"):
#: V_rest = V_reset = -52 mV, V_th = -45 mV, T_mbr = C_mbr x R_mbr = 20 ms,
#: refractory 2.2 ms, synapse decay tau = 5 ms, delay T_dly = 1.8 ms,
#: W_syn = 0.275 mV per synapse, dt = 0.1 ms, Brian2.
LIF_V_REST_MV = -52.0
LIF_V_RESET_MV = -52.0
LIF_V_THRESHOLD_MV = -45.0
LIF_TAU_MEMBRANE_MS = 20.0
LIF_TAU_SYNAPSE_MS = 5.0
LIF_REFRACTORY_MS = 2.2
LIF_DELAY_MS = 1.8
LIF_W_SYN_MV = 0.275
LIF_DT_MS = 0.1

#: Minimum synapses per modelled connection (Shiu et al. 2024 use 5).
LIF_MIN_SYNAPSES = 5
#: Odour drive: peak ORN firing rate at DoOR activation 1.0. 50 Hz sits mid-range for
#: antennal ORNs (roughly 10-150 Hz depending on glomerulus and dose); 25/100 Hz are the
#: pre-registered sensitivity checks.
DOOR_MAX_RATE_HZ = 50.0
LIF_DURATION_MS = 500.0
LIF_DRIVE_START_MS = 50.0
LIF_DRIVE_STOP_MS = 350.0

#: Sub-network weight gain. Shiu et al. 2024 tune W_syn = 0.275 mV for the whole brain,
#: where each neuron also receives the brain's inhibition; the AL-only sub-network
#: saturates at gain 1.0 (a single DL4->LHAV1a1 contact is 494 synapses = 136 mV). Gain is
#: calibrated once, on the four generalist odours only (never on target/control), so that
#: the median PN rate across generalists lands at LIF_CALIBRATION_PN_HZ. Frozen in A3.
LIF_WEIGHT_SCALE = 0.5
LIF_CALIBRATION_PN_HZ = (20.0, 50.0)

#: How many downstream neurons the AL sub-network keeps: LH types per focus circuit
#: and KC neurons in total, so the model fits in 15 GB.
AL_LH_TYPES_PER_CIRCUIT = 25
AL_KC_NEURONS = 200

# --------------------------------------------------------------------- figure 1 (3D)

FIGURES_DIR = PROJECT_ROOT / "outputs" / "figures"

#: Reference-set colours requested for the two channels (matplotlib tab palette).
ESCAPE_COLOR = "#D62728"
FEEDING_COLOR = "#1F77B4"
FRAME_COLOR = "#C8C8C8"
KC_COLOR = "#7F7F7F"

#: Cell-type groups drawn in figure 1. Escape = parasitoid-wasp channel (DL4), feeding =
#: food/oviposition channel (DM2). LH targets are the three strongest LH partners named in
#: RESULTS §9 and used again by the §12 convergence test.
FIGURE_ESCAPE_TYPES: tuple[str, ...] = (DL4_ORN, DL4_PN, "LHAV1a1", "LHAV2b10", "LHAV6b4")
FIGURE_FEEDING_TYPES: tuple[str, ...] = (DM2_ORN, DM2_PN)
POINT_LH_TARGETS: tuple[str, ...] = ("LHAV1a1", "LHAV2b10", "LHAV6b4")

#: FlyWire precomputed skeletons (v783). Fetched per root ID, cached as SWC, so the 5.4 GB
#: Zenodo skeleton archive is never downloaded.
SKELETON_CACHE = DATA_RAW / "skeletons_783"
SKELETON_MAX_ORN = 8
FIGURE_WIDTH_PX = 1200
FIGURE_HEIGHT_PX = 900
#: plotly/kaleido raster scale: 1200 px x 3 = 3600 px = 300 dpi at 12 in.
FIGURE_PNG_SCALE = 3

# ------------------------------------------------------------- replication (BANC v888)

BANC_DIR = DATA_RAW / "banc"
BANC_META_PATH = BANC_DIR / "banc_888_meta.feather"
BANC_EDGES_V2_PATH = BANC_DIR / "banc_888_edgelist_simple_v2.feather"
BANC_EDGES_V3_PATH = BANC_DIR / "banc_888_edgelist_simple_v3.feather"

#: The BANC edgelists already apply their own synapse threshold (v2 >= 5, v3 >= 10), so
#: the threshold is a property of the file, not a filter we re-apply. Kept explicit so the
#: table in RESULTS.md can name it.
BANC_EDGE_THRESHOLDS: dict[str, int] = {"v2": 5, "v3": 10}

#: Optional third individual. Needs a free neuPrint token; without one the module reports
#: that it is skipped rather than guessing numbers.
MALECNS_DATASET = "male-cns:v1.0"

# ------------------------------------------------------- evolution (Sprint 5, A5)

#: Divergence times in millions of years. The melanogaster subgroup topology is
#: ((D. simulans, D. sechellia), D. melanogaster): the two island endemics are sisters, and
#: D. melanogaster is the outgroup, so the tree is rooted on the melanogaster branch.
DIVERGENCE_MY: dict[str, float] = {
    "mel_sim_sech": 2.75,  # midpoint of the 2.5-3 My range
    "sim_sech": 0.325,  # midpoint of the 0.25-0.4 My range
}

SPECIES: tuple[str, ...] = ("mel", "sim", "sech")
SPECIES_LABELS: dict[str, str] = {
    "mel": "D. melanogaster",
    "sim": "D. simulans",
    "sech": "D. sechellia",
}

#: Ornstein-Uhlenbeck strength values used as a sensitivity grid (per My). alpha is not
#: identifiable from three tips, so it is never fitted; the band is reported instead.
OU_ALPHA_GRID: tuple[float, ...] = (0.1, 0.5, 1.0, 2.0, 5.0)

#: Larval connectome (Winding et al. 2023), supplementary matrices distributed at
#: github.com/brain-networks/larval-drosophila-connectome.
LARVA_DIR = DATA_RAW / "larva" / "Supplementary-Data-S1"
LARVA_ANNOTATIONS_PATH = LARVA_DIR / "annotations.csv"
LARVA_MATRIX_PATH = LARVA_DIR / "all-all_connectivity_matrix.csv"
LARVA_OLFACTORY_PN_LABEL = "olfactory 2nd_order PN"

FIGURE4_PATH = FIGURES_DIR / "fig4_evolutionary_trajectory.png"

# ------------------------------------------------------------------------- analysis

RANDOM_SEED = 20261204
BOOTSTRAP_RESAMPLES = 1000
NULL_REPLICATES = 100

#: §12 downstream-convergence test: how many random LH modules of the same size the
#: observed ablation is compared against, and which LIF duration to use.
CONVERGENCE_REPS = 12
CONVERGENCE_DURATION_MS = 500.0


@dataclass(frozen=True)
class CircuitSpec:
    """A named circuit: one source cell-type group and one or more target groups."""

    name: str
    source: tuple[str, ...]
    targets: tuple[str, ...]
    notes: str = ""
    extra: dict[str, str] = field(default_factory=dict)


CIRCUITS: dict[str, CircuitSpec] = {
    "dl4_wasp": CircuitSpec(
        name="dl4_wasp",
        source=(DL4_ORN,),
        targets=(DL4_PN,),
        notes="Or49a/Or85f (ab10B) -> DL4_adPN; parasitoid semiochemical channel.",
    ),
    "dm2_food": CircuitSpec(
        name="dm2_food",
        source=(DM2_ORN,),
        targets=(DM2_PN,),
        notes=(
            "Or22a (ab3A) -> DM2_lPN; food/oviposition channel (marula, noni). "
            "v783 has no DM2_adPN, so this circuit is lPN-only."
        ),
    ),
}
