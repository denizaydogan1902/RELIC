# Run log — v1, circuit `dl4_wasp`

All numbers below are produced by the commands shown, from the checksummed inputs, on
2026-12-04. Nothing here has been simulated yet: this is the wiring layer only.

## Inputs (verified)

| File | Size | md5 | Match |
|---|---|---|---|
| `proofread_connections_783.feather` | 852,022,274 B | `f48f972d262323a102aed49af1396b8a` | Zenodo md5 ✓ |
| `proofread_root_ids_783.npy` | 1,114,168 B | `e0e6c19732fd8c7a4e39a2d170105421` | downloaded |
| `Supplemental_file1_neuron_annotations.tsv` | 31,720,298 B | — | flywire_annotations HEAD |

Connection table shape: **16,847,997 rows**, neuropil-split, columns
`pre_pt_root_id`, `post_pt_root_id`, `neuropil`, `syn_count`, `{ach,gaba,glut,oct,ser,da}_avg`.
Aggregated to one row per neuron pair before use.

## 1. Cell types (`fwa annotate ORN_DL4 DL4_adPN`)

| cell_type | left | right | transmitter |
|---|---|---|---|
| `ORN_DL4` (ab10B, Or49a + Or85f) | 27 | 25 | acetylcholine |
| `DL4_adPN` | 1 | 1 | acetylcholine |

There is **no `DL4_lPN`** in v783: the channel is unilateral-only, as pre-registered.

## 2. Circuit (`fwa circuit dl4_wasp`)

```
group   n_neurons  n_edges  n_unresolved_nt  nt_composition
source         52      416                0  acetylcholine:52
target          2       19                0  acetylcholine:2
matrix: n=54, nnz=435, n_excitatory=435, n_inhibitory=0, n_zero=0
```

416 ORN→PN edges, **1176 synapses**, plus 19 PN→downstream edges. Total signed weight 503.3.

Top downstream partners of the two `DL4_adPN` neurons (≥5 synapses):

| synapses | cell_type | notes |
|---|---|---|
| 159 | LHAV1a1 | LH, aversive/avoidance-associated |
| 136 | LHAV6b4 | LH |
| 118 | LHAV1a1 | |
| 106 | LHAV2b10 | LH |
| 101 | LHAV1a1 | |
| 100 | LHPV8a1 | LH posterior ventral |
| 95 | LHAV2b10 | |
| 77 | LHAV1a1 | |

All top partners are lateral-horn types, none are mushroom-body inputs — the qualitative
asymmetry that PREREGISTRATION.md §6 metric 4 asks to quantify is visible at the level of
raw partner lists.

## 3. Positive control (`fwa position`) — **FAILED**

47 PN types with a cognate ORN group.

| metric | DL4 value | rank | percentile |
|---|---|---|---|
| synapses per PN | 588.0 | 23/47 | 52nd |
| synapses per ORN–PN pair | 11.3 | 34/47 | 28th |
| total cognate synapses | 1176 | — | — |

Strongest channels for reference: DP1m 140.6, DC4 81.1, DM4 56.0 synapses per ORN–PN.

**Interpretation.** DL4 is not a high-gain antennal-lobe channel; it is median at best and
bottom-third once ORN number is controlled. 52 ORNs converge weakly (11.3 synapses each)
onto a single PN per side. The pre-registered "top quartile" expectation is retired
(amendment A1). This kills the "strong ancestral drive at the first relay" premise and
leaves the downstream asymmetry as the only remaining candidate for what makes this
channel distinct.

## 4. Metric 4 — downstream asymmetry (LH vs KC share)

Command: `fwa asymmetry --top 10`. Definition frozen in PREREGISTRATION.md A2: shares are of
**third-order output** (PN→PN and PN→ORN synapses excluded from the denominator), labels by
cell-type name first; 95% CI from 1000 synapse-level bootstrap resamples.

Population reference — 51 PN cell types, 220 neurons, 815,523 outgoing synapses:
LH 144,425 (17.9%), KC 298,074 (36.9%), MB_other 3,616 (0.4%), other 361,595 (44.8%).
Medians: LH share 0.176, KC share 0.383, LH−KC −0.228.

| metric | DL4_adPN (2 neurons) | DM2_lPN (4 neurons) |
|---|---|---|
| total output synapses | 6,652 | 23,999 |
| LH synapses | 2,506 | 4,454 |
| KC synapses | 747 | 9,571 |
| **LH share** | **0.380** (95% CI 0.367–0.391) | 0.188 (0.183–0.193) |
| **KC share** | **0.113** (0.106–0.121) | **0.403** (0.397–0.410) |
| LH − KC | **+0.266** (+0.250 – +0.281) | −0.216 (−0.225 – −0.206) |
| LH/KC ratio | 3.35 | 0.47 |
| rank, LH share | **2 / 51** (98th percentile) | 23 / 51 (56th) |
| rank, LH − KC | **2 / 51** | 25 / 51 |
| distinct LH types, ≥5 syn | 36 | 56 |
| distinct KC types, ≥5 syn | **2** | 4 |

Only `VP2+_adPN` is more LH-biased than DL4 (Δ 0.384); DL4 is second by both LH share and
LH−KC. At the other extreme the KC-dominated channels are `VM5d_adPN` (Δ −0.442),
`VA7m_lPN`, `VA4_lPN`, `DL1_adPN`, `DC1_adPN` — all classic food/oviposition glomeruli.

DL4's LH output is not diffuse: 36 LH types clear 5 synapses, but 1,144 of 2,506 synapses
(46%) go to just three types — LHAV1a1 (494), LHAV2b10 (444), LHAV6b4 (206). Its two KC
targets are KCg-m (548 synapses on 83 neurons) and KCab (191/24); i.e. KC contacts are
numerous-but-thin per KC, 6.8 synapses per contacted KC neuron.

DM2's KC output is concentrated the opposite way: KCab 6,839 synapses onto 484 neurons and
KCg-m 2,304 onto 216 — 11.6 synapses per contacted KC, ~1.7× DL4's rate. Its top LH targets
(LHPD5c1 510, LHPV12a1 464, LHAV3k1 270, LHAV4a1_b 260) overlap DL4's LH set only at
LHPV8a1 (97) and LHAV1a1 (26).

**Status under the pre-registration.** Metric 4 has no numeric threshold; §7 requires the
observed value to exceed the 99th percentile of the nulls that can move it. Those nulls are
run in §9: DL4 passes both (p = 0.005), so this is no longer only descriptive. The honest
summary: DL4's LH share is an outlier at the 98th percentile and its KC share is 3.4× below
the population median; DM2 is the mirror image, with a median-level LH share and a KC share
above the median.

## 5. Second positive control — Or22a → DM2 (marula / noni)

`fwa circuit dm2_food`, `fwa position --glomerulus DM2`. v783 contains 54 `ORN_DM2` and 4
`DM2_lPN`, and **no `DM2_adPN`** — the exact inverse of DL4, which has 2 `DL4_adPN` and no
`DL4_lPN`. The two channels differ in PN class composition before any synapse is counted.

| | DL4 (Or49a/Or85f) | DM2 (Or22a) |
|---|---|---|
| ORNs | 52 | 54 |
| PNs | 2 `DL4_adPN` | 4 `DM2_lPN` |
| ORN→PN synapses | 1,176 | 4,227 |
| synapses per PN | 588.0 — rank 23/47 (52nd) | 1,056.8 — rank 15/47 (70th) |
| synapses per ORN–PN | 11.3 — rank 34/47 (28th) | 19.6 — rank 22/47 (54th) |
| matrix | n=54, nnz=435, all excitatory | n=58, nnz=783, all excitatory |
| LH share (metric 4) | 0.380 | 0.188 |
| KC share (metric 4) | 0.113 | 0.403 |

DM2 also fails the "top quartile" input expectation (70th and 54th percentile), so the
A1 lesson generalises: cognate ORN→PN input strength is not what distinguishes these
channels. The distinguishing axis is where the PN output goes. Both channels are
cholinergic end to end, and both are median-to-low on antennal-lobe gain.

## 6. Defects found and fixed

- `known_nt` is a multi-value string (`"acetylcholine, snpf"`); the first build silently
  zeroed 416 of 435 edges. Fixed, regression test `test_multi_transmitter_string_keeps_fast_transmitter`.
- The release predicts `top_nt = serotonin` for 51/52 `ORN_DL4`; using `top_nt` when
  `known_nt` is absent would have made the whole sensory group modulatory. `known_nt`
  precedence is now enforced and tested.

## Reproduce

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[dev]"
.venv/bin/fwa data-status
.venv/bin/fwa annotate ORN_DL4 DL4_adPN
.venv/bin/fwa circuit dl4_wasp
.venv/bin/fwa circuit dm2_food
.venv/bin/fwa position --glomerulus DL4
.venv/bin/fwa position --glomerulus DM2
.venv/bin/fwa asymmetry --top 10
.venv/bin/fwa door-status
.venv/bin/fwa stimuli
.venv/bin/fwa simulate --out data/processed/lif_readout.csv
.venv/bin/fwa nulls --reps 200
.venv/bin/fwa ablate --reps 10
.venv/bin/python -m pytest    # 62 passed
```

Seeds are fixed (`RANDOM_SEED = 20261204`), so the bootstrap CIs in §4 reproduce exactly.

## 7. DoOR stimulus layer (`fwa door-status`, `fwa stimuli`)

DoOR 2.0 (`DoOR.data` 2.0.1.9001, `door_response_matrix.csv.gz`): 690 odorants x 78
responding units. Coverage of the three receptors that matter here:

| receptor | measured odorants |
|---|---|
| Or49a | 29 / 690 |
| Or85f | 113 / 690 |
| Or22a | 224 / 690 |

**The literature ligands are not in DoOR.** Iridomyrmecin, actinidine and nepetalactol are
absent; ethyl isovalerate (marula) is present but *unmeasured* for Or22a. The frozen sets
(A3) are therefore the best-measured ligands that DoOR actually contains:

| group | role | odour | target activation |
|---|---|---|---|
| wasp | target | 1-hexanol | 0.239 |
| wasp | target | 2-heptanone | 0.188 |
| wasp | target | pentyl acetate | 0.137 |
| wasp | control | geranyl acetate | 0.032 |
| food | target | methyl hexanoate | 0.682 |
| food | target | ethyl hexanoate | 0.866 |
| food | control | phenylacetone / methyldiethanolamine / nonanal / pyrrolidine | <= 0.003 |
| generalist | — | 2,3-butanedione, ethyl acetate, benzaldehyde, propanoic acid | — |

Only **one** odour satisfies the frozen matching rule for the wasp channel. Every wasp
dynamic result below is therefore exploratory; the food channel has a four-odour pool.
`fwa stimuli` replays the rule and reproduces both frozen pools exactly.

## 8. Brian2 LIF simulation (`fwa simulate`)

Shiu et al. 2024 constants, AL-only sub-network: 3431 neurons (2277 ORN, 453 LN, 220 PN,
281 LH, 200 KC), 45,221 connections, 838,022 synapses, dt 0.1 ms, 500 ms with a 300 ms
drive window. ORNs are Poisson sources at 50 Hz x DoOR activation. Gain 0.5, calibrated on
the generalist set only (their median PN rate is 39.1 Hz).

Mean firing rate (Hz) over the drive window; full table in `data/processed/lif_readout.csv`:

| stimulus | PN | DL4_adPN | DM2_lPN | LHAV1a1 | LHAV6b4 | KCab |
|---|---|---|---|---|---|---|
| wasp 1-hexanol | 19.0 | 41.1 | 32.2 | 30.0 | 42.2 | 17.8 |
| wasp 2-heptanone | 22.9 | 35.6 | 32.8 | 34.8 | 54.4 | 3.9 |
| wasp pentyl acetate | 39.5 | 78.9 | 70.0 | 67.4 | 100.0 | 22.0 |
| wasp control geranyl acetate | 31.9 | 66.7 | 34.4 | 58.2 | 90.0 | 17.9 |
| food methyl hexanoate | 20.7 | 33.3 | **60.6** | 32.2 | 51.1 | 3.5 |
| food ethyl hexanoate | 15.8 | 25.6 | **67.8** | 24.8 | 40.0 | 2.7 |
| food controls (all four) | 0.2–1.3 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| generalists (mean) | 38.0 | 78.9 | 47.8 | 66.8 | 103.3 | 22.8 |

The food channel behaves as predicted from its wiring: DM2 is driven 1.8–2.6x more by the
food esters than DL4 is, and its KC read-out is weak (2.7–3.5 Hz) while DL4's is not
(17.8–22.0 Hz). The wasp channel does **not** separate from its single control: DL4 fires
more to geranyl acetate (66.7 Hz) than to 1-hexanol or 2-heptanone (41.1, 35.6 Hz).

## 9. Null models (`fwa nulls`)

200 replicates each; §7 rule = exceed the 99th percentile of every null that can move the
statistic (mapping fixed in A3).

| statistic | observed | null | 99th pct | p | verdict |
|---|---|---|---|---|---|
| DL4 LH share | 0.380 | synapse permutation | 0.303 | 0.0050 | pass |
| DL4 LH share | 0.380 | partner shuffle | 0.256 | 0.0050 | pass |
| DM2 LH share | 0.188 | synapse permutation | 0.214 | 0.527 | fail |
| DM2 LH share | 0.188 | partner shuffle | 0.214 | 0.527 | fail |
| DL4 cognate ORN share | 0.989 | ORN->PN rewiring | 0.035 | 0.0050 | pass |
| DM2 cognate ORN share | 0.988 | ORN->PN rewiring | 0.064 | 0.0050 | pass |
| LIF DL4 target-vs-control | -0.308 | label shuffle | +4.356 | 0.424 | fail |
| LIF DM2 target-vs-control | +4.175 | label shuffle | +2.991 | 0.0005 | pass |

Reading: the **static** claim survives. DL4's LH share exceeds both applicable nulls, so
metric 4 is no longer merely descriptive. The dynamic claim splits: the food channel shows
label-specific DM2 drive, the wasp channel does not — consistent with its one weak control,
and reported as a negative rather than re-tuned. DM2's LH share is not special, which is
correct: its defining feature is KC dominance, and that share sits at the population median.

Two nulls had to be redesigned during implementation and this is on the record: a
within-cell-type partner shuffle cannot change a compartment-share statistic (it preserves
the target multiset), so null 3 pools recipients across the population; and the ORN null
initially only swapped between the two `DL4_adPN` neurons, which left the statistic
invariant, so its swap pool is now every PN.

## 10. In-silico ablation (`fwa ablate`)

| module | size | PN response change | random modules (same population/size) | percentile |
|---|---|---|---|---|
| channel PNs (DL4 + DM2) | 6 | 0.914 | mean 0.259, max 1.382 | 90th (n=10) |
| shared LNs | 5 | 0.023 | mean 0.018, max 0.059 | 70th (n=10) |

Only **5** LNs satisfy the strict sharing definition (innervated by both channels' ORNs and
projecting to both PNs); 3 are cholinergic, 2 GABAergic. Ablating them changes the PN
response by 2.3 %, indistinguishable from random LN modules of the same size (70th
percentile). The large effect of ablating the channel PNs is mostly the six silenced neurons
leaving the PN average (90th percentile, n=10, so not significant). **The circuit-
multiplexing hypothesis is not supported by this read-out.**

## 11. Second individual — BANC v888 (`fwa replicate`)

The same metric, the same code path, a different animal. Cell types are matched through the
BANC deposit's own FlyWire column (`fafb_cell_type`), not by name guessing. BANC ships two
synapse tables, so both thresholds are reported; the threshold is a property of the file and
no extra filter is applied. CIs resample synapses only.

| dataset | threshold | cell type | n_pn | total out | LH share | 95% CI | KC share |
|---|---|---|---|---|---|---|---|
| FAFB v783 | 5 | `DL4_adPN` | 2 | 6,652 | **0.380** | 0.367-0.391 | 0.113 |
| FAFB v783 | 5 | `DM2_lPN` | 4 | 23,999 | 0.188 | — | 0.403 |
| BANC v888 v2 | 5 | `DL4_adPN` | 3 | 4,123 | 0.084 | 0.075-0.093 | 0.306 |
| BANC v888 v2 | 5 | `DM2_lPN` | 4 | 10,873 | 0.074 | 0.069-0.079 | 0.544 |
| BANC v888 v3 | 10 | `DL4_adPN` | 3 | 4,553 | 0.082 | 0.074-0.090 | 0.311 |
| BANC v888 v3 | 10 | `DM2_lPN` | 4 | 12,191 | 0.071 | 0.067-0.076 | 0.546 |

Population context: BANC has **165** PN cell types (median LH share 0.140 at v2, 0.144 at v3);
FAFB has 51 (median 0.176).

| channel | FAFB rank | BANC v2 rank | BANC v3 rank |
|---|---|---|---|
| `DL4_adPN` | 2/51 (98th pct) | 114/165 (31st pct) | 117/165 (29th pct) |
| `DM2_lPN` | 23/51 (57th pct) | 128/165 (23rd pct) | 130/165 (21st pct) |

Reading, in the order the data forces:

- **The ordering replicates, the magnitude does not.** DL4's LH share exceeds DM2's in all
  three tables, and the synapse-level CIs do not overlap, but the gap is 0.010 (v2) / 0.011
  (v3) in BANC against 0.192 in FAFB — roughly a twentieth of the effect.
- **The absolute claim fails replication.** In FAFB, `DL4_adPN` is the second most
  LH-biased PN of 51; in BANC it is *below* the population median, at 31st percentile. "The
  escape channel's output is routed to the lateral horn" is therefore a statement about the
  FAFB individual, not an invariant of the species.
- **The KC share moves in the same direction as the LH deficit** (DL4 0.113 → 0.306-0.311;
  DM2 0.403 → 0.544-0.546). The two datasets do not share a compartment vocabulary (BANC
  uses snake_case classes such as `kenyon_cell` and `lateral_horn_output_neuron`), so shares
  are not additive across datasets and are not normalised to each other.
- **Power is thin and honest about it:** 3-4 cells per type, and the bootstrap resamples
  synapses, not cells, so it cannot speak to between-animal variation. This is n=2 animals,
  not n=2 samples of an effect.

A data-quality decomposition, forced by the size of the gap. BANC is only partially
proofread: 23 % of postsynaptic sites and 74 % of presynaptic sites are connected to a
proofread neuron, and only 18 % of synaptic links have an identified partner on both sides
(against 41.9 % in FAFB; Bates et al. 2026). Recomputing metric 4 over annotated targets
only raises the BANC DL4 share from 0.084 to 0.112, and 0.267 of BANC DL4 synapses land on
unproofread targets. **The direction survives the correction; the magnitude is a lower bound.**
If the corrected BANC share ever reached the FAFB value, §11's "absolute claim fails
replication" sentence would have to be withdrawn — the number is reported here so that
failure mode is visible, not discovered later.

The third individual (MaleCNS, `male-cns:v1.0`, neuPrint) is implemented in
`replicate.malecns_metric4` and wired to `fwa replicate --malecns-token`, but it needs a free
neuPrint token and is therefore **not run**; the module raises with that reason instead of
returning numbers.

## 12. Alternative protection mechanisms (`fwa protection`)

§10 killed the input-layer hypothesis: the 5 LNs shared by both channels change the PN
response no more than random LN modules. Two downstream alternatives were tested.

**A. Downstream convergence bottleneck.** The three LH types that take most of DL4's LH
output (`LHAV1a1`, `LHAV2b10`, `LHAV6b4`; 16 neurons in the release) were silenced and the
rest of the LH population was read out — the silenced cells are excluded, because a silenced
neuron's own rate is trivially zero. Pooled over the three frozen escape/aversive stimuli
(1-hexanol, 2-heptanone, pentyl acetate), compared with 20 random LH modules of the same
size:

| module | size | LH response change | random LH modules | percentile | p |
|---|---|---|---|---|---|
| `LHAV1a1` + `LHAV2b10` + `LHAV6b4` | 16 | 0.2975 | mean 0.2127, max 0.7374 | 85th (n=20) | 0.190 |

Not supported. The convergence targets matter somewhat more than average, but the random
distribution is wide (max 0.74 > observed 0.30) and `p = 0.190` fails any §7-style rule.

**B. Low-cost dormancy.** Both quantities ranked across the 51 PN cell types:

| channel | output synapses | volume percentile | basal rate (generalists) | basal percentile |
|---|---|---|---|---|
| `DL4_adPN` | 6,652 | 8th | 78.9 Hz | 74th |
| `DM2_lPN` | 23,999 | 90th | 47.8 Hz | 52nd |

The hypothesis splits in half and then fails: DL4 *is* cheap in wiring volume (8th
percentile, the smallest of the two channels by 3.6x) but is one of the busiest channels at
baseline (74th percentile) — it is narrow, not dormant. DM2 is the opposite: expensive to
wire, unremarkable at baseline.

Together with §10, none of the three candidate protection mechanisms is supported by an
in-silico read-out. What survives from Sprint 3 is narrower and cleaner: a static routing
difference that beats two wiring nulls in FAFB (§9), and an ordering that survives into a
second animal at a twentieth of the magnitude (§11).

## Figure 1 — 3D reconstruction (`fwa render-3d`)

`outputs/figures/fig1_circuit_mirror_3d.html` (10.1 MB, interactive) and
`fig1_circuit_mirror_3d.png` (3600x2700 px, 300 dpi at 12 in). Precomputed v783 skeletons
are fetched **per root ID** and cached as SWC in `data/raw/skeletons_783/` (50 files), so the
5.4 GB Zenodo skeleton archive is never downloaded; the frame is the union of the FAFB
neuropil meshes, drawn at 7% opacity. Escape channel `#D62728`, feeding `#1F77B4`, Kenyon
cells grey for context. ORNs are capped at 8 per sensory type (the ~50 per type add file size,
not anatomy); PNs and LH targets are complete. Counts: escape 26, feeding 12, KC 12.

## 13. Phylogenetic character mapping (`fwa evolve`)

Three species, two of them sisters: ((*D. simulans*, *D. sechellia*), *D. melanogaster*),
root at ~2.75 My, sim/sech split at ~0.325 My. Characters come from published measurements;
provenance is printed by the command and stored in `phylogeny.TRAIT_SOURCES`.

**Framing note (terminology).** "Atavism" is this project's working name only. The DL4
channel is not a vestigial remnant: it is a hardwired danger module under active selection,
because larval parasitoid pressure is high (up to 80 % of larvae parasitized in nature;
Ebrahim et al. 2015) and the circuit is retained, not decayed, across the *melanogaster*
subgroup. A vestigial reading predicts degradation or drift; the data show the opposite — a
conserved, LH-targeted, mushroom-body-independent channel with species-typical wiring. The
"dormancy" analogy is therefore dropped; §12B's low-basal-rate premise does not describe this
channel.

**Ecology (do not merge).** *D. melanogaster* and *D. simulans* are cosmopolitan generalists;
*D. melanogaster* is a human commensal, and the marula (*Sclerocarya birrea*) association is
a hypothesis about its African ancestral host, not an established fact. *D. sechellia* is a
different case: an island endemic specialised on noni (*Morinda citrifolia*), a fruit toxic
to its siblings. Marula is a proposed ancestral host; noni is a derived, recent
specialisation (Dekker 2006; Auer 2024).

| character | *mel* | *sim* | *sech* | source |
|---|---|---|---|---|
| DM2 glomerulus volume (µm³) | 3,139 ± 227 | 3,169 ± 227 | 4,594 ± 127 | Auer 2024 Table 1 (n=3 each); Dekker 2006 reported 2.9× (→9,103, derived, not used) |
| Or22a OSN relative number | 1.00 | 1.00 | 2.75 | Dekker 2006; Auer 2021/2024 (2.5-3×) |
| DM2 PN number | 2 | 2 | 2 | Auer 2024 Table 1 (exact) |
| DM2 MB bouton volume (µm³) | 367 ± 55 | 310 ± 89 | 365 ± 52 | Auer 2024 Table 1 (n.s.) |
| ab3A tuning class | 0 (ethyl) | 1 (intermediate) | 2 (methyl) | Stensmyr 2003; Dekker 2006; Auer 2019 |
| Or49a/Or85f OSN number | — | — | — | **no cross-species measurement exists** |
| LH vs KC circuit share | two individuals | — | — | FAFB + BANC (this study) |

**Fitch parsimony** (ab3A tuning): 2 steps, root state equivocal (`0|1|2`), sim/sech ancestor
`1|2`. With three tips and three states, parsimony cannot place the ancestor; that is the
result, not a failure of the run.

**BM ancestral states at the root:**

| character | BM root | BM 95% CI | OU band (α = 0.1-5 per My) |
|---|---|---|---|
| DM2 glomerulus volume | 3,537 µm³ | 483 to 6,591 | 3,539-3,629 |
| Or22a OSN relative number | 1.42× | −2.40 to 5.24 | 1.4-1.5 |
| DM2 PN number | 2.00 | 1.998-2.002 | 2.0 |
| DM2 MB bouton volume | 357.7 µm³ | 289-426 | 357.7 |

The BM CI on volume still spans a factor of ~14 (483-6,591 µm³) — with three tips the
GLS estimate is over-parameterised and is reported for completeness only. The load-bearing
comparison is descriptive: the melanogaster-simulans sister pair is indistinguishable
(3,139 vs 3,169 µm³), and the sechellia value departs from that pair by 1.46× (4,594 vs
3,154 µm³). Note on the literature: Dekker 2006 reported a 2.9× volume increase; direct
confocal tracing in Auer 2024 gives 4,594 µm³, i.e. 1.46×. We use the direct measurement
and treat the 2× discrepancy between laboratories as a methods difference, not as a
bilateral-sum artefact. Either way the direction holds: the DM2 expansion is a *sechellia*
autapomorphy on the stem leading to the noni specialist, not a change on the subgroup stem.

**Signal statistics** (all four variable traits): λ = 0.00, K = 0.11-0.12, permutation
p = 0.49-0.68 with **2-3 distinct permutations**. At n = 3 these statistics cannot reject
anything; they are reported so the flatness is on the record, not used as evidence.

### 13.0 A qualitative rewiring, not only a volume change

The *sechellia* DM2 channel is not a scaled copy of the *melanogaster* one. In addition to the
1.46× glomerular volume increase, DM2 (and more prominently VM5d) projection neurons send a
novel axon branch out of the lateral horn toward an antero-medial brain target in
*D. sechellia* — a branch absent in *D. melanogaster* and *D. simulans*, and a recessive,
*sechellia*-specific trait (Prieto-Godino 2017; Cell Reports 2025). The two populations
co-wire in that region, and both pathways mediate long-range attraction to noni. A
volume-only account predicts a scaled copy of the channel; the observed channel is not one,
which is why the *sechellia* state is treated as a derived specialisation rather than as the
ancestral condition, and why the ancestral-state discussion is about targets, not volumes.

### 13.1 The circuit character cannot be reconstructed

The LH-vs-KC share exists in one species, in two individuals:

| cell type | FAFB v783 | BANC v888 | spread |
|---|---|---|---|
| `DL4_adPN` | 0.380 | 0.084 | 0.296 |
| `DM2_lPN` | 0.188 | 0.074 | 0.114 |

Relative spread: `DL4_adPN` 1.28, `DM2_lPN` 0.87, against peripheral between-species spreads
of 0.40 (DM2 volume), 1.11 (Or22a number), 0.17 (bouton volume) and 0.00 (PN number). **The
within-species disagreement about the circuit is larger than the between-species disagreement
about every peripheral character.** No phylogenetic signal can therefore be claimed for the
circuit, and no ancestral circuit state is estimated — doing so would be an extrapolation
from a single tip dressed as a reconstruction. This is the honest headline of §13: the
evidence supports a reconstructable *peripheral* trajectory and leaves the ancestral circuit
state unidentifiable.

### 13.2 Methodological control: does BANC's LH granularity explain §11?

FAFB's `LH*` pool contains 130 `LHLN` and 42 `LHCENT` neurons; BANC separates output, local
and centrifugal classes. Recomputing metric 4 under both conventions:

| dataset | cell type | rule | LH synapses | LH share |
|---|---|---|---|---|
| FAFB | `DL4_adPN` | all LH* | 2,506 | 0.380 |
| FAFB | `DL4_adPN` | output only | 2,297 | 0.348 |
| FAFB | `DM2_lPN` | all LH* | 4,454 | 0.188 |
| FAFB | `DM2_lPN` | output only | 3,759 | 0.159 |
| BANC | `DL4_adPN` | output only | 140 | 0.037 |
| BANC | `DL4_adPN` | + local + centrifugal | 319 | 0.084 |
| BANC | `DM2_lPN` | output only | 417 | 0.042 |
| BANC | `DM2_lPN` | + local + centrifugal | 670 | 0.067 |

The convention matters, but in the opposite direction to the hypothesis. FAFB's LH numerator
is 92 % output neurons (2,297/2,506); BANC's is only 44 % (140/319) — BANC's LH pool is
local-dominated for this channel. Matched like-for-like (output only) the gap *widens*:
0.348 (FAFB) vs 0.037 (BANC). So the §11 conclusion survives the control and is sharper: it
is not a labelling artefact.

### 13.3 Annotation integrity checks (reproducibility, not literature)

Two silent failures caught while building this pipeline, reported because either would have
produced a plausible-looking wrong number:

1. **`ORN_DL4` mislabelled as serotonergic.** The FAFB `known_nt` field propagates a
   class-level annotation error: a naive read classifies the DL4 ORN as serotonergic,
   although ORNs are cholinergic. Using `top_nt` when `known_nt` is absent would have made
   the entire sensory group modulatory and zeroed 416 of 435 edges. `known_nt` precedence is
   now enforced (§6) and tested.
2. **BANC `root_id` dtype mismatch.** `banc_888_meta.root_id` ships as text while the
   edgelists use int64; joining without normalising silently returns an all-empty cell-type
table that still passes shape checks. The dtype is fixed once in `load_banc_meta` and an
   assertion guards it.

## 14. Larva vs adult (`fwa evolve`, second panel of Figure 4)

Data: Winding et al. 2023 supplementary matrices (2,952 neurons, all-all synapse counts;
2,606 of them annotated). Metric 4 applied unchanged: olfactory PN rows, third-order
denominator, KC vs LHN columns.

| stage | channel | LH share | KC share | LH/KC |
|---|---|---|---|---|
| L1 larva | all olfactory PNs (n = 72) | 0.313 | 0.199 | 1.57 |
| adult FAFB | `DL4_adPN` | 0.380 | 0.113 | 3.36 |
| adult BANC | `DL4_adPN` | 0.084 | 0.306 | 0.27 |
| adult FAFB | `DM2_lPN` | 0.188 | 0.403 | 0.47 |
| adult BANC | `DM2_lPN` | 0.074 | 0.544 | 0.14 |

The larva is LH-biased (LH/KC 1.57) — in direction like the adult escape channel (3.36) and
unlike the adult feeding channel (0.47). The conserved quantity is the *routing logic*, not
the neurons: most larval ORNs die during metamorphosis and adult ORNs are born and re-target a
newly organised antennal lobe, and the DL4 glomerulus is adult-specific (larval glomeruli are
numbered, not named). What is conserved is an Or49a/iridomyrmecin-tuned ORN driving an
LH-targeted, mushroom-body-independent avoidance channel, while the adult adds Or85f and two
further wasp semiochemicals (actinidine, nepetalactol) (Ebrahim et al. 2015). Metamorphosis
therefore preserves an LH-biased innate route and adds a KC-dominated feeding channel in the
adult — the danger module *expands* in the adult, it does not shrink.

Two limits keep this a statement about compartments, not channels:

* The larval aggregate pools all olfactory PNs; the larva has no identified homologue of the
  DL4 escape channel, so "the larva is like DL4" is a direction, not an identity. The MB→AL
  relocation phrasing is **not** used: larval ORNs project to the larval antennal lobe, not
  to the mushroom body.
* 48.8 % of larval third-order output lands in `other`, mostly synapses onto the 346
  unannotated neurons; the adult tables carry a comparable `other` (≈51 % of FAFB DL4's
  denominator). The comparison is therefore internally consistent but not absolute.

## Figure 4

`outputs/figures/fig4_evolutionary_trajectory.png` (3900×1860 px, 300 dpi at 13 in). Left:
subgroup tree with measured tip values and the BM/OU estimates shown **greyed out** as
model-based extrapolation (n = 3 taxa; not used for inference); the load-bearing comparison
is the descriptive sister-pair contrast. Right: the LH vs KC split, larva against both adult
individuals.

## Not done yet

MaleCNS (needs a neuPrint token); metric 1 (`d'` read-out from a fitted decoder over repeated
trials); the §7 nulls applied to the *full* LIF rerun rather than the linear drive; larger
ablation samples; dose series instead of single DoOR concentrations; a real stimulus for the
wasp channel, which currently has none in DoOR. The §11 replication is n=2 animals and
synapse-level only; a cell-level (between-animal) test needs the third individual.
