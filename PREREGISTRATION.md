# Pre-registration — FlyWire Atavism (v1)

Frozen before any simulation is run. Any change requires a dated amendment section at the
bottom; the amendment log is part of the record.

## 1. Question

Does the antennal-lobe → lateral-horn channel that carries parasitoid-wasp semiochemicals
(`Or49a`/`Or85f`, ab10B sensillum, glomerulus **DL4**) still produce a discriminable
downstream signal in the adult *D. melanogaster* connectome, and is that signal
distinguishable from what a degree-matched null wiring diagram would produce?

Secondary: is the DL4 channel's projection-neuron output separable from the general
olfactory background (the "latent ancestral channel" claim)?

## 1b. What is explicitly NOT claimed

- No memory, learning or plasticity claim. A static connectome contains no plasticity.
- No behavioural claim. All outputs are model predictions, not measured behaviour.
- No evolutionary-constraint (pleiotropy) claim in v1. In-silico ablation measures model
  sensitivity, not selection pressure.
- No cross-species wiring claim. Only one species has a whole-brain connectome.

## 2. Circuit under test (v1)

| Element | Definition in data |
|---|---|
| Sensory | `cell_type == "ORN_DL4"` (ab10B; Or49a + Or85f co-expressing ORN) |
| Projection | `cell_type == "DL4_adPN"` |
| Downstream | all neurons receiving ≥ 5 synapses from the DL4 projection neurons, split into LH types vs other |

Verified counts in the release (FAFB v783 annotations, Schlegel et al. 2024):
52 `ORN_DL4` (27 left, 24 right, 1 unassigned side) and 2 `DL4_adPN` (1 per side).
There is no `DL4_lPN`; the channel is unilateral-only. This is a pre-registered
expectation: if a later annotation release adds lPNs, that is an amendment.

## 3. Data

- Connectivity + synapse counts + neurotransmitter probabilities: Zenodo
  `10.5281/zenodo.10676866` (`proofread_connections_783.feather`), FAFB v783.
- Cell types: `flyconnectome/flywire_annotations`, `Supplemental_file1_neuron_annotations.tsv`.
- Replication datasets (Sprint 3, not v1): BANC v888, MaleCNS v1.0.

## 4. Neurotransmitter / sign policy (pre-registered)

1. Use `known_nt` when present.
2. Else use `top_nt` with its confidence.
3. Sign map: acetylcholine → +1, GABA → −1, glutamate → −1, everything else
   (dopamine, serotonin, octopamine, histamine) → modulatory, excluded from the fast
   pathway in v1.
4. **Known artefact, must be reported:** the release's `top_nt` predicts *serotonin* for 51 of
   52 `ORN_DL4` neurons, contradicting the established cholinergic identity of ORNs. Fields
   where `known_nt` is empty are therefore flagged `nt_unresolved` and never silently
   treated as serotonergic. Significance analysis is repeated with ORNs forced to
   acetylcholine as a sensitivity check.

## 5. Weight model (pre-registered)

`w_ij = log1p(sum of syn_count over all rows with (pre=i, post=j))`, multiplied by the
presynaptic sign. No normalisation in the primary analysis; row-normalised (sum of
|w| = 1) reported as a sensitivity check. Synapse counts are not quantal weights.

## 6. Metrics (frozen)

Primary metric — **channel discriminability** `d'`-style separation at the DL4 PN output:

1. Fit a linear read-out from the 2 `DL4_adPN` neurons' input vector to a stimulus label
   (target odour vs matched control odour set drawn from DoOR).
2. Report balanced accuracy and the effect size (Cohen's d) of PN drive for target vs
   control, with 95% CI from 1000 bootstrap resamples over synapses.

Secondary metrics:

3. Rank of the DL4 PN among all PNs by input from its cognate ORN group (the
   "underrepresented channel" positive control). Pre-registered expectation: DL4 is in the
   bottom 25 % of PN→KC input (Lin et al. 2024) but top quartile of ORN→PN input strength.
4. Downstream convergence: number of distinct LH cell types receiving ≥ 5 synapses, and the
   share of the DL4 PN's output that lands on avoidance-associated LH types.

## 7. Null models (all four required, primary analysis reports all four)

1. Degree-preserving rewiring of the ORN→PN bipartite graph (1000 swaps per edge, 100 reps).
2. Synapse-count permutation across edges (weights shuffled, topology fixed).
3. Within-cell-type rewiring (preserve per-type in/out degree, randomise partners).
4. Stimulus-label shuffle (labels permuted across the target/control odour sets).

Decision rule: the observed metric must exceed the 99th percentile of **all four** nulls.
Failing any single null downgrades the claim to "descriptive".

## 8. Go/no-go

- If DL4 fails the positive control in metric 3, the circuit definition or the data join is
  wrong; stop and debug before any odour analysis.
- If the primary metric does not clear all four nulls, v1 is published as a descriptive
  wiring report, not as a "latent ancestral channel" result.

Outcome so far, recorded in amendment A1: metric 3 failed while the join verified clean, so
"strong AL drive" is dropped as a premise and the analysable claim narrows to the
downstream asymmetry.

## 9. Analysis code

Everything producing a number in the paper lives in `src/flywire_atavism/`, runs from a
single CLI entry point, and is covered by unit tests. Random seeds are fixed in
`config.py`. Data are never modified in place.

## Amendment log

### A1 — 2026-12-04 — after the first circuit extraction, before any simulation

1. **§6 metric 3 (positive control) FAILED.** DL4 ranks 23/47 among PN types by cognate
   ORN input per PN (52nd percentile) and 34/47 by input per ORN–PN pair (28th
   percentile). The pre-registered expectation was "top quartile". The expectation is
   retired, not re-tuned: no alternative normalisation was searched for in order to
   recover it.
2. **Companion metric added (declared after seeing A1.1):** `syn_per_orn_pn` =
   total cognate synapses / (n_ORN x n_PN). Rationale: a glomerulus with more sensory
   neurons accumulates more synapses regardless of per-connection strength. It is
   reported alongside, not instead of, the per-PN metric, and it *lowers* DL4 further, so
   it cannot be read as a rescue.
3. **§8 go/no-go outcome.** The stop condition in §8 was written for a data/join error.
   Independent checks of the join all pass: 52 `ORN_DL4` (27 left / 24 right / 1
   unassigned), 2 `DL4_adPN` (1 per side), 416 ORN→PN edges totalling 1176 synapses,
   every neuron resolved to acetylcholine, and downstream partners are lateral-horn
   avoidance types (LHAV1a1, LHAV6b4, LHAV2b10, LHPV8a1). The join is therefore treated
   as correct and the prediction as wrong. Consequence: the "strong antennal-lobe drive"
   framing is dropped. If anything is distinctive about DL4, it must be the downstream
   asymmetry (LH targeting vs mushroom-body underrepresentation), which is metric 4 and
   is still untested.
4. Field-level defect recorded: the release ships `known_nt` as a multi-value string
   (e.g. `"acetylcholine, snpf"`). An early build dropped 416 of 435 circuit edges to zero
   weight because of it. The parser now canonicalises multi-value strings; a regression
   test covers it. Any future analysis of this table must split that field.

### A2 — 2026-12-05 — operational definition of metric 4 (written with the implementation,
### before the DL4–DM2 comparison was run)

§6.4 asks for "the share of the DL4 PN's output that lands on avoidance-associated LH
types". The release has no valence label per LH cell type. Rather than import an unregistered
valence map, metric 4 is operationalised anatomically and the valence wording is dropped:

1. **Partition.** Each postsynaptic partner is labelled `LH` (cell_type starts `LH`), `KC`
   (`cell_class == "Kenyon_Cell"` or cell_type starts `KC`), `MB_other` (`MBON`/`DAN`/
   `MBIN`), `PN`, `ORN`, or `other`. Cell-type name takes precedence over `cell_class`,
   because that column is empty for most lateral-horn types (302 distinct `LH*` types,
   only 172 with an LH cell class). Rules live in `config.py` and are unit-tested.
2. **Denominator.** Shares are computed over third-order output only: `LH + KC + MB_other
   + other`. PN→PN and PN→ORN synapses are counted in the raw totals but excluded from the
   denominator. Primary statistics: `lh_share`, `kc_share`, `delta_lh_kc = lh_share −
   kc_share`, `lh_kc_ratio`.
3. **Population.** All 51 PN cell types with outgoing synapses. Rank 1 = highest share.
   Metric 3 keeps its own 47-type population (types with a cognate ORN group); the two
   denominators are reported separately and never mixed.
4. **Uncertainty.** Synapse-level multinomial bootstrap, 1000 resamples, seed
   `RANDOM_SEED`; percentile 95% interval.
5. **Convergence.** Number of distinct LH (and KC) cell types receiving ≥ 5 synapses from
   the PN type.
6. **Disclosure.** The DL4 partner list was already inspected in A1 and was visibly all-LH,
   so metric 4 is not a blind test of DL4. The DM2 side was unexamined when this amendment
   was written. No numeric threshold is invented: metric 4's inferential status is still
   decided by §7 (99th percentile of all four nulls). Until those run, every metric-4
   statement is descriptive.

Measurement note added after running A2, not part of its definition: the pre-registered
metric 3 ranking population is 47 PN types, while metric 4's is 51. `DM2_lPN` has 4
neurons and no `DM2_adPN`; `DL4_adPN` has 2 neurons and no `DL4_lPN`. That adPN/lPN
composition difference is itself part of the structural contrast and is reported as such.

### A3 — 2026-12-05 — stimulus layer and LIF model (written during implementation)

**DoOR coverage, discovered while building the stimulus layer.** DoOR 2.0 (R package
`DoOR.data` 2.0.1.9001; `door_response_matrix.csv.gz`, 690 odorants x 78 responding units)
contains Or49a, Or85f and Or22a, but **not** iridomyrmecin, actinidine or nepetalactol.
Ethyl isovalerate (marula) is present but unmeasured for Or22a. Measured coverage is
Or49a 29/690, Or85f 113/690, Or22a 224/690. Consequence, declared rather than hidden: the
wasp channel cannot be stimulated with its literature ligands, and its control pool is thin.

1. **Frozen stimulus sets.** `config.DOOR_STIMULI` / `DOOR_GENERALISTS`.
   Wasp targets: 1-hexanol, 2-heptanone, pentyl acetate (the best-measured joint Or49a/Or85f
   ligands). Food targets: methyl hexanoate (Or22a 0.682), ethyl hexanoate (0.866).
   Generalists: 2,3-butanedione, ethyl acetate, benzaldehyde, propanoic acid.
2. **Frozen matched-control rule.** For a target, zero its receptor columns, rank all other
   odorants by cosine similarity to that masked vector, and keep those that (a) have the
   target receptor(s) **measured**, (b) show target activation < 0.05, (c) have >= 20
   measured receptors, (d) are not solvents/placeholders. Keep the top 3 per target; the
   control pool is the union over a group's targets. The rule reproduces the frozen list
   exactly (`fwa stimuli`), which is why the lists are constants and not recomputed at run
   time. Result: **one** control for the wasp channel (geranyl acetate), four for food.
   A single control is not a matched set; every wasp dynamic result is therefore exploratory.
3. **LIF model.** Shiu et al. 2024, Nature, Methods: V_rest = V_reset = -52 mV,
   V_th = -45 mV, tau_m = 20 ms, tau_syn = 5 ms, refractory 2.2 ms, delay 1.8 ms,
   W_syn = 0.275 mV per synapse, dt = 0.1 ms, Brian2, minimum 5 synapses per connection.
4. **Model reductions (stated, not silent).** ORNs are Poisson spike sources at
   DoOR activation x `DOOR_MAX_RATE_HZ` (50 Hz at activation 1.0); the connectome supplies
   ORN->PN and ORN->LN weights. Only LNs, PNs and read-out LH/KC neurons are LIF units.
   The network is AL-only: 2277 ORN, 453 LN, 220 PN, 281 LH (47 types), 200 KC,
   45,221 connections, 838,022 synapses.
5. **Sub-network gain, calibrated once.** At gain 1.0 the AL-only network saturates
   (a single DL4->LHAV1a1 contact is 494 synapses = 136 mV). Gain is set so that the median
   PN rate **across the four generalists only** falls in 20-50 Hz; targets and controls were
   not inspected. Gain 0.5 gives generalist PN means of 33.8-40.1 Hz; frozen.
6. **Null -> metric mapping.** All four §7 nulls are run, but not every null can move every
   statistic, so the mapping is fixed here: metric 4 (static wiring) is tested against
   null 2 (synapse-count permutation) and null 3 (partner shuffle, pooling recipients across
   the population). The LIF read-out is tested against null 1 (degree-preserving ORN->PN
   rewiring, applied to the linear PN drive rather than a full LIF rerun) and null 4
   (stimulus-label shuffle). Swaps use 2x the edge count, not the 1000-per-edge of §7;
   the 1000-per-edge requirement is infeasible at this graph size and is recorded as a
   deviation.
7. **Ablation.** The module is (a) the channel PNs `DL4_adPN` + `DM2_lPN` and (b) the LNs
   innervated by both channels' ORNs **and** projecting to both PNs (strict sharing).
   Effect = relative L1 change of the PN rate vector for methyl hexanoate. Control = random
   modules of the same population and size, 10 draws. Silencing sets the neuron's threshold
   out of reach and removes its outgoing edges.
8. **Disclosure of order.** This amendment was written after the DoOR table had been
   inspected, after the gain had been calibrated on the generalist read-outs, and after a
   first LIF read-out table had been printed. Items fixed before output: the stimulus sets,
   the control rule, Shiu's parameters, the model reductions, and the 50 Hz peak rate.
   Items fixed after output: gain 0.5 and the 20-50 Hz calibration band. Consequently every
   target-vs-control dynamic statement below is **exploratory**, not confirmatory; only the
   static metric-4 result is confirmatory under §7.

### A4 — 2026-12-05 — figure 1, cross-individual replication, §12 protection tests

Written during Sprint 4 implementation, before the protection tests were run but **after**
the BANC numbers had been printed; the order is disclosed explicitly at the end of this
amendment.

1. **Figure 1 (`fwa render-3d`).** Skeletons are the v783 precomputed skeletons fetched one
   root ID at a time through `fafbseg.flywire.get_skeletons` and cached as SWC. The 5.4 GB
   Zenodo skeleton archive is deliberately not downloaded. The frame is the union of the FAFB
   neuropil meshes (7% opacity); if that service is unreachable the frame is omitted rather
   than replaced by a fabricated hull. Colours are fixed: escape `#D62728`, feeding `#1F77B4`.
   ORNs are capped at 8 per sensory type for file size; `DL4_adPN`, `DM2_lPN` and all
   `LHAV1a1`/`LHAV2b10`/`LHAV6b4` neurons are always drawn in full.
2. **Cross-individual replication of metric 4.** The metric definition is unchanged (A2). Cell
   types are matched through the BANC deposit's own `fafb_cell_type` column
   (`fafb_match`), never by name suffix. BANC v2 (>= 5 synapses) is primary because it is the
   table the BANC paper uses; v3 (>= 10) is the sensitivity check. The bootstrap resamples
   individual synapses, so it quantifies synapse sampling only — **not** between-animal
   variation. `n_pn` is reported in every row because it is 3-4 cells.
3. **What "replicates" means here.** Stated as: same sign of the DL4-DM2 difference, with the
   focus channel's rank in the upper half of that individual's PN population. Both conditions
   are reported separately, so a reader can apply a stricter rule.
4. **§12A downstream convergence.** Module = every neuron of `LHAV1a1`, `LHAV2b10`,
   `LHAV6b4` present in the LIF sub-network. Read-out = relative L1 change of the **LH
   population rate vector excluding the silenced cells** (including them would make any
   working ablation look effective). Stimuli = the frozen wasp target set (A3), pooled. Null =
   20 random LH modules of the same size, drawn without replacement from the LH population.
   Decision rule: §7 (exceed the 99th percentile; reported as p).
5. **§12B low-cost dormancy.** Two quantities, both ranked across all 51 PN cell types: total
   outgoing synapses (volume cost) and mean firing rate under the four generalist odours (basal
   cost). A channel counts as dormant only if it is low on **both**.
6. **Disclosure of order.** Items 2-3 were written after the BANC table had been printed; the
   replication rule (sign + upper-half rank) therefore cannot be called confirmatory and is
   labelled exploratory. Items 4-5 and the figure were specified before their runs. No
   parameter was re-tuned after any of the §11/§12 numbers were seen.

### A5 — 2026-12-05 — phylogenetic mapping, larva comparison, BANC class control

1. **Tree and times.** ((*D. simulans*, *D. sechellia*), *D. melanogaster*), rooted on the
   melanogaster branch; split 2.75 My (midpoint of 2.5-3 My), sim/sech split 0.325 My
   (midpoint of 0.25-0.4 My). Branch lengths are time, and the BM process starts at the root,
   so tip-to-tip path lengths are twice the divergence time.
2. **Character provenance.** Peripheral characters are transcribed from published
   measurements (Auer et al. 2024 Table 1; Dekker et al. 2006) and stored with a source
   string. The *sechellia* DM2 volume is **measured** at 4,594 +/- 127 um3 (Auer 2024
   Table 1); Dekker 2006's 2.9x implies 9,103, which was used in an earlier draft and is
   now flagged as derived (not measured) and not used. The 2x discrepancy between
   laboratories is reported, not resolved. `Or49a/Or85f` cross-species numbers do not
   exist and are left as explicit missing values, never imputed.
3. **Ancestral reconstruction.** Fitch parsimony for the ordinal tuning state; BM GLS with
   measurement error for the continuous characters, with sigma2 profiled by ML. OU strength
   is never fitted (three tips cannot identify it); instead an alpha grid of 0.1-5 per My is
   reported as a band. The BM interval is reported even when it spans impossible values,
   because at n=3 an uninformative interval is the finding.
4. **Signal statistics.** Pagel's lambda and Blomberg's K are computed, with K normalised by
   simulating BM on the same tree. Both are labelled non-interpretable at three tips; the
   permutation p-value is reported with the number of distinct permutations so its
   degeneracy is visible.
5. **The circuit character is not reconstructed.** Precondition for reconstruction: the
   character must exist in all three species. It exists in one species in two individuals, so
   it is reported as an interval plus the individual spread. No ancestral circuit state is
   produced.
6. **Larval metric.** Same metric 4 definition (A2): source rows = PNs annotated as carrying
   olfactory input, denominator = KC + LHN + other, PN->PN excluded, KC and LHN taken from the
   larval cell-type column (KC, LHN). Annotations are expanded from left/right pairs; neurons
   absent from the annotation table fall into `other` and that share is reported (0.488).
7. **BANC class control.** Same metric under two explicit conventions (all `LH*` types vs
   output-only), applied to both datasets, so the comparison is like-for-like in either
   direction rather than only in the one that flatters FAFB.
8. **Disclosure of order.** Items 1-3 and 6-7 were specified before their runs. The
   *conclusion* that the circuit character carries no reconstructable phylogenetic signal
   was formed after the Sprint 4 BANC result, i.e. after seeing the individual spread; it is
   therefore exploratory, and the numbers behind it (two individuals, 3-4 cells each) are
   printed in full so a reader can disagree with the framing while reusing the measurements.
   No parameter was tuned after any §13/§14 number was seen.

### A6 — 2026-12-05 — reviewer corrections applied post hoc

1. **Model demotion.** OU/BM fits on three tips are over-parameterised; they are now
   reported for completeness only, never used as inference. The load-bearing comparison is
   the descriptive sister-pair contrast (mel/sim indistinguishable, sech departing by
   1.46x). `descriptive_outgroup()` is added for this.
2. **Data-quality decomposition of the BANC gap.** Three new columns in `banc_metric4`:
   `kc_share` (already present), `unproofread_target_share`, `lh_share_of_annotated`.
   Direction survives; magnitude is a lower bound. 23 % of BANC postsynaptic sites are
   connected to a proofread neuron (Bates et al. 2026).
3. **Gain sensitivity of the dormancy rejection.** `gain_sensitivity()` reruns the
   generalist read-out at gains 0.25/0.5/1.0 and reports DL4/DM2 basal percentiles; the
   rejection is reported as robust only if it survives every gain. This is an amendment,
   not a pre-registered test, and is labelled as such.
4. **Terminology.** "Atavism" is the project's working name only; the DL4 channel is framed
   as a hardwired danger module under selection, not a vestigial remnant. Marula (proposed
   ancestral host of *D. melanogaster*) and noni (derived specialisation of *D. sechellia*)
   are no longer merged under one "ancestral diet" bracket.
5. **Metamorphosis framing.** The larva-adult comparison tests conservation of routing
   logic, not identity of neurons; the DL4 glomerulus is adult-specific and most larval ORNs
   die during metamorphosis. The MB-to-AL relocation phrasing is dropped. The adult adds
   Or85f and two further wasp semiochemicals (Ebrahim et al. 2015).
6. **Annotation integrity.** Two silent join/label failures are reported as reproducibility
   contributions, not literature claims.