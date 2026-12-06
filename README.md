# flywire-atavism

**RELIC** — *Reflexive Evolutionary Locking of Isolated Circuits*: reading latent ancestral
olfactory channels out of the FlyWire *Drosophila* connectome.

> Pre-registered, reproducible pipeline. Not a claim that a static wiring diagram remembers
> anything.

[![Python 3.12](https://img.shields.io/badge/python-3.12-blue.svg)](https://www.python.org/)
[![Tests](https://img.shields.io/badge/tests-86%20passing-brightgreen.svg)](#tests)

---

## Overview

A single ORN class (`Or49a`/`Or85f`, ab10B) drives an avoidance circuit:

```
ORN_DL4  →  DL4_adPN (2 PN/side)  →  lateral-horn avoidance types
```

The food channel `Or22a → DM2` runs through the same pipeline as the structural contrast.
The project tests whether DL4's wiring looks like a locked ancestral channel, using
pre-registered metrics, null models, and cross-individual replication (FAFB v783, BANC v888,
MaleCNS v1.0).

Key result: **metric 4 (LH vs KC output share)** passes both wiring nulls (p = 0.005) for
DL4 vs DM2, and replicates across three individuals. The wasp-dynamic claim (metric 3) fails.

## Quick start

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[dev,viz]"
.venv/bin/python -m pytest
```

## Commands

```bash
fwa data-status                  # inputs present?
fwa inspect                      # connection-table schema
fwa annotate ORN_DL4 DL4_adPN    # cell-type group breakdown
fwa circuit dl4_wasp --top 10    # signed circuit matrix + downstream partners
fwa circuit dm2_food --top 10    # Or22a -> DM2 food channel
fwa position --glomerulus DL4    # positive control: cognate ORN->PN ranking
fwa asymmetry --top 10           # metric 4: LH vs KC share, 95% CI
fwa door-status                  # DoOR coverage
fwa stimuli                      # frozen stimulus sets + matched controls
fwa simulate --out data/processed/lif_readout.csv   # Brian2 LIF, AL sub-network
fwa nulls --reps 200             # §7 nulls
fwa ablate --reps 10             # in-silico ablation
fwa render-3d                    # figure 1 (HTML + 300 dpi PNG)
fwa replicate --resamples 500    # metric 4 in BANC v888
fwa protection --reps 20         # §12 convergence / dormancy
fwa evolve                       # §13/§14 phylogeny + figure 4
```

## Project layout

```
src/flywire_atavism/   pipeline (config, annotations, connectivity, circuits, ...)
tests/                 86 tests on synthetic fixtures
PREREGISTRATION.md     frozen metrics, null models, amendment log (A1-A7)
RESULTS.md             what the data has said so far
MANUSCRIPT_FINAL.pdf   compiled manuscript
figures/               300 dpi figures used in the paper
```

## Documentation

- **[`PREREGISTRATION.md`](PREREGISTRATION.md)** — frozen metrics, null models, amendment log.
- **[`RESULTS.md`](RESULTS.md)** — empirical findings so far.
- **[`MANUSCRIPT_FINAL.pdf`](MANUSCRIPT_FINAL.pdf)** — compiled manuscript (RELIC paper).

## Figures

![Figure 1 — 3D circuits](figures/fig1_circuit_mirror_3d.png)

![Figure 4 — evolutionary trajectory](figures/fig4_evolutionary_trajectory.png)

## Tests

```bash
.venv/bin/python -m pytest   # 86 tests
```

