"""Command-line entry point: `fwa <command>`."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from .annotations import assign_neurotransmitter, describe_group, load_annotations, resolve_group
from .circuits import (
    add_population_ranks,
    bootstrap_compartment_shares,
    circuit_summary,
    cognate_input_ranking,
    compartment_partners,
    downstream_partners,
    extract_circuit,
    pn_output_edges,
    pn_output_table,
)
from .alnetwork import (
    build_al_network,
    channel_readout,
    run_lif,
    select_readout_types,
    stimulus_rates,
)
from .config import (
    ANNOTATIONS_PATH,
    LIF_WEIGHT_SCALE,
    CIRCUITS,
    CONNECTIONS_PATH,
    DL4_ORN,
    DL4_PN,
    DOOR_DIR,
    DOOR_GENERALISTS,
    DOOR_MATRIX_PATH,
    DOOR_MAPPINGS_PATH,
    DOOR_MAX_RATE_HZ,
    DOOR_ODOR_PATH,
    DOOR_STIMULI,
    LIF_DURATION_MS,
    RANDOM_SEED,
    ROOT_IDS_PATH,
    SHARE_DENOMINATOR,
)
from .door import (
    build_stimulus,
    load_door_matrix,
    load_odor_names,
    load_receptor_glomerulus,
    matched_controls,
    receptor_rates,
    stimulus_sets,
)
from .connectivity import (
    aggregate_connections,
    load_connections,
    matrix_report,
)


def _cmd_data_status(_args: argparse.Namespace) -> int:
    checks = {
        "connections": CONNECTIONS_PATH,
        "annotations": ANNOTATIONS_PATH,
        "root_ids": ROOT_IDS_PATH,
    }
    ok = True
    for name, path in checks.items():
        state = "OK" if path.exists() else "MISSING"
        size = f"{path.stat().st_size / 1e6:.1f} MB" if path.exists() else "-"
        print(f"{name:12s} {state:8s} {size:>10s}  {path}")
        ok &= path.exists()
    if not ok:
        print(
            "\nFetch: data/raw/proofread_connections_783.feather from Zenodo 10.5281/zenodo.10676866\n"
            "       data/raw/annotations_repo (flyconnectome/flywire_annotations, supplemental_files)"
        )
    return 0 if ok else 1


def _cmd_inspect(_args: argparse.Namespace) -> int:
    raw = pd.read_feather(CONNECTIONS_PATH)
    print(f"rows: {len(raw):,}")
    print("columns:")
    for column, dtype in raw.dtypes.items():
        print(f"  {column:24s} {dtype}")
    print(raw.head(5).to_string())
    return 0


def _cmd_annotate(args: argparse.Namespace) -> int:
    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    print(describe_group(annotations, tuple(args.cell_type)).to_string(index=False))
    return 0


def _cmd_circuit(args: argparse.Namespace) -> int:
    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    spec = CIRCUITS[args.circuit]
    circuit = extract_circuit(spec, annotations, connections, normalise=args.normalise)

    print(f"circuit: {spec.name}  ({spec.notes})")
    print(circuit_summary(circuit).to_string(index=False))
    print(f"matrix: {matrix_report(circuit.matrix)}")

    partners = downstream_partners(circuit, connections, top_n=args.top)
    if partners.empty:
        print("\nno downstream partners above threshold")
    else:
        print(f"\ntop {len(partners)} downstream of {spec.targets}:")
        print(partners.to_string(index=False))
    return 0


def _cmd_position(args: argparse.Namespace) -> int:
    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    ranking = cognate_input_ranking(annotations, connections)

    target = args.glomerulus
    print(f"cognate ORN -> PN input, {len(ranking)} PN types, ranked by synapses per ORN x PN")
    columns = [
        "glomerulus",
        "pn_type",
        "n_orn",
        "n_pn",
        "total_syn",
        "syn_per_pn",
        "syn_per_orn_pn",
        "rank_per_orn_pn",
        "percentile_per_orn_pn",
    ]
    print(ranking.head(args.top)[columns].to_string(index=False))
    row = ranking[ranking["glomerulus"] == target]
    if row.empty:
        print(f"\n{target}: not in ranking")
        return 0
    r = row.iloc[0]
    print(
        f"\n{target}: {int(r['total_syn'])} synapses from {int(r['n_orn'])} {target} ORNs onto "
        f"{int(r['n_pn'])} PN; {r['syn_per_pn']:.1f} per PN, {r['syn_per_orn_pn']:.1f} per ORN-PN.\n"
        f"  rank per PN {int(r['rank_per_pn'])}/{len(ranking)} "
        f"({100 * r['percentile_per_pn']:.0f}. yuzdelik), "
        f"rank per ORN-PN {int(r['rank_per_orn_pn'])}/{len(ranking)} "
        f"({100 * r['percentile_per_orn_pn']:.0f}. yuzdelik); higher = stronger"
    )
    return 0


def _cmd_asymmetry(args: argparse.Namespace) -> int:
    """Metric 4: LH vs KC share of every PN's third-order output (PREREGISTRATION §6.4)."""
    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    table = add_population_ranks(pn_output_table(annotations, connections))
    edges = pn_output_edges(annotations, connections)

    print(
        f"PN population: {len(table)} cell types, {int(table['n_pn'].sum())} neurons, "
        f"{int(table['total_out'].sum()):,} outgoing synapses"
    )
    denom = table[list(SHARE_DENOMINATOR)].sum()
    shares = denom / denom.sum()
    print(
        "third-order output by compartment: "
        + ", ".join(f"{k} {int(v):,} ({100 * shares[k]:.1f}%)" for k, v in denom.items())
    )
    print(
        f"population medians: LH share {table['lh_share'].median():.3f}, "
        f"KC share {table['kc_share'].median():.3f}, "
        f"LH-KC {table['delta_lh_kc'].median():+.3f}"
    )

    focus: dict[str, dict[str, object]] = {}
    for name in args.circuits:
        spec = CIRCUITS[name]
        present = [t for t in spec.targets if t in table.index]
        missing = [t for t in spec.targets if t not in table.index]
        if not present:
            print(f"\n{name}: no target PN type with outgoing synapses")
            continue
        if missing:
            print(f"\n{name}: target types absent from the release: {missing}")

        sub = edges[edges["pre_type"].isin(present)]
        counts = sub.groupby("compartment")["syn"].sum().reindex(list(SHARE_DENOMINATOR), fill_value=0)
        total = int(sub["syn"].sum())
        boot = bootstrap_compartment_shares(sub, resamples=args.resamples, seed=RANDOM_SEED)
        primary = table.loc[present[0]]
        n_lh_types = table.loc[present, "n_lh_types"].sum()
        n_kc_types = table.loc[present, "n_kc_types"].sum()

        focus[f"{name} ({'+'.join(present)})"] = {
            "PN neurons": int(table.loc[present, "n_pn"].sum()),
            "total output syn": total,
            "LH syn": int(counts["LH"]),
            "KC syn": int(counts["KC"]),
            "LH share": boot["lh_share"]["estimate"],
            "LH 95% CI": f"{boot['lh_share']['lo']:.3f}-{boot['lh_share']['hi']:.3f}",
            "KC share": boot["kc_share"]["estimate"],
            "KC 95% CI": f"{boot['kc_share']['lo']:.3f}-{boot['kc_share']['hi']:.3f}",
            "LH-KC": boot["delta_lh_kc"]["estimate"],
            "LH-KC 95% CI": (
                f"{boot['delta_lh_kc']['lo']:+.3f}-{boot['delta_lh_kc']['hi']:+.3f}"
            ),
            "LH/KC ratio": float(counts["LH"] / counts["KC"]) if counts["KC"] else float("inf"),
            "rank LH share": f"{int(primary['rank_lh_share'])}/{len(table)}",
            "percentile": f"{100 * float(primary['percentile_lh_share']):.0f}",
            "rank LH-KC": f"{int(primary['rank_delta_lh_kc'])}/{len(table)}",
            f"LH types >={args.min_synapses}": int(n_lh_types),
            f"KC types >={args.min_synapses}": int(n_kc_types),
        }

    if focus:
        print(f"\nmetric 4 by circuit (LH/KC shares of third-order output, "
              f"{args.resamples} synapse-level bootstrap resamples):")
        print(pd.DataFrame(focus).to_string(float_format=lambda v: f"{v:.3f}"))

        for name in args.circuits:
            spec = CIRCUITS[name]
            present = [t for t in spec.targets if t in table.index]
            if not present:
                continue
            for compartment in ("LH", "KC"):
                partners = compartment_partners(
                    annotations,
                    connections,
                    present,
                    compartment=compartment,
                    min_synapses=args.min_synapses,
                    top_n=args.top,
                )
                print(f"\n{name}: top {compartment} partners of {'+'.join(present)}")
                print(
                    "(none)" if partners.empty else partners.to_string(index=False)
                )

    print("\npopulation extremes by LH-KC share:")
    columns = ["n_pn", "LH", "KC", "lh_share", "kc_share", "delta_lh_kc"]
    print("strongest LH bias")
    print(table.head(args.top)[columns].to_string(float_format=lambda v: f"{v:.3f}"))
    print("strongest KC bias")
    print(table.tail(args.top)[columns].to_string(float_format=lambda v: f"{v:.3f}"))
    return 0


def _cmd_door_status(_args: argparse.Namespace) -> int:
    checks = {
        "DoOR matrix": DOOR_MATRIX_PATH,
        "DoOR odorants": DOOR_ODOR_PATH,
        "DoOR receptor map": DOOR_MAPPINGS_PATH,
    }
    ok = True
    for name, path in checks.items():
        state = "OK" if path.exists() else "MISSING"
        print(f"{name:20s} {state:8s} {path}")
        ok &= path.exists()
    if not ok:
        print(
            "\nFetch DoOR 2.0 (R data package; the data/ directory is plain CSV):\n"
            "  curl -fsSL -o data/raw/door/door.data.tar.gz \\\n"
            "    https://ropensci.r-universe.dev/src/contrib/DoOR.data_2.0.1.9001.tar.gz\n"
            "  tar xzf data/raw/door/door.data.tar.gz -C data/raw/door"
        )
        return 1

    matrix = load_door_matrix()
    print(f"\n{matrix.shape[0]} odorants x {matrix.shape[1]} responding units")
    for receptor in ("Or49a", "Or85f", "Or22a"):
        print(f"  {receptor}: {int(matrix[receptor].notna().sum())} measured odorants")
    print("\nliterature ligands: iridomyrmecin / actinidine / nepetalactol are absent from DoOR;")
    print("ethyl isovalerate (marula) is present but unmeasured for Or22a.")
    return 0


def _cmd_stimuli(args: argparse.Namespace) -> int:
    matrix = load_door_matrix()
    names = load_odor_names()
    table = stimulus_sets(matrix, names)
    print(f"frozen stimulus sets (PREREGISTRATION.md A3), {len(table)} stimuli:")
    print(
        table[
            ["group", "role", "name", "intensity", "target_activation", "n_driven_receptors"]
        ].to_string(index=False, float_format=lambda v: f"{v:.3f}")
    )

    print("\nmatched-control rule replay (frozen list must be what the rule returns):")
    for group, spec in DOOR_STIMULI.items():
        receptors = tuple(spec["receptors"])
        exclude = tuple(spec["targets"].values())
        union: set[str] = set()
        for name, key in spec["targets"].items():
            stimulus = build_stimulus(matrix, key, name)
            found = matched_controls(
                matrix, stimulus, receptors, names=names, exclude=exclude
            )
            union.update(found["name"])
            print(f"  {group}/{name}: rule -> {list(found['name'])}")
        frozen = set(spec["controls"])
        flag = "ok" if union == frozen else "DIFFERS"
        print(f"  {flag:8s} {group} frozen pool: {sorted(frozen)}")

    print(f"\ngeneralists: {sorted(DOOR_GENERALISTS)}")
    print(f"peak ORN rate: {args.rate:.0f} Hz at DoOR activation 1.0")
    return 0


def _cmd_simulate(args: argparse.Namespace) -> int:
    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    matrix = load_door_matrix()
    mapping = load_receptor_glomerulus()

    lh_types, kc_ids = select_readout_types(
        annotations, connections, kc_neurons=args.kc_neurons
    )
    network = build_al_network(
        annotations, connections, lh_types=lh_types, kc_ids=kc_ids,
        min_synapses=args.min_synapses, weight_scale=args.gain,
    )
    print(
        f"AL sub-network: {network.n_neurons} neurons {network.populations}, "
        f"{len(network.edges)} connections, {int(network.edges['syn'].sum()):,} synapses"
    )
    print(f"read-out LH types: {lh_types}; KC neurons: {len(kc_ids)}")

    stimuli: dict[str, tuple[str, str]] = {}
    for group, spec in DOOR_STIMULI.items():
        for role, mapping_items in (("target", spec["targets"]), ("control", spec["controls"])):
            for name, key in mapping_items.items():
                stimuli[f"{group}:{role}:{name}"] = (group, key)
    for name, key in DOOR_GENERALISTS.items():
        stimuli[f"generalist:{name}"] = ("generalist", key)

    readout_types = (
        "DL4_adPN",
        "DM2_lPN",
        "LHAV1a1",
        "LHAV2b10",
        "LHAV6b4",
        "KCab",
        "KCg-m",
    )
    rows = []
    for label, (group, key) in stimuli.items():
        glomerulus_rates = receptor_rates(
            matrix, mapping, key, max_rate_hz=args.rate
        )
        rates = stimulus_rates(network, glomerulus_rates)
        result = run_lif(
            network,
            rates,
            duration_ms=args.duration,
            seed=RANDOM_SEED,
        )
        readout = channel_readout(result, readout_types).to_dict()
        total = result.groupby("population")["rate_hz"].mean().to_dict()
        n_driven = int((glomerulus_rates > 0).sum())
        peak = float(glomerulus_rates.max()) if len(glomerulus_rates) else 0.0
        rows.append(
            {
                "stimulus": label,
                "glomeruli_driven": n_driven,
                "max_glomerulus_hz": peak,
                "PN_mean_hz": total.get("PN", 0.0),
                "LN_mean_hz": total.get("LN", 0.0),
                "LH_mean_hz": total.get("LH", 0.0),
                "KC_mean_hz": total.get("KC", 0.0),
                **{f"{t}_hz": readout.get(t, 0.0) for t in readout_types},
            }
        )

    table = pd.DataFrame(rows)
    print("\nLIF read-out (mean firing rate over the drive window, Hz):")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    if args.out:
        table.to_csv(args.out, index=False)
        print(f"\nwrote {args.out}")
        network.neurons.to_csv(str(args.out).replace(".csv", "_neurons.csv"), index=False)
    return 0


def _cmd_nulls(args: argparse.Namespace) -> int:
    from .nulls import (
        clears_all_nulls,
        lh_share,
        null_metric4,
        null_orn_rewire,
        null_stimulus_labels,
        orn_output_matrix,
    )

    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    table = add_population_ranks(pn_output_table(annotations, connections))

    print(f"metric 4 nulls ({args.reps} reps each; §7 rule = exceed 99th percentile)")
    for pn_type in ("DL4_adPN", "DM2_lPN"):
        if pn_type not in table.index:
            continue
        observed = float(table.loc[pn_type, "lh_share"])
        nulls = {
            "weights": null_metric4(
                annotations, connections, pn_type=pn_type, kind="weights", reps=args.reps
            ),
            "partners": null_metric4(
                annotations, connections, pn_type=pn_type, kind="partners", reps=args.reps
            ),
        }
        verdict = clears_all_nulls(observed, nulls)
        print(f"\n{pn_type}: observed LH share {observed:.3f}")
        for name, result in verdict.items():
            if name == "clears_all":
                continue
            print(
                f"  {name:9s} p={result['p']:.4f}  99th pct={result['q99']:.3f}  "
                f"{'pass' if result['passes'] else 'FAIL'}"
            )
        print(f"  clears all: {verdict['clears_all']}")

    print("\nnull 1 — ORN->PN degree-preserving rewiring (cognate input share)")
    orn_table = orn_output_matrix(annotations, connections)
    for pn_type, orn_type in (("DL4_adPN", "ORN_DL4"), ("DM2_lPN", "ORN_DM2")):
        sub = orn_table[orn_table["post_type"] == pn_type]
        total = float(sub["syn"].sum())
        if total == 0:
            continue
        observed = float(sub.loc[sub["pre_type"] == orn_type, "syn"].sum() / total)
        null = null_orn_rewire(
            annotations, connections, pn_type=pn_type, reps=args.reps
        )
        from .nulls import pvalue  # local import keeps the module surface small

        print(
            f"  {pn_type}: cognate share {observed:.3f}; null q99 "
            f"{np.percentile(null, 99):.3f}; p={pvalue(observed, null):.4f}"
        )

    if args.readout and Path(args.readout).exists():
        readout = pd.read_csv(args.readout)
        print("\nnull 4 — stimulus-label shuffle on the LIF read-out")
        for channel, group in (("DL4_adPN_hz", "wasp"), ("DM2_lPN_hz", "food")):
            values = readout[channel].to_numpy(dtype="float64")
            labels = readout["stimulus"].astype(str)
            n_target = int(labels.str.startswith(f"{group}:target").sum())
            n_control = int(labels.str.startswith(f"{group}:control").sum())
            if n_target == 0 or n_control == 0:
                continue
            score = np.log1p(values)
            observed = float(
                score[labels.str.startswith(f"{group}:target")].mean()
                - score[labels.str.startswith(f"{group}:control")].mean()
            )
            null = null_stimulus_labels(
                score, n_target=n_target, n_control=n_control, reps=max(args.reps * 20, 1000)
            )
            from .nulls import pvalue

            print(
                f"  {channel}: observed log-difference {observed:+.3f}; "
                f"null q99 {np.percentile(null, 99):+.3f}; p={pvalue(observed, null):.4f}"
            )
    else:
        print(f"\n(skipping null 4: no read-out table at {args.readout}; run `fwa simulate --out ...`)")
    return 0


def _cmd_ablate(args: argparse.Namespace) -> int:
    from .ablation import pn_response_change, random_module, shared_ln_partners, silence

    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    matrix = load_door_matrix()
    mapping = load_receptor_glomerulus()

    lh_types, kc_ids = select_readout_types(annotations, connections, kc_neurons=args.kc_neurons)
    network = build_al_network(
        annotations, connections, lh_types=lh_types, kc_ids=kc_ids, min_synapses=args.min_synapses
    )

    shared = shared_ln_partners(annotations, connections)
    pn_ids = annotations.index[
        annotations["cell_type"].fillna("").astype(str).isin(["DL4_adPN", "DM2_lPN"])
    ].to_numpy()
    print(f"ablation module: {len(shared)} shared LNs + {len(pn_ids)} channel PNs")
    if len(shared) == 0:
        print("warning: no LN is shared by both channels under the strict definition")

    key = DOOR_STIMULI["food"]["targets"]["methyl hexanoate"]
    glomerulus_rates = receptor_rates(matrix, mapping, key, max_rate_hz=args.rate)
    rates = stimulus_rates(network, glomerulus_rates)
    baseline = run_lif(network, rates, duration_ms=args.duration, seed=RANDOM_SEED)

    for label, module, population in (
        ("channel PNs", pn_ids, "PN"),
        ("shared LNs", shared, "LN"),
    ):
        if len(module) == 0:
            continue
        ablated = run_lif(
            silence(network, module), rates, duration_ms=args.duration, seed=RANDOM_SEED
        )
        observed = pn_response_change(baseline, ablated)
        draws = []
        for rep in range(args.reps):
            decoy = random_module(
                network,
                size=int(len(module)),
                exclude=module,
                population=population,
                seed=RANDOM_SEED + rep,
            )
            if len(decoy) == 0:
                break
            control = run_lif(
                silence(network, decoy), rates, duration_ms=args.duration, seed=RANDOM_SEED
            )
            draws.append(pn_response_change(baseline, control))
        draws = np.array(draws) if draws else np.array([np.nan])
        percentile = float((draws < observed).mean() * 100)
        print(
            f"\n{label} (n={len(module)}): PN response change {observed:.4f}\n"
            f"  random {population} modules (n={len(draws)}): mean {np.nanmean(draws):.4f}, "
            f"max {np.nanmax(draws):.4f}; observed at {percentile:.0f}th percentile"
        )
        if population == "PN":
            readout = channel_readout(ablated, ("DL4_adPN", "DM2_lPN"))
            print(f"  channel read-out after ablation: {readout.round(1).to_dict()}")
    return 0


def _cmd_render3d(args: argparse.Namespace) -> int:
    """Figure 1: both channels as 3D skeletons in a translucent FAFB frame."""
    from .render3d import render

    annotations = load_annotations(args.annotations)
    report = render(
        annotations,
        out_html=args.html,
        out_png=args.png,
        max_orn=args.max_orn,
        stride=args.stride,
        png_scale=args.scale,
    )
    for key in ("escape", "feeding", "kc"):
        if key in report:
            print(f"{key:8s} requested {report[key]['requested']:3d}  drawn {report[key]['drawn']:3d}")
    print(f"frame: {report['frame']}")
    print(f"wrote {report['html']} ({report['html_mb']} MB)")
    print(f"wrote {report['png']} at {report['png_px'][0]}x{report['png_px'][1]} px")
    return 0


def _cmd_replicate(args: argparse.Namespace) -> int:
    """Metric 4 in a second (and optionally third) individual."""
    from .replicate import (
        banc_metric4,
        banc_population,
        load_banc_edges,
        load_banc_meta,
        replicate_table,
    )
    from .config import BANC_EDGES_V2_PATH, BANC_EDGES_V3_PATH, BANC_EDGE_THRESHOLDS

    table = replicate_table(resamples=args.resamples)
    print("metric 4 across individuals (LH share of third-order output):")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    meta = load_banc_meta()
    for path, version in ((BANC_EDGES_V2_PATH, "v2"), (BANC_EDGES_V3_PATH, "v3")):
        population = banc_population(meta, load_banc_edges(path))
        print(
            f"\nBANC {version} (>= {BANC_EDGE_THRESHOLDS[version]} synapses): "
            f"{len(population)} PN types, median LH share "
            f"{population['lh_share'].median():.3f}"
        )
        for pn_type in ("DL4_adPN", "DM2_lPN"):
            if pn_type not in population.index:
                print(f"  {pn_type}: absent from the BANC PN table")
                continue
            row = population.loc[pn_type]
            print(
                f"  {pn_type}: n_pn={int(row['n_pn'])}, LH {row['LH']:,}, KC {row['KC']:,}, "
                f"LH share {row['lh_share']:.3f}, rank {int(row['rank_lh_share'])}/{len(population)}"
            )

    if args.malecns_token:
        from .replicate import malecns_metric4

        try:
            male = malecns_metric4(token=args.malecns_token)
            print("\nMaleCNS (neuPrint):")
            print(male.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        except Exception as error:  # noqa: BLE001 - report, never fake a third individual
            print(f"\nMaleCNS replication failed: {error}")
    else:
        print("\nMaleCNS: skipped (no --malecns-token / FWA_MALECNS_TOKEN).")
    return 0


def _cmd_protection(args: argparse.Namespace) -> int:
    """§12: downstream convergence bottleneck and low-cost dormancy."""
    from .config import DOOR_STIMULI
    from .protection import (
        basal_pn_rates,
        convergence_test,
        dormancy_summary,
        dormancy_table,
        gain_sensitivity,
        lh_target_ids,
    )

    annotations = assign_neurotransmitter(load_annotations(args.annotations))
    connections = aggregate_connections(load_connections(args.connections))
    matrix = load_door_matrix()
    mapping = load_receptor_glomerulus()

    lh_types, kc_ids = select_readout_types(annotations, connections, kc_neurons=args.kc_neurons)
    network = build_al_network(
        annotations, connections, lh_types=lh_types, kc_ids=kc_ids, min_synapses=args.min_synapses
    )

    # A. downstream convergence, on the frozen escape/aversive stimulus set (A3)
    escape = DOOR_STIMULI["wasp"]["targets"]
    rate_vectors = {}
    for name, key in escape.items():
        rates = stimulus_rates(
            network, receptor_rates(matrix, mapping, key, max_rate_hz=args.rate)
        )
        rate_vectors[name] = rates
    targets = lh_target_ids(annotations)
    print(
        f"convergence targets: {args.targets} -> {len(targets)} neurons in the release; "
        f"escape stimuli: {list(rate_vectors)}"
    )
    result = convergence_test(
        network,
        rate_vectors,
        target_ids=targets,
        reps=args.reps,
        duration_ms=args.duration,
    )
    print(
        f"  LH response change after silencing them: {result['observed']:.4f}; "
        f"random LH modules (n={result['n_reps']}): mean {result['null_mean']:.4f}, "
        f"max {result['null_max']:.4f}"
    )
    print(
        f"  observed at {result['percentile']:.0f}th percentile of the random distribution, "
        f"p={result['p']:.3f}  ({'supported' if result['p'] <= 0.05 else 'not supported'})"
    )

    # B. low-cost dormancy: volume cost plus basal (generalist) firing
    generalist_vectors = [
        stimulus_rates(network, receptor_rates(matrix, mapping, key, max_rate_hz=args.rate))
        for key in DOOR_GENERALISTS.values()
    ]
    basal = basal_pn_rates(network, generalist_vectors, duration_ms=args.duration)
    table = dormancy_table(annotations, connections, basal_hz=basal)
    print(f"\ndormancy: {len(table)} PN types ranked by output volume and basal rate")
    for pn_type in ("DL4_adPN", "DM2_lPN"):
        if pn_type not in table.index:
            print(f"  {pn_type}: absent")
            continue
        summary = dormancy_summary(table, pn_type)
        print(
            f"  {pn_type}: {summary['total_out']:,.0f} output synapses "
            f"({summary['percentile_total_out'] * 100:.0f}th pct), "
            f"basal {summary.get('basal_hz', float('nan')):.2f} Hz "
            f"({summary.get('percentile_basal_hz', float('nan')) * 100:.0f}th pct)"
        )
    if args.out:
        table.to_csv(args.out)
        print(f"\nwrote {args.out}")

    if getattr(args, "gain_sweep", False):
        sweep = gain_sensitivity(
            annotations,
            connections,
            gains=(0.25, 0.5, 1.0),
            min_synapses=args.min_synapses,
            kc_neurons=args.kc_neurons,
            rate=args.rate,
            duration_ms=args.duration,
        )
        print("\ngain sensitivity of the dormancy read-out (basal rate percentile):")
        print(sweep.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    return 0


def _cmd_evolve(args: argparse.Namespace) -> int:
    """Sprint 5: phylogenetic character mapping + larva/adult comparison + figure 4."""
    from .figure4 import render_figure4
    from .larva_adult import comparison, larva_metric4
    from .phylogeny import (
        CONTINUOUS_TRAITS,
        TRAIT_SOURCES,
        blomberg_k,
        character_matrix,
        descriptive_outgroup,
        individual_noise_floor,
        pagels_lambda,
        reconstruct_peripheral,
        signal_vs_noise,
    )
    from .replicate import granularity_check

    matrix = character_matrix()
    print("character matrix (rows: species, columns: characters):")
    print(matrix.to_string(float_format=lambda v: f"{v:.2f}"))
    print("\nprovenance:")
    for trait, source in TRAIT_SOURCES.items():
        print(f"  {trait}: {source}")

    parsimony, bm, band = reconstruct_peripheral()
    print("\nFitch parsimony (discrete):")
    print(parsimony.to_string(index=False))
    print("\nBM ancestral state at the subtree root (95% CI):")
    print(bm.to_string(index=False, float_format=lambda v: f"{v:,.3f}"))
    print("\nOU sensitivity band (alpha not fitted):")
    print(band.to_string(index=False, float_format=lambda v: f"{v:,.1f}"))

    print("\ndescriptive outgroup comparison (load-bearing; n=3 taxa):")
    print(descriptive_outgroup(matrix).to_string(index=False, float_format=lambda v: f"{v:,.3f}"))

    print("\nphylogenetic signal (three tips: descriptive only):")
    for trait in CONTINUOUS_TRAITS:
        values = {s: float(matrix.loc[s, trait]) for s in matrix.index}
        lam = pagels_lambda(values, trait=trait)
        k = blomberg_k(values, trait=trait)
        print(
            f"  {trait}: lambda={lam['lambda']:.2f} (profile flat), "
            f"K={k['k']:.2f}, permutation p={k['p_permutation']:.3f} "
            f"with {k['n_distinct_permutations']} distinct permutations"
        )

    noise = individual_noise_floor()
    print("\nthe same circuit character in two D. melanogaster individuals:")
    print(noise.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    signal = signal_vs_noise()
    print(
        "\nrelative spread - peripheral characters: "
        + ", ".join(f"{k}={v:.2f}" for k, v in signal["peripheral_relative_spread"].items())
    )
    print(
        "relative spread - circuit character (within species): "
        + ", ".join(
            f"{k}={v['relative_spread']:.2f}"
            for k, v in signal["circuit_relative_spread"].items()
        )
    )
    print(f"circuit noise exceeds every peripheral spread: {signal['circuit_exceeds_all_peripheral']}")

    larva = larva_metric4()
    print(
        f"\nlarva (Winding 2023): {larva['n_pn']} olfactory PNs, {larva['total_out']:,} "
        f"third-order synapses; LH share {larva['lh_share']:.3f}, KC share "
        f"{larva['kc_share']:.3f}, LH/KC {larva['lh_kc_ratio']:.2f}"
    )
    print(
        f"  annotation coverage: {larva['n_annotated_targets']}/{larva['n_targets']} target "
        f"neurons labelled; unlabelled synapses sit in 'other' "
        f"({larva['other_share']:.3f})"
    )

    table = comparison(larva)
    print("\nlarva vs adult (metric 4):")
    print(table.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    granularity = granularity_check()
    print("\nBANC class-granularity check (same metric under both conventions):")
    print(granularity.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

    path = render_figure4(table, bm, parsimony, args.figure, band=band)
    print(f"\nwrote {path}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="fwa", description=__doc__)
    parser.add_argument("--annotations", type=Path, default=ANNOTATIONS_PATH)
    parser.add_argument("--connections", type=Path, default=CONNECTIONS_PATH)
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("data-status", help="check that the input files are present").set_defaults(
        func=_cmd_data_status
    )
    sub.add_parser("inspect", help="print the connection table schema").set_defaults(func=_cmd_inspect)

    p_ann = sub.add_parser("annotate", help="show a cell-type group breakdown")
    p_ann.add_argument("cell_type", nargs="+", default=[DL4_ORN, DL4_PN])
    p_ann.set_defaults(func=_cmd_annotate)

    p_circ = sub.add_parser("circuit", help="extract a pre-registered circuit")
    p_circ.add_argument("circuit", nargs="?", default="dl4_wasp", choices=sorted(CIRCUITS))
    p_circ.add_argument("--normalise", choices=["presynaptic"], default=None)
    p_circ.add_argument("--top", type=int, default=15)
    p_circ.set_defaults(func=_cmd_circuit)

    sub.add_parser("door-status", help="check the DoOR inputs and stimulus coverage").set_defaults(
        func=_cmd_door_status
    )

    p_stim = sub.add_parser("stimuli", help="print the frozen DoOR stimulus sets")
    p_stim.add_argument("--rate", type=float, default=DOOR_MAX_RATE_HZ)
    p_stim.set_defaults(func=_cmd_stimuli)

    p_sim = sub.add_parser("simulate", help="Brian2 LIF simulation of the AL sub-network")
    p_sim.add_argument("--rate", type=float, default=DOOR_MAX_RATE_HZ)
    p_sim.add_argument("--duration", type=float, default=LIF_DURATION_MS)
    p_sim.add_argument("--min-synapses", type=int, default=5)
    p_sim.add_argument("--kc-neurons", type=int, default=200)
    p_sim.add_argument("--gain", type=float, default=LIF_WEIGHT_SCALE)
    p_sim.add_argument("--out", type=Path, default=None)
    p_sim.set_defaults(func=_cmd_simulate)

    p_null = sub.add_parser("nulls", help="§7 null models for metric 4 and the LIF read-out")
    p_null.add_argument("--reps", type=int, default=200)
    p_null.add_argument("--readout", type=Path, default=Path("data/processed/lif_readout.csv"))
    p_null.set_defaults(func=_cmd_nulls)

    p_abl = sub.add_parser("ablate", help="in-silico ablation of the channel module")
    p_abl.add_argument("--reps", type=int, default=20)
    p_abl.add_argument("--rate", type=float, default=DOOR_MAX_RATE_HZ)
    p_abl.add_argument("--duration", type=float, default=LIF_DURATION_MS)
    p_abl.add_argument("--min-synapses", type=int, default=5)
    p_abl.add_argument("--kc-neurons", type=int, default=200)
    p_abl.set_defaults(func=_cmd_ablate)

    p_asy = sub.add_parser(
        "asymmetry", help="metric 4: LH vs KC share of PN third-order output"
    )
    p_asy.add_argument(
        "--circuits", nargs="+", default=["dl4_wasp", "dm2_food"], choices=sorted(CIRCUITS)
    )
    p_asy.add_argument("--top", type=int, default=10)
    p_asy.add_argument("--min-synapses", type=int, default=5)
    p_asy.add_argument("--resamples", type=int, default=1000)
    p_asy.set_defaults(func=_cmd_asymmetry)

    p_pos = sub.add_parser("position", help="positive control: cognate ORN -> PN input ranking")
    p_pos.add_argument("--glomerulus", default="DL4")
    p_pos.add_argument("--top", type=int, default=12)
    p_pos.set_defaults(func=_cmd_position)

    p_viz = sub.add_parser("render-3d", help="figure 1: the two channels in 3D")
    p_viz.add_argument("--html", type=Path, default=Path("outputs/figures/fig1_circuit_mirror_3d.html"))
    p_viz.add_argument("--png", type=Path, default=Path("outputs/figures/fig1_circuit_mirror_3d.png"))
    p_viz.add_argument("--max-orn", type=int, default=8)
    p_viz.add_argument("--stride", type=int, default=2)
    p_viz.add_argument("--scale", type=int, default=3)
    p_viz.set_defaults(func=_cmd_render3d)

    p_rep = sub.add_parser("replicate", help="metric 4 in BANC (and optionally male CNS)")
    p_rep.add_argument("--resamples", type=int, default=1000)
    p_rep.add_argument("--malecns-token", default=None)
    p_rep.set_defaults(func=_cmd_replicate)

    p_prot = sub.add_parser("protection", help="§12 convergence bottleneck + dormancy")
    p_prot.add_argument("--targets", nargs="+", default=["LHAV1a1", "LHAV2b10", "LHAV6b4"])
    p_prot.add_argument("--reps", type=int, default=12)
    p_prot.add_argument("--rate", type=float, default=DOOR_MAX_RATE_HZ)
    p_prot.add_argument("--duration", type=float, default=LIF_DURATION_MS)
    p_prot.add_argument("--min-synapses", type=int, default=5)
    p_prot.add_argument("--kc-neurons", type=int, default=200)
    p_prot.add_argument("--out", type=Path, default=Path("data/processed/pn_dormancy.csv"))
    p_prot.add_argument("--gain-sweep", action="store_true", default=False)
    p_prot.set_defaults(func=_cmd_protection)

    p_evo = sub.add_parser(
        "evolve", help="Sprint 5: phylogenetic mapping, larva vs adult, figure 4"
    )
    p_evo.add_argument(
        "--figure", type=Path, default=Path("outputs/figures/fig4_evolutionary_trajectory.png")
    )
    p_evo.set_defaults(func=_cmd_evolve)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
