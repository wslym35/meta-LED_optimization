#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ANGLE-ROBUST sloped re-optimization (2026-11; see robust_common.py for the
why and the decisions). Same 11-variable, 2-ribbon/2-notch, 3-fixed-QW
problem and settings as D_opt_sloped_production.py (N=300, dz=0.865/8,
Sanford, 55 nm, reciprocity-N 26, 36 workers), but every trial is evaluated
at 2.3, 2.55 AND 2.8 deg and Ax maximizes the MEAN D_dual.

Trial plan (user, 2026-11-10): warm start from the 12 designs of the 2026-10
top-12 N=500 re-validation (robust_seeds.json, attached as manual trials and
scored on the new objective), then 55 Sobol (5 x dim) + 165 BoTorch. Attached
trials have no generation node, so they don't count toward the Sobol step.

The loop mirrors symmetric_notch_dOpt.D_opt_symmetric (same GenerationStrategy,
same 3-decimal rounding, checkpoint after every trial, ZeroDivisionError ->
abandon) instead of editing it, since the off-normal sibling run imports that
module. Per-angle D_s/D_p/D_dual go to PER_ANGLE_JSON (keyed by trial index,
never overwritten on resume, unlike the old CSV); the CSV is regenerated from
it at the end.

Resumable: rerun the same script (seeds already in the experiment are not
re-attached; the trial target counts from the checkpoint).
"""

import json
import os
import random

import numpy as np
import pandas as pd

import symmetric_notch_dOpt as m
import sloped_common as sc
import robust_common as rc

CHECKPOINT_PATH = "D_opt_robust_production_checkpoint.json"
PER_ANGLE_JSON = "D_opt_robust_production_per_angle.json"
RESULTS_CSV = "D_opt_robust_production_results.csv"
SEEDS_FILE = "robust_seeds.json"
OBJECTIVE = "Directivity"

variables, constraints = rc.robust_search_space()
training_count = 5 * len(variables)   # 55
learning_count = 3 * training_count   # 165


def save_json(obj, path):
    tmp = path + ".tmp"
    json.dump(obj, open(tmp, 'w'), indent=1)
    os.replace(tmp, path)


def evaluate(parameterization, label, robust_eval=None):
    v = rc.round_params(parameterization)
    per, mean = (robust_eval or rc.robust_eval)(v, sc.N_SEARCH, sc.DZ_SEARCH)
    for k, r in per.items():
        print(f"  {label} {k}: D_dual={r['D_dual']:.6f} (D_s {r['D_s']:.4f}, D_p {r['D_p']:.4f}) "
              f"wall={r['wall']:.4f} nstep={r['nstep']} {r['seconds']:.0f}s", flush=True)
    print(f"{label} robust mean D_dual: {mean!r}", flush=True)
    return v, per, mean


def new_client(training_count=training_count):
    gs = m.GenerationStrategy(steps=[
        m.GenerationStep(model=m.Models.SOBOL, num_trials=training_count,
                         min_trials_observed=training_count, max_parallelism=4,
                         model_kwargs={"seed": random.randint(1, 99), "fallback_to_sample_polytope": True},
                         model_gen_kwargs={'model_gen_options': {"max_rs_draws": 1.1e7}}),
        m.GenerationStep(model=m.Models.BOTORCH_MODULAR, num_trials=-1, max_parallelism=4),
    ])
    ax_client = m.AxClient(gs)
    ax_client.create_experiment(name='robust_angle_experiment', parameters=variables,
                                objectives={OBJECTIVE: m.ObjectiveProperties(minimize=False)},
                                parameter_constraints=constraints)
    return ax_client


def write_csv(per_angle, results_csv=RESULTS_CSV):
    rows = []
    for idx in sorted(per_angle, key=int):
        r = per_angle[idx]
        row = dict(trial=int(idx), source=r['source'], mean_D_dual=r['mean'])
        for k, a in r.get('per_angle', {}).items():
            row[f'D_dual_{k}'] = a['D_dual']
            row[f'D_s_{k}'] = a['D_s']
            row[f'D_p_{k}'] = a['D_p']
        row.update(r['params'])
        rows.append(row)
    pd.DataFrame(rows).to_csv(results_csv, index=False)


def run(n_sobol=training_count, n_botorch=learning_count, checkpoint_path=CHECKPOINT_PATH,
        per_angle_json=PER_ANGLE_JSON, results_csv=RESULTS_CSV, seeds_file=SEEDS_FILE, robust_eval=None):
    """Seeds -> Sobol -> BoTorch. robust_eval substitutes rc.robust_eval (pre-flight dry run only)."""
    seeds = json.load(open(seeds_file))
    feasible = [s for s in seeds if rc.is_feasible_robust(s['params'])]
    for s in seeds:
        if s not in feasible:
            print(f"seed trial {s['trial']} violates the {max(rc.ROBUST_DEGS)} deg constraints: DROPPED", flush=True)
    trial_target = len(feasible) + n_sobol + n_botorch

    print(f"=== ANGLE-ROBUST D_opt: mean D_dual over {rc.ROBUST_DEGS} deg; {len(feasible)} seeds + "
          f"{n_sobol} Sobol + {n_botorch} BoTorch = {trial_target} trials, "
          f"Fourier-N={sc.N_SEARCH}, reciprocity-N=26, n-workers={sc.N_WORKERS}, dz={sc.DZ_SEARCH:.6f} um, "
          f"GaN={sc.GAN_INDEX_SET}, min feature={sc.MIN_FEATURE} um, {len(constraints)} constraints "
          f"(base at {max(rc.ROBUST_DEGS)} deg) ===", flush=True)

    if os.path.exists(checkpoint_path):
        ax_client = m.AxClient.load_from_json_file(checkpoint_path)
        print(f"Resuming from checkpoint: {checkpoint_path}, {len(ax_client.experiment.trials)} trials so far", flush=True)
    else:
        ax_client = new_client(n_sobol)
    try:
        per_angle = json.load(open(per_angle_json))
    except FileNotFoundError:
        per_angle = {}

    def record(idx, source, v, per, mean):
        per_angle[str(idx)] = dict(source=source, params=v, per_angle=per, mean=mean)
        save_json(per_angle, per_angle_json)

    # --- warm start: attach seeds not yet in the experiment ---
    present = [rc.round_params(t.arm.parameters) for t in ax_client.experiment.trials.values()]
    for s in feasible:
        if s['params'] in present:
            continue
        label = f"seed (2026-10 trial {s['trial']})"
        try:
            v, per, mean = evaluate(s['params'], label, robust_eval)
        except ZeroDivisionError:
            print(f"{label}: empty QW mask, not attached", flush=True)
            continue
        _, idx = ax_client.attach_trial(parameters=s['params'])
        ax_client.complete_trial(trial_index=idx, raw_data=mean)
        record(idx, f"seed_2026-10_trial{s['trial']}", v, per, mean)
        ax_client.save_to_json_file(checkpoint_path)
        print(f"attached as trial {idx}\n", flush=True)

    # --- Sobol -> BoTorch ---
    while len(ax_client.experiment.trials) < trial_target:
        parameterization, idx = ax_client.get_next_trial()
        try:
            v, per, mean = evaluate(parameterization, f"trial {idx}", robust_eval)
        except ZeroDivisionError:
            ax_client.abandon_trial(idx)
            per_angle[str(idx)] = dict(source='abandoned', params=rc.round_params(parameterization), mean=None)
            save_json(per_angle, per_angle_json)
            ax_client.save_to_json_file(checkpoint_path)
            print(f"trial {idx} abandoned: QW_xy was likely empty.\n", flush=True)
            continue
        ax_client.complete_trial(trial_index=idx, raw_data=mean)
        gen = ax_client.experiment.trials[idx].generator_runs[0]._model_key
        record(idx, gen or 'unknown', v, per, mean)
        ax_client.save_to_json_file(checkpoint_path)
        done = [r['mean'] for r in per_angle.values() if r['mean'] is not None]
        print(f"trial {idx} ({gen}) done; {len(ax_client.experiment.trials)}/{trial_target}, "
              f"best mean so far {max(done):.4f}\n", flush=True)

    write_csv({k: r for k, r in per_angle.items() if r['mean'] is not None}, results_csv)
    best = max(((k, r) for k, r in per_angle.items() if r['mean'] is not None), key=lambda t: t[1]['mean'])
    print(f"\n=== DONE === best trial {best[0]} mean D_dual {best[1]['mean']:.6f}: "
          + ", ".join(f"{k} {a['D_dual']:.4f}" for k, a in best[1]['per_angle'].items()), flush=True)
    return ax_client, per_angle


if __name__ == "__main__":
    run()
