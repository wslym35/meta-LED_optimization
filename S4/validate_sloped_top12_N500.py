#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Re-evaluate the top candidates of the sloped re-optimization
(D_opt_sloped_production.py) at the higher-fidelity settings from Gate A:
Fourier-N=500, sub-layer dz=0.865/16 (nstep=16 at trial 394's etch depth),
same 2.3 deg taper / Sanford indices / 55 nm mesa / reciprocity-N=26 /
n-workers=36. Last time the N=300 -> N=500 ranking shifted by up to 15%,
so the winner is chosen from THIS pass, not the search ranking (user,
2026-10-08: rank 1 by D_dual here is the winner).

Candidates are read from the Ax checkpoint (full trial history, robust to
resumed jobs), parameters rounded to 3 decimals = exactly what the search
evaluated (evaluate() rounds before building). Before the top-K pass, the
search's best trial is re-run at the SEARCH settings (N=300, dz=0.865/8) as
a reproducibility spot-check: it must match its checkpoint D.

Usage: python validate_sloped_top12_N500.py [--top K]   (default 12)
Resumable: entries already in OUT_FILE are skipped.
"""

import argparse
import json
import time

import numpy as np

import symmetric_notch_dOpt as m
import sloped_common as sc

CHECKPOINT_PATH = "D_opt_sloped_production_checkpoint.json"
OUT_FILE = "validate_sloped_top12_N500_results.json"


def load_trials(checkpoint_path=CHECKPOINT_PATH):
    """[(trial_index, D_search, rounded_params)] for every completed trial."""
    from ax.service.ax_client import AxClient
    ax_client = AxClient.load_from_json_file(checkpoint_path)
    df = ax_client.experiment.fetch_data().df
    means = dict(zip(df['trial_index'], df['mean']))
    rows = []
    for idx, trial in ax_client.experiment.trials.items():
        if idx in means and trial.status.is_completed:
            v = {k: float(np.round(x, 3)) for k, x in trial.arm.parameters.items()}
            rows.append((int(idx), float(means[idx]), v))
    return rows


def evaluate(v, N, dz):
    p = sc.build_sloped_params(v, N, dz)
    t = time.time()
    D_s, D_p, D_dual = m.D_z_2d_symmetric_mp(p, p['QW-depths-fixed'], n_workers=p['n-workers'], return_components=True)
    w = np.array(p['QW-relative-intensities'])
    return dict(D_s=float(np.dot(D_s, w)), D_p=float(np.dot(D_p, w)), D_dual=float(np.dot(D_dual, w)),
                wall=p['sidewall-wall'], nstep=p['sidewall-nstep'], seconds=time.time() - t)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--top', type=int, default=12)
    a = ap.parse_args()

    try:
        results = json.load(open(OUT_FILE))
    except FileNotFoundError:
        results = {}

    trials = sorted(load_trials(), key=lambda r: -r[1])
    print(f"=== {len(trials)} completed search trials; validating top {a.top} at N={sc.N_VALIDATE}, "
          f"dz={sc.DZ_VALIDATE:.6f}; {len(results)} entries already done ===", flush=True)

    best_idx, best_D, best_v = trials[0]
    key = f"repro_trial{best_idx}_N{sc.N_SEARCH}"
    if key not in results:
        r = evaluate(best_v, sc.N_SEARCH, sc.DZ_SEARCH)
        r.update(trial=best_idx, search_D=best_D, params=best_v, match=abs(r['D_dual'] - best_D) < 1e-6)
        results[key] = r
        json.dump(results, open(OUT_FILE, 'w'), indent=2)
        print(key, r, flush=True)

    for rank, (idx, D_search, v) in enumerate(trials[:a.top], start=1):
        key = f"trial{idx}"
        if key in results:
            continue
        r = evaluate(v, sc.N_VALIDATE, sc.DZ_VALIDATE)
        r.update(trial=idx, search_rank=rank, search_D=D_search, params=v)
        results[key] = r
        json.dump(results, open(OUT_FILE, 'w'), indent=2)
        print(key, r, flush=True)

    rows = sorted((r for k, r in results.items() if k.startswith('trial')), key=lambda r: -r['D_dual'])
    print("\nN500 rank  trial  search rank  N300 (search)  N500 D_dual   D_s      D_p     delta")
    for i, r in enumerate(rows, start=1):
        print(f"{i:9d}  {r['trial']:5d}  {r['search_rank']:11d}  {r['search_D']:13.4f}  {r['D_dual']:11.4f}  "
              f"{r['D_s']:7.4f}  {r['D_p']:7.4f}  {100 * (r['D_dual'] / r['search_D'] - 1):+6.1f}%")
    print("\n=== DONE ===")
