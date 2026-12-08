#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Re-evaluate the top candidates of the angle-robust search
(D_opt_robust_production.py, ranked by its mean-over-angles objective) at
the validation settings (Fourier-N=500, dz=0.865/16) at every robust angle
(2.3 / 2.55 / 2.8 deg). The winner is rank 1 by the N=500 MEAN D_dual
(robust_winner_followup.load_winner), near-ties < 1% flagged.

Parallelizable: --part i/n evaluates every n-th (trial, angle) pair into
validate_robust_top12_N500_results_part{i}of{n}.json. Part 0 also re-runs
the search's best trial at the SEARCH settings (all angles) and checks its
mean reproduces the checkpoint value. Resumable by key.

Usage: python validate_robust_top12_N500.py [--top K] [--part i/n]
"""

import argparse
import glob
import json

import numpy as np

import sloped_common as sc
import robust_common as rc

CHECKPOINT_PATH = "D_opt_robust_production_checkpoint.json"
OUT_PREFIX = "validate_robust_top12_N500_results"


def merged_validation(pattern=OUT_PREFIX + "_part*.json"):
    """{trial: {'trial', 'search_rank', 'search_mean', 'params', 'per_angle': {deg_key: r}, 'mean'}}
    from all part files (mean only when every robust angle is present)."""
    out = {}
    for f in sorted(glob.glob(pattern)):
        for k, r in json.load(open(f)).items():
            if not k.startswith('trial'):
                continue
            t = out.setdefault(r['trial'], dict(trial=r['trial'], search_rank=r['search_rank'],
                                               search_mean=r['search_mean'], params=r['params'], per_angle={}))
            t['per_angle'][rc.deg_key(r['deg'])] = r
    for t in out.values():
        keys = [rc.deg_key(d) for d in rc.ROBUST_DEGS]
        t['mean'] = float(np.mean([t['per_angle'][k]['D_dual'] for k in keys])) \
            if all(k in t['per_angle'] for k in keys) else None
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--top', type=int, default=12)
    ap.add_argument('--part', default='0/1')
    a = ap.parse_args()
    i, n_parts = (int(x) for x in a.part.split('/'))
    out_file = f"{OUT_PREFIX}_part{i}of{n_parts}.json"
    try:
        results = json.load(open(out_file))
    except FileNotFoundError:
        results = {}

    trials = sorted(rc.load_trials(CHECKPOINT_PATH), key=lambda r: -r[1])
    tasks = [(rank, idx, D, v, d) for rank, (idx, D, v) in enumerate(trials[:a.top], start=1)
             for d in rc.ROBUST_DEGS][i::n_parts]
    print(f"=== {len(trials)} completed robust-search trials; part {i}/{n_parts}: {len(tasks)} (trial, angle) "
          f"evals at N={sc.N_VALIDATE}, dz={sc.DZ_VALIDATE:.6f}; {len(results)} entries already done ===", flush=True)

    if i == 0:
        best_idx, best_mean, best_v = trials[0]
        key = f"repro_trial{best_idx}_N{sc.N_SEARCH}"
        if key not in results:
            per, mean = rc.robust_eval(best_v, sc.N_SEARCH, sc.DZ_SEARCH)
            results[key] = dict(trial=best_idx, search_mean=best_mean, mean=mean, per_angle=per,
                                params=best_v, match=abs(mean - best_mean) < 1e-6)
            json.dump(results, open(out_file, 'w'), indent=2)
            print(key, results[key], flush=True)

    for rank, idx, D_search, v, d in tasks:
        key = f"trial{idx}_{rc.deg_key(d)}"
        if key in results:
            continue
        r = rc.eval_angle(v, d, sc.N_VALIDATE, sc.DZ_VALIDATE)
        r.update(trial=idx, search_rank=rank, search_mean=D_search, params=v)
        results[key] = r
        json.dump(results, open(out_file, 'w'), indent=2)
        print(key, r, flush=True)

    rows = sorted((t for t in merged_validation().values() if t['mean'] is not None), key=lambda t: -t['mean'])
    print("\nN500 rank  trial  search rank  search mean  N500 mean   " + "  ".join(rc.deg_key(d) for d in rc.ROBUST_DEGS))
    for r_i, t in enumerate(rows, start=1):
        print(f"{r_i:9d}  {t['trial']:5d}  {t['search_rank']:11d}  {t['search_mean']:11.4f}  {t['mean']:9.4f}   "
              + "  ".join(f"{t['per_angle'][rc.deg_key(d)]['D_dual']:7.4f}" for d in rc.ROBUST_DEGS))
    print("\n=== DONE ===")
