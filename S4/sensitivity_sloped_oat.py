#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
One-at-a-time fabrication-tolerance sweep for the sloped re-optimization
winner (rank 1 by N=500 D_dual in validate_sloped_top12_N500_results.json),
generalized from sensitivity_trial394_oat.py. Each of the 11 free
parameters is perturbed alone by {-5,-2,-1,+1,+2,+5} nm at the validation
settings (Fourier-N=500, dz=0.865/16, 2.3 deg, Sanford, 55 nm mesa,
reciprocity-N=26, 36 workers).

Per perturbation the wall is re-derived through the fixed angle (an
etched-GaN-thickness offset changes it), but the sub-layer COUNT is held at
the winner's baseline nstep: ceil(etched/dz) would otherwise jump by one
slice for a few-nm etch change, mixing a discretization step into the
sensitivity. Feasibility uses the 55 nm top-outline + base-trench >= 0
limits (sloped_common.is_feasible_sloped).

The baseline is the winner's own validation entry (identical settings, so
recomputing it would reproduce it exactly).

Parallelizable across nodes: --part i/n evaluates every n-th (param, offset)
pair starting at i into its own results file; --summary merges all parts.
Resumable: keys already in the part's file are skipped.
"""

import argparse
import glob
import json
import time

import symmetric_notch_dOpt as m
import sloped_common as sc
from sloped_winner_followup import load_winner

OFFSETS_NM = [-5, -2, -1, 1, 2, 5]


def winner_baseline():
    win, _ = load_winner()
    base = sc.build_sloped_params(win['params'], sc.N_VALIDATE, sc.DZ_VALIDATE)
    return win, base['sidewall-nstep']


def evaluate_design(v, nstep):
    p = sc.build_sloped_params(v, sc.N_VALIDATE, sc.DZ_VALIDATE)
    p['sidewall-nstep'] = nstep
    D, _ = m.FoM_2d_symmetric(p)
    return float(D), p['sidewall-wall']


def merged(prefix):
    rows = {}
    for f in sorted(glob.glob(f'{prefix}*.json')):
        rows.update(json.load(open(f)))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--summary', action='store_true')
    a = ap.parse_args()

    win, nstep = winner_baseline()
    base_D = win['D_dual']
    names = sc.PARAM_NAMES

    if a.summary:
        res = merged('sensitivity_sloped_oat_results')
        print(f"winner trial {win['trial']}, baseline D={base_D:.4f}; {len(res)}/{len(names) * len(OFFSETS_NM)} done")
        worst = []
        for n in names:
            d = [(o, res[f'{n}_{o:+d}nm']['D']) for o in OFFSETS_NM
                 if f'{n}_{o:+d}nm' in res and res[f'{n}_{o:+d}nm'].get('D') is not None]
            if d:
                o, D = min(d, key=lambda t: t[1])
                worst.append((n, o, D))
        for n, o, D in sorted(worst, key=lambda t: t[2]):
            print(f"{n:22s} worst {o:+d}nm D={D:.4f} delta={D - base_D:+.4f} ({100 * (D / base_D - 1):+.1f}%)")
        raise SystemExit

    i, n_parts = (int(x) for x in a.part.split('/'))
    out_file = f"sensitivity_sloped_oat_results_part{i}of{n_parts}.json"
    try:
        results = json.load(open(out_file))
    except FileNotFoundError:
        results = {}

    pairs = [(n, o) for n in names for o in OFFSETS_NM][i::n_parts]
    print(f"=== sloped OAT, winner trial {win['trial']} (baseline D={base_D:.4f}, nstep={nstep}), "
          f"part {i}/{n_parts}: {len(pairs)} evals, {len(results)} already done ===", flush=True)
    for param, off in pairs:
        key = f"{param}_{off:+d}nm"
        if key in results:
            continue
        v = dict(win['params'])
        v[param] = round(v[param] + off * 0.001, 6)
        if not sc.is_feasible_sloped(v):
            results[key] = {"param": param, "offset_nm": off, "D": None, "infeasible": True}
            json.dump(results, open(out_file, 'w'), indent=2)
            print(f"{key}: INFEASIBLE, skipping", flush=True)
            continue
        t = time.time()
        try:
            D, wall = evaluate_design(v, nstep)
        except Exception as e:
            print(f"{key} FAILED: {e!r}", flush=True)
            continue
        results[key] = {"param": param, "offset_nm": off, "D": D, "wall": wall, "seconds": time.time() - t}
        json.dump(results, open(out_file, 'w'), indent=2)
        print(key, results[key], flush=True)
    print("\n=== DONE ===")
