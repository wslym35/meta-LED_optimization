#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Combined-tolerance Monte-Carlo sweep for the sloped re-optimization winner,
generalized from sensitivity_trial394_montecarlo.py. Parameters perturbed
simultaneously (user's choice, 2026-10-08, fixed in advance so this runs in
parallel with the OAT sweep): ribbon-widths-0/1, notch-widths-0/1,
etched-GaN-thickness -- each by an independent uniform offset in [-5, +5] nm,
20 draws from a fixed seed (deterministic, resumable by draw index).

Same settings and per-perturbation handling as sensitivity_sloped_oat.py
(validation settings, wall re-derived through the fixed angle, sub-layer
count held at the winner's baseline nstep, 55 nm + base-trench feasibility).
"""

import json
import time

import numpy as np

import sloped_common as sc
from sensitivity_sloped_oat import winner_baseline, evaluate_design

MC_PARAMS = ['ribbon-widths-0', 'ribbon-widths-1', 'notch-widths-0', 'notch-widths-1', 'etched-GaN-thickness']
N_DRAWS = 20
OFFSET_RANGE_NM = 5.0
MC_SEED = 20261008
OUT_FILE = "sensitivity_sloped_montecarlo_results.json"


def generate_draws():
    rng = np.random.default_rng(MC_SEED)
    return [{p: float(rng.uniform(-OFFSET_RANGE_NM, OFFSET_RANGE_NM)) for p in MC_PARAMS} for _ in range(N_DRAWS)]


if __name__ == "__main__":
    win, nstep = winner_baseline()
    try:
        results = json.load(open(OUT_FILE))
    except FileNotFoundError:
        results = {}
    print(f"=== sloped Monte-Carlo, winner trial {win['trial']} (baseline D={win['D_dual']:.4f}, nstep={nstep}): "
          f"{N_DRAWS} draws over {MC_PARAMS}, {len(results)} already done ===", flush=True)

    for i, offsets in enumerate(generate_draws()):
        key = f"draw_{i:02d}"
        if key in results:
            continue
        v = dict(win['params'])
        for param, off in offsets.items():
            v[param] = v[param] + off * 0.001
        if not sc.is_feasible_sloped(v):
            results[key] = {"offsets_nm": offsets, "D": None, "infeasible": True}
            json.dump(results, open(OUT_FILE, 'w'), indent=2)
            print(f"{key}: INFEASIBLE, skipping", flush=True)
            continue
        t = time.time()
        try:
            D, wall = evaluate_design(v, nstep)
        except Exception as e:
            print(f"{key} FAILED: {e!r}", flush=True)
            continue
        results[key] = {"offsets_nm": offsets, "D": D, "wall": wall, "seconds": time.time() - t}
        json.dump(results, open(OUT_FILE, 'w'), indent=2)
        print(key, results[key], flush=True)

    Ds = np.array([r['D'] for r in results.values() if r.get('D') is not None])
    if len(Ds):
        print(f"\n{len(Ds)}/{N_DRAWS} draws: min={Ds.min():.4f} max={Ds.max():.4f} mean={Ds.mean():.4f} "
              f"std={Ds.std():.4f}; mean delta {100 * (Ds.mean() / win['D_dual'] - 1):+.1f}%")
    print("\n=== DONE ===")
