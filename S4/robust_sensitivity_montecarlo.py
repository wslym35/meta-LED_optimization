#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Combined-tolerance Monte-Carlo for the angle-robust winner at the central
robust angle (2.55 deg). Same scheme as sensitivity_sloped_montecarlo.py
(independent uniform [-5, +5] nm offsets, 20 draws, fixed seed, wall
re-derived, nstep held at baseline), with period-0 ADDED to the parameter
set (user, 2026-11-10: it was trial 428's top OAT driver and was missing
from the 2026-10 MC). Resumable by draw index.
"""

import json
import time

import numpy as np

import robust_common as rc
from robust_sensitivity_oat import winner_baseline, evaluate_design, DEG

MC_PARAMS = ['ribbon-widths-0', 'ribbon-widths-1', 'notch-widths-0', 'notch-widths-1',
             'etched-GaN-thickness', 'period-0']
N_DRAWS = 20
OFFSET_RANGE_NM = 5.0
MC_SEED = 20261110
OUT_FILE = "robust_montecarlo_results.json"


def generate_draws():
    rng = np.random.default_rng(MC_SEED)
    return [{p: float(rng.uniform(-OFFSET_RANGE_NM, OFFSET_RANGE_NM)) for p in MC_PARAMS} for _ in range(N_DRAWS)]


if __name__ == "__main__":
    win, base_D, nstep = winner_baseline()
    try:
        results = json.load(open(OUT_FILE))
    except FileNotFoundError:
        results = {}
    print(f"=== robust Monte-Carlo at {DEG} deg, winner trial {win['trial']} (baseline D={base_D:.4f}, "
          f"nstep={nstep}): {N_DRAWS} draws over {MC_PARAMS}, {len(results)} already done ===", flush=True)

    for i, offsets in enumerate(generate_draws()):
        key = f"draw_{i:02d}"
        if key in results:
            continue
        v = dict(win['params'])
        for param, off in offsets.items():
            v[param] = v[param] + off * 0.001
        if not rc.is_feasible_robust(v, tan=rc.tan_deg(DEG)):
            results[key] = {"offsets_nm": offsets, "D": None, "infeasible": True}
            json.dump(results, open(OUT_FILE, 'w'), indent=2)
            print(f"{key}: INFEASIBLE, skipping", flush=True)
            continue
        t = time.time()
        try:
            D, wall, r = evaluate_design(v, nstep)
        except Exception as e:
            print(f"{key} FAILED: {e!r}", flush=True)
            continue
        results[key] = {"offsets_nm": offsets, "D": D, "D_s": r['D_s'], "D_p": r['D_p'],
                        "wall": wall, "seconds": time.time() - t}
        json.dump(results, open(OUT_FILE, 'w'), indent=2)
        print(key, results[key], flush=True)

    Ds = np.array([r['D'] for r in results.values() if r.get('D') is not None])
    if len(Ds):
        print(f"\n{len(Ds)}/{N_DRAWS} draws: min={Ds.min():.4f} max={Ds.max():.4f} mean={Ds.mean():.4f} "
              f"std={Ds.std():.4f}; mean delta {100 * (Ds.mean() / base_D - 1):+.1f}%")
    print("\n=== DONE ===")
