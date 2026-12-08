#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
One-at-a-time fabrication-tolerance sweep for the angle-robust winner, at the
CENTRAL robust angle (2.55 deg; user, 2026-11-10). Same scheme as
sensitivity_sloped_oat.py: each of the 11 parameters alone by
{-5,-2,-1,+1,+2,+5} nm at the validation settings (N=500, dz=0.865/16), wall
re-derived through the fixed angle, sub-layer count held at the winner's
baseline nstep, feasibility = 55 nm top outline + base trench >= 0 at 2.55 deg.
Baseline = the winner's own 2.55 deg validation entry.

--part i/n -> robust_oat_results_part{i}of{n}.json; --summary merges.
Resumable by key.
"""

import argparse
import glob
import json
import time

import sloped_common as sc
import robust_common as rc
from robust_winner_followup import load_winner

OFFSETS_NM = [-5, -2, -1, 1, 2, 5]
DEG = rc.CENTRAL_DEG
OUT_PREFIX = "robust_oat_results"


def winner_baseline():
    win, _ = load_winner()
    base = win['per_angle'][rc.deg_key(DEG)]
    return win, base['D_dual'], base['nstep']


def evaluate_design(v, nstep):
    r = rc.eval_angle(v, DEG, sc.N_VALIDATE, sc.DZ_VALIDATE, nstep=nstep)
    return r['D_dual'], r['wall'], r


def merged(prefix=OUT_PREFIX):
    rows = {}
    for f in sorted(glob.glob(f'{prefix}_part*.json')):
        rows.update(json.load(open(f)))
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', default='0/1')
    ap.add_argument('--summary', action='store_true')
    a = ap.parse_args()

    win, base_D, nstep = winner_baseline()
    names = sc.PARAM_NAMES

    if a.summary:
        res = merged()
        print(f"winner trial {win['trial']}, {DEG} deg baseline D={base_D:.4f}; {len(res)}/{len(names) * len(OFFSETS_NM)} done")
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
    out_file = f"{OUT_PREFIX}_part{i}of{n_parts}.json"
    try:
        results = json.load(open(out_file))
    except FileNotFoundError:
        results = {}

    pairs = [(n, o) for n in names for o in OFFSETS_NM][i::n_parts]
    print(f"=== robust OAT at {DEG} deg, winner trial {win['trial']} (baseline D={base_D:.4f}, nstep={nstep}), "
          f"part {i}/{n_parts}: {len(pairs)} evals, {len(results)} already done ===", flush=True)
    for param, off in pairs:
        key = f"{param}_{off:+d}nm"
        if key in results:
            continue
        v = dict(win['params'])
        v[param] = round(v[param] + off * 0.001, 6)
        if not rc.is_feasible_robust(v, tan=rc.tan_deg(DEG)):
            results[key] = {"param": param, "offset_nm": off, "D": None, "infeasible": True}
            json.dump(results, open(out_file, 'w'), indent=2)
            print(f"{key}: INFEASIBLE, skipping", flush=True)
            continue
        t = time.time()
        try:
            D, wall, r = evaluate_design(v, nstep)
        except Exception as e:
            print(f"{key} FAILED: {e!r}", flush=True)
            continue
        results[key] = {"param": param, "offset_nm": off, "D": D, "D_s": r['D_s'], "D_p": r['D_p'],
                        "wall": wall, "seconds": time.time() - t}
        json.dump(results, open(out_file, 'w'), indent=2)
        print(key, results[key], flush=True)
    print("\n=== DONE ===")
