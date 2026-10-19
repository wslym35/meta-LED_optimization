#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
One-at-a-time (OAT) fabrication-tolerance sensitivity sweep for trial 394
(the current best design), rounded to the nearest nanometer (see
plot_trial394_nm_rounded_heatmap.py -- NM_ROUNDED_PARAMS there is the
baseline every perturbation here is relative to).

For each of the 11 free parameters, perturb it alone by {-5,-2,-1,+1,+2,+5}nm
(holding the other 10 at the nm-rounded baseline) and record the resulting
scalar Directivity (FoM_2d_symmetric, not the full heatmap -- cheaper, and
all we need for a sensitivity ranking) at Fourier-N=500/reciprocity-N=26/
n-workers=36, matching the top-10 validation's settings exactly.

66 evaluations (11 params x 6 offsets) + 1 baseline (0nm) = 67 total, at the
top-10 validation's measured ~48-49 min/evaluation -> ~54 hours estimated.
Given that length, this writes results incrementally to
sensitivity_trial394_oat_results.json AND resumes by skipping any (param,
offset) pair already present in that file on startup -- directly reusing
the lesson from the production run needing a checkpoint/resume mechanism
for a similarly long job (see CLAUDE.md).
"""

import json
import time

import symmetric_notch_dOpt as m
from plot_trial394_nm_rounded_heatmap import build_params, NM_ROUNDED_PARAMS

OFFSETS_NM = [-5, -2, -1, 1, 2, 5]
OUT_FILE = "sensitivity_trial394_oat_results.json"


def is_feasible(v):
    """Mirror symmetric_notch_dOpt.py's var_2d/constraints construction for
    ribbon-count=2, notch-count=2, min_trench_width=min_mesa_width=0.050 --
    cheap defensive check, not expected to ever trigger at these
    perturbation scales (max 5nm on ~130-900nm-scale dimensions)."""
    m2 = 0.025  # min_trench_width/2 == min_mesa_width/2 here
    p0, p1 = v['period-0'], v['period-1']
    for r in (0, 1):
        rc, rw = v[f'ribbon-centers-{r}'], v[f'ribbon-widths-{r}']
        if rw > 0.5 * p0 - m2:
            return False
        if rc - 0.5 * rw - (r / 2) * p0 < m2:
            return False
        if rc + 0.5 * rw - ((r + 1) / 2) * p0 > -m2:
            return False
    for n in (0, 1):
        nc, nw = v[f'notch-centers-{n}'], v[f'notch-widths-{n}']
        if nw > 0.5 * p1 - m2:
            return False
        if nc - 0.5 * nw - (n / 2) * p1 < m2:
            return False
        if nc + 0.5 * nw - ((n + 1) / 2) * p1 > -m2:
            return False
    return True


def load_results():
    try:
        with open(OUT_FILE) as f:
            return json.load(f)
    except FileNotFoundError:
        return {}


def save_results(results):
    with open(OUT_FILE, "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    results = load_results()
    print(f"=== OAT sensitivity sweep: {len(NM_ROUNDED_PARAMS)} params x {len(OFFSETS_NM)} offsets "
          f"+ baseline, resuming with {len(results)} already done ===")

    if "baseline" not in results:
        tic = time.time()
        p = build_params()
        D, QW_z = m.FoM_2d_symmetric(p)
        results["baseline"] = {"param": None, "offset_nm": 0, "D": float(D), "seconds": time.time() - tic}
        save_results(results)
        print("baseline:", results["baseline"])

    for param in NM_ROUNDED_PARAMS:
        for offset_nm in OFFSETS_NM:
            key = f"{param}_{offset_nm:+d}nm"
            if key in results:
                continue

            perturbed_value = NM_ROUNDED_PARAMS[param] + offset_nm * 0.001
            v = dict(NM_ROUNDED_PARAMS)
            v[param] = perturbed_value

            if not is_feasible(v):
                print(f"{key}: INFEASIBLE, skipping")
                results[key] = {"param": param, "offset_nm": offset_nm, "D": None, "infeasible": True}
                save_results(results)
                continue

            tic = time.time()
            p = build_params(overrides={param: perturbed_value})
            try:
                D, QW_z = m.FoM_2d_symmetric(p)
            except Exception as e:
                print(f"{key} FAILED: {e}")
                continue
            toc = time.time()

            row = {"param": param, "offset_nm": offset_nm, "D": float(D), "seconds": toc - tic}
            results[key] = row
            save_results(results)
            print(key, row)

    print("\n=== DONE ===")
    baseline_D = results["baseline"]["D"]
    print(f"baseline D = {baseline_D:.4f}")
    for param in NM_ROUNDED_PARAMS:
        deltas = [(o, results[f'{param}_{o:+d}nm'].get('D')) for o in OFFSETS_NM
                  if f'{param}_{o:+d}nm' in results and results[f'{param}_{o:+d}nm'].get('D') is not None]
        if deltas:
            worst = min(deltas, key=lambda t: t[1])
            print(f"{param:20s} worst: {worst[0]:+d}nm -> D={worst[1]:.4f} (delta={worst[1]-baseline_D:+.4f})")
