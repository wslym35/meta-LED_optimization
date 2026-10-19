#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Combined-tolerance Monte-Carlo sweep for trial 394 (the current best design),
following up the OAT sensitivity sweep (sensitivity_trial394_oat.py). The OAT
sweep perturbed each of the 11 free parameters ONE AT A TIME and found 5
parameters with the largest worst-case impact on directivity (see CLAUDE.md,
2026-09-20 OAT results): ribbon-widths-1, ribbon-widths-0, period-1,
period-0, and etched-GaN-thickness (user's choice, 2026-09-21 -- period-0
included despite ranking 7th in the OAT sweep, ahead of the 4th/5th-ranked
etched-GaN-thickness/notch-widths-1, at the user's discretion).

This sweep perturbs all 5 of those parameters SIMULTANEOUSLY per draw
(uniform random offset in [-5, +5] nm each, independently), holding the
other 6 parameters at the nm-rounded trial-394 baseline
(plot_trial394_nm_rounded_heatmap.NM_ROUNDED_PARAMS) -- this is what the OAT
sweep's one-at-a-time design cannot capture: whether simultaneous worst-case
(or best-case) shifts across multiple sensitive dimensions compound linearly
or interact.

20 draws at Fourier-N=500/reciprocity-N=26/n-workers=36 (same settings as
the OAT sweep) -> ~20 x 48-49min ~= 16.3hr estimated. Draws are generated
from a fixed seed (MC_SEED) so the full draw set is deterministic and
resuming (skip any draw index already in the results file) reproduces
exactly the same draws for already-completed indices.
"""

import json
import time

import numpy as np

import symmetric_notch_dOpt as m
from plot_trial394_nm_rounded_heatmap import build_params, NM_ROUNDED_PARAMS
from sensitivity_trial394_oat import is_feasible

MC_PARAMS = ['ribbon-widths-1', 'ribbon-widths-0', 'period-1', 'period-0', 'etched-GaN-thickness']
N_DRAWS = 20
OFFSET_RANGE_NM = 5.0
MC_SEED = 20260921
OUT_FILE = "sensitivity_trial394_montecarlo_results.json"


def load_results():
    try:
        with open(OUT_FILE) as f:
            return json.load(f)
    except FileNotFoundError:
        return {}


def save_results(results):
    with open(OUT_FILE, "w") as f:
        json.dump(results, f, indent=2)


def generate_draws():
    """Deterministic from MC_SEED: draws[i] is a dict {param: offset_nm} for
    draw i, independent of how many draws have already been computed."""
    rng = np.random.default_rng(MC_SEED)
    draws = []
    for _ in range(N_DRAWS):
        offsets = {p: float(rng.uniform(-OFFSET_RANGE_NM, OFFSET_RANGE_NM)) for p in MC_PARAMS}
        draws.append(offsets)
    return draws


if __name__ == "__main__":
    results = load_results()
    draws = generate_draws()
    print(f"=== Monte-Carlo combined-tolerance sweep: {N_DRAWS} draws over {MC_PARAMS}, "
          f"resuming with {len(results)} already done ===")

    for i, offsets_nm in enumerate(draws):
        key = f"draw_{i:02d}"
        if key in results:
            continue

        v = dict(NM_ROUNDED_PARAMS)
        overrides = {}
        for param, offset_nm in offsets_nm.items():
            perturbed_value = NM_ROUNDED_PARAMS[param] + offset_nm * 0.001
            v[param] = perturbed_value
            overrides[param] = perturbed_value

        if not is_feasible(v):
            print(f"{key}: INFEASIBLE ({offsets_nm}), skipping")
            results[key] = {"offsets_nm": offsets_nm, "D": None, "infeasible": True}
            save_results(results)
            continue

        tic = time.time()
        p = build_params(overrides=overrides)
        try:
            D, QW_z = m.FoM_2d_symmetric(p)
        except Exception as e:
            print(f"{key} FAILED: {e}")
            continue
        toc = time.time()

        row = {"offsets_nm": offsets_nm, "D": float(D), "seconds": toc - tic}
        results[key] = row
        save_results(results)
        print(key, row)

    print("\n=== DONE ===")
    Ds = [results[f"draw_{i:02d}"]["D"] for i in range(N_DRAWS)
          if f"draw_{i:02d}" in results and results[f"draw_{i:02d}"].get("D") is not None]
    if Ds:
        Ds_arr = np.array(Ds)
        print(f"{len(Ds)}/{N_DRAWS} draws succeeded")
        print(f"D: min={Ds_arr.min():.4f} max={Ds_arr.max():.4f} mean={Ds_arr.mean():.4f} std={Ds_arr.std():.4f}")
        worst_i = int(np.argmin(Ds_arr))
        worst_key = [f"draw_{i:02d}" for i in range(N_DRAWS)
                     if f"draw_{i:02d}" in results and results[f"draw_{i:02d}"].get("D") is not None][worst_i]
        print(f"worst draw: {worst_key} -> {results[worst_key]}")
