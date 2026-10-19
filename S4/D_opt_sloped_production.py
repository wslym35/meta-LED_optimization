#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Sloped-sidewall re-optimization (2026-10; plan:
results/production_run_results/2026-10-09/Claude_plan.md). Same 11-variable,
2-ribbon/2-notch, 3-fixed-QW problem as D_opt_symmetric_production.py, but
every trial is built with:
  - a fixed 2.3 deg etch taper (wall = tan * (etched-GaN + ITO), derived per
    trial by apply_sidewall_derivations in D_opt_symmetric's evaluate()),
    sliced at a fixed sub-layer thickness dz = 0.865/8 um (Gate A: nstep=8
    converged at trial 394's etch depth)
  - Sanford 2003 GaN indices (Gate B, user 2026-10-08)
  - 55 nm minimum feature size (trench + fixed mesa) on the drawn top outline,
    plus base-footprint constraints (base trench >= 0) -- sloped_common.search_space()
  - Fourier-N=300, reciprocity-N=26, n-workers=36 (trials run serially, so
    each gets the whole node -- see CLAUDE.md)
Clean Sobol -> BoTorch start (110 + 330 trials), no seeding from the
vertical-wall run. NEW checkpoint/CSV names -- must never resume the
vertical-wall D_opt_symmetric_production_checkpoint.json.

Checkpointed after every trial; RESUME=True picks up where an interrupted
job left off (a no-op on the first run).
"""

import pandas as pd

import symmetric_notch_dOpt as m
import sloped_common as sc

CHECKPOINT_PATH = "D_opt_sloped_production_checkpoint.json"
RESULTS_CSV = "D_opt_sloped_production_results.csv"
RESUME = True

variables, constraints = sc.search_space()
production_params = sc.base_params(sc.N_SEARCH, sc.DZ_SEARCH)

training_count = 10 * len(variables)  # 110
learning_count = 3 * training_count   # 330

if __name__ == "__main__":
    print(f"=== Sloped D_opt_symmetric: {training_count} Sobol + {learning_count} BoTorch = "
          f"{training_count + learning_count} total trials, Fourier-N={production_params['Fourier-N']}, "
          f"reciprocity-N={production_params['reciprocity-N']}, n-workers={production_params['n-workers']}, "
          f"slope={sc.SLOPE_DEG} deg, dz={sc.DZ_SEARCH:.6f} um, GaN={sc.GAN_INDEX_SET}, "
          f"min feature={sc.MIN_FEATURE} um, {len(constraints)} constraints ===", flush=True)

    data, ax_client = m.D_opt_symmetric(
        m.dim, variables, production_params, constraints,
        (training_count, learning_count),
        sobol_max_parallelism=4, botorch_max_parallelism=4,
        checkpoint_path=CHECKPOINT_PATH, resume=RESUME,
    )

    if data.shape[0] > 1:
        pd.DataFrame(data[1:], columns=data[0]).to_csv(RESULTS_CSV, index=False)
        print(f"\nWrote {data.shape[0] - 1} new trial records to {RESULTS_CSV}")
    else:
        print("\nNo new trials completed this invocation (checkpoint already had every trial).")

    print("\n=== DONE ===")
    best_input, best_output = ax_client.get_best_parameters()
    print("Best parameters:", best_input)
    print("Best objective:", best_output)
