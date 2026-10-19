#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Production Ax-driven optimization run for the symmetric-notch meta-LED
geometry: 2 ribbons, 2 shared notches (dogbone depth derived per-ribbon from
min-mesa-width), variable etch depth into a fixed-total 2.500um GaN stack
(uniform-GaN thickness derived), 3 fixed real QWs (2.200/2.209/2.219 um from
sapphire, weighted 0.22/0.33/0.45 -- furthest from sapphire weighted most),
period bounds up to 2.0*wavelength. See symmetric_notch_dOpt.py's var_2d /
params_2d / constraints for the full free-parameter list -- 11 free
variables, 12 constraints (confirmed with user 2026-09-08).

Two-stage Fourier-N plan (confirmed 2026-09-08, based on the Pod convergence
sweep + geometry-dependence check -- see CLAUDE.md):
  - THIS is the search-phase run: Fourier-N=300, reciprocity-N=26 (already
    validated). All 440 Sobol+BoTorch trials run at this setting.
  - After this completes, separately re-validate the top ~10 candidates by
    this run's Directivity ranking at Fourier-N=500 before trusting final
    absolute numbers (not part of this script).

Sizing (corrected 2026-09-08 after job 463488 was caught running at only
10/40 cores and cancelled after 1 trial): D_opt_symmetric's evaluate() calls
p.start() then immediately p.join() on each trial's subprocess before asking
Ax for the next one -- trials run STRICTLY SERIALLY, never concurrently,
regardless of Ax's max_parallelism setting (that setting only limits how
many candidates Ax is willing to have outstanding; it does nothing here since
this code never dispatches more than one trial at a time). The
sobol_max_parallelism=4/botorch_max_parallelism=4 args below are passed for
documentation purposes but are functionally inert given this. Since there is
no cross-trial concurrency to share cores with, each trial should just get
the WHOLE node: n-workers=36 (of Pod's 40 cores, leaving a few for OS/
scheduler overhead -- same sizing that worked well in the Fourier-N
convergence sweeps). ~8.4 min/trial x 440 trials =~61 hours total estimated.
multiprocessing.Process/Pool are single-node only (fork-based) -- this whole
run is confined to the one node the sbatch script requests.

Checkpointed via Ax's own save/load (see D_opt_symmetric's checkpoint_path/
resume args) -- safe to resubmit after any interruption (node failure,
SLURM time limit, preemption): just re-run this same script, RESUME=True
picks up from the last completed trial instead of starting over. This is
also why RESUME defaults to True even on what you expect to be a first run --
it's a no-op if CHECKPOINT_PATH doesn't exist yet.
"""

import copy
import numpy as np
import pandas as pd

import symmetric_notch_dOpt as m

CHECKPOINT_PATH = "D_opt_symmetric_production_checkpoint.json"
RESULTS_CSV = "D_opt_symmetric_production_results.csv"
RESUME = True

production_params = copy.deepcopy(m.params_2d)
production_params['Fourier-N'] = 300      # search-phase value -- validate top candidates at 500 separately, after this run
production_params['reciprocity-N'] = 26   # already validated (see CLAUDE.md), unchanged
production_params['n-workers'] = 36       # trials run serially (see note above) -- give each one the whole node

training_count = 10 * len(m.var_2d)   # 110
learning_count = 3 * training_count   # 330

if __name__ == "__main__":
    print(f"=== Production D_opt_symmetric: {training_count} Sobol + {learning_count} BoTorch = "
          f"{training_count + learning_count} total trials, Fourier-N={production_params['Fourier-N']}, "
          f"reciprocity-N={production_params['reciprocity-N']}, n-workers={production_params['n-workers']} ===")

    data, ax_client = m.D_opt_symmetric(
        m.dim, m.var_2d, production_params, m.constraints,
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
