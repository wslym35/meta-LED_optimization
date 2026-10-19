#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Re-run of Fourier_N_convergence_symmetric_notch.py's Fourier-N sweep, but at
the REAL target reciprocity-N=26 instead of the coarse reciprocity-N=4 used
there. That earlier sweep turned out to be confounded: the reciprocity-N
sweep run afterward (also at reciprocity-N=26) showed D_s-D_p = -0.116 at
Fourier-N=90, vs -0.577 from the Fourier-N sweep's reciprocity-N=4 mesh at
the same Fourier-N=90 -- a 5x difference, meaning the earlier Fourier-N table
was dominated by reciprocity-mesh error, not Fourier-order error, and can't
be trusted to answer the Fourier-N convergence question.

This uses D_z_2d_symmetric_mp (multiprocessing across the k-mesh, see
symmetric_notch_dOpt.py's "Parallelism note") to make a proper reciprocity-N=26
sweep tractable -- each point would otherwise take ~20-30+ minutes serially.
"""

import time
import json
import copy

import symmetric_notch_dOpt as m

base_params = copy.deepcopy(m.params_2d)
base_params['period'] = [0.480, 0.480]
base_params['ribbon-centers'] = [0.240]
base_params['ribbon-widths'] = [0.300]
base_params['notch-centers'] = [0.240]
base_params['notch-widths'] = [0.150]
base_params['target-k'] = (0, 0)
base_params['reciprocity-N'] = 26  # the real target value, not the coarse N=4 used previously

QW_z_range = [base_params['QW-depth-fixed']]

Fourier_N_range = [10, 20, 30, 50, 70, 90, 101, 150, 200, 250, 300]
N_WORKERS = 16  # nothing else competing for cores right now

if __name__ == "__main__":
    results = []
    print(f"=== Fourier-N sweep at reciprocity-N=26, {N_WORKERS} workers ===")
    for N in Fourier_N_range:
        p = copy.deepcopy(base_params)
        p['Fourier-N'] = N
        tic = time.time()
        try:
            D_s, D_p, D_dual = m.D_z_2d_symmetric_mp(p, QW_z_range, n_workers=N_WORKERS, return_components=True)
        except Exception as e:
            print(f"Fourier_N={N} FAILED: {e}")
            continue
        toc = time.time()
        row = {
            "Fourier_N": N,
            "D_s": float(D_s[0]), "D_p": float(D_p[0]), "D_dual": float(D_dual[0]),
            "D_s_minus_D_p": float(D_s[0] - D_p[0]),
            "seconds": toc - tic,
        }
        results.append(row)
        print(row)
        with open("Fourier_N_convergence_symmetric_notch_mp_results.json", "w") as f:
            json.dump({"Fourier_N_sweep_at_reciprocity_N_26": results}, f, indent=2)

    print("\nFourier_N   D_s       D_p       D_dual    D_s - D_p   seconds")
    for row in results:
        print(f"{row['Fourier_N']:9d}   {row['D_s']:.4f}   {row['D_p']:.4f}   {row['D_dual']:.4f}   {row['D_s_minus_D_p']:+.4f}   {row['seconds']:.1f}")
