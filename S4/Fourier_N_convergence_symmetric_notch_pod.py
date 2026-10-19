#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Extension of Fourier_N_convergence_symmetric_notch_mp.py's Fourier-N sweep to
higher N, now that Pod compute nodes (40 cores) are available instead of the
local 20-core machine. The local sweep (see
Fourier_N_convergence_symmetric_notch_mp_results.json) reached N=300 in ~93
min with 16 workers and found D_s-D_p oscillating in a +0.050 to +0.058 band
from N=200-300 -- plausibly converged, but not confirmed beyond N=300. This
sweep re-runs 250/300 (for cross-machine sanity-check against the local
numbers) and pushes to 350/400/450/500 to confirm the trend actually holds
rather than continuing to drift.

Same physical setup as the local sweep: symmetric-notch/50nm-mesa geometry,
reciprocity-N=26 (the real target mesh, not the earlier coarse-N=4 sweep
that turned out to be confounded by reciprocity-mesh error).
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
base_params['reciprocity-N'] = 26

QW_z_range = [base_params['QW-depth-fixed']]

Fourier_N_range = [250, 300, 350, 400, 450, 500]
N_WORKERS = 36  # Pod batch-partition node: 40 cores, leave a few for scheduler/OS overhead

OUT_FILE = "Fourier_N_convergence_symmetric_notch_pod_results.json"

if __name__ == "__main__":
    results = []
    print(f"=== Fourier-N sweep (Pod, extending to higher N) at reciprocity-N=26, {N_WORKERS} workers ===")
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
        with open(OUT_FILE, "w") as f:
            json.dump({"Fourier_N_sweep_at_reciprocity_N_26_pod": results}, f, indent=2)

    print("\nFourier_N   D_s       D_p       D_dual    D_s - D_p   seconds")
    for row in results:
        print(f"{row['Fourier_N']:9d}   {row['D_s']:.4f}   {row['D_p']:.4f}   {row['D_dual']:.4f}   {row['D_s_minus_D_p']:+.4f}   {row['seconds']:.1f}")
