#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Geometry-dependence check for the Fourier-N convergence lag found in
Fourier_N_convergence_symmetric_notch_pod.py (baseline notch-width=0.150:
D_s-D_p climbed from +0.0577 at N=300 to +0.1295 at N=500, a +0.0718 delta,
with no clean plateau -- driven, we suspect, by slow Fourier convergence at
the notch's sharp rectangular corners).

If that convergence lag is roughly geometry-independent, the N=300->500
delta here (at a much thinner, sharper-relative-to-period notch) should be
similar in size to the baseline's +0.0718. If it's much larger, the lag is
geometry-dependent and a cheap-N Ax search could systematically mislead the
optimizer about which candidate geometries are actually best (since Ax
searches over notch-width/ribbon-width directly).

Only 2 points (N=300, N=500) -- this is a quick stress test, not a full
re-sweep.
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
base_params['notch-widths'] = [0.070]  # baseline was 0.150 -- much thinner, sharper feature relative to period
base_params['target-k'] = (0, 0)
base_params['reciprocity-N'] = 26

QW_z_range = [base_params['QW-depth-fixed']]

Fourier_N_range = [300, 500]
N_WORKERS = 36

OUT_FILE = "Fourier_N_convergence_symmetric_notch_pod_geom_check_results.json"

if __name__ == "__main__":
    results = []
    print(f"=== Geometry-dependence check: notch-width=0.070 (vs baseline 0.150), N={Fourier_N_range}, {N_WORKERS} workers ===")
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
            json.dump({"notch_width": 0.070, "Fourier_N_geom_check": results}, f, indent=2)

    if len(results) == 2:
        delta = results[1]["D_s_minus_D_p"] - results[0]["D_s_minus_D_p"]
        print(f"\nnotch-width=0.070: N=300->500 delta = {delta:+.4f}  (baseline notch-width=0.150 delta was +0.0718)")
