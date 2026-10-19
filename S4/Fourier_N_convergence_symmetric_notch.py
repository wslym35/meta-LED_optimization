#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convergence check for the symmetric-notch geometry in symmetric_notch_dOpt.py,
run before committing to Fourier-N=90 / reciprocity-N=26 for the optimization.

Unlike Fourier_N_sp_convergence.py (bare single ribbon, no notches), this uses
the ACTUAL fixed layer stack from symmetric_notch_dOpt.params_2d (sapp/GaN 2.5um/
ITO 0.12um/air @ 480nm) and a representative symmetric-notch geometry with the
same 50 nm min-mesa-width bilateral cut planned for the real optimization --
notches introduce finer features (the 50 nm mesa bridge) than a bare ribbon,
so bare-ribbon convergence behavior doesn't necessarily transfer.

Two sweeps:
  1. Fourier-N sweep at coarse reciprocity-N=4 (fast), tracking D_s, D_p, D_dual
     separately -- same approach as Fourier_N_sp_convergence.py.
  2. reciprocity-N sweep at a fixed Fourier-N, to check angular-mesh convergence
     independently of the Fourier-order convergence.
"""

import time
import json
import copy
import numpy as np
if not hasattr(np, "trapz"):  # np.trapz removed in numpy>=2.0, renamed to np.trapezoid
    np.trapz = np.trapezoid

import symmetric_notch_dOpt as m
from directivity import emission_k_2d

NA = 1.3

# Representative symmetric-notch geometry: same fixed layer stack as the
# planned optimization, with a plausible mid-range notch/ribbon geometry
# (same one used for the earlier structure sanity check).
base_params = copy.deepcopy(m.params_2d)
base_params['period'] = [0.480, 0.480]
base_params['ribbon-centers'] = [0.240]
base_params['ribbon-widths'] = [0.300]
base_params['notch-centers'] = [0.240]
base_params['notch-widths'] = [0.150]
base_params['target-k'] = (0, 0)

QW_z_range = [base_params['QW-depth-fixed']]


def D_s_p_dual(params):
    sim = m.struct_2d_symmetric_notch(params)

    n_measure = np.sqrt(np.real(m.directivity.rms(
        params['layer-epsilons'][0][0][0],
        params['layer-epsilons'][0][1][1],
        params['layer-epsilons'][0][2][2],
    )))
    k_inplane = np.linspace(-NA, +NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    QW_xy = m.QW_xy_2d_symmetric(sim, params)

    D = {}
    for pol in ['s', 'p']:
        I_kx_ky_z = []
        for r in range(len(kx_range)):
            row = []
            for c in range(len(ky_range)):
                row.append(emission_k_2d(sim, params, QW_xy, QW_z_range, kx[r, c], ky[r, c], pol))
            I_kx_ky_z.append(row)
        I_kx_ky_z = np.array(I_kx_ky_z)

        apod = []
        for r in range(len(kx_range)):
            row = []
            for c in range(len(ky_range)):
                if (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2)) > NA:
                    row.append(1)
                else:
                    row.append(1 / np.cos(np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2) / n_measure * np.pi / 2))
            apod.append(row)
        apod = np.array(apod)
        I_kx_ky_z *= apod[:, :, None]

        I_target_z = I_kx_ky_z[np.where(kx_range == target_k[0])[0][0], np.where(ky_range == target_k[1])[0][0]]
        I_avg_z = np.trapz(np.trapz(I_kx_ky_z, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg_z *= np.size(I_kx_ky_z[:, :, 0]) / np.size(np.nonzero(I_kx_ky_z[:, :, 0])[0])
        D[pol] = (I_target_z / I_avg_z)[0]

    del sim
    D_dual = D['s'] + D['p'] - abs(D['s'] - D['p'])
    return D['s'], D['p'], D_dual


# =============================================================================
# Sweep 1: Fourier-N convergence at coarse reciprocity-N
# =============================================================================
Fourier_N_range = [10, 20, 30, 50, 70, 90, 101, 150, 200]
coarse_reciprocity_N = 4

results_FourierN = []
print(f"=== Fourier-N sweep (reciprocity-N={coarse_reciprocity_N}) ===")
for N in Fourier_N_range:
    p = copy.deepcopy(base_params)
    p['Fourier-N'] = N
    p['reciprocity-N'] = coarse_reciprocity_N
    tic = time.time()
    try:
        D_s, D_p, D_dual = D_s_p_dual(p)
    except Exception as e:
        print(f"Fourier_N={N} FAILED: {e}")
        continue
    toc = time.time()
    row = {"Fourier_N": N, "D_s": float(D_s), "D_p": float(D_p), "D_dual": float(D_dual), "D_s_minus_D_p": float(D_s - D_p), "seconds": toc - tic}
    results_FourierN.append(row)
    print(row)
    with open("Fourier_N_convergence_symmetric_notch_results.json", "w") as f:
        json.dump({"Fourier_N_sweep": results_FourierN}, f, indent=2)

print("\nFourier_N   D_s       D_p       D_dual    D_s - D_p   seconds")
for row in results_FourierN:
    print(f"{row['Fourier_N']:9d}   {row['D_s']:.4f}   {row['D_p']:.4f}   {row['D_dual']:.4f}   {row['D_s_minus_D_p']:+.4f}   {row['seconds']:.1f}")


# =============================================================================
# Sweep 2: reciprocity-N convergence at a fixed Fourier-N (=90, the planned value)
# =============================================================================
fixed_Fourier_N = 90
reciprocity_N_range = [10, 16, 20, 26, 32]

results_reciprocityN = []
print(f"\n=== reciprocity-N sweep (Fourier-N={fixed_Fourier_N}) ===")
for rN in reciprocity_N_range:
    p = copy.deepcopy(base_params)
    p['Fourier-N'] = fixed_Fourier_N
    p['reciprocity-N'] = rN
    tic = time.time()
    try:
        D_s, D_p, D_dual = D_s_p_dual(p)
    except Exception as e:
        print(f"reciprocity_N={rN} FAILED: {e}")
        continue
    toc = time.time()
    row = {"reciprocity_N": rN, "D_s": float(D_s), "D_p": float(D_p), "D_dual": float(D_dual), "D_s_minus_D_p": float(D_s - D_p), "seconds": toc - tic}
    results_reciprocityN.append(row)
    print(row)
    with open("Fourier_N_convergence_symmetric_notch_results.json", "w") as f:
        json.dump({"Fourier_N_sweep": results_FourierN, "reciprocity_N_sweep": results_reciprocityN}, f, indent=2)

print("\nreciprocity_N   D_s       D_p       D_dual    D_s - D_p   seconds")
for row in results_reciprocityN:
    print(f"{row['reciprocity_N']:13d}   {row['D_s']:.4f}   {row['D_p']:.4f}   {row['D_dual']:.4f}   {row['D_s_minus_D_p']:+.4f}   {row['seconds']:.1f}")
