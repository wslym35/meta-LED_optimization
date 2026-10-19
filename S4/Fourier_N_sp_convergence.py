#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Stage 2 of the Lumerical-RCWA polarization-convergence investigation
(see nanonotches/KNOWN_ISSUE_polarization_convergence.md in the Lumerical
meta-LED_optimization project).

Cross-validates the Lumerical-side Fourier_N sweep (bare single ribbon,
no notches) against this project's S4 solver, tracking D_s and D_p
SEPARATELY (directivity.D_z_2d only returns the combined dual-pol value,
so this script calls emission_k_2d/QW_xy_2d directly instead, matching
D_z_2d's own normalization/apodization logic).

Structure mirrors the Lumerical-side test as closely as differing material
databases allow: single bare ribbon, 25% fill fraction, 540 nm period,
sapp/GaN/air stack, QW plane at 0.878 um from the sapp/GaN interface,
wavelength 480 nm. Materials use simple isotropic real indices (n_sapp =
1.77, n_GaN = 2.45) since this is a self-consistency / trend check, not an
absolute-value comparison -- the material dispersion doesn't need to match
Lumerical's "custom" models exactly for that purpose.
"""

import time
import json
import numpy as np
if not hasattr(np, "trapz"):  # np.trapz removed in numpy>=2.0, renamed to np.trapezoid
    np.trapz = np.trapezoid

import makeS4structure as makeS4
from directivity import QW_xy_2d, emission_k_2d, rms

NA = 1.3

params = {
    'wavelength': 0.480,
    'period': [0.540, 0.540],
    'layer-count': 3,
    'layer-names': ['sapp', 'GaN', 'air'],
    'layer-materials': ['sapp', 'GaN', 'vac'],
    'layer-thicknesses': [1.0, 0.996, 1.0],
    'layer-epsilons': [1.77**2, 2.45**2, 1.0],
    'layer-is-etched': [False, True, False],
    'ribbon-count': 1,
    'notch-count': 0,
    'ribbon-centers': [0.270],
    'ribbon-widths': [0.135],
    'target-k': (0, 0),
    'reciprocity-N': 4,  # matches the coarse k_mesh used on the Lumerical side
}

QW_z_range = [0.878]  # matches QW_fixed used on the Lumerical side (measured from sapp)


def D_s_and_D_p(Fourier_N):
    params['Fourier-N'] = Fourier_N
    sim = makeS4.struct_2d(params)

    n_measure = np.sqrt(np.real(params['layer-epsilons'][0]))
    k_inplane = np.linspace(-NA, +NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    QW_xy = QW_xy_2d(sim, params)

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
                if (np.sqrt(kx[r, c]**2 + ky[r, c]**2)) > NA:
                    row.append(1)
                else:
                    row.append(1 / np.cos(np.sqrt(kx[r, c]**2 + ky[r, c]**2) / n_measure * np.pi / 2))
            apod.append(row)
        apod = np.array(apod)
        I_kx_ky_z *= apod[:, :, None]

        I_target_z = I_kx_ky_z[np.where(kx_range == target_k[0])[0][0], np.where(ky_range == target_k[1])[0][0]]
        I_avg_z = np.trapz(np.trapz(I_kx_ky_z, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg_z *= np.size(I_kx_ky_z[:, :, 0]) / np.size(np.nonzero(I_kx_ky_z[:, :, 0])[0])
        D[pol] = (I_target_z / I_avg_z)[0]

    del sim
    return D['s'], D['p']


Fourier_N_range = [10, 20, 30, 40, 50, 70, 101, 150, 200, 300]

results = []
for N in Fourier_N_range:
    tic = time.time()
    try:
        D_s, D_p = D_s_and_D_p(N)
    except Exception as e:
        print(f"Fourier_N={N} FAILED: {e}")
        continue
    toc = time.time()
    row = {"Fourier_N": N, "D_s": float(D_s), "D_p": float(D_p), "D_s_minus_D_p": float(D_s - D_p), "seconds": toc - tic}
    results.append(row)
    print(row)
    with open("Fourier_N_sp_convergence_results.json", "w") as f:
        json.dump(results, f, indent=2)

print("\nFourier_N   D_s       D_p       D_s - D_p")
for row in results:
    print(f"{row['Fourier_N']:9d}   {row['D_s']:.4f}   {row['D_p']:.4f}   {row['D_s_minus_D_p']:+.4f}")
