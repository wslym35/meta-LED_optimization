#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hand-time a single (kx=0, ky=0, pol='s') RCWA solve for trial 394's
nm-rounded geometry with sloped sidewalls, at the real Fourier-N=500 /
reciprocity-N=26 settings -- the sloped structure has ~11 S4 layers for the
etched block instead of 2 (vertical-wall case), so it will be slower than
the ~48-49 min/full-mesh-point-average baseline. Run this on a Pod batch
node (same node type as the real job) BEFORE sizing the sbatch --time
budget for plot_trial394_sloped_sidewall_heatmap.sbatch -- same practice as
the Wood's-anomaly-point timing check in CLAUDE.md, rather than assuming.
"""

import time

import symmetric_notch_dOpt as m
import directivity
from plot_trial394_nm_rounded_heatmap import build_params
from plot_trial394_sloped_sidewall_heatmap import SIDEWALL_WALL, SIDEWALL_NSTEP

if __name__ == "__main__":
    p = build_params()
    p['sidewall-wall'] = SIDEWALL_WALL
    p['sidewall-nstep'] = SIDEWALL_NSTEP

    t0 = time.time()
    sim = m.struct_2d_symmetric_notch(p)
    t1 = time.time()
    print(f"struct_2d_symmetric_notch build time: {t1 - t0:.2f}s")

    QW_xy = m.QW_xy_2d_symmetric(sim, p)
    t2 = time.time()
    print(f"QW_xy_2d_symmetric time: {t2 - t1:.2f}s")

    I = directivity.emission_k_2d(sim, p, QW_xy, p['QW-depths-fixed'], 0.0, 0.0, 's')
    t3 = time.time()
    print(f"Single (kx=0,ky=0,s-pol) emission_k_2d solve time: {t3 - t2:.2f}s")
    print(f"I = {I}")

    reciprocity_N = p['reciprocity-N']
    # D_z_2d_symmetric's kx/ky grids are np.linspace(-NA,+NA,reciprocity-N) plus
    # one inserted target_k point each -> (reciprocity-N+1)^2 points per pol
    # (matches the "1458-point mesh" convention noted elsewhere for N=26, 2 pols)
    n_kpoints = (reciprocity_N + 1) ** 2 * len(p['polarization'])
    print(f"\nRough full-mesh size estimate: ~{n_kpoints} (kx,ky,pol) points")
    print(f"At {t3 - t2:.1f}s/point serial, / 36 workers: "
          f"~{n_kpoints * (t3 - t2) / 36 / 60:.1f} min wall time (rough, ignores per-point variation)")
