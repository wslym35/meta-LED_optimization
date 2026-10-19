#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Time one (kx=0, ky=0, s-pol) RCWA solve for a given (Fourier-N, nstep) of the
sloped-sidewall convergence sweeps, to size sbatch --time before submitting
(same practice as time_single_kpoint_sloped.py). Usage:
    python time_single_kpoint_convergence.py N nstep [N nstep ...]
"""
import sys
import time

import symmetric_notch_dOpt as m
import directivity
from sloped_sidewall_convergence import make_params, n_sublayers

if __name__ == "__main__":
    args = [int(a) for a in sys.argv[1:]]
    for N, nstep in zip(args[0::2], args[1::2]):
        p = make_params(N, nstep)
        t0 = time.time()
        sim = m.struct_2d_symmetric_notch(p)
        QW_xy = m.QW_xy_2d_symmetric(sim, p)
        t1 = time.time()
        directivity.emission_k_2d(sim, p, QW_xy, p['QW-depths-fixed'], 0.0, 0.0, 's')
        t2 = time.time()
        n_pts = (p['reciprocity-N'] + 1) ** 2 * len(p['polarization'])
        print(f"N={N} nstep={nstep} sub-layers={n_sublayers(p)}: build {t1-t0:.1f}s, "
              f"point {t2-t1:.1f}s -> full mesh ~{n_pts*(t2-t1)/36/60:.0f} min at 36 workers", flush=True)
