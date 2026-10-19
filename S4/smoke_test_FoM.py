#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Runtime smoke test for a freshly built S4 extension -- confirms it can
actually solve a structure and produce a directivity number, not just
`import S4` cleanly. Deliberately fast (small Fourier-N, small
reciprocity-N) since this is a build-verification check, not a real
convergence-quality result.

Exercises both FoM_2d_symmetric code paths:
  1. serial (n-workers=1)          -- struct_2d_symmetric_notch + D_z_2d_symmetric
  2. multiprocessing (n-workers>1) -- D_z_2d_symmetric_mp, the path production
                                       optimization runs actually use

Run inside the target conda env, e.g.:
    conda activate S4-env
    python smoke_test_FoM.py
"""

import copy
import time

import symmetric_notch_dOpt as m

base_params = copy.deepcopy(m.params_2d)
base_params['period'] = [0.480, 0.480]
base_params['ribbon-centers'] = [0.240]
base_params['ribbon-widths'] = [0.300]
base_params['notch-centers'] = [0.240]
base_params['notch-widths'] = [0.150]
base_params['target-k'] = (0, 0)
base_params['Fourier-N'] = 20        # fast, not converged -- build check only
base_params['reciprocity-N'] = 4     # fast, not converged -- build check only

if __name__ == "__main__":
    print("=== S4 runtime smoke test ===")

    p_serial = copy.deepcopy(base_params)
    p_serial['n-workers'] = 1
    tic = time.time()
    D, z = m.FoM_2d_symmetric(p_serial)
    print(f"serial (n-workers=1):  D={D:.4f} @ QW depth {z}  ({time.time() - tic:.1f}s)")

    p_mp = copy.deepcopy(base_params)
    p_mp['n-workers'] = 4
    tic = time.time()
    D, z = m.FoM_2d_symmetric(p_mp)
    print(f"mp (n-workers=4):      D={D:.4f} @ QW depth {z}  ({time.time() - tic:.1f}s)")

    print("\nSmoke test passed: S4 solved a real structure and returned a directivity value.")
