#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Directivity heatmap (k_x vs k_y) for trial 394 (the current best design,
nm-rounded parameters -- see plot_trial394_nm_rounded_heatmap.py) but with
sloped (non-vertical) etch sidewalls instead of the perfectly vertical walls
every prior run of this design used.

Motivation: the SHG-from-Larrys sibling investigation
(measurements/SHG-from-Larrys/2026-10-02/) found that this project's GaN
etch process produces ribbons that are NOT vertical-walled -- 45-degree
tilted SEM cross-sections showed each sidewall moving ~50nm inward from the
open (top) surface down to the etch floor (base), i.e. ~2.3 degrees off
vertical. This script applies that same SEM-measured taper
(sidewall-wall=0.050um) to trial 394's etched-GaN+ITO block (treated as one
continuous etch, per struct_2d_symmetric_notch's new sloped-sidewall support)
to see whether it moves trial 394's directivity away from the vertical-wall
baseline (D_s=4.3088, D_p=3.9448, D_dual=7.8311 -- job 481780).

Same Fourier-N=500 / reciprocity-N=26 / n-workers=36 convention as the
vertical-wall baseline, for direct comparability.
"""

import symmetric_notch_dOpt as m
from plot_trial394_nm_rounded_heatmap import build_params

SIDEWALL_WALL = 0.050   # um, SEM-measured taper from SHG-from-Larrys/2026-10-02/
SIDEWALL_NSTEP = 8      # sub-layer slices across the etched-GaN thickness (ITO gets proportionally fewer)

if __name__ == "__main__":
    p = build_params()
    p['sidewall-wall'] = SIDEWALL_WALL
    p['sidewall-nstep'] = SIDEWALL_NSTEP
    D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(
        p, n_workers=36, save_dir='.', label='trial394_sloped_sidewall_heatmap'
    )
    print(f"\ntrial 394 (nm-rounded, sidewall-wall={SIDEWALL_WALL}um): "
          f"D_s={D['s']:.4f}  D_p={D['p']:.4f}  D_dual={D_dual:.4f}")
    print("Vertical-wall baseline (job 481780): D_s=4.3088  D_p=3.9448  D_dual=7.8311")
    print(f"Delta D_dual: {D_dual - 7.8311:+.4f} ({100*(D_dual - 7.8311)/7.8311:+.2f}%)")
