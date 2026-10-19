#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Directivity heatmap (k_x vs k_y) for "Larry's dual-pol optimized metasurface"
-- the single-QW, no-notch (plain 3-ribbon) design defined at dOpt.py lines
577-606. Older design, from the original dOpt.py/makeS4structure.py
framework that predates this project's symmetric-notch/multi-QW redesign
(2026-09-08) -- different wavelength (0.540 vs 0.480 um), different 3-layer
stack (sapp/GaN/air, no ITO), different material dispersion (540nm values,
not 480nm), single fixed QW depth (not the 3-QW weighted stack), plain
rectangular ribbons (notch-count=0, no notches at all).

Uses directivity.plot_at_QWz_2d_mp (new 2026-09-16, parallel port of
plot_at_QWz_2d for exactly this use case) -- the corrected apodization
factor (fixed 2026-09-10) applies here too, it's the same physical BFP
correction regardless of geometry/wavelength.

Fourier-N=90, matching dOpt.py's own original setting for this specific
design (its comment there notes "convergence_test(N=90) is 90% of
convergence_test(N=900)" for this design/wavelength combo). NOT 300 (this
project's setting for the notch designs) -- a first attempt at N=300
(2026-09-16, job 481737) timed out after 1hr: single-point timing showed
~18s/point (only ~44% slower than the notch design's ~12.4s/point at N=300,
which should total ~12min for the full mesh), so the stall is very likely a
handful of k-points near Wood's-anomaly-type resonances (period=wavelength=
0.540um in a thin, 0.996um, high-index-contrast film is a classic setup for
sharp guided-mode resonances) taking far longer than typical and stalling
pool.map() -- confirmed with the user, drop to N=90 rather than chase a
much longer time budget at N=300 for this side-comparison plot.
"""

import directivity as d

params_2d = {
    'Fourier-N': 90,
    'reciprocity-N': 26,
    'polarization': ['s', 'p'],
    'wavelength': 0.540,
    'layer-count': 3,
    'layer-names': ['sapp', 'GaN', 'air'],
    'layer-thicknesses': [0, 0.996, 0],
    'layer-materials': ['c-sapp', 'c-GaN', 'vac'],
    'layer-epsilons': [(
        (3.0726 + 0.073626j, 0, 0),
        (0, 3.0726 + 0.073626j, 0),
        (0, 0, 2.9890 + 0.069160j)
    ), (
        (2.4194 ** 2, 0, 0),
        (0, 2.4194 ** 2, 0),
        (0, 0, 2.3121 ** 2)
    ),
        1.00
    ],
    'layer-is-etched': [False, True, False],
    'QW-layer': 1,
    'ribbon-count': 3,
    'notch-count': 0,
    'target-k': (0, 0),
    'period': [0.540, 0.540],
    'ribbon-centers': [0.065, 0.215, 0.435],
    'ribbon-widths': [0.050, 0.070, 0.110],
    'notch-centers': [],
    'notch-widths': [],
    'notch-depths': [],
}
QW_depth = 0.996 - (0.120 + 0.003)  # measured from sapphire, per dOpt.py line 606

if __name__ == "__main__":
    D, D_dual = d.plot_at_QWz_2d_mp(
        params_2d, QW_depth, n_workers=36, save_dir='.', label='larry_ribbon_design_heatmap'
    )
    print(f"\nD_s={D['s']:.4f}  D_p={D['p']:.4f}  D_dual={D_dual:.4f}")
