#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Directivity heatmap (k_x vs k_y) for trial 394 (the current best design)
with all 11 free parameters rounded to the nearest nanometer -- a value you
could actually hand to a fab, unlike the raw full-precision CSV values used
in the earlier trial394_heatmap_*.png (Fourier-N=300).

This rounding is the SAME 3-decimal-place rounding D_opt_symmetric's
evaluate() already applies internally during production (see CLAUDE.md's
rounding-mismatch note, 2026-09-16) -- so this nm-rounded baseline is
actually a closer match to what production genuinely evaluated for trial 394
than the raw CSV values were.

Run at Fourier-N=500 (this design's family already validated cleanly at
N=500 during the top-10 pass, no Wood's-anomaly risk expected -- see
CLAUDE.md). This is also the baseline/reference point for the OAT
sensitivity sweep (sensitivity_trial394_oat.py) -- both use the identical
nm-rounded parameter set below.
"""

import copy

import symmetric_notch_dOpt as m

# Trial 394's raw CSV parameters, rounded to 3 decimals (nearest nm) -- see
# results/production_run_results/2026-09-15/D_opt_symmetric_production_results.csv
NM_ROUNDED_PARAMS = {
    'period-0': 0.880, 'period-1': 0.914,
    'ribbon-centers-0': 0.139, 'ribbon-widths-0': 0.134,
    'ribbon-centers-1': 0.553, 'ribbon-widths-1': 0.132,
    'notch-centers-0': 0.186, 'notch-widths-0': 0.199,
    'notch-centers-1': 0.653, 'notch-widths-1': 0.228,
    'etched-GaN-thickness': 0.865,
}


def build_params(overrides=None, Fourier_N=500, reciprocity_N=26):
    """Build a full params dict from symmetric_notch_dOpt.params_2d, using
    NM_ROUNDED_PARAMS with optional per-key overrides (for the sensitivity
    sweep's perturbed evaluations)."""
    v = dict(NM_ROUNDED_PARAMS)
    if overrides:
        v.update(overrides)

    p = copy.deepcopy(m.params_2d)
    p['Fourier-N'] = Fourier_N
    p['reciprocity-N'] = reciprocity_N
    # params_2d's baked-in default ('n-workers': 4) is tuned for a 20-core
    # local dev machine -- override for Pod's 40-core nodes. Matters for
    # FoM_2d_symmetric() (reads params['n-workers'] internally, e.g. used by
    # sensitivity_trial394_oat.py); plot_heatmap_2d_symmetric_multiQW_mp()
    # takes n_workers as an explicit call argument instead so isn't affected,
    # but setting it here too keeps this dict consistent. See CLAUDE.md,
    # bug found 2026-09-17: this caused sensitivity_trial394_oat.py's job
    # 481781 to run at 4 workers instead of 36 (~4.5x slower than intended).
    p['n-workers'] = 36
    p['period'] = [v['period-0'], v['period-1']]
    p['ribbon-centers'] = [v['ribbon-centers-0'], v['ribbon-centers-1']]
    p['ribbon-widths'] = [v['ribbon-widths-0'], v['ribbon-widths-1']]
    p['notch-centers'] = [v['notch-centers-0'], v['notch-centers-1']]
    p['notch-widths'] = [v['notch-widths-0'], v['notch-widths-1']]
    p['etched-GaN-thickness'] = v['etched-GaN-thickness']
    p['layer-thicknesses'][2] = p['etched-GaN-thickness']
    p['layer-thicknesses'][1] = p['total-GaN-thickness'] - p['etched-GaN-thickness']
    return p


if __name__ == "__main__":
    p = build_params()
    D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(
        p, n_workers=36, save_dir='.', label='trial394_nm_rounded_heatmap'
    )
    print(f"\ntrial 394 (nm-rounded): D_s={D['s']:.4f}  D_p={D['p']:.4f}  D_dual={D_dual:.4f}")
