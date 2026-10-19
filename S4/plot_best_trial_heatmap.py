#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Directivity heatmap (k_x vs k_y) for a single production-run trial, at
Fourier-N=300/reciprocity-N=26 (matching the search-phase setting, so the
result is directly comparable to that trial's reported search-phase D).

Uses symmetric_notch_dOpt.plot_heatmap_2d_symmetric_multiQW_mp, which (unlike
the older single-QW plot_at_QWz_2d_symmetric) weights across the fixed 3-QW
stack (2.200/2.209/2.219 um, weighted 0.22/0.33/0.45) the same way the
production FoM did, and uses the corrected apodization factor (fixed
2026-09-10).

Parameters are the CSV's raw (unrounded) values -- see CLAUDE.md's
rounding-mismatch note (2026-09-16): these are off by up to +/-0.0005 per
parameter from what evaluate() actually rounded-and-evaluated in production,
which is why a fresh re-evaluation doesn't land on the exact reported D.
Confirmed with the user this is an acceptable, understood gap.

TRIAL_TO_PLOT selects which candidate to render (both known top-10
candidates are embedded below; add more from
results/production_run_results/2026-09-15/D_opt_symmetric_production_results.csv
as needed).
"""

import copy

import symmetric_notch_dOpt as m

TRIAL_TO_PLOT = 394  # 2026-09-16: treated as the new best design after N=500 validation

CANDIDATE_PARAMS = {
    401: {  # original N=300 "best" (D=8.0996 as reported); N=500-validated: 7.9234
        'period-0': 0.8784678605459822, 'period-1': 0.9147585663307658,
        'ribbon-centers-0': 0.13912416884550338, 'ribbon-widths-0': 0.13442841157137136,
        'ribbon-centers-1': 0.5532510487227, 'ribbon-widths-1': 0.13237308532186684,
        'notch-centers-0': 0.18775198528438525, 'notch-widths-0': 0.19753886004462634,
        'notch-centers-1': 0.6510557145565585, 'notch-widths-1': 0.23223656515786967,
        'etched-GaN-thickness': 0.8663912706494115,
    },
    394: {  # new best design (D=7.9198 at N=300; N=500-validated: 7.9312, top of the N=500 ranking)
        'period-0': 0.8796746919952834, 'period-1': 0.9144450047117928,
        'ribbon-centers-0': 0.13941859037244175, 'ribbon-widths-0': 0.13431916340179317,
        'ribbon-centers-1': 0.5531892159150753, 'ribbon-widths-1': 0.13164736717849063,
        'notch-centers-0': 0.1861653537694703, 'notch-widths-0': 0.1991399095330582,
        'notch-centers-1': 0.6526517169836944, 'notch-widths-1': 0.22773818421188768,
        'etched-GaN-thickness': 0.8653848401232975,
    },
}

if __name__ == "__main__":
    p = copy.deepcopy(m.params_2d)
    p['Fourier-N'] = 300
    p['reciprocity-N'] = 26

    v = CANDIDATE_PARAMS[TRIAL_TO_PLOT]
    p['period'] = [v['period-0'], v['period-1']]
    p['ribbon-centers'] = [v['ribbon-centers-0'], v['ribbon-centers-1']]
    p['ribbon-widths'] = [v['ribbon-widths-0'], v['ribbon-widths-1']]
    p['notch-centers'] = [v['notch-centers-0'], v['notch-centers-1']]
    p['notch-widths'] = [v['notch-widths-0'], v['notch-widths-1']]
    p['etched-GaN-thickness'] = v['etched-GaN-thickness']
    p['layer-thicknesses'][2] = p['etched-GaN-thickness']
    p['layer-thicknesses'][1] = p['total-GaN-thickness'] - p['etched-GaN-thickness']

    D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(
        p, n_workers=36, save_dir='.', label=f'trial{TRIAL_TO_PLOT}_heatmap'
    )
    print(f"\ntrial {TRIAL_TO_PLOT}: D_s={D['s']:.4f}  D_p={D['p']:.4f}  D_dual={D_dual:.4f}")
