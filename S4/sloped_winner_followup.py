#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Follow-up evaluations for the sloped re-optimization winner (rank 1 by N=500
D_dual in validate_sloped_top12_N500_results.json -- user's rule, 2026-10-08).
All at Fourier-N=500, dz=0.865/16, Sanford, reciprocity-N=26, 36 workers,
each as a full multi-QW heatmap (PNGs + D_s/D_p/D_dual):

  --part heatmaps
      winner_2.3deg    winner at the nominal 2.3 deg taper (55 nm mesa)
      t394_2.3deg      trial 394 (nm-rounded, as-designed 50 nm mesa) at 2.3 deg
                       -- the new sloped baseline the winner is compared against
      t394_vertical    trial 394, vertical walls, Sanford (the 7.8311 reference
                       is Barker, so not directly comparable to Sanford numbers)
  --part slope
      winner at theta = 0 (vertical), 1.8, 2.05, 2.55, 2.8 deg
      (2.3 +- 0.5 and +- 0.25 deg; 2.3 itself is in 'heatmaps' / the validation)

Mesa width: the winner uses 55 nm, trial 394 its as-designed 50 nm -- note
this whenever they're compared. Resumable via OUT_FILE (one per part).
"""

import argparse
import json
import time

import numpy as np

import symmetric_notch_dOpt as m
import sloped_common as sc

VALIDATION_FILE = "validate_sloped_top12_N500_results.json"
TRIAL394 = {
    'period-0': 0.880, 'period-1': 0.914,
    'ribbon-centers-0': 0.139, 'ribbon-widths-0': 0.134,
    'ribbon-centers-1': 0.553, 'ribbon-widths-1': 0.132,
    'notch-centers-0': 0.186, 'notch-widths-0': 0.199,
    'notch-centers-1': 0.653, 'notch-widths-1': 0.228,
    'etched-GaN-thickness': 0.865,
}


def load_winner(validation_file=VALIDATION_FILE):
    res = json.load(open(validation_file))
    rows = sorted((r for k, r in res.items() if k.startswith('trial')), key=lambda r: -r['D_dual'])
    return rows[0], rows


def tan_deg(deg):
    return float(np.tan(np.radians(deg))) if deg else 0.0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', required=True, choices=['heatmaps', 'slope'])
    a = ap.parse_args()

    win, rows = load_winner()
    wv = win['params']
    print(f"winner: trial {win['trial']} N500 D_dual={win['D_dual']:.4f} (search rank {win['search_rank']})", flush=True)
    if len(rows) > 1 and rows[1]['D_dual'] > 0.99 * win['D_dual']:
        print(f"NOTE near-tie: trial {rows[1]['trial']} D_dual={rows[1]['D_dual']:.4f} within 1%", flush=True)

    if a.part == 'heatmaps':
        configs = {
            'winner_2.3deg': (wv, sc.SLOPE_TAN, sc.MIN_FEATURE),
            't394_2.3deg': (TRIAL394, sc.SLOPE_TAN, 0.050),
            't394_vertical': (TRIAL394, 0.0, 0.050),
        }
    else:
        configs = {f'winner_{d}deg': (wv, tan_deg(d), sc.MIN_FEATURE) for d in (0.0, 1.8, 2.05, 2.55, 2.8)}

    out_file = f"sloped_winner_followup_{a.part}_results.json"
    try:
        results = json.load(open(out_file))
    except FileNotFoundError:
        results = {}

    for key, (v, tan, mesa) in configs.items():
        if key in results:
            continue
        p = sc.build_sloped_params(v, sc.N_VALIDATE, sc.DZ_VALIDATE, tan=tan, min_mesa_width=mesa)
        t = time.time()
        D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(p, n_workers=p['n-workers'], save_dir='.',
                                                           label=f'sloped_{key}_trial{win["trial"]}' if key.startswith('winner') else f'sloped_{key}')
        results[key] = dict(D_s=float(D['s']), D_p=float(D['p']), D_dual=float(D_dual),
                            slope_deg=float(np.degrees(np.arctan(tan))), wall=p.get('sidewall-wall', 0.0),
                            nstep=p.get('sidewall-nstep') if tan else None, mesa=mesa,
                            trial=win['trial'] if key.startswith('winner') else 394,
                            params=v, seconds=time.time() - t)
        json.dump(results, open(out_file, 'w'), indent=2)
        print(key, results[key], flush=True)
    print("\n=== DONE ===")
