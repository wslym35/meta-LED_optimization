#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Angle sweep of the angle-robust winner (rank 1 by the N=500 MEAN D_dual over
2.3/2.55/2.8 deg in the validate_robust_top12_N500 part files; user's rule,
near-ties < 1% flagged), at the validation settings (Fourier-N=500,
dz=0.865/16, Sanford, reciprocity-N 26), each as a full multi-QW heatmap:

  winner at 0 (vertical), 2.05, 2.55 (central-angle heatmap; also re-checks
  the validation value), 3.05, 3.3 deg
  2026-10 winner trial 428 at 3.05, 3.3 deg (it already has 0-2.8 deg)

2.3 / 2.8 deg for the winner come from the validation. Resumable via OUT_FILE.
Worker count = SLURM_CPUS_PER_TASK (capped at 36): runs on a partly used node.
"""

import json
import os
import time

import symmetric_notch_dOpt as m
import sloped_common as sc
import robust_common as rc
from validate_robust_top12_N500 import merged_validation

OUT_FILE = "robust_winner_followup_slope_results.json"
N_WORKERS = min(sc.N_WORKERS, int(os.environ.get('SLURM_CPUS_PER_TASK', sc.N_WORKERS)))
TRIAL428 = {'period-0': 0.793, 'period-1': 0.91, 'ribbon-centers-0': 0.103, 'ribbon-widths-0': 0.119,
            'ribbon-centers-1': 0.502, 'ribbon-widths-1': 0.11, 'notch-centers-0': 0.231, 'notch-widths-0': 0.276,
            'notch-centers-1': 0.688, 'notch-widths-1': 0.256, 'etched-GaN-thickness': 0.674}


def load_winner():
    rows = sorted((t for t in merged_validation().values() if t['mean'] is not None), key=lambda t: -t['mean'])
    return rows[0], rows


if __name__ == "__main__":
    win, rows = load_winner()
    print(f"winner: robust-search trial {win['trial']} N500 mean D_dual={win['mean']:.4f} "
          f"(search rank {win['search_rank']}); {len(rows)} validated", flush=True)
    for r in rows[1:]:
        if r['mean'] > 0.99 * win['mean']:
            print(f"NOTE near-tie: trial {r['trial']} mean={r['mean']:.4f} "
                  f"({100 * (r['mean'] / win['mean'] - 1):+.2f}%)", flush=True)

    configs = {f'winner_{d:g}deg': (win['params'], d) for d in (0.0, 2.05, 2.55, 3.05, 3.3)}
    configs.update({f't428_{d:g}deg': (TRIAL428, d) for d in (3.05, 3.3)})
    try:
        results = json.load(open(OUT_FILE))
    except FileNotFoundError:
        results = {}

    for key, (v, deg) in configs.items():
        if key in results:
            continue
        p = sc.build_sloped_params(v, sc.N_VALIDATE, sc.DZ_VALIDATE, tan=rc.tan_deg(deg))
        p['n-workers'] = N_WORKERS
        t = time.time()
        label = f'robust_{key}_trial{win["trial"]}' if key.startswith('winner') else f'robust_{key}'
        D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(p, n_workers=N_WORKERS, save_dir='.', label=label)
        results[key] = dict(D_s=float(D['s']), D_p=float(D['p']), D_dual=float(D_dual), slope_deg=deg,
                            wall=p.get('sidewall-wall', 0.0), nstep=p.get('sidewall-nstep') if deg else None,
                            trial=win['trial'] if key.startswith('winner') else 428, params=v,
                            seconds=time.time() - t)
        json.dump(results, open(OUT_FILE, 'w'), indent=2)
        print(key, results[key], flush=True)
    print("\n=== DONE ===")
