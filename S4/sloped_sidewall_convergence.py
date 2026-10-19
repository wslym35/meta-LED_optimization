#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convergence check of the staircase sloped-sidewall RCWA model (trial 394,
nm-rounded, fixed 2.3 deg taper) -- see struct_2d_symmetric_notch.

2026-10-07: switched from a fixed wall=0.050um (≈2.9° at trial 394, from SEMs of a
different device) to the trusted fixed angle SLOPE_DEG=2.3°: wall = tan(2.3°) x
(etched-GaN + ITO) = 0.0396um at trial 394. Results also use the corrected QW
emitter mask (symmetric_notch_dOpt.qw_sidewall_offset), so they are NOT
comparable to job 517349's 1.3827 (0.050um wall, old base-offset mask).

The taper is modeled as a stack of vertical-wall sub-layers ('sidewall-nstep'),
on top of the usual Fourier-N truncation. This driver sweeps those
discretizations (and S4's polygon DiscretizationResolution) to find out
whether the sloped model is converged at the settings planned for the
sloped re-optimization (results/production_run_results/2026-10-09/Claude_plan.md).

Usage: python sloped_sidewall_convergence.py --sweep {nstep,N,interaction,continuity,res,summary}

Each config runs the full multi-QW heatmap (same code path as
plot_trial394_sloped_sidewall_heatmap.py; before the 2026-10-07 angle/mask
changes, N=500/nstep=8 reproduced job 517349 exactly) and saves PNGs plus a
resumable JSON per sweep.
"""

import argparse
import glob
import json
import time

import numpy as np

import symmetric_notch_dOpt as m
from plot_trial394_nm_rounded_heatmap import build_params

SLOPE_DEG = 2.3  # fixed etch angle off vertical (user, 2026-10-07); wall derived per geometry
N_WORKERS = 36

# key -> overrides. Shared reference point (N=300, nstep=8, 2.3° wall, res=4)
# lives only in the nstep sweep; summary merges all result files.
SWEEPS = {
    'nstep': {f'N300_nstep{n}': dict(N=300, nstep=n) for n in (2, 4, 8, 16, 32)},
    'N': {f'N{N}_nstep8': dict(N=N, nstep=8) for N in (200, 400, 600)},
    'interaction': {f'N500_nstep{n}': dict(N=500, nstep=n) for n in (4, 16)},
    'continuity': {'N300_nstep8_wall0': dict(N=300, nstep=8, wall=0.0),
                   'N300_nstep8_wall0.005': dict(N=300, nstep=8, wall=0.005)},
    # Is the large small-wall drop (wall0 -> wall0.005) a staircase artifact? Rerun the
    # 5nm point at nstep=16 (nstep=8 value already in 'continuity').
    'continuity16': {'N300_nstep16_wall0.005': dict(N=300, nstep=16, wall=0.005)},
    'res': {'N300_nstep8_res8': dict(N=300, nstep=8, res=8)},
}


def n_sublayers(p):
    """Number of S4 sub-layers the etched run is sliced into (mirrors
    struct_2d_symmetric_notch's slicing rule)."""
    if p.get('sidewall-wall', 0.0) == 0.0:
        return None
    ts = [t for t, e in zip(p['layer-thicknesses'], p['layer-is-etched']) if e]
    target = ts[0] / p['sidewall-nstep']
    return sum(max(1, round(t / target)) for t in ts)


def make_params(N, nstep, wall=None, res=4):
    """wall=None -> fixed SLOPE_DEG angle across the etched-GaN+ITO block;
    an explicit wall (um) overrides it (continuity sweep)."""
    p = build_params(Fourier_N=N)
    p['n-workers'] = N_WORKERS  # params_2d default is a local 4; see CLAUDE.md 2026-09-17
    if wall is None:
        H = sum(t for t, e in zip(p['layer-thicknesses'], p['layer-is-etched']) if e)
        wall = float(np.tan(np.radians(SLOPE_DEG)) * H)
    p['sidewall-wall'] = wall
    p['sidewall-nstep'] = nstep
    p['discretization-resolution'] = res
    return p


def summary():
    rows = {}
    for f in sorted(glob.glob('sloped_convergence_*_results.json')):
        rows.update(json.load(open(f)))
    print(f"{'config':26s} {'N':>4s} {'nstep':>5s} {'layers':>6s} {'wall':>6s} {'res':>3s}  {'D_s':>8s} {'D_p':>8s} {'D_dual':>8s} {'sec':>8s}")
    for k, r in sorted(rows.items(), key=lambda kv: (kv[1]['wall'], kv[1]['res'], kv[1]['N'], kv[1]['nstep'])):
        print(f"{k:26s} {r['N']:4d} {r['nstep']:5d} {str(r['layers']):>6s} {r['wall']:6.3f} {r['res']:3d}  "
              f"{r['D_s']:8.4f} {r['D_p']:8.4f} {r['D_dual']:8.4f} {r['seconds']:8.0f}")
    print("\nOld reference (job 517349; wall0.05 ≈2.9°, OLD base-offset QW mask -- not comparable): N500 nstep8 D_dual=1.3827")
    print("Reference vertical (job 481780): N500 D_s=4.3088 D_p=3.9448 D_dual=7.8311")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument('--sweep', required=True, choices=list(SWEEPS) + ['summary'])
    ap.add_argument('--N-override', type=int, default=None, help='testing only: replace Fourier-N')
    ap.add_argument('--recip-override', type=int, default=None, help='testing only: replace reciprocity-N')
    ap.add_argument('--workers', type=int, default=N_WORKERS)
    ap.add_argument('--out-suffix', default='')
    a = ap.parse_args()

    if a.sweep == 'summary':
        summary()
        raise SystemExit

    out_file = f"sloped_convergence_{a.sweep}{a.out_suffix}_results.json"
    try:
        results = json.load(open(out_file))
    except FileNotFoundError:
        results = {}

    configs = SWEEPS[a.sweep]
    print(f"=== sloped-sidewall convergence '{a.sweep}': {len(configs)} configs, {len(results)} already done ===", flush=True)
    for key, c in configs.items():
        if key in results:
            continue
        N = a.N_override or c['N']
        p = make_params(N, c['nstep'], c.get('wall'), c.get('res', 4))
        if a.recip_override:
            p['reciprocity-N'] = a.recip_override
        nl = n_sublayers(p)
        print(f"\n--- {key}: N={N} nstep={c['nstep']} S4 etched sub-layers={nl} ---", flush=True)
        tic = time.time()
        D, D_dual = m.plot_heatmap_2d_symmetric_multiQW_mp(
            p, n_workers=a.workers, save_dir='.', label=f'sloped_convergence_{key}{a.out_suffix}')
        results[key] = dict(N=N, nstep=c['nstep'], layers=nl, wall=p['sidewall-wall'], res=c.get('res', 4),
                            D_s=float(D['s']), D_p=float(D['p']), D_dual=float(D_dual),
                            seconds=time.time() - tic)
        json.dump(results, open(out_file, 'w'), indent=2)
        print(key, results[key], flush=True)
    print("\n=== DONE ===")
