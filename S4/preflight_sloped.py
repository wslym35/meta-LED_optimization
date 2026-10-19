#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pre-flight checks for the sloped re-optimization (Claude_plan.md,
"Pre-flight verification"). Usage:

  python preflight_sloped.py regress [--module-dir DIR]
      Prints repr() of FoM D for trial 394 at tiny N, (a) vertical walls with
      no new keys set, (b) sloped at an explicit wall/nstep (Barker). Run once
      with the pre-change module (--module-dir pointing at a copy) and once
      with the new one; outputs must match bit-for-bit. (c) new module only:
      the same sloped point via 'sidewall-tan'/'sidewall-dz' (must equal (b)).
  python preflight_sloped.py gatea
      Trial 394 (50 nm mesa), 2.3 deg via sidewall-tan, Sanford, N=300,
      dz=0.865/8 -> must reproduce Gate A's Sanford N300 nstep8 D_dual=1.4532.
  python preflight_sloped.py feasibility
      2000 Ax Sobol draws under the full sloped constraint list; base-footprint
      asserts; trial 394 / old top-10 vs the new limits; structure+mask build
      for a sample; tiny-N FoM for a few draws incl. the extreme etch depths.
  python preflight_sloped.py closure
      Notch narrower than 2*wall (pinches shut at the base) at tiny N.
  python preflight_sloped.py timing
      One (0,0,s) k-point at N=300, search dz, etched=1.10 (worst case) and 0.865.
"""

import argparse
import json
import sys
import time

ap = argparse.ArgumentParser()
ap.add_argument('check')
ap.add_argument('--module-dir', default=None)
ap.add_argument('--workers', type=int, default=36)
a = ap.parse_args()
if a.module_dir:
    sys.path.insert(0, a.module_dir)

import numpy as np
import symmetric_notch_dOpt as m
print('module:', m.__file__, flush=True)

TRIAL394 = {
    'period-0': 0.880, 'period-1': 0.914,
    'ribbon-centers-0': 0.139, 'ribbon-widths-0': 0.134,
    'ribbon-centers-1': 0.553, 'ribbon-widths-1': 0.132,
    'notch-centers-0': 0.186, 'notch-widths-0': 0.199,
    'notch-centers-1': 0.653, 'notch-widths-1': 0.228,
    'etched-GaN-thickness': 0.865,
}


def legacy_params(v, N, recip):
    """Same construction as plot_trial394_nm_rounded_heatmap.build_params,
    using only keys the pre-change module understands."""
    import copy
    p = copy.deepcopy(m.params_2d)
    p['Fourier-N'] = N
    p['reciprocity-N'] = recip
    p['n-workers'] = a.workers
    p['period'] = [v['period-0'], v['period-1']]
    p['ribbon-centers'] = [v['ribbon-centers-0'], v['ribbon-centers-1']]
    p['ribbon-widths'] = [v['ribbon-widths-0'], v['ribbon-widths-1']]
    p['notch-centers'] = [v['notch-centers-0'], v['notch-centers-1']]
    p['notch-widths'] = [v['notch-widths-0'], v['notch-widths-1']]
    p['etched-GaN-thickness'] = v['etched-GaN-thickness']
    p['layer-thicknesses'][2] = p['etched-GaN-thickness']
    p['layer-thicknesses'][1] = p['total-GaN-thickness'] - p['etched-GaN-thickness']
    return p


def fom(p):
    D, _ = m.FoM_2d_symmetric(p)
    return D


if a.check == 'regress':
    N, R = 60, 6
    p = legacy_params(TRIAL394, N, R)
    print('REGRESS vertical D =', repr(fom(p)), flush=True)
    tan = float(np.tan(np.radians(2.3)))
    p = legacy_params(TRIAL394, N, R)
    p['sidewall-wall'] = tan * (0.865 + 0.120)
    p['sidewall-nstep'] = 8
    print('REGRESS sloped-explicit D =', repr(fom(p)), 'wall', repr(p['sidewall-wall']), flush=True)
    if hasattr(m, 'apply_sidewall_derivations'):
        p = legacy_params(TRIAL394, N, R)
        p['sidewall-tan'] = tan
        p['sidewall-dz'] = 0.865 / 8
        m.apply_sidewall_derivations(p)
        print('NEW sloped-via-tan D =', repr(fom(p)), 'wall', repr(p['sidewall-wall']), 'nstep', p['sidewall-nstep'], flush=True)

elif a.check == 'gatea':
    import sloped_common as sc
    p = sc.build_sloped_params(TRIAL394, 300, sc.DZ_SEARCH, min_mesa_width=0.050)
    print(f"wall={p['sidewall-wall']:.6f} nstep={p['sidewall-nstep']} gan={p['gan-index-set']} eps_GaN={p['layer-epsilons'][2]}", flush=True)
    t = time.time()
    D_s, D_p, D_dual = m.D_z_2d_symmetric_mp(p, p['QW-depths-fixed'], n_workers=a.workers, return_components=True)
    w = np.array(p['QW-relative-intensities'])
    print(f"GATEA D_s={np.dot(D_s, w):.4f} D_p={np.dot(D_p, w):.4f} D_dual={np.dot(D_dual, w):.4f} "
          f"(Gate A Sanford N300 nstep8: 1.4532) [{time.time() - t:.0f}s]", flush=True)

elif a.check == 'feasibility':
    import sloped_common as sc
    from ax.service.ax_client import AxClient, ObjectiveProperties
    from ax.modelbridge.registry import Models

    var, cons = sc.search_space()
    print(f'{len(var)} variables, {len(cons)} constraints:')
    for c in cons:
        print('  ', c)
    ax_client = AxClient()
    ax_client.create_experiment(name='feas', parameters=var,
                                objectives={'D': ObjectiveProperties(minimize=False)},
                                parameter_constraints=cons)
    sobol = Models.SOBOL(search_space=ax_client.experiment.search_space, seed=7,
                         fallback_to_sample_polytope=True)
    t = time.time()
    gr = sobol.gen(n=2000, model_gen_options={'max_rs_draws': 1.1e7})
    draws = [arm.parameters for arm in gr.arms]
    print(f'{len(draws)} Sobol draws in {time.time() - t:.0f}s', flush=True)

    bad = 0
    etch = []
    for v in draws:
        wall = sc.SLOPE_TAN * (v['etched-GaN-thickness'] + 0.120)
        p0 = v['period-0']
        L0 = v['ribbon-centers-0'] - v['ribbon-widths-0'] / 2 - wall
        R0 = v['ribbon-centers-0'] + v['ribbon-widths-0'] / 2 + wall
        L1 = v['ribbon-centers-1'] - v['ribbon-widths-1'] / 2 - wall
        R1 = v['ribbon-centers-1'] + v['ribbon-widths-1'] / 2 + wall
        ok = (L0 >= -1e-9) and (R0 <= L1 + 1e-9) and (R1 <= p0 + 1e-9) and (L1 - R0 >= -1e-9)
        ok = ok and sc.is_feasible_sloped(v)
        tops = [v['ribbon-centers-0'] - v['ribbon-widths-0'] / 2, (v['ribbon-centers-1'] - v['ribbon-widths-1'] / 2) - (v['ribbon-centers-0'] + v['ribbon-widths-0'] / 2),
                p0 - (v['ribbon-centers-1'] + v['ribbon-widths-1'] / 2)]
        ok = ok and min(tops) >= sc.MIN_FEATURE / 2 - 1e-9 and min(v['notch-widths-0'], v['notch-widths-1']) >= sc.MIN_FEATURE - 1e-9
        bad += not ok
        etch.append(v['etched-GaN-thickness'])
    print(f'FEAS base-footprint/limits violations: {bad}/{len(draws)}; etched range {min(etch):.3f}-{max(etch):.3f}', flush=True)

    print('FEAS trial 394 under 55nm + sloped limits:', sc.is_feasible_sloped(TRIAL394))
    import validate_top10_N500 as vt
    n_inf = 0
    for c in vt.candidates:
        f = sc.is_feasible_sloped(c['params'])
        n_inf += not f
        print(f"   old top-10 trial {c['trial']}: feasible={f}")
    print(f'FEAS old top-10 infeasible under new limits: {n_inf}/{len(vt.candidates)}', flush=True)

    # Structure + emitter mask build for a sample (no solve)
    rng = np.random.default_rng(0)
    idx = rng.choice(len(draws), 200, replace=False)
    empty = 0
    nsteps = []
    for i in idx:
        p = sc.build_sloped_params(draws[i], 30, sc.DZ_SEARCH)
        p['reciprocity-N'] = 26
        S = m.struct_2d_symmetric_notch(p)
        q = m.QW_xy_2d_symmetric(S, p)
        empty += (len(q) == 0)
        nsteps.append(p['sidewall-nstep'])
    print(f'FEAS 200 sampled structures built; empty emitter masks: {empty}; nstep range {min(nsteps)}-{max(nsteps)}', flush=True)

    # tiny-N end-to-end FoM on shallowest / deepest / 2 random draws
    order = np.argsort(etch)
    for i in [order[0], order[-1], idx[0], idx[1]]:
        p = sc.build_sloped_params(draws[i], 40, sc.DZ_SEARCH)
        p['reciprocity-N'] = 6
        p['n-workers'] = a.workers
        t = time.time()
        D = fom(p)
        print(f"FEAS tiny FoM etched={draws[i]['etched-GaN-thickness']:.3f} nstep={p['sidewall-nstep']} D={D:.4f} [{time.time() - t:.1f}s]", flush=True)

elif a.check == 'closure':
    import sloped_common as sc
    v = dict(TRIAL394)
    v['notch-widths-0'] = 0.060   # < 2*wall (~0.079) -> pinches shut at the base
    v['notch-widths-1'] = 0.060
    p = sc.build_sloped_params(v, 40, sc.DZ_SEARCH)
    p['reciprocity-N'] = 6
    p['n-workers'] = a.workers
    S = m.struct_2d_symmetric_notch(p)
    q = m.QW_xy_2d_symmetric(S, p)
    print(f"CLOSURE wall={p['sidewall-wall']:.4f} gw_QW={m.qw_sidewall_offset(p):.4f} mask points={len(q)}", flush=True)
    print('CLOSURE D =', fom(p), flush=True)

elif a.check == 'timing':
    import sloped_common as sc
    import directivity
    for etched in (1.10, 0.865):
        v = dict(TRIAL394)
        v['etched-GaN-thickness'] = etched
        p = sc.build_sloped_params(v, sc.N_SEARCH, sc.DZ_SEARCH)
        t0 = time.time()
        sim = m.struct_2d_symmetric_notch(p)
        q = m.QW_xy_2d_symmetric(sim, p)
        t1 = time.time()
        directivity.emission_k_2d(sim, p, q, p['QW-depths-fixed'], 0.0, 0.0, 's')
        t2 = time.time()
        n_pts = (p['reciprocity-N'] + 1) ** 2 * len(p['polarization'])
        print(f"TIMING etched={etched} nstep={p['sidewall-nstep']} wall={p['sidewall-wall']:.4f}: "
              f"build {t1 - t0:.1f}s point {t2 - t1:.1f}s -> ~{n_pts * (t2 - t1) / 36 / 60:.0f} min/trial at 36 workers", flush=True)
else:
    raise SystemExit(f'unknown check {a.check}')
