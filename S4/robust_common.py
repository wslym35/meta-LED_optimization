#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared settings for the ANGLE-ROBUST sloped re-optimization (2026-11; plan:
~/.claude/plans/execute-the-plan-as-vivid-mist.md, results in
results/production_run_results/2026-11-10/).

Why: the 2026-10 run optimized at a single 2.3 deg taper, and its winner
(trial 428) is steeply angle-dependent (N=500 D_dual 4.657 / 3.811 / 2.110 at
2.3 / 2.55 / 2.8 deg). The GaN SHG project's 2026-11-05 SEM re-analysis
(measurements/SHG-from-Larrys/2026-11-05/sem_thickness_reanalysis.md) puts
narrow-trench tapers at 2.6-2.8 deg once the depth axis is not read as
vertical faces, so the true angle is uncertain.

Decisions (user, 2026-11-10):
  - objective = MEAN of D_dual over ROBUST_DEGS = 2.3 / 2.55 / 2.8 deg
  - base-footprint constraints at the STEEPEST angle (base trench >= 0 at
    2.8 deg implies >= 0 at the shallower ones)
  - everything else as the 2026-10 run (sloped_common): Sanford, 55 nm
    minimum feature, dz rule, reciprocity-N 26, 36 workers, 3 fixed QWs

Self-contained on purpose: the off-normal sibling run (D_opt_sloped_oblique)
shares symmetric_notch_dOpt.py / sloped_common.py, so this module only READS
them and never needs them changed. On Pod it runs from its own subfolder
with frozen copies of both.
"""

import time

import numpy as np

import symmetric_notch_dOpt as m
import sloped_common as sc

ROBUST_DEGS = (2.3, 2.55, 2.8)
ROBUST_TANS = tuple(float(np.tan(np.radians(d))) for d in ROBUST_DEGS)
TAN_MAX = max(ROBUST_TANS)
CENTRAL_DEG = 2.55   # OAT / Monte-Carlo angle


def tan_deg(deg):
    return float(np.tan(np.radians(deg))) if deg else 0.0


def deg_key(deg):
    return f"{deg:g}deg"


def robust_search_space():
    """55 nm top-outline limits + base-trench >= 0 at the steepest angle."""
    var, cons = m.make_search_space(sc.MIN_FEATURE, sc.MIN_FEATURE)
    ito_t = m.params_2d['layer-thicknesses'][3]
    return var, cons + m.sloped_constraints(TAN_MAX, ito_t, sc.MIN_BASE_TRENCH)


def is_feasible_robust(v, tan=TAN_MAX):
    return sc.is_feasible_sloped(v, tan=tan)


def eval_angle(design, deg, Fourier_N, dz, nstep=None, n_workers=None):
    """One full-mesh evaluation of `design` (11 PARAM_NAMES -> um, used as
    given) at taper `deg`. Same path as validate_sloped_top12_N500.evaluate,
    which reproduced the 2026-10 search D bit-for-bit. nstep overrides the
    dz-derived slice count (fab perturbations hold it at the baseline)."""
    p = sc.build_sloped_params(design, Fourier_N, dz, tan=tan_deg(deg))
    if nstep is not None and deg:
        p['sidewall-nstep'] = nstep
    if n_workers is not None:
        p['n-workers'] = n_workers
    t = time.time()
    D_s, D_p, D_dual = m.D_z_2d_symmetric_mp(p, p['QW-depths-fixed'], n_workers=p['n-workers'],
                                             return_components=True)
    w = np.array(p['QW-relative-intensities'])
    return dict(deg=float(deg), D_s=float(np.dot(D_s, w)), D_p=float(np.dot(D_p, w)),
                D_dual=float(np.dot(D_dual, w)), wall=p.get('sidewall-wall', 0.0),
                nstep=p.get('sidewall-nstep'), seconds=time.time() - t)


def robust_eval(design, Fourier_N, dz, degs=ROBUST_DEGS, n_workers=None):
    """{deg_key: eval_angle(...)} for every angle, plus the mean D_dual."""
    per = {deg_key(d): eval_angle(design, d, Fourier_N, dz, n_workers=n_workers) for d in degs}
    return per, float(np.mean([r['D_dual'] for r in per.values()]))


def round_params(parameterization):
    """3-decimal rounding, exactly as D_opt_symmetric's evaluate() builds."""
    return {k: float(np.round(x, 3)) for k, x in parameterization.items()}


def load_trials(checkpoint_path):
    """[(trial_index, objective mean, rounded params)] for every completed
    trial (copy of validate_sloped_top12_N500.load_trials)."""
    from ax.service.ax_client import AxClient
    ax_client = AxClient.load_from_json_file(checkpoint_path)
    df = ax_client.experiment.fetch_data().df
    means = dict(zip(df['trial_index'], df['mean']))
    rows = []
    for idx, trial in ax_client.experiment.trials.items():
        if idx in means and trial.status.is_completed:
            rows.append((int(idx), float(means[idx]), round_params(trial.arm.parameters)))
    return rows
