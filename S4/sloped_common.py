#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Shared settings and params builder for the sloped-sidewall re-optimization
(2026-10; plan: results/production_run_results/2026-10-09/Claude_plan.md) and
every downstream script (top-12 validation, winner follow-up, OAT, Monte-Carlo).

Decisions (user, 2026-10-07/08):
  - fixed etch angle SLOPE_DEG=2.3 off vertical; wall = tan * (etched-GaN + ITO)
  - GaN indices: Sanford 2003 (Gate B)
  - 55 nm minimum feature size (trench + fixed mesa), as-drawn top outline;
    base trench >= 0 (sloped_constraints)
  - staircase slicing by a FIXED sub-layer thickness dz, from Gate A's
    converged nstep at trial 394's etch depth (0.865 um): search dz=0.865/8,
    re-evaluation dz=0.865/16
"""

import copy

import numpy as np

import symmetric_notch_dOpt as m

SLOPE_DEG = 2.3
SLOPE_TAN = float(np.tan(np.radians(SLOPE_DEG)))
GAN_INDEX_SET = 'sanford2003'
MIN_FEATURE = 0.055          # um; min_trench_width == min_mesa_width
MIN_BASE_TRENCH = 0.0
DZ_SEARCH = 0.865 / 8        # Gate A: nstep=8 converged at trial 394's 0.865 um etch
DZ_VALIDATE = 0.865 / 16     # Gate A: nstep=16 for the N=500 re-evaluation
N_SEARCH = 300
N_VALIDATE = 500
N_WORKERS = 36               # see CLAUDE.md 2026-09-17: params_2d's 4 is a local-machine default

PARAM_NAMES = ['period-0', 'period-1',
               'ribbon-centers-0', 'ribbon-widths-0', 'ribbon-centers-1', 'ribbon-widths-1',
               'notch-centers-0', 'notch-widths-0', 'notch-centers-1', 'notch-widths-1',
               'etched-GaN-thickness']


def search_space():
    """(variables, constraints) for the sloped search: 55 nm top-outline
    limits plus the base-footprint constraints at SLOPE_TAN."""
    var, cons = m.make_search_space(MIN_FEATURE, MIN_FEATURE)
    ito_t = m.params_2d['layer-thicknesses'][3]
    return var, cons + m.sloped_constraints(SLOPE_TAN, ito_t, MIN_BASE_TRENCH)


def base_params(Fourier_N, dz, tan=SLOPE_TAN, min_mesa_width=MIN_FEATURE):
    """params_2d copy with the sloped-run settings, no geometry yet."""
    p = copy.deepcopy(m.params_2d)
    p['Fourier-N'] = Fourier_N
    p['reciprocity-N'] = 26
    p['n-workers'] = N_WORKERS
    p['gan-index-set'] = GAN_INDEX_SET
    p['min-mesa-width'] = min_mesa_width
    p['sidewall-dz'] = dz
    if tan:
        p['sidewall-tan'] = tan
    # tan == 0 -> vertical walls: leave 'sidewall-tan' unset (sidewall-wall stays 0.0)
    return p


def build_sloped_params(design, Fourier_N, dz, tan=SLOPE_TAN, min_mesa_width=MIN_FEATURE):
    """Full params dict for one geometry. `design` maps the 11 PARAM_NAMES to
    um values (used as given -- round beforehand if needed). Re-derives
    layer thicknesses, GaN indices, and wall/nstep from the geometry, so call
    it fresh for every perturbed design (an etched-GaN-thickness change moves
    the wall through the fixed angle)."""
    p = base_params(Fourier_N, dz, tan, min_mesa_width)
    v = design
    p['period'] = [v['period-0'], v['period-1']]
    p['ribbon-centers'] = [v['ribbon-centers-0'], v['ribbon-centers-1']]
    p['ribbon-widths'] = [v['ribbon-widths-0'], v['ribbon-widths-1']]
    p['notch-centers'] = [v['notch-centers-0'], v['notch-centers-1']]
    p['notch-widths'] = [v['notch-widths-0'], v['notch-widths-1']]
    p['etched-GaN-thickness'] = v['etched-GaN-thickness']
    p['layer-thicknesses'][2] = p['etched-GaN-thickness']
    p['layer-thicknesses'][1] = p['total-GaN-thickness'] - p['etched-GaN-thickness']
    m.apply_gan_indices(p)
    m.apply_sidewall_derivations(p)
    return p


def is_feasible_sloped(v, min_feature=MIN_FEATURE, tan=SLOPE_TAN, min_base_trench=MIN_BASE_TRENCH):
    """Mirror of search_space()'s constraints for a single design dict (used
    by the OAT/Monte-Carlo sweeps to skip perturbations that leave the
    feasible region). Top outline: half-trench min_feature/2 per side; base:
    edges pushed out by tan*(etched+ITO)."""
    h = min_feature / 2
    wall = tan * (v['etched-GaN-thickness'] + m.params_2d['layer-thicknesses'][3])
    p0, p1 = v['period-0'], v['period-1']
    for r in (0, 1):
        rc, rw = v[f'ribbon-centers-{r}'], v[f'ribbon-widths-{r}']
        if rw < min_feature:
            return False
        for g, margin in ((0.0, h), (wall, min_base_trench / 2)):
            if rw + 2 * g > 0.5 * p0 - 2 * margin:
                return False
            if rc - 0.5 * rw - g - (r / 2) * p0 < margin:
                return False
            if rc + 0.5 * rw + g - ((r + 1) / 2) * p0 > -margin:
                return False
    for n in (0, 1):
        nc, nw = v[f'notch-centers-{n}'], v[f'notch-widths-{n}']
        if nw < min_feature:
            return False
        if nw > 0.5 * p1 - h:
            return False
        if nc - 0.5 * nw - (n / 2) * p1 < h:
            return False
        if nc + 0.5 * nw - ((n + 1) / 2) * p1 > -h:
            return False
    if not (0.300 <= v['etched-GaN-thickness'] <= 1.100):
        return False
    return True
