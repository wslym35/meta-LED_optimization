#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: wkmills

Symmetric-notch variant of the ribbon+notch meta-LED directivity optimization.

Unlike makeS4structure.struct_2d / directivity.py (which cut each notch into
only one side of the ribbon, with an independently optimizable notch depth),
this script cuts each notch symmetrically into BOTH sides of the ribbon, down
to a fixed central "mesa" strip of width min_mesa_width -- i.e. notch depth is
NOT a free parameter, it's derived per ribbon as:

    depth_per_side = ribbon_width/2 - min_mesa_width/2

This exactly mirrors the geometry built by setup() in
~/Dropbox/research/computation/Lumerical/RCWA/meta-LED_optimization/LumRCWA/nanonotches/directivity.py
(see the "negative side" / "positive side" rectangle etches there), just
implemented as a single S4 polygon per ribbon instead of two Lumerical rects.

This file intentionally does NOT run anything expensive on import/execution.
Structure-sanity-check and full-optimization calls are left commented out at
the bottom -- uncomment the one you want and run that section yourself
(e.g. as a Spyder cell) after reviewing params_2d / var_2d / constraints below.

Parallelism note (2026-09-02): S4's C extension holds the GIL through
SetExcitationPlanewave/GetFields (confirmed empirically -- threading made
things ~1.5x SLOWER), so within-evaluation speedup has to come from
multiprocessing, not threading. D_z_2d_symmetric_mp below splits the
reciprocity k-mesh x polarization grid across a process Pool, each worker
building its own S4 structure once (via an initializer) and reusing it for
all (kx,ky,pol) points assigned to it. Each worker process must NOT also let
its BLAS backend spawn a full thread pool -- with N worker processes each
grabbing ~nproc BLAS threads you get massive oversubscription -- hence the
*_NUM_THREADS=1 env vars set below, BEFORE numpy/S4 are imported.
"""

import os
# Must be set before numpy/S4 are imported: caps each process (including
# multiprocessing.Pool workers, which inherit env via fork) to 1 BLAS thread,
# so N worker processes actually use N cores instead of oversubscribing them.
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('MKL_NUM_THREADS', '1')
os.environ.setdefault('NUMEXPR_NUM_THREADS', '1')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS', '1')

import S4
import numpy as np
if not hasattr(np, "trapz"):  # np.trapz removed in numpy>=2.0, renamed to np.trapezoid
    np.trapz = np.trapezoid
# ax-platform==0.4.0 (pinned, see CLAUDE.md) predates numpy 2.0 and its
# internal BoTorch code (e.g. ax/models/model_utils.py's best_in_sample_point)
# still references the old capitalized scalar aliases removed in numpy 2.0.
# Confirmed via a crash on Pod (numpy 2.x there vs 1.26.4 locally, same
# pattern as the trapz issue above) exactly when the BoTorch generation step
# first runs -- this happens in D_opt_symmetric's MAIN process, not an
# isolated per-trial subprocess, so an unpatched crash here would kill the
# entire run (and recur identically on every resume, since it's deterministic
# at the Sobol->BoTorch handoff). Patching all the commonly-removed aliases
# defensively here, not just the one that's crashed so far, since a
# multi-day production run is expensive to re-discover these in one at a time.
for _name, _value in [("Inf", np.inf), ("Infinity", np.inf), ("PINF", np.inf),
                       ("NAN", np.nan), ("NaN", np.nan), ("NINF", -np.inf)]:
    if not hasattr(np, _name):
        setattr(np, _name, _value)
import pandas as pd
import multiprocessing as mp
import sys
import random  # for seeding the SOBOL trial generator
import time

from ax.service.ax_client import AxClient, ObjectiveProperties
from ax.modelbridge.generation_strategy import GenerationStep, GenerationStrategy
from ax.modelbridge.registry import Models

# Reuse the already-validated reciprocity engine (untouched) -- only the
# structure geometry and emitting-region (QW_xy) logic change for symmetric notches.
import directivity  # for emission_k_2d, rms, NA

dim = "2-d"


# =============================================================================
# Optional per-geometry derivations (sloped re-optimization, 2026-10-08)
# =============================================================================

def sanford2003_indices(wavelength_um):
    """(n_o, n_e) of GaN, Sanford et al., J. Appl. Phys. 94, 2980 (2003),
    sample 1 Sellmeier fits (n_e valid 442-1064 nm); L = lambda^2 in nm^2.
    Ported from the sanford-convergence worktree's
    sloped_sidewall_convergence_sanford.py (itself copied from the
    SHG-from-Larrys sibling project's twostep_common.py)."""
    L = (wavelength_um * 1e3) ** 2
    n_o = np.sqrt(1 + 0.083 * L / (L - 354.8 ** 2) + 4.085 * L / (L - 180.3 ** 2))
    n_e = np.sqrt(1 + 4.321 * L / (L - 189.2 ** 2))
    return float(n_o), float(n_e)


def apply_gan_indices(params):
    """
    Overwrite every 'c-GaN' layer's epsilon tensor per params['gan-index-set']:
    'barker' (default; leaves params_2d's Barker & Ilegems values untouched) or
    'sanford2003'. Idempotent. Called at the top of struct_2d_symmetric_notch,
    so every FoM/heatmap/mp-worker path picks it up.
    """
    index_set = params.get('gan-index-set', 'barker')
    if index_set == 'barker':
        return params
    if index_set != 'sanford2003':
        raise ValueError(f"unknown gan-index-set {index_set!r}")
    n_o, n_e = sanford2003_indices(params['wavelength'])
    gan = ((n_o ** 2, 0, 0), (0, n_o ** 2, 0), (0, 0, n_e ** 2))
    for li in range(params['layer-count']):
        if params['layer-materials'][li] == 'c-GaN':
            params['layer-epsilons'][li] = gan
    return params


def apply_sidewall_derivations(params):
    """
    Fixed-etch-angle taper: if params['sidewall-tan'] (= tan(theta), theta off
    vertical) is set, derive params['sidewall-wall'] = tan * (etched-GaN + ITO)
    -- the combined etched run, layer-thicknesses[2] + [3] -- and
    params['sidewall-nstep'] = ceil(etched-GaN / params['sidewall-dz']), so
    the sub-layer thickness (and per-step offset tan*dz) is fixed across etch
    depths instead of growing with them. Must be called AFTER
    layer-thicknesses are set for the geometry (and again after any
    etched-GaN-thickness perturbation). No-op if 'sidewall-tan' is unset.
    """
    tan = params.get('sidewall-tan')
    if tan is None:
        return params
    etched = params['layer-thicknesses'][2]
    params['sidewall-wall'] = float(tan * (etched + params['layer-thicknesses'][3]))
    params['sidewall-nstep'] = max(1, int(np.ceil(etched / params['sidewall-dz'] - 1e-9)))
    return params


# =============================================================================
# Structure builder: ribbons with notches cut symmetrically into both sides
# =============================================================================

def struct_2d_symmetric_notch(params):
    """
    Same role as makeS4structure.struct_2d, but each ribbon's notches are cut
    symmetrically from both the +x and -x edges, leaving a fixed-width central
    mesa strip (params['min-mesa-width']) wherever a notch band crosses the ribbon.

    Optional sloped-sidewall mode (params['sidewall-wall'], default 0.0, um):
    mirrors the etch-sidewall taper found in the SHG-from-Larrys sibling
    investigation (measurements/SHG-from-Larrys/2026-10-02/) -- GaN/ITO
    material widens by 'sidewall-wall' per edge from the top (open, air-
    facing surface) down to the base (etch floor), linear in height. Every
    contiguous run of etched layers (today: etched-GaN + ITO, which already
    share the same ribbon/notch footprint) is sliced into 'sidewall-nstep'
    (default 8, sized off the first/thickest layer in the run) thin
    sub-layers spanning the run's combined thickness continuously. The taper
    is applied isotropically, not just to the ribbon-facing (x) edges: the
    notch bands (cut in y) also narrow toward the base by the same offset,
    since a real sloped etch doesn't pick a direction -- every GaN/vacuum
    sidewall in the pattern (ribbon edges, mesa edges, AND the notch's y
    end-walls) widens with material by the same gw(z) = sidewall-wall *
    (1 - z/H). Default sidewall-wall=0.0 reproduces today's
    single-polygon-per-layer vertical-wall structure exactly.
    """
    apply_gan_indices(params)  # no-op unless params['gan-index-set'] is set
    S = S4.New(Lattice=((params['period'][0], 0), (0, params['period'][1])), NumBasis=params['Fourier-N'])

    for m in range(params['layer-count']):
        S.SetMaterial(Name=params['layer-materials'][m], Epsilon=params['layer-epsilons'][m])

    S.SetOptions(SubpixelSmoothing=True, DiscretizationResolution=params.get('discretization-resolution', 4))

    min_mesa_width = params['min-mesa-width']
    period_y = params['period'][1]
    # Sort notches by y-center once (shared across ribbons/heights) so the
    # up/down traces are monotonic in y.
    notches_sorted = sorted(
        zip(params['notch-centers'], params['notch-widths']),
        key=lambda t: t[0],
    )

    def ribbon_verts(gw):
        """
        Bilateral (both-sides) notch-cut polygon vertices for every ribbon,
        with every edge -- ribbon, mesa, AND notch y end-walls -- pushed
        outward from nominal by offset `gw` (um). gw=0 reproduces the
        nominal (top, as-optimized) vertical-wall outline exactly.
        """
        verts = []
        for r in range(params['ribbon-count']):
            center = params['ribbon-centers'][r]
            width = params['ribbon-widths'][r]
            x_left, x_right = center - width / 2 - gw, center + width / 2 + gw
            x_left_in, x_right_in = center - min_mesa_width / 2 - gw, center + min_mesa_width / 2 + gw

            pts = [[x_left, 0], [x_right, 0]]
            # Zigzag up the right edge (y increasing)
            for nc, nw in notches_sorted:
                half_nw = max(0.0, nw / 2 - gw)  # notch band narrows toward the base
                y0, y1 = nc - half_nw, nc + half_nw
                pts.append([x_right, y0])
                pts.append([x_right_in, y0])
                pts.append([x_right_in, y1])
                pts.append([x_right, y1])
            pts.append([x_right, period_y])
            pts.append([x_left, period_y])
            # Zigzag down the left edge (y decreasing), mirrored
            for nc, nw in reversed(notches_sorted):
                half_nw = max(0.0, nw / 2 - gw)
                y0, y1 = nc - half_nw, nc + half_nw
                pts.append([x_left, y1])
                pts.append([x_left_in, y1])
                pts.append([x_left_in, y0])
                pts.append([x_left, y0])
            # Implicit closing segment back to [x_left, 0]

            verts.append(np.array(pts))
        return verts

    verts = ribbon_verts(0.0)

    sidewall_wall = params.get('sidewall-wall', 0.0)
    sidewall_nstep = params.get('sidewall-nstep', 8)

    # Add each of the layers
    if params['ribbon-count'] == 0:  # If there are no ribbons, add all the layers as specified in 'layer materials'
        for li in range(params['layer-count']):
            S.AddLayer(params['layer-names'][li], params['layer-thicknesses'][li], params['layer-materials'][li])
    elif sidewall_wall == 0.0:  # if there are ribbons, vertical (unsloped) sidewalls
        for li in range(params['layer-count']):
            if params['layer-is-etched'][li]:  # if the layer is etched
                S.AddLayer(params['layer-names'][li], params['layer-thicknesses'][li], 'vac')
                for ri in range(params['ribbon-count']):
                    S.SetRegionPolygon(params['layer-names'][li], params['layer-materials'][li], (0, 0), 0, tuple(map(tuple, verts[ri])))
            else:  # if the layer is not etched, add material as specified in 'layer materials'
                S.AddLayer(params['layer-names'][li], params['layer-thicknesses'][li], params['layer-materials'][li])
    else:  # sloped sidewalls: slice each contiguous run of etched layers into thin tapered sub-layers
        li = 0
        while li < params['layer-count']:
            if not params['layer-is-etched'][li]:
                S.AddLayer(params['layer-names'][li], params['layer-thicknesses'][li], params['layer-materials'][li])
                li += 1
                continue

            # Contiguous run of etched layers (shares the same footprint/verts
            # today) -- taper spans their combined thickness continuously,
            # z=0 at the bottom (base, widest) of the run, z=H at the top
            # (narrowest, equal to the nominal/as-drawn verts above).
            run_start = li
            while li < params['layer-count'] and params['layer-is-etched'][li]:
                li += 1
            run_end = li  # exclusive
            run_thicknesses = params['layer-thicknesses'][run_start:run_end]
            H = sum(run_thicknesses)
            target_slice_t = run_thicknesses[0] / sidewall_nstep

            z_bottom = 0.0
            for layer_idx, t_layer in zip(range(run_start, run_end), run_thicknesses):
                n_sub = max(1, round(t_layer / target_slice_t))
                sub_t = t_layer / n_sub
                for s in range(n_sub):
                    z_mid = z_bottom + (s + 0.5) * sub_t
                    gw = sidewall_wall * (1 - z_mid / H)
                    sub_name = f"{params['layer-names'][layer_idx]}_s{s}"
                    S.AddLayer(sub_name, sub_t, 'vac')
                    sub_verts = ribbon_verts(gw)
                    for ri in range(params['ribbon-count']):
                        S.SetRegionPolygon(sub_name, params['layer-materials'][layer_idx], (0, 0), 0, tuple(map(tuple, sub_verts[ri])))
                z_bottom += t_layer

    S.SetFrequency(1 / params['wavelength'])

    return S


# =============================================================================
# Emitting-region (QW_xy) logic matched to the symmetric-notch geometry
# =============================================================================

def qw_sidewall_offset(params):
    """
    Taper offset gw (um, per edge) of the sloped etched footprint at the
    middle QW's height -- same linear gw(z) = sidewall-wall * (1 - z/H) as
    struct_2d_symmetric_notch, z measured from the base of the contiguous
    etched run (H = its combined thickness). QW depths are absolute z from
    the sapphire interface (sapphire layer thickness is 0, so this is also
    S4's global z). Clamped to [0, sidewall-wall]: a QW below the etch floor
    sees the full base offset, one above the etched block sees none.

    Fixed 2026-10-07: QW_xy_2d_symmetric previously used the full base
    offset (sidewall-wall) for the mask, which is only right if the QWs sit
    below the etch floor. This project's QWs (2.200-2.219 um in a 2.500 um
    GaN stack) are always INSIDE the etched block, ~0.28-0.30 um below the
    GaN top, so the base offset overstated the emitting footprint by ~23 nm
    per edge at trial 394 (2.3 deg). One gw at the middle QW is used for all
    QWs -- the 3 QWs' offsets differ by <1 nm, below the mask grid spacing.
    """
    wall = params.get('sidewall-wall', 0.0)
    if wall == 0.0:
        return 0.0
    qw_depths = params.get('QW-depths-fixed')
    if not qw_depths:
        return wall
    z_qw = float(np.median(qw_depths))

    li = 0
    z_base = 0.0
    while li < params['layer-count'] and not params['layer-is-etched'][li]:
        z_base += params['layer-thicknesses'][li]
        li += 1
    H = 0.0
    while li < params['layer-count'] and params['layer-is-etched'][li]:
        H += params['layer-thicknesses'][li]
        li += 1
    if H <= 0:
        return wall
    return float(np.clip(wall * (1 - (z_qw - z_base) / H), 0.0, wall))


def QW_xy_2d_symmetric(sim, params):
    """
    Same role as directivity.QW_xy_2d, but notch_x uses the symmetric (both-sides)
    exclusion test -- mirrors QW_xy() in the Lumerical nanonotches/directivity.py.

    When params['sidewall-wall'] is nonzero (see struct_2d_symmetric_notch),
    the ribbon/mesa footprint used here is widened (and the notch narrowed)
    by the taper offset at the middle QW's height (qw_sidewall_offset), so
    the emitter mask matches the sloped structure's cross-section at the
    QW plane. Default sidewall-wall=0.0 leaves this unchanged.
    """
    X = np.linspace(0, params['period'][0], 2 * params['reciprocity-N'])
    Y = np.linspace(0, params['period'][1], 2 * params['reciprocity-N'])
    QW_xy = []
    nonemitting_thickness = 0.010  # matches S4 project convention (directivity.QW_xy_2d)
    min_mesa_width = params['min-mesa-width']
    gw_qw = qw_sidewall_offset(params)  # taper offset at the middle QW's height

    unpatterned = (params['ribbon-count'] == 0) & (params['notch-count'] == 0)

    def ribbon_x(x):
        result = False
        for r in range(params['ribbon-count']):
            half_width = params['ribbon-widths'][r] / 2 + gw_qw
            result = result or (params['ribbon-centers'][r] - half_width + nonemitting_thickness <= x <= params['ribbon-centers'][r] + half_width - nonemitting_thickness)
        return result

    def notch_y(y):
        # Notch band narrows by gw_qw at the QW plane, same as
        # struct_2d_symmetric_notch's ribbon_verts(gw) -- a sloped etch
        # doesn't pick a direction, so the notch's y end-walls taper too.
        result = False
        for n in range(params['notch-count']):
            half_nw = max(0.0, params['notch-widths'][n] / 2 - gw_qw)
            result = result or (params['notch-centers'][n] - half_nw - nonemitting_thickness <= y <= params['notch-centers'][n] + half_nw + nonemitting_thickness)
        return result

    def notch_x(x):
        # Bilateral: excluded if x falls within either side's etched band, i.e.
        # its distance from the ribbon center is between min_mesa_width/2 and ribbon_width/2
        # (both widened by gw_qw at the QW plane, same as struct_2d_symmetric_notch)
        result = False
        for r in range(params['ribbon-count']):
            dist = np.abs(params['ribbon-centers'][r] - x)
            result = result or (min_mesa_width / 2 + gw_qw - nonemitting_thickness <= dist <= params['ribbon-widths'][r] / 2 + gw_qw - nonemitting_thickness)
        return result

    for x in X:
        for y in Y:
            emitting = unpatterned
            if ribbon_x(x):
                if notch_y(y):
                    if not notch_x(x):
                        emitting = True
                else:
                    emitting = True
            if emitting:
                QW_xy.append((x, y))

    return QW_xy


# =============================================================================
# Directivity / figure-of-merit, mirroring directivity.py's D_z_2d / FoM_2d / FoM
# =============================================================================

def D_z_2d_symmetric(sim, params, QW_z_range):
    if (params is None) or (sim is None):
        print('Please include the parameters and a simulation as arguments')
        return 0

    if np.size(params['layer-epsilons'][0]) == 1:
        n_measure = np.sqrt(np.real(params['layer-epsilons'][0]))
    else:
        n_measure = np.sqrt(np.real(directivity.rms(params['layer-epsilons'][0][0][0], params['layer-epsilons'][0][1][1], params['layer-epsilons'][0][2][2])))

    k_inplane = np.linspace(-directivity.NA, +directivity.NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    QW_xy = QW_xy_2d_symmetric(sim, params)
    D = {}

    for pol in params['polarization']:
        I_kx_ky_z = []
        for r in range(len(kx_range)):
            row = []
            for c in range(len(ky_range)):
                row.append(directivity.emission_k_2d(sim, params, QW_xy, QW_z_range, kx[r, c], ky[r, c], pol))
            I_kx_ky_z.append(row)
        I_kx_ky_z = np.array(I_kx_ky_z)

        apod = []
        for r in range(len(kx_range)):
            row = []
            for c in range(len(ky_range)):
                if (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2)) > directivity.NA:
                    row.append(1)
                else:
                    # Apodization 1/cos(theta), theta = arcsin(k_par/n) (equivalently
                    # cos(theta) = k_z/(n*k0) = sqrt(1-(k_par/n)^2)) -- see
                    # ~/Dropbox/research/Claude.md. Fixed 2026-09-10: previously used
                    # theta ~= (k_par/n)*(pi/2), a linear-in-k_par approximation that
                    # overestimated this factor by up to ~71% at the mesh edge for this
                    # project's sapphire index -- caught mid-production-run (job 468857,
                    # ~250 trials), which was cancelled and restarted with this fix.
                    row.append(1 / np.sqrt(1 - (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2) / n_measure) ** 2))
            apod.append(row)
        apod = np.array(apod)
        I_kx_ky_z *= apod[:, :, None]

        I_target_z = I_kx_ky_z[np.where(kx_range == target_k[0])[0][0], np.where(ky_range == target_k[1])[0][0]]
        I_avg_z = np.trapz(np.trapz(I_kx_ky_z, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg_z *= np.size(I_kx_ky_z[:, :, 0]) / np.size(np.nonzero(I_kx_ky_z[:, :, 0])[0])
        D[pol] = I_target_z / I_avg_z

    return D['s'] + D['p'] - np.abs(D['s'] - D['p'])  # Larry's dual-pol D


# =============================================================================
# Multiprocessing-parallel version of D_z_2d_symmetric
# =============================================================================
# The (kx, ky, pol) grid is embarrassingly parallel -- each point is an
# independent RCWA solve with no data dependency on the others. Threading
# doesn't help (S4 holds the GIL), so this uses a process Pool instead, with
# each worker building the S4 structure ONCE (in _mp_worker_init) and reusing
# it for every (kx,ky,pol) point assigned to that worker.

_mp_worker_sim = None
_mp_worker_params = None
_mp_worker_QW_xy = None


def _mp_worker_init(params):
    global _mp_worker_sim, _mp_worker_params, _mp_worker_QW_xy
    _mp_worker_params = params
    _mp_worker_sim = struct_2d_symmetric_notch(params)
    _mp_worker_QW_xy = QW_xy_2d_symmetric(_mp_worker_sim, params)


def _mp_worker_emission(task):
    kx, ky, pol, QW_z_range = task
    return directivity.emission_k_2d(_mp_worker_sim, _mp_worker_params, _mp_worker_QW_xy, QW_z_range, kx, ky, pol)


def D_z_2d_symmetric_mp(params, QW_z_range, n_workers=None, pool=None, return_components=False):
    """
    Same result as D_z_2d_symmetric(struct_2d_symmetric_notch(params), params, QW_z_range),
    but evaluates the (kx, ky, pol) grid across a multiprocessing.Pool instead
    of serially on one core.

    Pass an already-open `pool` (created with initializer=_mp_worker_init,
    initargs=(params,)) to reuse workers/structure across many calls -- e.g.
    across an entire Fourier-N sweep, or across many Ax trials that share the
    same fixed params. Otherwise a fresh Pool is opened and closed internally.
    """
    if np.size(params['layer-epsilons'][0]) == 1:
        n_measure = np.sqrt(np.real(params['layer-epsilons'][0]))
    else:
        n_measure = np.sqrt(np.real(directivity.rms(params['layer-epsilons'][0][0][0], params['layer-epsilons'][0][1][1], params['layer-epsilons'][0][2][2])))

    k_inplane = np.linspace(-directivity.NA, +directivity.NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    tasks = []
    for pol in params['polarization']:
        for r in range(len(kx_range)):
            for c in range(len(ky_range)):
                tasks.append((kx[r, c], ky[r, c], pol, QW_z_range))

    owns_pool = pool is None
    if owns_pool:
        try:
            mp.set_start_method('fork')
        except RuntimeError:
            if mp.get_start_method() == 'spawn':
                print('Somehow the start method got set to spawn. Please restart the kernel.')
                sys.exit()
        if n_workers is None:
            n_workers = max(1, mp.cpu_count() - 1)
        pool = mp.Pool(processes=n_workers, initializer=_mp_worker_init, initargs=(params,))

    try:
        flat_results = pool.map(_mp_worker_emission, tasks)
    finally:
        if owns_pool:
            pool.close()
            pool.join()

    n_r, n_c = len(kx_range), len(ky_range)
    D = {}
    idx = 0
    for pol in params['polarization']:
        block = flat_results[idx: idx + n_r * n_c]
        idx += n_r * n_c
        I_kx_ky_z = np.array(block).reshape(n_r, n_c, -1)

        apod = []
        for r in range(n_r):
            row = []
            for c in range(n_c):
                if (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2)) > directivity.NA:
                    row.append(1)
                else:
                    # Apodization 1/cos(theta), theta = arcsin(k_par/n) (equivalently
                    # cos(theta) = k_z/(n*k0) = sqrt(1-(k_par/n)^2)) -- see
                    # ~/Dropbox/research/Claude.md. Fixed 2026-09-10: previously used
                    # theta ~= (k_par/n)*(pi/2), a linear-in-k_par approximation that
                    # overestimated this factor by up to ~71% at the mesh edge for this
                    # project's sapphire index -- caught mid-production-run (job 468857,
                    # ~250 trials), which was cancelled and restarted with this fix.
                    row.append(1 / np.sqrt(1 - (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2) / n_measure) ** 2))
            apod.append(row)
        apod = np.array(apod)
        I_kx_ky_z *= apod[:, :, None]

        I_target_z = I_kx_ky_z[np.where(kx_range == target_k[0])[0][0], np.where(ky_range == target_k[1])[0][0]]
        I_avg_z = np.trapz(np.trapz(I_kx_ky_z, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg_z *= np.size(I_kx_ky_z[:, :, 0]) / np.size(np.nonzero(I_kx_ky_z[:, :, 0])[0])
        D[pol] = I_target_z / I_avg_z

    D_dual = D['s'] + D['p'] - np.abs(D['s'] - D['p'])  # Larry's dual-pol D
    if return_components:
        return D['s'], D['p'], D_dual
    return D_dual


def plot_heatmap_2d_symmetric_multiQW_mp(params, n_workers=None, save_dir=None, label=''):
    """
    Directivity heatmap (k_x vs k_y) for a single geometry, weighted across
    the fixed multi-QW stack (params['QW-depths-fixed'] / ['QW-relative-intensities'])
    the same way FoM_2d_symmetric/production D_opt_symmetric scores trials --
    NOT a single-QW-depth plot like plot_at_QWz_2d_symmetric above, which
    predates the multi-QW redesign (2026-09-08) and would need a specific
    QW_z passed in rather than using the fixed 3-QW stack.

    The scalar D reported (and the value that lands exactly on the on-axis
    pixel of each per-polarization heatmap) is D[pol] = dot(D_z[pol], weights)
    -- identical to what the optimizer scored, computed by weighting each QW
    z's ALREADY-COMPUTED D_z = I_target_z/I_avg_z, not by averaging raw
    intensities first (those aren't the same thing, since D is a ratio).
    The displayed per-pol heatmap is built consistently with that: for each
    z, normalize by that z's own I_avg_z (so its contribution to the map's
    on-axis pixel equals its D_z contribution) *before* weighted-summing
    across z -- i.e. I_vis[pol] = sum_z weights[z] * I(:,:,z) / I_avg_z[z].
    The dual-pol map (I_vis['s']+I_vis['p']) is shown for visual reference,
    but its on-axis value is D['s']+D['p'], NOT the Larry's-D_dual scalar
    reported in the title (D_dual = D_s+D_p-|D_s-D_p| is a nonlinear
    combination that doesn't correspond to any single map's peak pixel).

    Uses the corrected apodization factor (1/sqrt(1-(k_par/n)^2), fixed
    2026-09-10 -- see CLAUDE.md) and the multiprocessing.Pool parallelization
    from D_z_2d_symmetric_mp (Fourier-N=300/reciprocity-N=26 gives a
    1458-point (kx,ky,pol) mesh, too slow to run serially).

    save_dir: if given, saves '<label>_<pol>.png' for each pol plus
    '<label>_dual.png', using the non-interactive Agg backend (no display
    needed, e.g. running headless via sbatch on Pod).
    """
    import matplotlib
    if save_dir is not None:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    if np.size(params['layer-epsilons'][0]) == 1:
        n_measure = np.sqrt(np.real(params['layer-epsilons'][0]))
    else:
        n_measure = np.sqrt(np.real(directivity.rms(params['layer-epsilons'][0][0][0], params['layer-epsilons'][0][1][1], params['layer-epsilons'][0][2][2])))

    k_inplane = np.linspace(-directivity.NA, +directivity.NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    QW_z_range = params['QW-depths-fixed']
    weights = np.array(params['QW-relative-intensities'])

    tasks = []
    for pol in params['polarization']:
        for r in range(len(kx_range)):
            for c in range(len(ky_range)):
                tasks.append((kx[r, c], ky[r, c], pol, QW_z_range))

    try:
        mp.set_start_method('fork')
    except RuntimeError:
        if mp.get_start_method() == 'spawn':
            print('Somehow the start method got set to spawn. Please restart the kernel.')
            sys.exit()
    if n_workers is None:
        n_workers = max(1, mp.cpu_count() - 1)
    pool = mp.Pool(processes=n_workers, initializer=_mp_worker_init, initargs=(params,))
    try:
        flat_results = pool.map(_mp_worker_emission, tasks)
    finally:
        pool.close()
        pool.join()

    n_r, n_c = len(kx_range), len(ky_range)

    apod = np.ones((n_r, n_c))
    for r in range(n_r):
        for c in range(n_c):
            kpar = np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2)
            if kpar <= directivity.NA:
                apod[r, c] = 1 / np.sqrt(1 - (kpar / n_measure) ** 2)

    tk_r = np.where(kx_range == target_k[0])[0][0]
    tk_c = np.where(ky_range == target_k[1])[0][0]

    D = {}
    I_vis = {}
    idx = 0
    D_z = {}  # per-pol, still arrays over z -- NOT yet weight-summed
    for pol in params['polarization']:
        block = flat_results[idx: idx + n_r * n_c]
        idx += n_r * n_c
        I_kx_ky_z = np.array(block).reshape(n_r, n_c, -1)
        I_kx_ky_z *= apod[:, :, None]

        I_target_z = I_kx_ky_z[tk_r, tk_c]
        I_avg_z = np.trapz(np.trapz(I_kx_ky_z, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg_z *= np.size(I_kx_ky_z[:, :, 0]) / np.size(np.nonzero(I_kx_ky_z[:, :, 0])[0])
        D_z[pol] = I_target_z / I_avg_z
        D[pol] = float(np.dot(D_z[pol], weights))  # matches FoM_2d_symmetric exactly

        # Visualization map: normalize each z-slice by its own I_avg_z before
        # weighted-summing, so the on-axis pixel equals D[pol] exactly (see
        # docstring) rather than an intensity-weighted average that wouldn't
        # match the scalar D actually being reported.
        I_vis[pol] = np.tensordot(I_kx_ky_z / I_avg_z[None, None, :], weights, axes=([2], [0]))

        plt.clf()
        fig, ax = plt.subplots()
        im = ax.imshow((I_vis[pol] / np.max(I_vis[pol])).T, extent=[kx_range[0], kx_range[-1], ky_range[0], ky_range[-1]], cmap='inferno')
        ax.set_xlabel('$k_x$/$k_0$')
        ax.set_ylabel('$k_y$/$k_0$')
        ax.set_title(pol + f'-pol, weighted over {len(QW_z_range)} QWs {QW_z_range}\nD = {D[pol]:.3f}')
        plt.colorbar(im)
        if save_dir is not None:
            plt.savefig(f'{save_dir}/{label}_{pol}.png', dpi=300, bbox_inches='tight')
        else:
            plt.show()

    # Larry's dual-pol D must be applied PER Z (elementwise on the z-arrays)
    # BEFORE weight-summing across the QW stack -- NOT weight-summed-D_s
    # combined with weight-summed-D_p afterward. These are NOT the same
    # thing, since the formula is nonlinear (equivalent to 2*min(D_s,D_p)) --
    # confirmed by cross-checking against FoM_2d_symmetric/D_z_2d_symmetric_mp
    # directly, which apply it in this same z-then-weight order (caught this
    # ordering bug via that cross-check before ever running this on Pod).
    D_dual_z = D_z['s'] + D_z['p'] - np.abs(D_z['s'] - D_z['p'])
    D_dual = float(np.dot(D_dual_z, weights))
    I_dual = I_vis['s'] + I_vis['p']

    plt.clf()
    fig, ax = plt.subplots()
    im = ax.imshow((I_dual / np.max(I_dual)).T, extent=[kx_range[0], kx_range[-1], ky_range[0], ky_range[-1]], cmap='inferno')
    ax.set_xlabel('$k_x$/$k_0$')
    ax.set_ylabel('$k_y$/$k_0$')
    ax.set_title(f'dual-pol, weighted over {len(QW_z_range)} QWs {QW_z_range}\nD_dual = {D_dual:.3f} (D_s={D["s"]:.3f}, D_p={D["p"]:.3f})')
    plt.colorbar(im)
    if save_dir is not None:
        plt.savefig(f'{save_dir}/{label}_dual.png', dpi=300, bbox_inches='tight')
    else:
        plt.show()

    return D, D_dual


def plot_at_QWz_2d_symmetric(sim, params, QW_z, correct_apod):
    import matplotlib.pyplot as plt

    if (params is None) or (sim is None):
        print('Please include the parameters and a simulation as arguments')
        return 0

    if np.size(params['layer-epsilons'][0]) == 1:
        n_measure = np.sqrt(np.real(params['layer-epsilons'][0]))
    else:
        n_measure = np.sqrt(np.real(directivity.rms(params['layer-epsilons'][0][0][0], params['layer-epsilons'][0][1][1], params['layer-epsilons'][0][2][2])))

    k_inplane = np.linspace(-directivity.NA, +directivity.NA, params['reciprocity-N'])
    target_k = params['target-k']
    kx_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[0]), target_k[0])
    ky_range = np.insert(k_inplane, np.searchsorted(k_inplane, target_k[1]), target_k[1])
    ky, kx = np.meshgrid(ky_range, kx_range)

    QW_xy = QW_xy_2d_symmetric(sim, params)
    I = {'dual': 0}
    D = {}

    for pol in params['polarization']:
        I_kx_ky = []
        for r in range(len(kx_range)):
            row = []
            for c in range(len(ky_range)):
                row.append(directivity.emission_k_2d(sim, params, QW_xy, [QW_z], kx[r, c], ky[r, c], pol)[0])
            I_kx_ky.append(row)

        I_kx_ky = np.array(I_kx_ky)

        if correct_apod:
            apod = []
            for r in range(len(kx_range)):
                row = []
                for c in range(len(ky_range)):
                    if (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2)) > directivity.NA:
                        row.append(1)
                    else:
                        row.append(1 / np.sqrt(1 - (np.sqrt(kx[r, c] ** 2 + ky[r, c] ** 2) / n_measure) ** 2))
                apod.append(row)
            apod = np.array(apod)
            I_kx_ky *= apod

        I_target = I_kx_ky[np.where(kx_range == target_k[0])[0][0], np.where(ky_range == target_k[1])[0][0]]
        I_avg = np.trapz(np.trapz(I_kx_ky, x=kx_range, axis=0) / (kx_range[-1] - kx_range[0]), x=ky_range, axis=0) / (ky_range[-1] - ky_range[0])
        I_avg *= np.size(I_kx_ky) / np.size(I_kx_ky[np.nonzero(I_kx_ky)])
        D[pol] = I_target / I_avg

        I['dual'] += I_kx_ky

        I_kx_ky = I_kx_ky / np.max(I_kx_ky)

        plt.imshow(I_kx_ky.T, extent=[kx_range[0], kx_range[-1], ky_range[0], ky_range[-1]], cmap='inferno')
        plt.xlabel('$k_x$/$k_0$')
        plt.ylabel('$k_y$/$k_0$')
        plt.title(pol + '-pol emissions from QW depth ' + str(QW_z) + ' um (symmetric notch) \n D = ' + str(np.round(D[pol], 2)))
        plt.colorbar()
        plt.show()

    I['dual'] /= np.max(I['dual'])
    D_dual = D['s'] + D['p'] - np.abs(D['s'] - D['p'])

    plt.imshow(I['dual'].T, extent=[kx_range[0], kx_range[-1], ky_range[0], ky_range[-1]], cmap='inferno')
    plt.xlabel('$k_x$/$k_0$')
    plt.ylabel('$k_y$/$k_0$')
    plt.title('dual-pol emissions from QW depth ' + str(QW_z) + ' um (symmetric notch) \n D = ' + str(np.round(D_dual, 2)))
    plt.colorbar()
    plt.show()
    return I


def FoM_2d_symmetric(params):
    import gc

    # 3 physical QWs from the already-grown epitaxy, fixed positions (NOT a
    # scan-for-the-best-depth) -- combined below via a relative-intensity
    # weighted sum, not argmax (all 3 genuinely emit simultaneously; picking
    # only the best-directivity one would misrepresent the real device).
    QW_z_range = params['QW-depths-fixed']
    weights = np.array(params['QW-relative-intensities'])

    # 'n-workers' > 1 in params routes through the multiprocessing Pool version
    # (D_z_2d_symmetric_mp) instead of the single-core serial version -- see
    # the "Parallelism note" at the top of this file. Only the dual-pol path
    # (below) supports it; matches the pre-existing dual-pol-only usage.
    n_workers = params.get('n-workers', 1)

    D_z = {'s': None, 'p': None, 'dual': None}

    if len(params['polarization']) == 1:
        sim = struct_2d_symmetric_notch(params)
        pol = params['polarization'][0]
        D_z[pol] = D_z_2d_symmetric(sim, params, QW_z_range)
        fom = float(np.dot(D_z[pol], weights))
        print(pol + '-directivity (weighted over 3 QWs): ' + str(fom))
        del sim
        gc.collect()
        return fom, QW_z_range
    else:
        if n_workers > 1:
            D_z['dual'] = D_z_2d_symmetric_mp(params, QW_z_range, n_workers=n_workers)
        else:
            sim = struct_2d_symmetric_notch(params)
            D_z['dual'] = D_z_2d_symmetric(sim, params, QW_z_range)
            del sim
        fom = float(np.dot(D_z['dual'], weights))
        print('dual-directivity (weighted over 3 QWs): ' + str(fom))
        gc.collect()
        return fom, QW_z_range


def FoM_symmetric(dim, params, queue=None):
    match dim:
        case "2-d":
            result = FoM_2d_symmetric(params)
            if queue is not None:
                queue.put(result)
            return result
        case _:
            print('Only \'2-d\' is implemented for the symmetric-notch script')
            return 0


# =============================================================================
# Ax-driven optimization loop, mirroring dOpt.D_opt
# =============================================================================

def D_opt_symmetric(dim, variables, params, constraints, trials,
                     sobol_max_parallelism=5, botorch_max_parallelism=3,
                     checkpoint_path=None, resume=False):
    """
    sobol_max_parallelism / botorch_max_parallelism: concurrent-trial counts
    for the two GenerationStrategy steps. Defaults (5/3) match the original
    tuning for a 20-core local machine at n-workers=4 (4*5=20, 4*3=12 --
    BoTorch under-utilizes even there). For Pod's 40-core batch nodes,
    equalizing both to 4 (with n-workers=10, i.e. 4*10=40) fully utilizes the
    node in both phases instead of leaving 16 cores idle through BoTorch
    (which is most of the trial budget) -- confirmed with the user 2026-09-08.
    Remember multiprocessing.Process/Pool here are single-node only (fork-based)
    -- (Ax parallelism) x n-workers must fit within ONE node's core count,
    not the cluster total.

    checkpoint_path / resume: if checkpoint_path is given, ax_client state is
    saved to that JSON file after every completed/abandoned trial (via Ax's
    own save_to_json_file), so a multi-hour/day production run survives node
    failure, preemption, or hitting the SLURM time limit -- just resubmit the
    same script with resume=True and it picks up from the last saved trial
    instead of starting over. resume=True with no existing checkpoint file is
    a safe no-op (starts fresh, as if resume=False).
    """
    try:
        mp.set_start_method('fork')
    except RuntimeError:
        if mp.get_start_method() == 'spawn':
            print('Somehow the start method got set to spawn. Please restart the kernel.')
            sys.exit()

    training_count, learning_count = trials
    trial_count = training_count + learning_count

    if resume and checkpoint_path and os.path.exists(checkpoint_path):
        print(f"Resuming from checkpoint: {checkpoint_path}")
        ax_client = AxClient.load_from_json_file(checkpoint_path)
        completed = len(ax_client.experiment.trials)
        print(f"{completed} of {trial_count} trials already completed/abandoned; continuing.")
    else:
        gs = GenerationStrategy(
            steps=[
                GenerationStep(
                    model=Models.SOBOL,
                    num_trials=training_count,
                    min_trials_observed=training_count,
                    max_parallelism=sobol_max_parallelism,
                    model_kwargs={"seed": random.randint(1, 99),
                                  "fallback_to_sample_polytope": True},
                    model_gen_kwargs={'model_gen_options': {"max_rs_draws": 1.1e7}},
                ),
                GenerationStep(
                    model=Models.BOTORCH_MODULAR,
                    num_trials=-1,
                    max_parallelism=botorch_max_parallelism,
                ),
            ]
        )

        ax_client = AxClient(gs)

        ax_client.create_experiment(
            name='symmetric_notch_experiment',
            parameters=variables,
            objectives={"Directivity": ObjectiveProperties(minimize=False)},
            parameter_constraints=constraints,
        )
        completed = 0

    def evaluate(parameterization):
        params['period'] = []
        params['ribbon-centers'] = []
        params['ribbon-widths'] = []
        params['notch-centers'] = []
        params['notch-widths'] = []
        for n in [v['name'] for v in variables]:
            if n[-1].isdigit():
                params[n[:-2]].append(np.round(parameterization.get(n), 3))
        # 'etched-GaN-thickness' isn't index-suffixed (only one value, not a
        # per-ribbon/notch list), so the generic loop above skips it --
        # assign it explicitly, then derive the two GaN sub-layer thicknesses
        # (uniform-GaN is what's left of the fixed, already-grown total).
        params['etched-GaN-thickness'] = np.round(parameterization.get('etched-GaN-thickness'), 3)
        params['layer-thicknesses'][2] = params['etched-GaN-thickness']
        params['layer-thicknesses'][1] = params['total-GaN-thickness'] - params['etched-GaN-thickness']
        apply_sidewall_derivations(params)  # no-op unless params['sidewall-tan'] is set
        print("Printing params now: ")
        print(params)
        q = mp.Queue()
        p = mp.Process(target=FoM_symmetric, args=(dim, params, q,))
        p.start()
        p.join()
        results = q.get()
        return {"Directivity": (results, 0.0)}

    results_ls = [['Directivity', 'QW depth', 'Input params']]

    for i in range(completed, trial_count):
        parameterization, trial_index = ax_client.get_next_trial()
        try:
            D, QW_depth = evaluate(parameterization)['Directivity'][0]
        except ZeroDivisionError:
            ax_client.abandon_trial(trial_index)
            print("Trial abandoned. QW_xy was likely empty.")
            if checkpoint_path:
                ax_client.save_to_json_file(checkpoint_path)
            continue
        # Record the 3-decimal-rounded values evaluate() actually built the
        # structure from, not Ax's raw parameterization (fixed 2026-10-08 --
        # see CLAUDE.md's CSV rounding-mismatch gotcha, 2026-09-16).
        results_ls.append([D, QW_depth, {k: float(np.round(v, 3)) for k, v in parameterization.items()}])
        ax_client.complete_trial(trial_index=trial_index, raw_data=D)
        if checkpoint_path:
            ax_client.save_to_json_file(checkpoint_path)
        print('\n')

    # NOTE: results_ls/n_results only cover trials completed IN THIS PROCESS
    # invocation -- on a resumed run, ax_client (and its checkpoint file)
    # holds the FULL trial history, but results_ls does not. trials_as_df
    # below is aligned to match via .tail(), defensively, since a mismatch
    # here (e.g. an abandoned trial in this run's tail segment) shouldn't
    # crash the final reporting step of a possibly multi-day job -- the full
    # history is always recoverable from the checkpoint JSON regardless.
    n_results = len(results_ls) - 1
    trials_df = pd.DataFrame(data=results_ls[1:], columns=results_ls[0])
    ax_df = ax_client.generation_strategy.trials_as_df
    gen_model_col = ax_df["Generation Model"].tail(n_results).reset_index(drop=True)
    if len(gen_model_col) != n_results:
        print(f"Warning: Generation Model column length mismatch ({len(gen_model_col)} vs {n_results} trials this run) -- filling with 'unknown'.")
        gen_model_col = pd.Series(['unknown'] * n_results)
    trials_df.insert(loc=len(trials_df.columns), column="Generation Model", value=gen_model_col)
    print(trials_df)

    best_input, best_output = ax_client.get_best_parameters()
    print(best_input)
    means, covariances = best_output
    print(means)

    header = ['\'D\'', '\'QW depth\'', '\'variables\'', '\'method\'', '\'fixed parameters\'']
    if n_results > 0:
        data = trials_df.to_numpy()
        p_array = np.reshape(np.repeat(params, n_results), (n_results, 1))
        data = np.append(data, p_array, 1)
        data = np.vstack([header, data])
    else:
        data = np.array([header])  # e.g. resuming a checkpoint that already had every trial completed

    return data, ax_client


# =============================================================================
# Fixed parameters (2026-09-02 decisions -- confirmed with user before running)
# =============================================================================
# - Notch depth: derived from min-mesa-width (bilateral cut to a fixed central
#   mesa strip), NOT an independent free variable.
# - Layer stack (updated 2026-09-08): sapp / uniform-GaN / etched-GaN / ITO /
#   air @ 480 nm. Total GaN thickness fixed at 2.500 um (epitaxy already
#   grown) -- only the etched/uniform split is searched, via the free
#   'etched-GaN-thickness' variable, bounds [0.300, 1.100] um (raised from
#   the Lumerical sibling's [0.250, 1.100] so all 3 QWs always stay within
#   the etched region). uniform-GaN-thickness is derived, not independently
#   free (see evaluate() in D_opt_symmetric). Epsilons reused from dOpt.py's
#   existing 480 nm block -- material dispersion doesn't change with thickness.
# - Geometry: 2 ribbons, 2 notches (updated 2026-09-08; notches are NOT
#   ribbon-indexed -- see struct_2d_symmetric_notch, every ribbon gets the
#   same shared notch list, with per-ribbon-derived depth), target-k = (0, 0)
#   (normal emission). Period upper bound raised 2026-09-08 from 1.5*wavelength
#   to 2.0*wavelength.
# - QW depth: 3 fixed physical QWs from the already-grown epitaxy, at
#   2.200/2.209/2.219 um (measured from sapphire), NOT scanned. Combined via a
#   relative-intensity-weighted sum (0.45/0.33/0.22, matching the Lumerical
#   sibling's find_fixed_QW_FoM weighting for this same QW stack -- see
#   LumRCWA/nanonotches/directivity.py and plotting_optimization_results.py's
#   QW_fixed = [2.200, 2.209, 2.219] example), not argmax -- all 3 QWs
#   genuinely emit simultaneously in the real device.

params_2d = {
    'Fourier-N': 90,
    'wavelength': 0.480,
    'reciprocity-N': 26,
    'polarization': ['s', 'p'],
    'layer-count': 5,
    'layer-names': ['sapp', 'uniform-GaN', 'etched-GaN', 'ITO', 'air'],  # reciprocity plane waves are incident from first layer
    # uniform-GaN / etched-GaN thicknesses are populated per-trial by
    # D_opt_symmetric's evaluate() from 'total-GaN-thickness' minus the free
    # 'etched-GaN-thickness' variable (see var_2d) -- epitaxy is already grown
    # (total GaN thickness fixed), only the etch depth into it is searched.
    'layer-thicknesses': [0, None, None, 0.120, 0],
    'layer-materials': ['c-sapp', 'c-GaN', 'c-GaN', 'ITO', 'vac'],
    'layer-epsilons': [(  # sapp, GaN, ITO, air @ 480 nm -- same dispersion values as dOpt.py's 480 nm block
        (3.0761 + 0.073668j, 0, 0),   # ordinary
        (0, 3.0761 + 0.073668j, 0),   # ordinary
        (0, 0, 2.9890 + 0.069160j)    # extraordinary
    ), (
        (2.4582 ** 2, 0, 0),          # ordinary axis
        (0, 2.4582 ** 2, 0),          # ordinary axis
        (0, 0, 2.3123 ** 2)           # extraordinary axis
    ), (
        (2.4582 ** 2, 0, 0),          # ordinary axis (etched-GaN -- same material as uniform-GaN)
        (0, 2.4582 ** 2, 0),          # ordinary axis
        (0, 0, 2.3123 ** 2)           # extraordinary axis
    ),
        3.7430 + 0.017632j,  # ITO index
        1.00                 # Vacuum index
    ],
    'layer-is-etched': [False, False, True, True, False],
    'QW-layer': 2,  # etched-GaN (unused by the live 2-d symmetric-notch FoM path today; kept for consistency)
    'ribbon-count': 2,
    'notch-count': 2,
    'target-k': (0, 0),  # (kx, ky)
    'total-GaN-thickness': 2.500,  # um; epitaxy already grown, fixed -- only the uniform/etched split is searched
    # 3 physical QWs from the already-grown epitaxy, measured from sapphire --
    # fixed positions, NOT scanned, ascending (index 0 closest to sapphire,
    # index 2 closest to the surface/etched region). Weighted by
    # 'QW-relative-intensities', confirmed with the user 2026-09-08: the QW
    # FURTHEST from sapphire gets the LARGEST weight (consistent with
    # standard InGaN/GaN MQW LED physics -- the QW closest to the p-side/
    # surface typically dominates emission due to poor hole-diffusion length
    # limiting carrier injection into deeper QWs). The Lumerical sibling's
    # LumRCWA/nanonotches/directivity.py find_fixed_QW_FoM uses the same
    # weight values but doesn't itself pin down this ordering (its QW_fixed
    # example in plotting_optimization_results.py is never executed against
    # a live weight assignment) -- the user's confirmation is what settles it.
    'QW-depths-fixed': [2.200, 2.209, 2.219],
    'QW-relative-intensities': [0.22, 0.33, 0.45],
    'min-mesa-width': 0.050,  # um; fixed central mesa strip left by the symmetric notch cut
    # Multiprocessing workers per FoM evaluation (see D_z_2d_symmetric_mp).
    # NOTE: D_opt_symmetric's Ax GenerationStrategy also runs multiple trials
    # concurrently (max_parallelism=5 during Sobol, =3 during BoTorch), each
    # in its own process -- total concurrent processes is roughly
    # (Ax max_parallelism) x (n-workers). This machine has 20 cores; 4 workers
    # x 5 concurrent Sobol trials = 20, so 4 is a reasonable starting point,
    # not something to raise without also checking Ax's max_parallelism.
    'n-workers': 4,
    # The params below will be populated by D_opt_symmetric's evaluate() from 'var_2d'
    'period': [],
    'ribbon-centers': [],
    'ribbon-widths': [],
    'notch-centers': [],
    'notch-widths': [],
    'etched-GaN-thickness': 0.0,
}

min_period = params_2d['wavelength'] * 0.50
max_period = params_2d['wavelength'] * 2.00


def make_search_space(min_trench_width=0.050, min_mesa_width=0.050):
    """
    Build (var_2d, constraints) for params_2d's ribbon/notch counts at the
    given minimum feature sizes (um, as-drawn top outline). Defaults (50 nm)
    reproduce the 2026-09 production run's search space exactly -- the
    module-level var_2d/constraints below. The sloped re-optimization
    (2026-10) calls make_search_space(0.055, 0.055) and must ALSO set
    params['min-mesa-width'] = 0.055 so the built geometry matches.
    """
    var_2d = []
    for p in range(2):
        var_2d.append({'name': 'period-' + str(p),
                        'type': 'range',
                        'bounds': [min_period, max_period]
                        })
    for r in range(params_2d['ribbon-count']):
        var_2d.append({'name': 'ribbon-centers-' + str(r),
                        'type': 'range',
                        'bounds': [r * min_period / params_2d['ribbon-count'] + min_mesa_width / 2 + min_trench_width / 2, (r + 1) * max_period / params_2d['ribbon-count'] - min_mesa_width / 2 - min_trench_width / 2]
                        })
        var_2d.append({'name': 'ribbon-widths-' + str(r),
                        'type': 'range',
                        'bounds': [min_mesa_width, max_period / params_2d['ribbon-count'] - min_trench_width / 2]
                        })
    for n in range(params_2d['notch-count']):
        var_2d.append({'name': 'notch-centers-' + str(n),
                        'type': 'range',
                        'bounds': [n * min_period / params_2d['notch-count'] + min_mesa_width / 2 + min_trench_width / 2, (n + 1) * max_period / params_2d['notch-count'] - min_mesa_width / 2 - min_trench_width / 2]
                        })
        var_2d.append({'name': 'notch-widths-' + str(n),
                        'type': 'range',
                        'bounds': [min_trench_width, max_period / params_2d['notch-count'] - min_mesa_width / 2]
                        })
        # Note: no 'notch-depths' variable -- depth is derived from min-mesa-width, see struct_2d_symmetric_notch

    # Etch depth into the (fixed-total) GaN stack -- NOT indexed (no trailing
    # '-N'), so D_opt_symmetric's evaluate() assigns it explicitly rather than
    # through the generic per-index append loop. Lower bound raised from the
    # Lumerical sibling's 0.250 to 0.300 um so all 3 fixed QW depths (shallowest
    # at 2.500 - 2.219 = 0.281 um below the surface) always fall within the
    # etched region, confirmed with the user 2026-09-08.
    var_2d.append({'name': 'etched-GaN-thickness',
                    'type': 'range',
                    'bounds': [0.300, 1.100]
                    })

    constraints = []
    for r in range(params_2d['ribbon-count']):
        constraints.append('ribbon-widths-' + str(r) + ' - ' + str(round(1 / params_2d['ribbon-count'], 6)) + '*period-0 <= ' + str(-min_trench_width / 2))
        constraints.append('ribbon-centers-' + str(r) + ' - 0.5*ribbon-widths-' + str(r) + ' - ' + str(round(r / params_2d['ribbon-count'], 6)) + '*period-0 >= ' + str(min_trench_width / 2))
        constraints.append('ribbon-centers-' + str(r) + ' + 0.5*ribbon-widths-' + str(r) + ' - ' + str(round((r + 1) / params_2d['ribbon-count'], 6)) + '*period-0 <= ' + str(-min_trench_width / 2))
    for n in range(params_2d['notch-count']):
        constraints.append('notch-widths-' + str(n) + ' - ' + str(round(1 / params_2d['notch-count'], 6)) + '*period-1 <= ' + str(-min_mesa_width / 2))
        constraints.append('notch-centers-' + str(n) + ' - 0.5*notch-widths-' + str(n) + ' - ' + str(round(n / params_2d['notch-count'], 6)) + '*period-1 >= ' + str(min_mesa_width / 2))
        constraints.append('notch-centers-' + str(n) + ' + 0.5*notch-widths-' + str(n) + ' - ' + str(round((n + 1) / params_2d['notch-count'], 6)) + '*period-1 <= ' + str(-min_mesa_width / 2))
    # No ribbon-width-vs-notch-depth constraint needed: depth is derived so the
    # remaining mesa is always exactly min_mesa_width, guaranteed by construction
    # as long as ribbon-widths-r >= min_mesa_width (already the variable's lower bound).
    return var_2d, constraints


def sloped_constraints(tan, ito_t, min_base_trench=0.0):
    """
    Extra linear Ax constraints for the fixed-angle sloped taper (k = tan):
    at the etch floor each ribbon edge sits k*(etched-GaN-thickness + ito_t)
    further out than drawn, so require the BASE footprint to keep a trench
    >= min_base_trench between ribbons and stay inside its half of the cell
    (same slot structure as make_search_space's top-outline constraints:
    ribbon r lives in [r/2, (r+1)/2]*period-0, half the trench on each side).
    Keeps S4 polygons from overlapping or leaving the unit cell. Notches get
    no extra constraint -- they may pinch shut toward the base (V-groove).
    """
    k = float(tan)
    cons = []
    n_r = params_2d['ribbon-count']
    for r in range(n_r):
        cons.append(f'ribbon-widths-{r} - {round(1 / n_r, 6)}*period-0 + {2 * k:.8f}*etched-GaN-thickness <= {-(min_base_trench + 2 * k * ito_t):.8f}')
        cons.append(f'ribbon-centers-{r} - 0.5*ribbon-widths-{r} - {round(r / n_r, 6)}*period-0 - {k:.8f}*etched-GaN-thickness >= {min_base_trench / 2 + k * ito_t:.8f}')
        cons.append(f'ribbon-centers-{r} + 0.5*ribbon-widths-{r} - {round((r + 1) / n_r, 6)}*period-0 + {k:.8f}*etched-GaN-thickness <= {-(min_base_trench / 2 + k * ito_t):.8f}')
    return cons


min_trench_width = 0.050
min_mesa_width = params_2d['min-mesa-width']
var_2d, constraints = make_search_space(min_trench_width, min_mesa_width)


# =============================================================================
# Proposed run (NOT executed automatically -- review, then run this section yourself)
# =============================================================================
# training_count = 10 * len(var_2d)   # 60
# learning_count = 3 * training_count  # 180
# tic = time.time()
# data, client = D_opt_symmetric(dim, var_2d, params_2d, constraints, (training_count, learning_count))
# toc = time.time()
# print('Total optimization time: ' + str(toc - tic) + ' seconds')


# =============================================================================
# Quick structure sanity check (NOT executed automatically -- uncomment to try)
# =============================================================================
# sanity_params = dict(params_2d)
# sanity_params['period'] = [0.480, 0.480]
# sanity_params['ribbon-centers'] = [0.240]
# sanity_params['ribbon-widths'] = [0.300]
# sanity_params['notch-centers'] = [0.240]
# sanity_params['notch-widths'] = [0.150]
# I = plot_at_QWz_2d_symmetric(struct_2d_symmetric_notch(sanity_params), sanity_params, sanity_params['QW-depth-fixed'], correct_apod=True)
