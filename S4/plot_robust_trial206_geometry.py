#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
To-scale sketch of the angle-robust winner (trial 206, 2026-11 robust run;
results/production_run_results/2026-11-10/robust_SUMMARY.md).

(a) top view of one unit cell: notched ribbons, as-drawn top outline (solid)
    and the base footprint at the 2.55 deg central taper (dashed), the same
    isotropic offset struct_2d_symmetric_notch applies (ribbon + mesa edges
    pushed out, notch bands narrowed by the wall offset).
(b) side view, x-z cut at y = 0.476 um (between the two notch bands, full
    ribbon width), with the notch-band (mesa) cross-section dashed.

Geometry follows symmetric_notch_dOpt.struct_2d_symmetric_notch's
ribbon_verts(); parameters are the as-evaluated (3-decimal) values from
validate_robust_top12_N500_results_part0of3.json. Pure matplotlib, no S4.
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import numpy as np

plt.rcParams['axes.grid'] = False
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '../results/production_run_results/2026-11-10/robust_trial206_geometry')

P = {'period-0': 0.797, 'period-1': 0.919,
     'ribbon-centers-0': 0.103, 'ribbon-widths-0': 0.106,
     'ribbon-centers-1': 0.505, 'ribbon-widths-1': 0.110,
     'notch-centers-0': 0.254, 'notch-widths-0': 0.293,
     'notch-centers-1': 0.681, 'notch-widths-1': 0.258,
     'etched-GaN-thickness': 0.663}
MESA = 0.055           # fixed central mesa (min feature), um
ITO = 0.120
GAN_TOTAL = 2.500
QWS = (2.200, 2.209, 2.219)
QW_W = (0.22, 0.33, 0.45)
DEGS = (2.3, 2.55, 2.8)
DEG_DRAW = 2.55

LX, LY = P['period-0'], P['period-1']
ETCH = P['etched-GaN-thickness']
Z_BASE = GAN_TOTAL - ETCH          # etch floor (top of uniform GaN)
Z_TOP = GAN_TOTAL + ITO
H = ETCH + ITO                     # tapered block height


def wall(deg):
    return np.tan(np.radians(deg)) * H


W = wall(DEG_DRAW)
RIBBONS = [(P['ribbon-centers-0'], P['ribbon-widths-0']), (P['ribbon-centers-1'], P['ribbon-widths-1'])]
NOTCHES = sorted([(P['notch-centers-0'], P['notch-widths-0']), (P['notch-centers-1'], P['notch-widths-1'])])


def ribbon_poly(c, w, gw):
    """Same vertex walk as struct_2d_symmetric_notch.ribbon_verts."""
    xl, xr = c - w / 2 - gw, c + w / 2 + gw
    xli, xri = c - MESA / 2 - gw, c + MESA / 2 + gw
    pts = [[xl, 0], [xr, 0]]
    for nc, nw in NOTCHES:
        h = max(0.0, nw / 2 - gw)
        pts += [[xr, nc - h], [xri, nc - h], [xri, nc + h], [xr, nc + h]]
    pts += [[xr, LY], [xl, LY]]
    for nc, nw in reversed(NOTCHES):
        h = max(0.0, nw / 2 - gw)
        pts += [[xl, nc + h], [xli, nc + h], [xli, nc - h], [xl, nc - h]]
    return np.array(pts)


C_GAN, C_GAN_E = '#b9cde0', '#3b5b7a'
C_ITO = '#f2c48d'
C_SAPP = '#e6e6e6'
C_DIM = '#b03a2e'      # optimized-parameter labels
C_FIX = '#555555'      # fixed / derived labels
# index-aligned with QWS/QW_W: darkest = largest weight = QW furthest from sapphire (2.219, p-side)
C_QW = ('#c9aee6', '#9a6fcf', '#5a2d8c')


def dim(ax, p0, p1, text, color=C_DIM, txt_xy=None, ha='center', va='center', fs=8.5, rot=0, lw=0.9):
    ax.annotate('', xy=p1, xytext=p0, arrowprops=dict(arrowstyle='<->', color=color, lw=lw,
                                                     shrinkA=0, shrinkB=0))
    if txt_xy is None:
        txt_xy = ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2)
    ax.text(*txt_xy, text, color=color, ha=ha, va=va, fontsize=fs, rotation=rot,
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85))


fig, (axt, axs) = plt.subplots(1, 2, figsize=(14.5, 7.6), gridspec_kw={'width_ratios': [1.0, 1.05]})

# ---------------- (a) top view ----------------
ax = axt
ax.add_patch(Rectangle((0, 0), LX, LY, fc='white', ec='k', lw=1.0, ls='-', zorder=0))
# faint neighbour copies for periodic context
for dx in (-LX, 0, LX):
    for dy in (-LY, 0, LY):
        if dx == 0 and dy == 0:
            continue
        for c, w in RIBBONS:
            ax.add_patch(Polygon(ribbon_poly(c, w, 0) + [dx, dy], closed=True, fc=C_GAN, ec='none', alpha=0.25, zorder=1))
# notch bands
for i, (nc, nw) in enumerate(NOTCHES):
    ax.add_patch(Rectangle((0, nc - nw / 2), LX, nw, fc='#fbeee6', ec='none', zorder=0.5))
for c, w in RIBBONS:
    ax.add_patch(Polygon(ribbon_poly(c, w, 0), closed=True, fc=C_GAN, ec=C_GAN_E, lw=1.2, zorder=2))
    ax.add_patch(Polygon(ribbon_poly(c, w, W), closed=True, fc='none', ec=C_GAN_E, lw=0.8, ls=(0, (3, 2)), zorder=3))
    ax.plot([c, c], [-0.02, LY + 0.02], color=C_GAN_E, lw=0.5, ls=':', zorder=3)

# periods
dim(ax, (0, -0.07), (LX, -0.07), 'period-0 = 0.797', txt_xy=(LX / 2, -0.07))
dim(ax, (-0.075, 0), (-0.075, LY), 'period-1 = 0.919', txt_xy=(-0.075, LY / 2), rot=90)
# ribbon centers (from cell origin, along x, above the cell)
dim(ax, (0, LY + 0.045), (RIBBONS[0][0], LY + 0.045), 'ribbon-centers-0\n= 0.103',
    txt_xy=(RIBBONS[0][0] + 0.012, LY + 0.105), ha='left')
dim(ax, (0, LY + 0.165), (RIBBONS[1][0], LY + 0.165), 'ribbon-centers-1 = 0.505', txt_xy=(RIBBONS[1][0] + 0.012, LY + 0.165), ha='left')
# ribbon widths (in the full-width region between the notch bands)
yw = 0.476
ax.plot([0, LX], [yw, yw], color='#777777', lw=0.7, ls='-.', zorder=1.5)
ax.text(0.33, yw - 0.035, 'cut for (b)', fontsize=7.5, color='#555555', ha='center', va='top')
for i, (c, w) in enumerate(RIBBONS):
    dim(ax, (c - w / 2, yw), (c + w / 2, yw), '', lw=1.0)
    ax.text(c + w / 2 + 0.012, yw, f'ribbon-widths-{i}\n= {w:.3f}', color=C_DIM, fontsize=8.5, ha='left', va='center',
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85))
# notch centers / widths (right of the cell); notch-k labelled in Ax order
order = {P['notch-centers-0']: 0, P['notch-centers-1']: 1}
for nc, nw in NOTCHES:
    k = order[nc]
    xc = LX + 0.05 + 0.1 * k
    dim(ax, (xc, 0), (xc, nc), '', lw=0.8)
    ax.text(xc + 0.01, nc * 0.5, f'notch-centers-{k}\n= {nc:.3f}', color=C_DIM, fontsize=8.5, rotation=90,
            ha='left', va='center')
    ax.plot([LX, xc + 0.02], [nc, nc], color=C_DIM, lw=0.5, ls=':')
    xw = 0.30
    dim(ax, (xw, nc - nw / 2), (xw, nc + nw / 2), f'notch-widths-{k}\n= {nw:.3f}', txt_xy=(xw, nc))
# mesa (fixed)
c1, _ = RIBBONS[1]
yn = NOTCHES[1][0]
ax.annotate('', xy=(c1 + MESA / 2, yn), xytext=(c1 - MESA / 2, yn),
            arrowprops=dict(arrowstyle='<->', color=C_FIX, lw=0.8, shrinkA=0, shrinkB=0), zorder=5)
ax.annotate('central mesa 0.055\n(fixed, 55 nm min. feature)', xy=(c1 + MESA / 2, yn), xytext=(c1 + 0.09, yn + 0.075),
            fontsize=8, color=C_FIX, arrowprops=dict(arrowstyle='-', color=C_FIX, lw=0.6))
ax.text(0.02, 0.02, 'origin (0, 0)', fontsize=7.5, color=C_FIX, va='bottom')
ax.set_xlim(-0.16, LX + 0.30)
ax.set_ylim(-0.14, LY + 0.24)
ax.set_aspect('equal')
ax.set_xlabel('x (µm)')
ax.set_ylabel('y (µm)')
ax.set_title('(a) Top view, one unit cell (to scale)', loc='left', fontsize=11)
from matplotlib.lines import Line2D
leg = [Rectangle((0, 0), 1, 1, fc=C_GAN, ec=C_GAN_E, label='GaN/ITO, top (as-drawn) outline'),
       Line2D([], [], color=C_GAN_E, ls=(0, (3, 2)), lw=0.8, label=f'base footprint at {DEG_DRAW}° taper (+{1000 * W:.0f} nm/edge)'),
       Rectangle((0, 0), 1, 1, fc='#fbeee6', ec='none', label='notch bands (cut from both ribbon edges)')]
ax.legend(handles=leg, loc='upper left', bbox_to_anchor=(0.0, -0.09), fontsize=8, frameon=False, ncol=1)

# ---------------- (b) side view ----------------
ax = axs
Z0 = 1.55          # view truncated inside the uniform GaN
XMIN, XMAX = -0.05, LX + 0.05
XR = LX + 0.55
ax.add_patch(Rectangle((XMIN - 0.02, Z0), XR - XMIN + 0.02, Z_BASE - Z0, fc=C_GAN, ec='none', zorder=1))
ax.axhline(Z_BASE, xmin=0, xmax=1, color=C_GAN_E, lw=0.6, zorder=2)
for xv in (0, LX):
    ax.axvline(xv, color='k', lw=0.6, ls=':', zorder=0)


def side_poly(c, half_top):
    """x-z section through a tapered block: half-width half_top at Z_TOP, +W at Z_BASE."""
    return np.array([[c - half_top - W, Z_BASE], [c + half_top + W, Z_BASE],
                     [c + half_top, Z_TOP], [c - half_top, Z_TOP]])


def half_at(z, half_top):
    return half_top + W * (Z_TOP - z) / H


for c, w in RIBBONS:
    # GaN part (Z_BASE..2.5) and ITO part (2.5..Z_TOP) of the full-width section
    hb, hg = half_at(Z_BASE, w / 2), half_at(GAN_TOTAL, w / 2)
    ax.add_patch(Polygon([[c - hb, Z_BASE], [c + hb, Z_BASE], [c + hg, GAN_TOTAL], [c - hg, GAN_TOTAL]],
                         closed=True, fc=C_GAN, ec=C_GAN_E, lw=1.1, zorder=2))
    ax.add_patch(Polygon([[c - hg, GAN_TOTAL], [c + hg, GAN_TOTAL], [c + w / 2, Z_TOP], [c - w / 2, Z_TOP]],
                         closed=True, fc=C_ITO, ec='#a0652a', lw=1.1, zorder=2))
    # notch-band section (mesa), dashed
    ax.add_patch(Polygon(side_poly(c, MESA / 2), closed=True, fc='none', ec='#333333', lw=0.8,
                         ls=(0, (3, 2)), zorder=4))
    # QWs: only inside the material at their height
    for zq, col in zip(QWS, C_QW):
        h = half_at(zq, w / 2)
        ax.plot([c - h, c + h], [zq, zq], color=col, lw=1.0, zorder=5)

# break marker in the uniform GaN
for dz in (0.0, 0.02):
    ax.plot([XMIN - 0.02, XR], [Z0 + 0.02 + dz, Z0 + 0.04 + dz], color='white', lw=2.5, zorder=3)
ax.text((XMIN + XR) / 2, Z0 + 0.10, 'uniform GaN, 2.500 − 0.663 = 1.837 µm (sapphire below; view truncated)',
        fontsize=8.5, color=C_FIX, ha='center')
dim(ax, (0, Z0 + 0.22), (LX, Z0 + 0.22), 'period-0 = 0.797', txt_xy=(LX / 2, Z0 + 0.22))

c0, w0 = RIBBONS[0]
c1, w1 = RIBBONS[1]
xr = LX + 0.09                      # right-margin dimension column
for zz in (Z_BASE, GAN_TOTAL, Z_TOP):
    ax.plot([c1 + w1 / 2 + 0.02, xr + 0.02], [zz, zz], color=C_FIX, lw=0.5, ls=':')
dim(ax, (xr, Z_BASE), (xr, GAN_TOTAL), '')
ax.text(xr + 0.015, 2.36, 'etched-GaN-thickness\n= 0.663', color=C_DIM, fontsize=8.5, va='center')
dim(ax, (xr, GAN_TOTAL), (xr, Z_TOP), '', color=C_FIX)
ax.text(xr + 0.015, (GAN_TOTAL + Z_TOP) / 2, 'ITO 0.120 (fixed)', color=C_FIX, fontsize=8.5, va='center')
# QW depth below the GaN top (fixed), between the ribbons
xq = 0.33
ax.plot([c0 + w0 / 2 + 0.03, xq + 0.02], [GAN_TOTAL, GAN_TOTAL], color=C_FIX, lw=0.5, ls=':')
ax.plot([c0 + w0 / 2 + 0.05, xq + 0.02], [QWS[1], QWS[1]], color=C_FIX, lw=0.5, ls=':')
dim(ax, (xq, QWS[1]), (xq, GAN_TOTAL), '', color=C_FIX)
ax.text(xq - 0.012, (QWS[1] + GAN_TOTAL) / 2, '0.28–0.30\nbelow\nGaN top', color=C_FIX, fontsize=8, va='center', ha='right')
ax.annotate('3 fixed QWs at\nz = 2.200 / 2.209 / 2.219\n(weights 0.22 / 0.33 / 0.45:\ntop QW, nearest the p-side,\nweighted most; darker = more);\nemitters only inside GaN',
            xy=(c1 + half_at(QWS[1], w1 / 2) - 0.005, QWS[1]), xytext=(xr + 0.015, 2.10), fontsize=8, color=C_QW[2],
            va='center', arrowprops=dict(arrowstyle='->', color=C_QW[2], lw=0.7))
# taper (fixed angles, robust objective)
ax.annotate(f'sidewall taper θ = 2.3 / 2.55 / 2.8°\noff vertical (objective = mean D\nover the three; drawn at {DEG_DRAW}°)\n'
            f'wall = tan θ·(0.663 + 0.120)\n= '
            f'{1000 * wall(2.3):.1f} / {1000 * wall(2.55):.1f} / {1000 * wall(2.8):.1f} nm per edge',
            xy=(c1 + half_at(2.38, w1 / 2) - 0.004, 2.38), xytext=(xr - 0.07, 2.92), va='top', fontsize=8, color=C_FIX,
            arrowprops=dict(arrowstyle='->', color=C_FIX, lw=0.7))
# ribbon widths at top
for i, (c, w) in enumerate(RIBBONS):
    dim(ax, (c - w / 2, Z_TOP + 0.025), (c + w / 2, Z_TOP + 0.025), '', lw=0.9)
    ax.text(c, Z_TOP + 0.06, f'ribbon-widths-{i}\n= {w:.3f} (top)', color=C_DIM, fontsize=8, ha='center', va='bottom')
ax.text(0.30, Z_TOP + 0.12, 'air', fontsize=9, color=C_FIX, ha='center')
ax.set_xlim(XMIN - 0.02, LX + 0.55)
ax.set_ylim(Z0, Z_TOP + 0.36)
ax.set_aspect('equal')
ax.set_xlabel('x (µm)')
ax.set_ylabel('z, height above sapphire (µm)')
ax.set_title('(b) Side view, x–z cut at y = 0.476 µm (to scale)', loc='left', fontsize=11)
leg = [Rectangle((0, 0), 1, 1, fc=C_GAN, ec=C_GAN_E, label='GaN (Sanford 2003)'),
       Rectangle((0, 0), 1, 1, fc=C_ITO, ec='#a0652a', label='ITO'),
       Line2D([], [], color='#333333', ls=(0, (3, 2)), lw=0.8, label='section through a notch band (55 nm mesa)'),
       Line2D([], [], color=C_QW[2], lw=1.0, label='QWs (darker = higher weight)')]
ax.legend(handles=leg, loc='upper left', bbox_to_anchor=(0.0, -0.09), fontsize=8, frameon=False, ncol=2)

fig.suptitle('Angle-robust winner, trial 206: N=500 mean D_dual 4.408 over 2.3 / 2.55 / 2.8° '
             '(red = optimized parameters, gray = fixed/derived; all lengths in µm)', fontsize=11.5)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(OUT + '.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT + '.pdf', bbox_inches='tight')
print('wrote', OUT + '.{png,pdf}')
