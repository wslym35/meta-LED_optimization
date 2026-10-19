#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Publication-style figures for the trial-394 fabrication-tolerance study
(OAT one-at-a-time sweep + Monte-Carlo combined-perturbation sweep). Reads
the two local results JSON files and produces:

  fig1_oat_tornado.{png,pdf}       -- tornado plot: for each parameter, the
                                       true [min, max] directivity spanned
                                       across all six +/-1/+/-2/+/-5 nm
                                       offsets, split blue/orange at the
                                       baseline crossing (some parameters,
                                       e.g. ribbon-widths-1, are slightly
                                       non-monotonic -- an interior offset
                                       can exceed the +/-5nm bar ends, which
                                       a naive "-5nm vs +5nm only" tornado
                                       would miss). Sorted by total range.
  fig2_montecarlo_distribution.{png,pdf}
                                    -- dot/strip plot of the 20 combined-
                                       perturbation draws, with baseline,
                                       mean +/- std, and the worst/best draws
                                       labeled.

Palette: fixed categorical slots 1 (blue, #2a78d6) and 2 (orange, #eb6834)
from the dataviz skill's validated 8-hue order (palette.md) -- this adjacent
pair is documented there as already clearing the CVD/normal-vision checks
(worst adjacent CVD Delta E 9.1 light, worst adjacent normal-vision Delta E
19.6 light), so it is reused as-is rather than re-validated locally (no node
available in this environment to run the palette validator script).
"""

import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = "../results/production_run_results/2026-09-15"
OAT_JSON = os.path.join(RESULTS_DIR, "sensitivity_trial394_oat_results.json")
MC_JSON = os.path.join(RESULTS_DIR, "sensitivity_trial394_montecarlo_results.json")
OUT_DIR = RESULTS_DIR

BLUE = "#2a78d6"      # categorical slot 1 -- below baseline (degradation)
ORANGE = "#eb6834"    # categorical slot 2 -- above baseline (improvement)
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
BASELINE_AXIS = "#c3c2b7"

PARAM_LABELS = {
    "period-0": "Period 0",
    "period-1": "Period 1",
    "ribbon-centers-0": "Ribbon 0 center",
    "ribbon-widths-0": "Ribbon 0 width",
    "ribbon-centers-1": "Ribbon 1 center",
    "ribbon-widths-1": "Ribbon 1 width",
    "notch-centers-0": "Notch 0 center",
    "notch-widths-0": "Notch 0 width",
    "notch-centers-1": "Notch 1 center",
    "notch-widths-1": "Notch 1 width",
    "etched-GaN-thickness": "Etched-GaN thickness",
}
MC_PARAMS = ["ribbon-widths-1", "ribbon-widths-0", "period-1", "period-0", "etched-GaN-thickness"]
# Overridden by make_sloped_fab_tolerance_figures.py for the sloped winner
DESIGN_LABEL = "trial 394"
SETTINGS_LABEL = "Fourier-N=500"
FILE_PREFIX = ""

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.edgecolor": BASELINE_AXIS,
    "axes.labelcolor": INK_PRIMARY,
    "text.color": INK_PRIMARY,
    "xtick.color": INK_SECONDARY,
    "ytick.color": INK_SECONDARY,
    "axes.linewidth": 0.8,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def load_json(path):
    with open(path) as f:
        return json.load(f)


def fig1_oat_tornado(oat):
    baseline_D = oat["baseline"]["D"]
    offsets = [-5, -2, -1, 1, 2, 5]

    rows = []
    for param in PARAM_LABELS:
        Ds = {o: oat[f"{param}_{o:+d}nm"]["D"] for o in offsets
              if f"{param}_{o:+d}nm" in oat and oat[f"{param}_{o:+d}nm"].get("D") is not None}
        if not Ds:
            continue
        D_min, D_max = min(Ds.values()), max(Ds.values())
        rows.append((param, Ds, D_min, D_max, D_max - D_min))
    rows.sort(key=lambda r: r[4])  # ascending range -> largest range ends up at top row

    fig, ax = plt.subplots(figsize=(7.2, 4.6))

    for i, (param, Ds, D_min, D_max, rng) in enumerate(rows):
        below_lo, below_hi = D_min, min(D_max, baseline_D)
        above_lo, above_hi = max(D_min, baseline_D), D_max
        if below_hi > below_lo:
            ax.barh(i, below_hi - below_lo, left=below_lo, height=0.58,
                    color=BLUE, zorder=3)
        if above_hi > above_lo:
            ax.barh(i, above_hi - above_lo, left=above_lo, height=0.58,
                    color=ORANGE, zorder=3)
        xs = [Ds[o] for o in offsets if o in Ds]
        ax.plot(xs, [i] * len(xs), color=INK_MUTED, linewidth=0.6, zorder=2, alpha=0.5)
        ax.plot(xs, [i] * len(xs), marker="o", markersize=2.4, linestyle="none",
                 color=INK_MUTED, markeredgewidth=0, zorder=4)

    ax.axvline(baseline_D, color=BASELINE_AXIS, linewidth=1.1, zorder=1)
    ax.text(baseline_D, len(rows) - 0.25, f"baseline\nD = {baseline_D:.2f}",
            ha="center", va="bottom", fontsize=7.5, color=INK_SECONDARY)

    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels([PARAM_LABELS[r[0]] for r in rows], fontsize=8.5)
    ax.set_xlabel("Directivity, D", fontsize=9.5)
    x_lo = min(r[2] for r in rows) - 0.2
    x_hi = max(max(r[3] for r in rows), baseline_D) + 0.15
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-0.7, len(rows) - 0.15)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRIDLINE, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

    legend_elems = [
        plt.Rectangle((0, 0), 1, 1, color=BLUE, label="Below baseline"),
        plt.Rectangle((0, 0), 1, 1, color=ORANGE, label="Above baseline"),
        plt.Line2D([0], [0], color=INK_MUTED, marker="o", markersize=4, lw=0.6,
                    label="±1, ±2, ±5 nm offsets"),
    ]
    ax.legend(handles=legend_elems, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False, fontsize=7.8, handlelength=1.3, borderaxespad=0.0)

    fig.subplots_adjust(left=0.19, right=0.78, top=0.95, bottom=0.24)
    fig.text(0.02, 0.045,
            "Figure 1. One-at-a-time (OAT) fabrication-tolerance sensitivity of %s (%s).\n"
            "Bars span the range of directivity achieved as each parameter alone is shifted by ±1, ±2, or ±5 nm from its\n"
            "nm-rounded value, holding all others fixed, colored by whether that value falls below (blue) or above (orange)\n"
            "the baseline. Rows sorted by total range, largest at top. Vertical line: baseline D = %.2f." % (DESIGN_LABEL, SETTINGS_LABEL, baseline_D),
            fontsize=7.3, color=INK_SECONDARY, va="bottom")

    fig.savefig(os.path.join(OUT_DIR, FILE_PREFIX + "fig1_oat_tornado.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, FILE_PREFIX + "fig1_oat_tornado.pdf"))
    plt.close(fig)
    print(f"wrote {FILE_PREFIX}fig1_oat_tornado.{{png,pdf}}")


def fig2_montecarlo_distribution(mc, baseline_D):
    draws = [mc[f"draw_{i:02d}"] for i in range(20) if f"draw_{i:02d}" in mc]
    Ds = np.array([d["D"] for d in draws])
    mean, std = Ds.mean(), Ds.std()
    worst_i = int(np.argmin(Ds))
    best_i = int(np.argmax(Ds))

    rng = np.random.default_rng(0)
    y_jitter = rng.uniform(-0.22, 0.22, size=len(Ds))

    fig, ax = plt.subplots(figsize=(7.0, 3.4))

    ax.axvspan(mean - std, mean + std, color=BLUE, alpha=0.10, zorder=1)
    ax.axvline(mean, color=BLUE, linewidth=1.3, zorder=3)
    ax.axvline(baseline_D, color=BASELINE_AXIS, linewidth=1.1, linestyle="--", zorder=2)

    colors = [ORANGE if i in (worst_i, best_i) else BLUE for i in range(len(Ds))]
    ax.scatter(Ds, y_jitter, s=24, color=colors, edgecolor="white", linewidth=0.5, zorder=4)

    ax.annotate(f"worst\nD={Ds[worst_i]:.2f} ({Ds[worst_i]-baseline_D:+.2f})",
                xy=(Ds[worst_i], y_jitter[worst_i]), xytext=(Ds[worst_i], -0.85),
                ha="center", va="top", fontsize=7.3, color=INK_SECONDARY,
                arrowprops=dict(arrowstyle="-", color=INK_MUTED, lw=0.6))
    ax.annotate(f"best\nD={Ds[best_i]:.2f} ({Ds[best_i]-baseline_D:+.2f})",
                xy=(Ds[best_i], y_jitter[best_i]), xytext=(Ds[best_i], 0.85),
                ha="center", va="bottom", fontsize=7.3, color=INK_SECONDARY,
                arrowprops=dict(arrowstyle="-", color=INK_MUTED, lw=0.6))

    ax.text(mean, 1.04, f"mean = {mean:.2f} ± {std:.2f}",
            ha="center", va="bottom", fontsize=7.8, color=BLUE)
    ax.text(baseline_D, -1.04, f"baseline = {baseline_D:.2f}",
            ha="center", va="top", fontsize=7.8, color=INK_SECONDARY)

    ax.set_xlabel("Directivity, D", fontsize=9.5)
    ax.set_yticks([])
    ax.set_ylim(-1.3, 1.3)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.grid(axis="x", color=GRIDLINE, linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)

    params_str = ", ".join(PARAM_LABELS[p] for p in MC_PARAMS)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.93, bottom=0.34)
    fig.text(0.02, 0.045,
            "Figure 2. Combined-tolerance Monte-Carlo sweep: 20 draws with independent uniform ±5 nm offsets applied\n"
            "simultaneously to %s.\n"
            "Shaded band: ±1 s.d. about the mean. Dashed line: baseline (all parameters at nm-rounded values)." % params_str,
            fontsize=7.3, color=INK_SECONDARY, va="bottom")

    fig.savefig(os.path.join(OUT_DIR, FILE_PREFIX + "fig2_montecarlo_distribution.png"), dpi=300)
    fig.savefig(os.path.join(OUT_DIR, FILE_PREFIX + "fig2_montecarlo_distribution.pdf"))
    plt.close(fig)
    print(f"wrote {FILE_PREFIX}fig2_montecarlo_distribution.{{png,pdf}}")


if __name__ == "__main__":
    oat = load_json(OAT_JSON)
    mc = load_json(MC_JSON)
    fig1_oat_tornado(oat)
    fig2_montecarlo_distribution(mc, oat["baseline"]["D"])
