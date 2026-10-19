#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Local figures for the sloped re-optimization, written into
results/production_run_results/2026-10-09/ (numpy + matplotlib only, so it
runs in the local S4-env, which has no pandas/ax).

  python analyze_sloped_run.py search LOG.out [LOG2.out ...]
      per-trial D and best-so-far, parsed from the production job logs
      ("dual-directivity (weighted over 3 QWs): X" lines, in order)
      -> sloped_search_progress.png
  python analyze_sloped_run.py slope
      D_dual vs etch angle for the winner (sloped_winner_followup_*_results.json
      + the winner's 2.3 deg validation entry) -> sloped_winner_slope_sensitivity.png
  python analyze_sloped_run.py fab
      OAT tornado + Monte-Carlo strip plot via make_fab_tolerance_figures,
      baseline = winner's N=500 validation D -> sloped_fig1_oat_tornado.*,
      sloped_fig2_montecarlo_distribution.*
"""

import glob
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "../results/production_run_results/2026-10-09")
BLUE, ORANGE, MUTED = "#2a78d6", "#eb6834", "#898781"


def winner():
    res = json.load(open(os.path.join(OUT, "validate_sloped_top12_N500_results.json")))
    rows = sorted((r for k, r in res.items() if k.startswith("trial")), key=lambda r: -r["D_dual"])
    return rows[0]


def search(logs):
    D = []
    for f in logs:
        D += [float(x) for x in re.findall(r"dual-directivity \(weighted over 3 QWs\): ([-\d.eE+]+)", open(f).read())]
    D = np.array(D)
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.plot(np.arange(len(D)), D, ".", color=MUTED, ms=3, label="trial D_dual (N=300)")
    ax.plot(np.arange(len(D)), np.maximum.accumulate(D), color=BLUE, lw=1.4, label="best so far")
    if len(D) > 110:
        ax.axvline(110, color=ORANGE, lw=0.8, ls="--", label="Sobol → BoTorch")
    ax.set_xlabel("trial")
    ax.set_ylabel("D_dual")
    ax.set_title(f"Sloped (2.3°) search progress: {len(D)} trials, best {D.max():.4f} (trial {int(D.argmax())})")
    ax.legend(frameon=False, fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "sloped_search_progress.png"), dpi=200)
    print(f"{len(D)} trials, best {D.max():.4f} at trial {int(D.argmax())}")


def slope():
    w = winner()
    pts = {2.3: w["D_dual"]}
    for f in glob.glob(os.path.join(OUT, "sloped_winner_followup_*_results.json")):
        for k, r in json.load(open(f)).items():
            if k.startswith("winner"):
                pts[round(r["slope_deg"], 3)] = r["D_dual"]
    th = np.array(sorted(pts))
    D = np.array([pts[t] for t in th])
    fig, ax = plt.subplots(figsize=(5.5, 3.6))
    ax.plot(th, D, "o-", color=BLUE)
    ax.axvline(2.3, color=MUTED, lw=0.8, ls="--")
    for t, d in zip(th, D):
        ax.annotate(f"{d:.3f}", (t, d), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7.5)
    ax.set_xlabel("sidewall angle off vertical (deg)")
    ax.set_ylabel("D_dual (N=500)")
    ax.set_title(f"Winner (trial {w['trial']}) vs etch angle; nominal 2.3°")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "sloped_winner_slope_sensitivity.png"), dpi=200)
    for t, d in zip(th, D):
        print(f"{t:5.2f} deg  D_dual={d:.4f}  ({100 * (d / w['D_dual'] - 1):+.1f}% vs 2.3 deg)")


def fab():
    sys.path.insert(0, HERE)
    import make_fab_tolerance_figures as f
    w = winner()
    oat = {}
    for p in glob.glob(os.path.join(OUT, "sensitivity_sloped_oat_results_part*.json")):
        oat.update(json.load(open(p)))
    oat["baseline"] = {"D": w["D_dual"]}
    f.OUT_DIR = OUT
    f.FILE_PREFIX = "sloped_"
    f.DESIGN_LABEL = f"sloped winner trial {w['trial']}"
    f.SETTINGS_LABEL = "2.3° taper, Fourier-N=500, Sanford GaN"
    f.MC_PARAMS = ["ribbon-widths-0", "ribbon-widths-1", "notch-widths-0", "notch-widths-1", "etched-GaN-thickness"]
    f.fig1_oat_tornado(oat)
    mc_file = os.path.join(OUT, "sensitivity_sloped_montecarlo_results.json")
    if os.path.exists(mc_file):
        mc = {k: v for k, v in json.load(open(mc_file)).items() if v.get("D") is not None}
        f.fig2_montecarlo_distribution(mc, w["D_dual"])


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "search":
        search(sys.argv[2:])
    elif cmd == "slope":
        slope()
    elif cmd == "fab":
        fab()
