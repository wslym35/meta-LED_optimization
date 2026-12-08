#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Local figures for the angle-robust re-optimization, written into
results/production_run_results/2026-11-10/ (numpy + matplotlib only; runs in
the local S4-env without pandas/ax). Inputs are md5-verified Pod copies.

  python analyze_robust_run.py search
      D_opt_robust_production_per_angle.json -> robust_search_progress.png
      (per-trial mean + per-angle D_dual, best-so-far mean, seeds marked)
  python analyze_robust_run.py slope
      winner + trial 428 D_dual vs etch angle (validation part files,
      tolerance-check/robust_winner_followup_slope_results.json, and the
      2026-10 trial-428 values) -> tolerance-check/robust_slope_comparison.png
  python analyze_robust_run.py fab
      OAT tornado + MC strip plot at 2.55 deg via make_fab_tolerance_figures
      -> tolerance-check/robust_fig1_oat_tornado.*, robust_fig2_montecarlo_distribution.*
"""

import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "../results/production_run_results/2026-11-10")
TOL = os.path.join(OUT, "tolerance-check")
OLD = os.path.join(HERE, "../results/production_run_results/2026-10-09")
DEGS = (2.3, 2.55, 2.8)
BLUE, ORANGE, MUTED, GREEN = "#2a78d6", "#eb6834", "#898781", "#3a9a5b"


def key(d):
    return f"{d:g}deg"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def validation():
    out = {}
    for f in sorted(glob.glob(os.path.join(OUT, "validate_robust_top12_N500_results_part*.json"))):
        for k, r in json.load(open(f)).items():
            if k.startswith("trial"):
                t = out.setdefault(r["trial"], dict(trial=r["trial"], search_rank=r["search_rank"],
                                                    search_mean=r["search_mean"], params=r["params"], per={}))
                t["per"][key(r["deg"])] = r
    rows = [t for t in out.values() if all(key(d) in t["per"] for d in DEGS)]
    for t in rows:
        t["mean"] = float(np.mean([t["per"][key(d)]["D_dual"] for d in DEGS]))
    return sorted(rows, key=lambda t: -t["mean"])


def old_trial428():
    pts = {2.3: json.load(open(os.path.join(OLD, "validate_sloped_top12_N500_results.json")))["trial428"]["D_dual"]}
    for k, r in json.load(open(os.path.join(OLD, "tolerance-check/sloped_winner_followup_slope_results.json"))).items():
        pts[round(r["slope_deg"], 3)] = r["D_dual"]
    return pts


def search():
    pa = json.load(open(os.path.join(OUT, "D_opt_robust_production_per_angle.json")))
    idx = sorted((int(k) for k, r in pa.items() if r["mean"] is not None))
    mean = np.array([pa[str(i)]["mean"] for i in idx])
    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    for d, c in zip(DEGS, (BLUE, GREEN, ORANGE)):
        ax.plot(idx, [pa[str(i)]["per_angle"][key(d)]["D_dual"] for i in idx], ".", ms=2.5, color=c, alpha=0.5,
                label=f"{d}°")
    ax.plot(idx, mean, ".", ms=4, color="k", label="mean (objective)")
    ax.plot(idx, np.maximum.accumulate(mean), color="k", lw=1.2, label="best mean so far")
    n_seed = sum(pa[str(i)]["source"].startswith("seed") for i in idx)
    ax.axvline(n_seed - 0.5, color=MUTED, lw=0.8, ls="--")
    ax.axvline(n_seed + 55 - 0.5, color=MUTED, lw=0.8, ls=":")
    ax.set_xlabel("trial (seeds | Sobol | BoTorch)")
    ax.set_ylabel("D_dual (N=300)")
    b = idx[int(mean.argmax())]
    ax.set_title(f"Angle-robust search: {len(idx)} trials, best mean {mean.max():.4f} (trial {b})")
    ax.legend(frameon=False, fontsize=7.5, ncol=5)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "robust_search_progress.png"), dpi=200)
    r = pa[str(b)]
    print(f"{len(idx)} trials, best mean {mean.max():.4f} at trial {b} ({r['source']}): "
          + ", ".join(f"{k} {a['D_dual']:.4f}" for k, a in r["per_angle"].items()))


def slope():
    rows = validation()
    w = rows[0]
    pts = {d: w["per"][key(d)]["D_dual"] for d in DEGS}
    old = old_trial428()
    f = os.path.join(TOL, "robust_winner_followup_slope_results.json")
    if os.path.exists(f):
        for k, r in json.load(open(f)).items():
            (pts if k.startswith("winner") else old)[round(r["slope_deg"], 3)] = r["D_dual"]
    fig, ax = plt.subplots(figsize=(6, 3.8))
    ax.axvspan(min(DEGS), max(DEGS), color=MUTED, alpha=0.12, lw=0, label="robust range")
    for p, c, lab in ((pts, BLUE, f"robust winner (trial {w['trial']})"), (old, ORANGE, "2026-10 winner (trial 428)")):
        th = sorted(p)
        ax.plot(th, [p[t] for t in th], "o-", color=c, ms=4, label=lab)
    ax.set_xlabel("sidewall angle off vertical (deg)")
    ax.set_ylabel("D_dual (N=500)")
    ax.set_title("D_dual vs etch angle")
    ax.legend(frameon=False, fontsize=8)
    style(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(TOL, "robust_slope_comparison.png"), dpi=200)
    m_old = np.mean([old[d] for d in DEGS])
    print(f"winner trial {w['trial']}: N500 mean {w['mean']:.4f} vs trial 428 {m_old:.4f} "
          f"({100 * (w['mean'] / m_old - 1):+.1f}%)")
    for t in sorted(set(pts) | set(old)):
        print(f"{t:5.2f} deg  winner {pts.get(t, float('nan')):.4f}  t428 {old.get(t, float('nan')):.4f}")


def fab():
    sys.path.insert(0, HERE)
    import make_fab_tolerance_figures as f
    w = validation()[0]
    base = w["per"]["2.55deg"]["D_dual"]
    oat = {}
    for p in glob.glob(os.path.join(TOL, "robust_oat_results_part*.json")):
        oat.update(json.load(open(p)))
    oat["baseline"] = {"D": base}
    f.OUT_DIR = TOL
    f.FILE_PREFIX = "robust_"
    f.DESIGN_LABEL = f"angle-robust winner trial {w['trial']}"
    f.SETTINGS_LABEL = "2.55° taper, Fourier-N=500, Sanford GaN"
    f.MC_PARAMS = ["ribbon-widths-0", "ribbon-widths-1", "notch-widths-0", "notch-widths-1",
                   "etched-GaN-thickness", "period-0"]
    f.fig1_oat_tornado(oat)
    mc_file = os.path.join(TOL, "robust_montecarlo_results.json")
    if os.path.exists(mc_file):
        mc = {k: v for k, v in json.load(open(mc_file)).items() if v.get("D") is not None}
        f.fig2_montecarlo_distribution(mc, base)


if __name__ == "__main__":
    {"search": search, "slope": slope, "fab": fab}[sys.argv[1]]()
