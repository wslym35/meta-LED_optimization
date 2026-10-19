#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Sep 12 10:11:59 2024
Updated 2026-09-15 for the N=300 production optimization run (job 470882,
D_opt_symmetric_production.py, completed 2026-09-14, 440 trials: 110 Sobol +
330 BoTorch). D_opt_symmetric_production.py writes results as a CSV, not the
.npy dump the original version of this script read -- load_results() below
handles that (including stripping the literal single-quote characters baked
into the CSV header by the original D_opt/D_opt_symmetric column-naming
code).

Updated 2026-09-16: the starred "best" trial is now an explicit override
(BEST_TRIAL below), not just the raw N=300 max. Top-10 Fourier-N=500
validation (see CLAUDE.md) showed trial 401 (the raw N=300 max, D=8.0996)
drops to 2nd once properly converged, while trial 394 (only 4th at N=300)
comes out on top (N500=7.9312 vs 401's 7.9234) -- confirmed with the user,
394 is now treated as the best design.

@author: quadrupole
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from os import getcwd

RESULTS_DIR = '../results/production_run_results/2026-09-15'
RESULTS_CSV = RESULTS_DIR + '/D_opt_symmetric_production_results.csv'
FoM = '$D_{s+p}$'  # weighted sum over 3 fixed QWs, not the older single-QW definitions this string covers below
#'$D_s + D_p$ '#'- |D_s - D_p|$'#'$D_{s+p}$' #'$(D_s D_p) / (D_s + D_p)$'

BEST_TRIAL = 394  # N=500-validated best (see CLAUDE.md rounding-mismatch + top-10 validation notes)
BEST_TRIAL_N500_D = 7.9312


def load_results(csv_path=RESULTS_CSV):
    df = pd.read_csv(csv_path)
    df.columns = [c.strip("'") for c in df.columns]  # header cells are literally "'D'", "'method'", etc.
    df['D'] = df['D'].astype(float)
    return df


def plot_per_trial(df, save=False, best_idx=None, best_label_extra=''):
    """Per-trial directivity scatter (Sobol vs BoTorch), best trial marked.

    best_idx: which trial to star. Defaults to the raw N=300 max (df['D'].idxmax())
    if not given, but that's NOT necessarily the true best design -- see
    BEST_TRIAL above and CLAUDE.md's top-10 Fourier-N=500 validation notes;
    the raw N=300 max can rank lower once properly converged."""
    plt.clf()
    fig, ax = plt.subplots()
    sobol = df['method'] == 'Sobol'
    botorch = df['method'] == 'BoTorch'
    ax.scatter(df.index[sobol], df.loc[sobol, 'D'], marker='P', label='training (Sobol)')
    ax.scatter(df.index[botorch], df.loc[botorch, 'D'], marker='o', label='learning (BoTorch)')
    if best_idx is None:
        best_idx = df['D'].idxmax()
    ax.scatter(best_idx, df.loc[best_idx, 'D'], marker='*', s=300, color='red', zorder=5,
               label=f'best design (trial {best_idx}, N300={df.loc[best_idx, "D"]:.3f}{best_label_extra})')
    ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=9)
    ax.set_box_aspect(1)
    plt.xlabel('Trial #')
    plt.ylabel('FoM')
    plt.title('Production run (job 470882) trial results\nFoM = ' + FoM)
    if save:
        plt.savefig(getcwd() + '/' + RESULTS_DIR + '/per_trial_directivity.png', dpi=300, bbox_inches='tight')
    plt.show()


def plot_convergence_trace(df, save=False):
    """Best-directivity-found-so-far vs trial # -- the actual convergence trace,
    distinct from the raw per-trial scatter above (which doesn't show how the
    optimizer's best result evolved over the run)."""
    plt.clf()
    fig, ax = plt.subplots()
    running_best = df['D'].cummax()
    ax.plot(df.index, running_best, drawstyle='steps-post', color='black')
    n_sobol = int((df['method'] == 'Sobol').sum())
    ax.axvline(n_sobol - 0.5, color='gray', linestyle='--',
               label=f'Sobol→BoTorch handoff (trial {n_sobol})')
    ax.legend()
    ax.set_box_aspect(1)
    plt.xlabel('Trial #')
    plt.ylabel('Best FoM found so far')
    plt.title('Convergence trace (job 470882)\nFoM = ' + FoM)
    if save:
        plt.savefig(getcwd() + '/' + RESULTS_DIR + '/convergence_trace.png', dpi=300, bbox_inches='tight')
    plt.show()


if __name__ == "__main__":
    data = load_results()
    plot_per_trial(data, save=True, best_idx=BEST_TRIAL,
                    best_label_extra=f', N500-validated={BEST_TRIAL_N500_D:.3f}')
    plot_convergence_trace(data, save=True)
