#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Tiny-N dry run of the whole sloped downstream chain (validation -> winner
follow-up -> OAT -> Monte-Carlo), so plumbing bugs surface before the
multi-day search finishes. Runs in ./preflight_downstream/ with Fourier-N
and reciprocity-N patched down; uses the VERTICAL production checkpoint as a
stand-in for the sloped one (only the candidate list is read from it).
Usage (from ~/meta-LED_optimization): python preflight_downstream.py
"""

import os
import runpy
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TEST = os.path.join(HERE, 'preflight_downstream')
shutil.rmtree(TEST, ignore_errors=True)
os.makedirs(TEST)
os.chdir(TEST)

import sloped_common as sc

sc.N_VALIDATE = 30
sc.N_SEARCH = 30
sc.N_WORKERS = 8
_orig = sc.base_params


def tiny_base_params(*args, **kwargs):
    p = _orig(*args, **kwargs)
    p['reciprocity-N'] = 4
    p['n-workers'] = 8
    return p


sc.base_params = tiny_base_params

STANDIN_CHECKPOINT = os.path.join(HERE, 'D_opt_symmetric_production_checkpoint.json')


def run(script, *args):
    print(f'\n##### {script} {" ".join(args)}', flush=True)
    sys.argv = [script, *args]
    try:
        runpy.run_path(os.path.join(HERE, script), run_name='__main__')
    except SystemExit:  # --summary modes exit explicitly
        pass


# runpy re-executes validate's source (resetting CHECKPOINT_PATH), so point
# its default relative path at the stand-in checkpoint via a symlink
os.symlink(STANDIN_CHECKPOINT, 'D_opt_sloped_production_checkpoint.json')
run('validate_sloped_top12_N500.py', '--top', '3')
run('sloped_winner_followup.py', '--part', 'heatmaps')
run('sloped_winner_followup.py', '--part', 'slope')
run('sensitivity_sloped_oat.py', '--part', '0/2')
run('sensitivity_sloped_oat.py', '--part', '1/2')
run('sensitivity_sloped_oat.py', '--summary')
run('sensitivity_sloped_montecarlo.py')
print('\n##### DOWNSTREAM DRY RUN OK', flush=True)
