#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pre-flight checks for the angle-robust re-optimization (robust_common.py).

  python preflight_robust.py ax      Ax dry run with a fast FAKE evaluator (no S4):
                                     seeds attach once, Sobol count excludes seeds,
                                     kill mid-seed + resume neither duplicates nor
                                     skips, per-angle JSON/CSV columns.
  python preflight_robust.py feas    2000 Sobol draws under robust_search_space(): base
                                     footprint >= 0 at 2.8 deg and 55 nm top limits;
                                     the 12 seeds' feasibility; 200 structure/mask builds.
  python preflight_robust.py repro   trial 428 at 2.3 deg via rc.eval_angle, N=300 search dz:
                                     must equal 4.69940957907588 (2026-10 search D);
                                     then 2.8 deg for timing (nstep is angle-independent).
"""

import json
import os
import shutil
import sys
import time

import numpy as np

import sloped_common as sc
import robust_common as rc

check = sys.argv[1]
SEEDS = json.load(open("robust_seeds.json"))

if check == 'ax':
    import pandas as pd
    import D_opt_robust_production as P

    d = "preflight_robust_ax"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    seeds_file = os.path.join(d, "seeds.json")
    json.dump(SEEDS[:3], open(seeds_file, 'w'))
    kw = dict(n_sobol=4, n_botorch=2, checkpoint_path=os.path.join(d, "ckpt.json"),
              per_angle_json=os.path.join(d, "per_angle.json"), results_csv=os.path.join(d, "res.csv"),
              seeds_file=seeds_file)
    calls = []

    class Kill(Exception):
        pass

    def fake(v, N, dz, kill_after=None):
        calls.append(dict(v))
        if kill_after is not None and len(calls) > kill_after:
            raise Kill()
        x = sum(v.values())
        per = {rc.deg_key(g): dict(deg=g, D_s=x, D_p=x + 1, D_dual=x / (1 + g), wall=0.0, nstep=1, seconds=0.0)
               for g in rc.ROBUST_DEGS}
        return per, float(np.mean([r['D_dual'] for r in per.values()]))

    try:
        P.run(robust_eval=lambda v, N, dz: fake(v, N, dz, kill_after=2), **kw)
    except Kill:
        print("AX killed during seed 3 (as intended)")
    ckpt = json.load(open(kw['checkpoint_path'])) if os.path.exists(kw['checkpoint_path']) else None
    print("AX after kill: per_angle entries", len(json.load(open(kw['per_angle_json']))))
    ax_client, per_angle = P.run(robust_eval=fake, **kw)
    trials = ax_client.experiment.trials
    keys = [t.generator_runs[0]._model_key for t in trials.values()]
    srcs = [per_angle[str(i)]['source'] for i in sorted(trials)]
    print("AX model keys:", keys)
    print("AX sources:", srcs)
    n_seed = sum(s.startswith('seed') for s in srcs)
    n_sobol = sum(k == 'Sobol' for k in keys)
    seed_params = [json.dumps(s['params'], sort_keys=True) for s in SEEDS[:3]]
    attached = [json.dumps(rc.round_params(trials[i].arm.parameters), sort_keys=True)
                for i in sorted(trials) if srcs[i].startswith('seed')]
    df = pd.read_csv(kw['results_csv'])
    ok = (len(trials) == 9 and n_seed == 3 and n_sobol == 4 and sorted(attached) == sorted(seed_params)
          and all(f'D_dual_{rc.deg_key(g)}' in df.columns for g in rc.ROBUST_DEGS) and len(df) == 9
          and abs(df['mean_D_dual'].iloc[0] - fake(SEEDS[0]['params'], 0, 0)[1]) < 1e-12)
    print(f"AX trials={len(trials)} seeds={n_seed} sobol={n_sobol} csv_rows={len(df)} cols={list(df.columns)[:9]}")
    # A second resume with everything done must be a no-op (no new evaluations)
    n_calls = len(calls)
    P.run(robust_eval=fake, **kw)
    ok = ok and len(calls) == n_calls
    print("AX PASS" if ok else "AX FAIL", flush=True)

elif check == 'feas':
    from ax.service.ax_client import AxClient, ObjectiveProperties
    from ax.modelbridge.registry import Models
    import symmetric_notch_dOpt as m

    var, cons = rc.robust_search_space()
    print(f"{len(var)} variables, {len(cons)} constraints (base at tan={rc.TAN_MAX:.6f}):")
    for c in cons:
        print("  ", c)
    ax_client = AxClient()
    ax_client.create_experiment(name='feas', parameters=var, objectives={'D': ObjectiveProperties(minimize=False)},
                                parameter_constraints=cons)
    sobol = Models.SOBOL(search_space=ax_client.experiment.search_space, seed=7, fallback_to_sample_polytope=True)
    t = time.time()
    draws = [a.parameters for a in sobol.gen(n=2000, model_gen_options={'max_rs_draws': 1.1e7}).arms]
    print(f"{len(draws)} Sobol draws in {time.time() - t:.0f}s", flush=True)
    bad = 0
    for v in draws:
        wall = rc.TAN_MAX * (v['etched-GaN-thickness'] + 0.120)
        p0 = v['period-0']
        L0 = v['ribbon-centers-0'] - v['ribbon-widths-0'] / 2
        R0 = v['ribbon-centers-0'] + v['ribbon-widths-0'] / 2
        L1 = v['ribbon-centers-1'] - v['ribbon-widths-1'] / 2
        R1 = v['ribbon-centers-1'] + v['ribbon-widths-1'] / 2
        ok = (L0 - wall >= -1e-9) and (R0 + wall <= L1 - wall + 1e-9) and (R1 + wall <= p0 + 1e-9)
        ok = ok and min(L0, L1 - R0, p0 - R1) >= sc.MIN_FEATURE / 2 - 1e-9
        ok = ok and min(v['notch-widths-0'], v['notch-widths-1']) >= sc.MIN_FEATURE - 1e-9
        ok = ok and rc.is_feasible_robust(v)
        bad += not ok
    print(f"FEAS violations at 2.8 deg: {bad}/{len(draws)}", flush=True)
    for s in SEEDS:
        print(f"FEAS seed trial {s['trial']}: feasible at 2.8 deg = {rc.is_feasible_robust(s['params'])}")
    rng = np.random.default_rng(0)
    empty = 0
    for i in rng.choice(len(draws), 200, replace=False):
        for g in (min(rc.ROBUST_DEGS), max(rc.ROBUST_DEGS)):
            p = sc.build_sloped_params(draws[i], 30, sc.DZ_SEARCH, tan=rc.tan_deg(g))
            S = m.struct_2d_symmetric_notch(p)
            empty += len(m.QW_xy_2d_symmetric(S, p)) == 0
    print(f"FEAS 200 draws x 2 angles built; empty emitter masks: {empty}", flush=True)

elif check == 'repro':
    v = SEEDS[0]['params']
    assert SEEDS[0]['trial'] == 428
    nw = min(sc.N_WORKERS, int(os.environ.get('SLURM_CPUS_PER_TASK', sc.N_WORKERS + 1)) - 1)
    print(f"repro with {nw} workers (D does not depend on the worker count)", flush=True)
    r = rc.eval_angle(v, 2.3, sc.N_SEARCH, sc.DZ_SEARCH, n_workers=nw)
    ref = 4.69940957907588
    print(f"REPRO 2.3 deg: {r!r}\nREPRO D_dual={r['D_dual']!r} vs {ref!r}: "
          f"{'PASS (bit-identical)' if r['D_dual'] == ref else 'diff ' + repr(r['D_dual'] - ref)}", flush=True)
    r = rc.eval_angle(v, 2.8, sc.N_SEARCH, sc.DZ_SEARCH, n_workers=nw)
    print(f"TIMING (compare the two 'seconds', same workers) 2.8 deg: {r!r}", flush=True)
