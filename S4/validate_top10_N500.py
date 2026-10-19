#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Re-validate the top 10 candidates from the production optimization run
(job 470882, completed 2026-09-14, search phase at Fourier-N=300,
reciprocity-N=26) at Fourier-N=500 -- the higher-fidelity setting from the
Pod convergence sweep, too slow (~52 min/point) to use for the full 440-trial
search but fine for a one-time validation pass on 10 points.

Per-candidate parameters are copied verbatim from
D_opt_symmetric_production_results.csv (top 10 by search-phase Directivity).
Uses the exact same evaluate()-derivation logic as D_opt_symmetric
(etched-GaN-thickness -> layer-thicknesses[1]/[2]) and the same
FoM_2d_symmetric (3-QW weighted) pipeline as the production run, so results
are directly comparable apart from the Fourier-N change.

Estimated cost: ~52 min/candidate (matches the N=500 point from the earlier
Fourier-N convergence sweep almost exactly, same mesh/n-workers) x 10 =
~8.7 hours total, run sequentially on one Pod node (n-workers=36, no
cross-trial concurrency benefit -- see CLAUDE.md's serial-trials gotcha).
"""

import copy
import time
import json

import symmetric_notch_dOpt as m

candidates = [
    {"trial": 401, "search_D": 8.0996, "params": {'period-0': 0.8784678605459822, 'period-1': 0.9147585663307658, 'ribbon-centers-0': 0.13912416884550338, 'ribbon-widths-0': 0.13442841157137136, 'ribbon-centers-1': 0.5532510487227, 'ribbon-widths-1': 0.13237308532186684, 'notch-centers-0': 0.18775198528438525, 'notch-widths-0': 0.19753886004462634, 'notch-centers-1': 0.6510557145565585, 'notch-widths-1': 0.23223656515786967, 'etched-GaN-thickness': 0.8663912706494115}},
    {"trial": 398, "search_D": 8.0852, "params": {'period-0': 0.8799258598816073, 'period-1': 0.9140880104928835, 'ribbon-centers-0': 0.1372604247959354, 'ribbon-widths-0': 0.1340039482410464, 'ribbon-centers-1': 0.5504413625927582, 'ribbon-widths-1': 0.1319198388185699, 'notch-centers-0': 0.18494884508594367, 'notch-widths-0': 0.19766525611871816, 'notch-centers-1': 0.6509862131181452, 'notch-widths-1': 0.2309829548730018, 'etched-GaN-thickness': 0.8663864859350463}},
    {"trial": 407, "search_D": 8.0701, "params": {'period-0': 0.878836235724875, 'period-1': 0.912029902721853, 'ribbon-centers-0': 0.1376403421193758, 'ribbon-widths-0': 0.1349099126973426, 'ribbon-centers-1': 0.5505637149367595, 'ribbon-widths-1': 0.1315857656779072, 'notch-centers-0': 0.18634797299405553, 'notch-widths-0': 0.19975013237028388, 'notch-centers-1': 0.6515085707293549, 'notch-widths-1': 0.23166699174032107, 'etched-GaN-thickness': 0.8683721219318628}},
    {"trial": 394, "search_D": 7.9198, "params": {'period-0': 0.8796746919952834, 'period-1': 0.9144450047117928, 'ribbon-centers-0': 0.13941859037244175, 'ribbon-widths-0': 0.13431916340179317, 'ribbon-centers-1': 0.5531892159150753, 'ribbon-widths-1': 0.13164736717849063, 'notch-centers-0': 0.1861653537694703, 'notch-widths-0': 0.1991399095330582, 'notch-centers-1': 0.6526517169836944, 'notch-widths-1': 0.22773818421188768, 'etched-GaN-thickness': 0.8653848401232975}},
    {"trial": 396, "search_D": 7.9124, "params": {'period-0': 0.8774862674401738, 'period-1': 0.9117840210920436, 'ribbon-centers-0': 0.13649644084340656, 'ribbon-widths-0': 0.1346318228091108, 'ribbon-centers-1': 0.5524453103101967, 'ribbon-widths-1': 0.13181393051530865, 'notch-centers-0': 0.18562495629776488, 'notch-widths-0': 0.19816163094958694, 'notch-centers-1': 0.6493975106960796, 'notch-widths-1': 0.22959801250291878, 'etched-GaN-thickness': 0.8658234705599215}},
    {"trial": 414, "search_D": 7.8695, "params": {'period-0': 0.8777732050605241, 'period-1': 0.9135123157400804, 'ribbon-centers-0': 0.1366769198402889, 'ribbon-widths-0': 0.13504375971016902, 'ribbon-centers-1': 0.5461524825689243, 'ribbon-widths-1': 0.13146251249299415, 'notch-centers-0': 0.18708133721498665, 'notch-widths-0': 0.19972655895089997, 'notch-centers-1': 0.6488970874901954, 'notch-widths-1': 0.2319520163876243, 'etched-GaN-thickness': 0.8659624712394633}},
    {"trial": 411, "search_D": 7.8643, "params": {'period-0': 0.880744669459457, 'period-1': 0.9125677643977267, 'ribbon-centers-0': 0.13721511125876795, 'ribbon-widths-0': 0.13438890998922343, 'ribbon-centers-1': 0.5473090499309297, 'ribbon-widths-1': 0.1317357478171386, 'notch-centers-0': 0.18881382436024435, 'notch-widths-0': 0.19875547446555902, 'notch-centers-1': 0.6537520143061393, 'notch-widths-1': 0.2337380875520083, 'etched-GaN-thickness': 0.8666311989564865}},
    {"trial": 405, "search_D": 7.8518, "params": {'period-0': 0.8784331879295534, 'period-1': 0.9132919457255422, 'ribbon-centers-0': 0.13293320237908762, 'ribbon-widths-0': 0.13419313410821793, 'ribbon-centers-1': 0.5520240224440218, 'ribbon-widths-1': 0.13166891105065862, 'notch-centers-0': 0.1863520665464658, 'notch-widths-0': 0.20041862182123055, 'notch-centers-1': 0.6497001136470886, 'notch-widths-1': 0.2338416431353441, 'etched-GaN-thickness': 0.8662366968481812}},
    {"trial": 409, "search_D": 7.8448, "params": {'period-0': 0.8792100329193908, 'period-1': 0.9149454135980928, 'ribbon-centers-0': 0.13593463199594574, 'ribbon-widths-0': 0.13514100772545373, 'ribbon-centers-1': 0.5481813919681182, 'ribbon-widths-1': 0.13163233369200245, 'notch-centers-0': 0.18834568047673395, 'notch-widths-0': 0.2020669105898723, 'notch-centers-1': 0.6550601572869015, 'notch-widths-1': 0.23158680973484558, 'etched-GaN-thickness': 0.8665345144107164}},
    {"trial": 416, "search_D": 7.8392, "params": {'period-0': 0.8817437645006854, 'period-1': 0.9135120421118793, 'ribbon-centers-0': 0.13978380028153042, 'ribbon-widths-0': 0.13537208360940028, 'ribbon-centers-1': 0.5485957591710785, 'ribbon-widths-1': 0.13234941352692886, 'notch-centers-0': 0.18761021928551835, 'notch-widths-0': 0.20200453102123556, 'notch-centers-1': 0.6487787852072758, 'notch-widths-1': 0.23254907259444096, 'etched-GaN-thickness': 0.8663165296132611}},
]

OUT_FILE = "validate_top10_N500_results.json"

if __name__ == "__main__":
    results = []
    print(f"=== Validating top {len(candidates)} candidates at Fourier-N=500, reciprocity-N=26, n-workers=36 ===")
    for c in candidates:
        p = copy.deepcopy(m.params_2d)
        p['Fourier-N'] = 500
        p['reciprocity-N'] = 26
        p['n-workers'] = 36

        v = c['params']
        p['period'] = [v['period-0'], v['period-1']]
        p['ribbon-centers'] = [v['ribbon-centers-0'], v['ribbon-centers-1']]
        p['ribbon-widths'] = [v['ribbon-widths-0'], v['ribbon-widths-1']]
        p['notch-centers'] = [v['notch-centers-0'], v['notch-centers-1']]
        p['notch-widths'] = [v['notch-widths-0'], v['notch-widths-1']]
        p['etched-GaN-thickness'] = v['etched-GaN-thickness']
        p['layer-thicknesses'][2] = p['etched-GaN-thickness']
        p['layer-thicknesses'][1] = p['total-GaN-thickness'] - p['etched-GaN-thickness']

        tic = time.time()
        try:
            D, QW_z = m.FoM_2d_symmetric(p)
        except Exception as e:
            print(f"trial {c['trial']} FAILED: {e}")
            continue
        toc = time.time()

        row = {
            "trial": c['trial'],
            "search_N300_D": c['search_D'],
            "validated_N500_D": float(D),
            "delta": float(D) - c['search_D'],
            "seconds": toc - tic,
        }
        results.append(row)
        print(row)
        with open(OUT_FILE, "w") as f:
            json.dump({"top10_N500_validation": results}, f, indent=2)

    print("\ntrial   N300 (search)   N500 (validated)   delta      seconds")
    for row in sorted(results, key=lambda r: -r['validated_N500_D']):
        print(f"{row['trial']:5d}   {row['search_N300_D']:13.4f}   {row['validated_N500_D']:17.4f}   {row['delta']:+7.4f}   {row['seconds']:.1f}")
