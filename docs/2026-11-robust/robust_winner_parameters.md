> Copy of `results/production_run_results/2026-11-10/robust_winner_parameters.md` (Dropbox only, not in git). Relative file paths below are relative to that folder.

# Angle-robust re-optimization: winning design

**Winner: trial 206**, ranked 1st by the N=500 mean of D_dual over 2.3 / 2.55 / 2.8° in the top-12 re-validation (jobs 549259–549261, completed 2026-12-05). It was 4th in the N=300 search.

Geometry sketch (top and side view, to scale, optimized parameters labelled): `robust_trial206_geometry.{png,pdf}` (script `S4/plot_robust_trial206_geometry.py`).

## Parameters (µm, as evaluated: 3-decimal rounding, identical to the search)

| parameter | value |
|---|---|
| period-0 | 0.797 |
| period-1 | 0.919 |
| ribbon-centers-0 | 0.103 |
| ribbon-widths-0 | 0.106 |
| ribbon-centers-1 | 0.505 |
| ribbon-widths-1 | 0.110 |
| notch-centers-0 | 0.254 |
| notch-widths-0 | 0.293 |
| notch-centers-1 | 0.681 |
| notch-widths-1 | 0.258 |
| etched-GaN-thickness | 0.663 |

Derived and fixed:
- Uniform (unetched) GaN = 2.500 − 0.663 = 1.837 µm. ITO is 0.120 µm.
- Taper is not a free parameter. The objective averages over 2.3 / 2.55 / 2.8° off vertical, which gives wall = tan θ × (0.663 + 0.120) = 31.4 / 34.9 / 38.3 nm per edge (top → base), applied isotropically.
- Staircase sub-layers: nstep 7 at the search dz of 0.108 µm, and nstep 13 at the validation dz of 0.054 µm.
- Minimum feature is 55 nm (trench and fixed central mesa) on the top outline. Base trench ≥ 0 at 2.8° (the steepest angle).
- Sanford 2003 GaN indices.
- 3 fixed QWs at 2.200 / 2.209 / 2.219 µm above the sapphire, weighted 0.22 / 0.33 / 0.45. The QW furthest from the sapphire (nearest the p-side, where hole injection limits the deeper QWs) gets the largest weight. They sit 0.281–0.300 µm below the GaN top, inside the etched ribbons.
- Reciprocity-N is 26.

## Directivity (D_dual = 2·min(D_s, D_p); s-limited at every angle)

| setting | angle | D_s | D_p | D_dual |
|---|---|---|---|---|
| search, Fourier-N 300, nstep 7 | 2.3° | 2.3319 | 2.8928 | 4.6099 |
| | 2.55° | 2.3006 | 2.7018 | 4.4768 |
| | 2.8° | 2.0910 | 2.3236 | 4.0477 |
| | **mean** | | | **4.3782** |
| **validation, Fourier-N 500, nstep 13** | 2.3° | 2.3425 | 3.0714 | 4.6849 |
| | 2.55° | 2.2733 | 2.7879 | 4.4673 |
| | 2.8° | 2.0934 | 2.4122 | 4.0714 |
| | **mean** | | | **4.4079** (+0.7% vs N=300) |

Repro check: search rank 1 (trial 207) re-run at the search settings gave mean 4.392375958…, bit-identical to the search.

## Top-12 N=500 ranking (mean over 2.3 / 2.55 / 2.8°)

| N500 rank | trial | search rank | N300 mean | N500 mean | 2.3° | 2.55° | 2.8° | Δ vs N300 | vs winner |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 206 | 4 | 4.3782 | **4.4079** | 4.6849 | 4.4673 | 4.0714 | +0.7% | — |
| 2 | 207 | 1 | 4.3924 | 4.3959 | 4.6329 | 4.4669 | 4.0877 | +0.1% | −0.27% |
| 3 | 99 | 3 | 4.3808 | 4.3930 | 4.5283 | 4.4982 | 4.1526 | +0.3% | −0.34% |
| 4 | 193 | 8 | 4.3728 | 4.3695 | 4.5114 | 4.4951 | 4.1019 | −0.1% | −0.87% |
| 5 | 197 | 6 | 4.3753 | 4.3649 | 4.4835 | 4.4833 | 4.1279 | −0.2% | −0.97% |
| 6 | 215 | 9 | 4.3702 | 4.3646 | 4.5560 | 4.4714 | 4.0663 | −0.1% | −0.98% |
| 7 | 213 | 12 | 4.3625 | 4.3644 | 4.5008 | 4.4867 | 4.1056 | +0.0% | −0.99% |
| 8 | 212 | 11 | 4.3627 | 4.3638 | 4.5444 | 4.4504 | 4.0966 | +0.0% | −1.00% |
| 9 | 204 | 7 | 4.3729 | 4.3635 | 4.5326 | 4.4813 | 4.0767 | −0.2% | −1.01% |
| 10 | 190 | 5 | 4.3780 | 4.3598 | 4.5583 | 4.4712 | 4.0500 | −0.4% | −1.09% |
| 11 | 228 | 2 | 4.3838 | 4.3532 | 4.4348 | 4.5141 | 4.1108 | −0.7% | −1.24% |
| 12 | 169 | 10 | 4.3687 | 4.3434 | 4.4257 | 4.4866 | 4.1178 | −0.6% | −1.46% |

## ⚠ Near-tie (<1%)

Six designs are within 1% of the winner: 207 (−0.27%), 99 (−0.34%), 193, 197, 215 and 213. Trial 212 is at −1.00%.
- All 12 are one design. Across them the spread is 1–2 nm in periods, ribbon centers and ribbon widths, 4 nm in etch depth, and 6–14 nm in notch centers and widths. The notch dimensions are the least sensitive in the OAT below.
- The N=300→500 shifts (−0.7…+0.7%) are as large as the gaps between designs. So the ranking within the top ~7 is not meaningful at this convergence level.
- Trial 206 is the winner by the pre-agreed rule (rank 1 by the N=500 mean). Any of 206 / 207 / 99 is an equally good fabrication target.

## Compared with the 2026-10 single-angle winner (trial 428)

| | 2.3° | 2.55° | 2.8° | mean |
|---|---|---|---|---|
| trial 428 (optimized at 2.3° only), N=500 | 4.657 | 3.811 | 2.110 | 3.526 |
| **trial 206 (robust), N=500** | **4.685** | **4.467** | **4.071** | **4.408 (+25%)** |

Trial 206 does at least as well as trial 428 at 2.3°, the angle trial 428 was optimized for (+0.6%, which is within N=500 noise). It is +17% at 2.55° and +93% at 2.8°. The two designs are close in geometry: trial 206 has a 13 nm narrower ribbon 0, a 17 nm wider notch 0 and an 11 nm shallower etch.

Sources: `validation/validate_robust_top12_N500_results_part{0,1,2}of3.json` and `validation/validate_robust_top12_N500_5492{59,60,61}.{out,err}` (md5-verified copies of the Pod files); search per-angle values from `search/D_opt_robust_production_per_angle.json`.
