> Copy of `results/production_run_results/2026-11-10/robust_SUMMARY.md` (Dropbox only, not in git). Relative file paths below are relative to that folder.

# Angle-robust sloped re-optimization: summary

This run went on Pod from 2026-11-10 to 2026-12-08. The full timeline, job IDs and checks are in `progress_log.md`, and the plan is in `~/.claude/plans/execute-the-plan-as-vivid-mist.md`. The winner's details are in `robust_winner_parameters.md`, and the geometry sketch is `robust_trial206_geometry.{png,pdf}`.

This folder also holds the parallel **oblique-emission** run: the files named `oblique_*`, `D_opt_sloped_oblique_*`, `validate_sloped_oblique_*`, and the `oblique_*` files in `followup/`. That run is a separate study. The angle-robust run's files are `robust_*`, `progress_log.md`, and the `robust_*`, `D_opt_robust_*` and `validate_robust_*` files in `search/`, `validation/`, `followup/`, `oat/` and `mc/`.

## Why

The 2026-10 winner (trial 428, optimized at a fixed 2.3° taper) is steeply angle-dependent: N=500 D_dual is 4.657 / 3.811 / 2.110 at 2.3 / 2.55 / 2.8°. The GaN SHG project's SEM re-analysis (`measurements/SHG-from-Larrys/2026-11-05/sem_thickness_reanalysis.md`) put narrow-trench tapers at 2.6–2.8°, so the true angle is uncertain. Decision (user, 2026-11-10): **optimize the mean of D_dual over 2.3 / 2.55 / 2.8°**.

## What was done

- **Model**
  - The model is unchanged from 2026-10: isotropic staircase taper with wall = tan θ × (etched GaN + 0.120 µm ITO), Sanford 2003 GaN indices, 55 nm minimum trench and fixed central mesa on the top outline, 3 fixed QWs (weights 0.22 / 0.33 / 0.45), reciprocity-N 26, and FoM D_dual = 2·min(D_s, D_p).
  - New: the base-trench ≥ 0 constraint is applied at the steepest angle (2.8°).
- **Code**
  - `S4/robust_common.py` (settings and evaluator), `D_opt_robust_production.py`, `validate_robust_top12_N500.py`, `robust_winner_followup.py`, `robust_sensitivity_oat.py`, `robust_sensitivity_montecarlo.py`, `preflight_robust.py`.
  - On Pod everything ran from `~/meta-LED_optimization/robust_2026-11/`, with frozen copies of the shared modules. This isolated it from the oblique session, which was editing `sloped_common.py`.
  - All jobs were set to nice 10000, which kept them below the user's other Pod jobs.
- **Pre-flight (2026-11-10)**: all passed.
  - Ax dry run with a fake evaluator, including a kill and resume.
  - Feasibility: 2000 Sobol draws gave 0 violations, all 12 seeds were feasible at 2.8°, and no emitter mask was empty.
  - Repro: trial 428 at 2.3° through the new code path gave 4.69940957907588, bit-identical to its 2026-10 search value.
  - Per-eval cost is angle-independent (+3.8% at 2.8°).
- **Search** (job 549257, 2026-11-15 → 12-02, 401 h of the 800 h limit, ~1.8 h per trial, 0 errors or abandoned trials)
  - 232 trials: the 2026-10 top-12 as seeds, then 55 Sobol trials, then 165 BoTorch trials, all at Fourier-N 300 and dz 0.108 µm.
  - Best seed: 2026-10 trial 401, mean 3.689. Trial 428 scored only 3.441, because it falls to 1.97 at 2.8°.
  - The best Sobol trial was 1.975. BoTorch passed the seeds at its 3rd trial (trial 69, 3.755) and plateaued at ~4.3–4.4 from about trial 100.
  - Best N=300 trial: **207, mean 4.3924**.
  - The resume job (549258) was never needed and was cancelled.
- **Re-validation** (jobs 549259–61, one angle per job, Fourier-N 500, dz 0.054 µm, ~3.0 h per eval)
  - Top 12 × 3 angles.
  - Trial 207 re-run at the search settings reproduced its search mean bit-for-bit.

## Winner: trial 206

| period-0 | period-1 | ribbon-centers-0 | ribbon-widths-0 | ribbon-centers-1 | ribbon-widths-1 | notch-centers-0 | notch-widths-0 | notch-centers-1 | notch-widths-1 | etched-GaN |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.797 | 0.919 | 0.103 | 0.106 | 0.505 | 0.110 | 0.254 | 0.293 | 0.681 | 0.258 | 0.663 |

(µm). Uniform GaN is 1.837 µm. The wall is 31.4 / 34.9 / 38.3 nm per edge at 2.3 / 2.55 / 2.8°.

- **N=500 mean D_dual 4.4079**: 4.6849 / 4.4673 / 4.0714 at 2.3 / 2.55 / 2.8°. It is s-limited at every angle. It was 4th in the search at N=300 (4.3782).
- **Near-tie**:
  - Six designs are within 1%: 207 (−0.27%), 99 (−0.34%), 193, 197, 215 and 213.
  - All 12 lie within 1.5% and in one basin, with a parameter spread of 1–4 nm (6–14 nm in the notch dimensions).
  - N=300→500 shifts were −0.7…+0.7%, as small as in 2026-10 (−0.5…−1.7%).
- **Against trial 428**: N=500 mean 4.408 vs 3.526 (**+25%**). Trial 206 equals trial 428 at 2.3° (4.685 vs 4.657), is +17% at 2.55° and nearly doubles it at 2.8° (4.071 vs 2.110). **Robustness came at no cost at the nominal angle.**

## Fabrication tolerance (2.55°, N=500, dz 0.054 µm; `followup/`, `oat/`, `mc/`)

### Etch angle (job 549262)

| angle | 0° | 2.05° | 2.3° | **2.55°** | 2.8° | 3.05° | 3.3° |
|---|---|---|---|---|---|---|---|
| trial 206 | 2.629 | 4.046 | 4.685 | **4.467** | 4.071 | 2.680 | 1.530 |
| vs 2.55° | −41% | −9% | +5% | — | −9% | −40% | −66% |
| trial 428 (2026-10) | 2.372 | 4.153 | 4.657 | 3.811 | 2.110 | 1.195 | 0.739 |

- Trial 206 holds D_dual ≥ 4.0 from about 2.05° to 2.8°, a window of ~0.75°. Trial 428 manages only ~0.3° (2.05–2.3°).
- Outside that window it still falls steeply: −40% at 3.05° and −41% for vertical walls.
- The robust objective widened the usable angle window about 2.5×. It did not remove the angle sensitivity. **Keep the etch angle within roughly 2.1–2.8°.**
- Heatmaps for every angle (and trial 428 at 3.05 / 3.3°) are in `followup/robust_winner_*deg_trial206_*.png` and `followup/robust_t428_*.png`.

### One-at-a-time ±1 / ±2 / ±5 nm (jobs 549263–5, 66 evals, baseline 4.4673)

| rank | parameter | worst | Δ% | trial 428 (2026-10) Δ% | trial 394 (2026-09) Δ% |
|---|---|---|---|---|---|
| 1 | period-0 | +5 nm | **−11.9%** | −10.5% | −5.5% |
| 2 | ribbon-centers-0 | −5 nm | −3.1% | −3.9% | −4.3% |
| 3 | ribbon-widths-0 | −5 nm | −2.4% | −4.7% | −27.8% |
| 4 | etched-GaN-thickness | −5 nm | −2.1% | −2.4% | −10.7% |
| 5 | ribbon-centers-1 | −5 nm | −1.9% | −2.5% | −4.4% |
| 6 | ribbon-widths-1 | −5 nm | −1.8% | −3.5% | −28.3% |
| 7 | period-1 | +5 nm | −1.3% | −2.5% | −15.2% |
| 8 | notch-centers-0 | +5 nm | −0.5% | −0.1% | −1.3% |
| 9 | notch-centers-1 | −5 nm | −0.3% | −1.0% | −1.3% |
| 10 | notch-widths-1 | +5 nm | −0.3% | −0.2% | −7.7% |
| 11 | notch-widths-0 | +5 nm | −0.2% | −0.4% | −6.9% |

- **period-0 is the one sensitive dimension.** It is asymmetric: +1 nm already costs 4.4% and +2 nm costs 5.7%, while −1 nm gives +0.2% and −5 nm gives −5.7%.
- Every other dimension stays within 3.1% at ±5 nm. Ribbon widths are now as tolerant as everything else (vs ~28% for trial 394).
- Some responses are mildly non-monotonic: period-1 −2 nm gives +1.0% and ribbon-widths-0 +2 nm gives +0.5%, so trial 206 sits close to, but not exactly at, the local optimum at 2.55°.
- Per-offset values are in `oat/robust_oat_results_part{0,1,2}of3.json`.

### Monte-Carlo, 20 draws (job 549266)

The draws were uniform ±5 nm on ribbon-widths-0/1, notch-widths-0/1, etched-GaN and period-0 (this time including period-0, the top OAT driver).
- D_dual mean **4.187 (−6.3%)**, std 0.169, range 3.951 (−11.6%) to 4.542 (+1.7%). 3 of the 20 draws are within 1% of the baseline or above it.
- For comparison, trial 428 gave −2.3% / −5.2% and trial 394 gave −10.2% / −26.2%. Trial 428's set did *not* include period-0, so the two aren't like-for-like, and the OAT suggests period-0 accounts for most of trial 206's MC spread.
- Data: `mc/robust_montecarlo_results.json`.

## Caveats

- **Convergence:** in the 2026-10 Sanford N-sweep (trial 394 geometry), N=300 was 2.2% below N=600 and still creeping up. N=500 is closer but not fully converged, and the near-tie ordering is within that residual.
- **Heatmap PNGs have a mirrored ky axis.** The frozen copy of `symmetric_notch_dOpt.py` predates the `imshow` `origin='lower'` fix (CLAUDE.md, found 2026-12-02). The D values are unaffected, and kx is correct.
- **The taper model is still a single isotropic linear taper**, and the three angles are equally weighted. A real device could have different tapers on trench and notch walls.
- The 2026-09 vertical-wall numbers (trial 394, 7.83) are not comparable: they used Barker indices, vertical walls and a 50 nm mesa.

## Bottom line

Optimizing the mean over 2.3–2.8° gave trial 206. It matches the single-angle optimum at 2.3° (4.685 vs 4.657) and is far more tolerant of the etch angle: ≥4.0 over 2.05–2.8°, versus 2.11 at 2.8° for trial 428. Its dimensional tolerance is good except for **period-0 (0.797 µm), which should be held to about ±1 nm**. Over a ±5 nm MC that includes period-0, the expected loss is ~6% and the worst case ~12%. The remaining fabrication risks are the period-0 accuracy and keeping the sidewall angle inside roughly 2.1–2.8°.
