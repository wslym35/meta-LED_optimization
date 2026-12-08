> Copy of `results/production_run_results/2026-11-10/progress_log.md` (Dropbox only, not in git). Relative file paths below are relative to that folder.

# Angle-robust re-optimization: progress log

Plan: `~/.claude/plans/execute-the-plan-as-vivid-mist.md`. Code: `S4/robust_common.py` (settings + evaluator), `S4/D_opt_robust_production.py`, `validate_robust_top12_N500.py`, `robust_winner_followup.py`, `robust_sensitivity_oat.py`, `robust_sensitivity_montecarlo.py`, `preflight_robust.py` (+ `.sbatch` each).

## Decisions (user, 2026-11-10)
- Objective: mean D_dual over 2.3 / 2.55 / 2.8° (motivated by the SHG project's 2026-11-05 SEM re-analysis, `measurements/SHG-from-Larrys/2026-11-05/sem_thickness_reanalysis.md`: narrow-trench taper 2.6–2.8°).
- Search: 12 seeds (the 2026-10 top-12, `S4/robust_seeds.json`) + 55 Sobol + 165 BoTorch at N=300, dz 0.865/8. Base-trench constraints at 2.8°.
- Follow-up: top-12 × 3 angles at N=500 (winner = rank 1 by N=500 mean; near-ties <1% flagged), angle sweep 0/2.05/2.55/3.05/3.3° (+ trial 428 at 3.05/3.3°), OAT ±1/2/5 nm and 20-draw MC (now incl. period-0) at 2.55°.
- Unchanged: Sanford, 55 nm, reciprocity-N 26, 36 workers, 3 fixed QWs, isotropic single taper.
- **Priority:** these jobs must rank below other projects' Pod jobs, incl. the off-normal sibling run → every job gets `--nice=510000` (age weight max is 500000, fairshare is per-user).

## Isolation from the off-normal sibling run
The off-normal session (`D_opt_sloped_oblique`, jobs 549113–6) runs from `~/meta-LED_optimization/` and edits `sloped_common.py` / `validate_sloped_top12_N500.py` (local and Pod). So this run edits **no shared file**: the robust loop is its own module (mirrors `D_opt_symmetric`), and on Pod everything runs from `~/meta-LED_optimization/robust_2026-11/` with frozen copies of `symmetric_notch_dOpt.py`, `sloped_common.py`, `directivity.py`, `makeS4structure.py` (copied 2026-11-10, md5 = current local).

## Timeline
- 2026-11-10: code written; local tiny-N smoke test of `robust_eval` OK (3 angles, vertical, nstep override). Pod subfolder set up, all files md5-verified.
- 2026-11-10: pre-flight on largemem (partial nodes, no exclusive node free): 549145 `ax` (fake-evaluator Ax dry run), 549146 `feas`, 549149 `repro` (21 CPUs, 20 workers).
- **Shared Pod folder:** a parallel angle-robust optimization session runs from `~/meta-LED_optimization/robust_2026-11/`
  (frozen copies of the shared modules, `--nice=510000`; jobs incl. 549145/6/9). **Exclude `robust_2026-11/` and its jobs from
  any Pod cleanup or scancel.** Its new S4/ files (robust_*.py, D_opt_robust_production.py, validate_robust_top12_N500.py,
  preflight_robust.py, robust_seeds.json + .sbatch) are not ours either.
- 2026-11-10 ~16:45: **`ax` PASS (549145)**: 3 seeds attached once each across a kill during seed 3 + resume; model keys [None×3, Sobol×4, BoTorch×2] (attached trials don't count toward the Sobol step); per-angle JSON/CSV columns present; a rerun after completion makes no new evaluations.
- 2026-11-10 ~16:46: **`feas` PASS (549146, 4 min)**: 2000 Sobol draws in 225 s, 0 violations at 2.8° base + 55 nm top limits; all 12 seeds feasible at 2.8°; 200 draws × {2.3°, 2.8°} built, 0 empty emitter masks.
- `repro` (549149) started 16:44 on node101, 20 workers.
- 2026-11-10 ~18:07: **`repro` PASS (549149)**: trial 428 at 2.3° via `rc.eval_angle` (N=300, dz 0.865/8, nstep 7, wall 0.03189 µm, 20 workers) gives D_dual **4.69940957907588**, bit-identical to the 2026-10 search value. 3828 s at 20 workers on a shared largemem node. The 2.8° timing eval is still running (informational only; nstep is angle-independent by construction).
- Shared-module regression: `symmetric_notch_dOpt.py` / `sloped_common.py` are not modified by this run (frozen copies), so the vertical and single-angle paths are unchanged by construction; the repro above exercises the single-angle path end to end.
- 2026-11-10 ~18:08: **chain submitted** (all `--nice=510000`, priority 1):
  | job | stage | dependency | time limit |
  |---|---|---|---|
  | 549257 | search (12 seeds + 55 Sobol + 165 BoTorch) | — | 800 h |
  | 549258 | search resume | afternotok:549257 | 800 h |
  | 549259/60/61 | validation `--part 0/3, 1/3, 2/3` | afterok:549257 ? afterok:549258 | 72 h |
  | 549262 | angle sweep (16 cpu, shared node) | afterok all validation | 120 h |
  | 549263/4/5 | OAT at 2.55°, `--part i/3` | afterok all validation | 120 h |
  | 549266 | Monte-Carlo at 2.55° (6 params incl. period-0) | afterok all validation | 120 h |
- Monitoring: cron `2ec378fd`, every 4 h at :23 (expires after 7 days; re-create before then).
- Note: with nice 510000 the computed priority floors at 1, i.e. below every pending `batch` job from any user, not only the off-normal run. Under sched/builtin (no backfill) the search starts only when nothing else is pending ahead of it.

## 2026-11-10 20:43 check
- **Pre-flight 549113 COMPLETED** (2 h 19 m, exit 0; 16 workers on shared node105). Copied to `preflight/` (md5-verified).
  - **regress_k0: PASS.** Trial 428 at k=0 through the new `sloped_common` path gives D_dual = 4.69940957907588, bit-identical
    to its search value (D_s 2.3525, D_p 3.2605; wall 0.0319 µm, nstep 7). 4049 s.
  - **oblique reference:** the normal-emission winner (trial 428) at target-k (−0.3, −0.3), i.e. emission at (+0.3, +0.3):
    **D_dual 1.6056** (D_s 0.8028, D_p 1.1028), 4275 s. That is 34% of its on-axis value. It's the baseline the oblique search has to beat.
  - Time per eval at 16 workers is ~2.3× the 36-worker figure (~1790 s), so per-trial cost is unchanged by the oblique target.
- Search 549114: PENDING (Priority), start time N/A. 549115 and 549116 are waiting on dependencies, as expected. The chain stays.

## 2026-11-10 ~21:00 check (angle-robust run)
- **Pre-flight 549149 COMPLETED** (2 h 11 m, exit 0). 2.8° timing eval of trial 428 (N=300, nstep 7, wall 0.03883 µm, 20 workers):
  **3973 s vs 3828 s at 2.3° (+3.8%)**, so per-eval cost is essentially angle-independent, as expected. Per trial that's 3 evals,
  about 1.5 h at 36 workers. Trial 428 at 2.8°, N=300: D_dual 1.9688 (D_s 1.6356, D_p 0.9844), versus 2.110 at N=500 in 2026-10.
- All six `preflight_robust_*_5491{45,46,49}.out/.err` logs and `preflight_robust_ax/` were copied to `preflight/` (md5-verified),
  then removed from Pod `robust_2026-11/`. Only the .py/.sbatch files remain there.
- Search 549257: PENDING (Priority, priority 1, nice floor). The rest of the chain is waiting on dependencies.
  Highest pending `batch` priority is ~508k (other users); the off-normal search 549114 is at 62876.

## 2026-11-11 00:43 check
- Search 549114 still PENDING (Priority), priority 74681, start time N/A; no output files yet. 549115/549116 waiting on dependencies (priority 50434; no age accrual while dependent). No action.

## 2026-11-11 00:45 check (angle-robust run)
- Search 549257: still PENDING (Priority, priority 1). 225 jobs pending on `batch`. The off-normal search 549114 is pending at 74781.
  The rest of the chain is waiting on dependencies. No outputs yet in `robust_2026-11/`. Nothing to do.

## 2026-11-11 04:43 check
- Search 549114 still PENDING (Priority), priority 86586 (rising with age), no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-11 04:45 check (angle-robust run)
- Search 549257: still PENDING (Priority, priority 1). 222 jobs pending on `batch`. Off-normal search 549114 is pending at 86685.
  The rest of the chain is waiting on dependencies, and there are no outputs yet. Nothing to do.

## 2026-11-11 08:43 check
- Search 549114 still PENDING (Priority), priority 98491, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-11 08:45 check (angle-robust run)
- Search 549257: still PENDING (Priority, priority 1). 218 jobs pending on `batch`; off-normal 549114 is pending at 98590.
  The rest of the chain is waiting on dependencies, and there are no outputs yet. Nothing to do.

## 2026-11-11 ~09:00: priority rule changed (user)
- User: "This job should have the lowest priority of any job I submit, but not necessarily the lowest of any jobs on Pod
  submitted by other users." The nice 510000 floor (priority 1, below everyone) was stricter than intended.
- `scontrol update Nice=10000` on all 10 robust jobs (549257–549266). Lowering nice as a regular user is accepted on Pod.
  Dependencies were checked afterwards and are intact.
  - 549257 is now at 84892, below the off-normal search 549114 at 99433. 549114 was submitted earlier, so it has more age
    accrued, and the extra 10000 nice keeps 549257 below it even after both reach max age.
  - Dependency-pending robust jobs sit at 40434, versus 50434 for the dependency-pending off-normal 549115/6.
- Monitoring cron re-created as `087dead7` (replaces `2ec378fd`) with a rule: if any eligible pending robust job is at or above
  any eligible pending non-robust wmills job, raise its nice via `scontrol update` until it is below.

## 2026-11-11 12:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 95017 (nice 10000). That is below the off-normal search 549114 at 109602, so the priority rule holds and no change is needed.
  215 jobs pending on `batch`. The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-11 16:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 106922. That is below 549114 at 121507, so the priority rule holds and no change is needed. 214 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-11 20:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 118827. That is below 549114 at 133412, so the priority rule holds and no change is needed. 170 jobs pending on `batch`
  (down from 214). The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 00:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 130731. That is below 549114 at 145316, so the priority rule holds and no change is needed. 173 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 04:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 142636. That is below 549114 at 157221, so the priority rule holds and no change is needed. 173 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 08:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 154541. That is below 549114 at 169126, so the priority rule holds and no change is needed. 171 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-11 12:43 check
- Search 549114 still PENDING (Priority), priority 110396, no output yet. 549115/549116 waiting on dependencies. No action.
- (16:43, 20:43, 2026-11-12 00:43/04:43 checks were skipped: session was accidentally in plan mode.)

## 2026-11-12 08:44 check
- Search 549114 still PENDING (Priority), priority 169969 (~+3000/h of age), start time N/A, no output yet. 549115/549116 waiting on dependencies. No action.
- Queue position: ~101 other users' pending batch jobs (~126 nodes) rank above 549114 (top priorities ~508k, presumably fairshare); batch has ~60 nodes, so the start may still be days away. The robust run's search 549257 (nice 10000) ranks below ours (155434 vs 170019), as intended.

## 2026-11-12 12:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 166375. That is below 549114 at 180960, so the priority rule holds and no change is needed. 176 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 12:43 check
- Search 549114 still PENDING (Priority), priority 181754, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-12 16:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 178210. That is below 549114 at 192795, so the priority rule holds and no change is needed. 176 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 16:43 check
- Search 549114 still PENDING (Priority), priority 193588, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-12 20:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 190114. That is below 549114 at 204699, so the priority rule holds and no change is needed. Pending jobs on `batch` jumped to 404 (from 176).
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-12 20:43 check
- Search 549114 still PENDING (Priority), priority 205493, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-13 00:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 202019. That is below 549114 at 216604, so the priority rule holds and no change is needed. 402 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 00:43 check
- Search 549114 still PENDING (Priority), priority 217398, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-13 04:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 213924. That is below 549114 at 228509, so the priority rule holds and no change is needed. 402 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 04:43 check
- Search 549114 still PENDING (Priority), priority 229302, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-13 08:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 225829. That is below 549114 at 240414, so the priority rule holds and no change is needed. 398 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 08:43 check
- Search 549114 still PENDING (Priority), priority 241137, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-13 12:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 237663. That is below 549114 at 252248, so the priority rule holds and no change is needed. 393 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 12:43 check
- Search 549114 still PENDING (Priority), priority 252972, no output yet. 78 pending batch jobs (~90 nodes) still rank ahead (down from ~101/126 on 11-12 08:44). 549115/549116 waiting on dependencies. No action.

## 2026-11-13 16:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 249428. That is below 549114 at 264013, so the priority rule holds and no change is needed. 375 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 16:43 check
- Search 549114 still PENDING (Priority), priority 264807, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-13 20:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 264115. That is below 549114 at 278700, so the priority rule holds and no change is needed. 370 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-13 20:43 check
- Search 549114 still PENDING (Priority), priority 279494, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 00:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 276020. That is below 549114 at 290605, so the priority rule holds and no change is needed. 369 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 00:43 check
- Search 549114 still PENDING (Priority), priority 291399, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 04:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 287925. That is below 549114 at 302510, so the priority rule holds and no change is needed. 370 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 04:43 check
- Search 549114 still PENDING (Priority), priority 303304, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 08:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 299830. That is below 549114 at 314415, so the priority rule holds and no change is needed. 363 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 08:43 check
- Search 549114 still PENDING (Priority), priority 315208, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 12:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 311734. That is below 549114 at 326319, so the priority rule holds and no change is needed. 359 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 12:43 check
- Search 549114 still PENDING (Priority), priority 327113, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 16:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 323639. That is below 549114 at 338224, so the priority rule holds and no change is needed. 359 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 16:43 check
- Search 549114 still PENDING (Priority), priority 339018, no output yet. Ahead in batch: 35 jobs / ~37 nodes (78 / ~90 on 11-13 12:43), so likely 1–2 more days. 549115/549116 waiting on dependencies. No action.

## 2026-11-14 20:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 335544. That is below 549114 at 350129, so the priority rule holds and no change is needed. 359 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-14 20:43 check
- Search 549114 still PENDING (Priority), priority 350923, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-15 00:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 350231. That is below 549114 at 364816, so the priority rule holds and no change is needed. 357 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-15 00:43 check
- Search 549114 still PENDING (Priority), priority 368392, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-15 04:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 364918. That is below 549114 at 379503, so the priority rule holds and no change is needed. 359 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-15 04:43 check
- Search 549114 still PENDING (Priority), priority 380297, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-15 08:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 379605. That is below 549114 at 394190, so the priority rule holds and no change is needed. 358 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet. Cron `087dead7` expires around 2026-11-18 09:00; re-create it before then.

## 2026-11-15 08:43 check
- Search 549114 still PENDING (Priority), priority 394984, no output yet. 549115/549116 waiting on dependencies. No action.

## 2026-11-15 12:27 check (angle-robust run)
- Search 549257: PENDING (Priority) at 391510. That is below 549114 at 406095, so the priority rule holds and no change is needed. 361 jobs pending on `batch`.
  The rest of the chain is waiting on dependencies, and there are no outputs yet.

## 2026-11-15 12:43 check
- Search 549114 still PENDING (Priority), priority 406889, no output yet. 549115/549116 waiting on dependencies. No action.
- Ahead in batch: 28 jobs / 28 nodes (35 / ~37 on 11-14 16:43); the queue is draining slowly.

## 2026-11-15 16:27 check (angle-robust run)
- The off-normal search 549114 started around 15:34 on node9, ahead of ours as the priority rule requires.
- Search 549257 is now PENDING (**Resources**) at 403415, i.e. at the head of the queue and waiting for a free node. No other wmills job is
  eligible and pending, so the rule holds and no change is needed. 348 jobs pending on `batch`. The rest of the chain is waiting on dependencies.

## 2026-11-15 16:43 check
- **Search 549114 STARTED 2026-11-15 15:34 on node9** (~5 days in queue). Startup line confirmed: target-k (−0.3, −0.3) (emission at −target-k),
  110 Sobol + 330 BoTorch, N=300, reciprocity-N=26, 36 workers, 2.3°, dz 0.108125 µm, Sanford, 55 nm, 18 constraints. Trial-0 params
  are consistent (target-k (−0.3, −0.3), min-mesa-width 0.055, wall 0.0181 µm at etched 0.331 µm, nstep 4).
- 2 trials done in 1 h 09 m (D_dual 1.4909, 1.1546; shallow Sobol etches, so fast). Best so far 1.4909 vs the trial-428 oblique
  reference 1.6056. 0 errors, 0 abandoned. 549115 (resume) and 549116 (validation) wait on dependencies.

## 2026-11-15 20:27 check (angle-robust run)
- **Search 549257 STARTED around 17:38 on node28** (elapsed 2:49 at check). The startup line is as expected:
  12 seeds + 55 Sobol + 165 BoTorch = 232 trials; N=300, reciprocity-N 26, 36 workers, dz 0.108125, Sanford, 55 nm, 18 constraints with the base at 2.8°.
- **First seed done (trial 0 = 2026-10 trial 428):** D_dual 4.699410 / 3.656216 / 1.968773 at 2.3 / 2.55 / 2.8°. **Mean 3.441466.**
  Both match the pre-flight values: 2.3° the repro 4.69940957907588, and 2.8° the timing eval 1.9688.
  Per-angle times were 2208 s and 2221 s at 2.3° and 2.55°, so a full trial takes about 1.85 h (attached at 19:30, 1 h 52 m after the start).
  At that rate the 232 trials need about 430 h, inside the 800 h limit.
- Per-angle JSON: 1 entry. No errors, no abandoned trials. 549114 (off-normal) is running on node9.
  No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-15 20:43 check
- Search 549114 RUNNING 5 h 09 m on node9: 10 trials (~31 min/trial so far, shallow Sobol etches), best D_dual **2.3770** (already above the trial-428 oblique reference 1.6056). 0 errors, 0 abandoned.

## 2026-11-16 00:27 check (angle-robust run)
- Search 549257 is RUNNING on node28 (6:49 elapsed). **3/12 seeds done.** No errors, no abandoned trials.
  | trial | seed | 2.3° | 2.55° | 2.8° | mean |
  |---|---|---|---|---|---|
  | 0 | 2026-10 #428 | 4.6994 | 3.6562 | 1.9688 | 3.4415 |
  | 1 | 2026-10 #421 | 4.6900 | 3.6877 | 1.9678 | **3.4485** |
  | 2 | 2026-10 #402 | 4.6660 | 3.5363 | 1.8123 | 3.3382 |
  The best mean so far is 3.4485 (seed #421). All three seeds lose 58–61% between 2.3° and 2.8°.
- 549114 (off-normal) is running. No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 00:43 check
- Search 549114 RUNNING 9 h 09 m: 18 trials (~30 min/trial), best D_dual 2.3770 (unchanged). 0 errors, 0 abandoned.
- Monitoring cron replaced: 46693269 deleted, new **c27e9b9a** (same 4 h cadence, updated prompt; expires ~2026-11-23).

## 2026-11-16 04:27 check (angle-robust run)
- Search 549257 is RUNNING (10:49 elapsed). **5/12 seeds done**; no errors, no abandoned trials. New since the last check:
  | trial | seed | 2.3° | 2.55° | 2.8° | mean |
  |---|---|---|---|---|---|
  | 3 | 2026-10 #401 | 4.6963 | 4.0474 | 2.3232 | **3.6890** |
  | 4 | 2026-10 #422 | 4.6449 | 3.5603 | 1.8287 | 3.3446 |
  The best mean is now **3.6890 (seed #401)**. It is noticeably flatter: −51% from 2.3° to 2.8°, against −58…−61% for the others.
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 04:43 check
- Search 549114 RUNNING 13 h 09 m: 26 trials (~30 min/trial), best D_dual 2.3770 (unchanged). 0 errors, 0 abandoned.

## 2026-11-16 08:27 check (angle-robust run)
- Search 549257 is RUNNING (14:49 elapsed). **7/12 seeds done**; no errors, no abandoned trials. New since the last check:
  trial 5 (seed #420) 4.6651 / 3.9451 / 2.1959, mean 3.6020; trial 6 (seed #438) 4.6469 / 3.7884 / 2.0111, mean 3.4821.
  The best mean is still **3.6890 (seed #401: 4.6963 / 4.0474 / 2.3232)**. That is about 2.1 h per trial.
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 08:43 check
- Search 549114 RUNNING 17 h 09 m: 33 trials (~31 min/trial), best D_dual 2.3770 (unchanged). 0 errors, 0 abandoned.

## 2026-11-16 12:27 check (angle-robust run)
- Search 549257 is RUNNING (18:49 elapsed). **10/12 seeds done**; no errors, no abandoned trials. New since the last check:
  trial 7 (#434) 4.6631 / 3.9650 / 2.2301, mean 3.6194; trial 8 (#430) 4.6612 / 3.9386 / 2.2413, mean 3.6137; trial 9 (#437) 4.6397 / 3.8505 / 2.1251, mean 3.5384.
  The best mean is still **3.6890 (seed #401)**. Pace is about 1.85 h per trial.
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 12:43 check
- Search 549114 RUNNING 21 h 09 m: 41 trials (~31 min/trial), best D_dual 2.3770 (unchanged). 0 errors, 0 abandoned.

## 2026-11-16 16:27 check (angle-robust run)
- Search 549257 is RUNNING (22:49 elapsed). **All 12 seeds done** (attached as trials 0–11), with no errors and no abandoned trials.
  New: trial 10 (#396) 4.6334 / 3.8144 / 2.0649, mean 3.5042; trial 11 (#400) 4.6514 / 3.9924 / 2.2346, mean 3.6261.
- **The Sobol phase has started.** Trial 12 was generated at 15:58 "using model Sobol". 55 Sobol trials follow, then BoTorch from trial 67.
- Seed ranking by the robust mean:

  | rank | seed (2026-10 trial) | mean |
  |---|---|---|
  | 1 | 401 | 3.6890 |
  | 2 | 400 | 3.6261 |
  | 3 | 434 | 3.6194 |
  | 4 | 430 | 3.6137 |
  | 5 | 420 | 3.6020 |
  | 6 | 437 | 3.5384 |
  | 7 | 396 | 3.5042 |
  | 8 | 438 | 3.4821 |
  | 9 | 421 | 3.4485 |
  | 10 | 428 | 3.4415 |
  | 11 | 422 | 3.3446 |
  | 12 | 402 | 3.3382 |

  The 2.3° values are all within 1.4% of each other (4.63–4.70); the spread comes from 2.8° (1.81–2.32).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 16:43 check
- Search 549114 RUNNING 25 h 09 m: 49 trials (~31 min/trial), best D_dual **2.4254** (new). 0 errors, 0 abandoned.

## 2026-11-16 20:27 check (angle-robust run)
- Search 549257 is RUNNING (1-02:49 elapsed). **14/232 trials** (12 seeds + 2 Sobol); no errors, no abandoned trials.
  - Sobol trial 12: 0.8736 / 0.8207 / 0.8130 at 2.3 / 2.55 / 2.8°, mean 0.8358.
  - Sobol trial 13: 1.3851 / 1.5083 / 2.3247, mean 1.7393. Its D_dual *rises* with angle, and its 2.8° value equals the best seed's.
  - The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-16 20:43 check
- Search 549114 RUNNING 29 h 09 m: 57 trials (~31 min/trial), best D_dual 2.4254 (unchanged). 0 errors, 0 abandoned.

## 2026-11-17 00:27 check (angle-robust run)
- Search 549257 is RUNNING (1-06:49 elapsed). **18/232 trials** (12 seeds + 6 Sobol); no errors, no abandoned trials.
  - Sobol trials 14–17 have means of 1.227, 1.151, 1.701 and 1.220. Trial 16 is 2.4011 / 1.4862 / 1.2145.
  - Sobol trials are faster than the seeds, roughly 1 h each.
  - The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.
- Monitoring cron re-created as **`a5549b67`** (replaces `087dead7`, which would have expired around 11-18 09:00); same prompt.
  It expires around 2026-11-24 00:27.

## 2026-11-17 00:43 check
- Search 549114 RUNNING 33 h 09 m: 64 trials (~31 min/trial), best D_dual 2.4254 (unchanged). 0 errors, 0 abandoned.

## 2026-11-17 04:43 check
- Search 549114 RUNNING 37 h 09 m: 71 trials (~31 min/trial), best D_dual 2.4254 (unchanged). 0 errors, 0 abandoned.

## 2026-11-17 04:53 check (angle-robust run)
- Search 549257 is RUNNING (1-11:15 elapsed). **20/232 trials** (12 seeds + 8 Sobol); no errors, no abandoned trials.
  Sobol trials 18 and 19 have means of 1.394 and 1.014. The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-17 08:43 check
- Search 549114 RUNNING 41 h 09 m: 79 trials (~31 min/trial), best D_dual 2.4254 (unchanged). 0 errors, 0 abandoned.

## 2026-11-17 08:53 check (angle-robust run)
- Search 549257 is RUNNING (1-15:15 elapsed). **23/232 trials** (12 seeds + 11 Sobol); no errors, no abandoned trials.
  Sobol trials 20–22 have means of 0.847, 1.371 and 1.004. The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-17 12:43 check
- Search 549114 RUNNING 45 h 09 m: 87 trials (~31 min/trial), best D_dual 2.4254 (unchanged). 0 errors, 0 abandoned.

## 2026-11-17 12:53 check (angle-robust run)
- Search 549257 is RUNNING (1-19:15 elapsed). **26/232 trials** (12 seeds + 14 Sobol); no errors, no abandoned trials.
  Sobol trials 23–25 have means of 0.861, 1.047 and 0.500. The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-17 16:43 check
- Search 549114 RUNNING 49 h 09 m: 94 trials (~31 min/trial), best D_dual **2.6173** (new). 0 errors, 0 abandoned.

## 2026-11-17 16:53 check (angle-robust run)
- Search 549257 is RUNNING (1-23:15 elapsed). **28/232 trials** (12 seeds + 16 Sobol); no errors, no abandoned trials.
  Sobol trials 26 and 27 have means of 1.319 and 1.527. The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-17 20:43 check
- Search 549114 RUNNING 53 h 09 m: 103 trials (~31 min/trial), best D_dual 2.6173 (unchanged). 0 errors, 0 abandoned. Sobol→BoTorch handoff (trial 110) expected in ~4 h.

## 2026-11-17 20:53 check (angle-robust run)
- Search 549257 is RUNNING (2-03:15 elapsed). **31/232 trials** (12 seeds + 19 Sobol); no errors, no abandoned trials.
  Sobol trials 28–30 have means of 1.042, 1.650 and 1.378. The best mean is still 3.6890 (seed #401).
- No wmills job is eligible and pending, so the priority rule holds.

## 2026-11-18 00:43 check
- Search 549114 RUNNING 57 h 09 m: 110 trials (all Sobol) done, best D_dual 2.6173. 0 errors, 0 abandoned.
- **Sobol→BoTorch handoff confirmed:** trial 110 generated 2026-11-18 00:10:22 "using model BoTorch", no errors. The Sobol phase averaged ~31 min/trial.

## 2026-11-18 check (angle-robust run)
- Search 549257 RUNNING on node28 (2-07:15 elapsed). **34/232 trials** (12 seeds + 22 Sobol), 0 errors, 0 abandoned. Sobol trials 31–33 means 1.396 / 1.464 / 1.875 (33: 2.074/1.880/1.672). Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: all other robust jobs and both pending oblique jobs are on Dependency; no eligible pending wmills jobs. Rule holds, no change.

## 2026-11-18 04:43 check
- Search 549114 RUNNING 61 h 09 m: 117 trials (7 BoTorch), best D_dual **2.6779** (new, from BoTorch). 0 errors, 0 abandoned.

## 2026-11-18 04:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (2-11:15 elapsed). **37/232 trials** (12 seeds + 25 Sobol), 0 errors, 0 abandoned. Sobol trials 34–36 means 1.320 / 1.273 / 0.970. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-18 08:43 check
- Search 549114 RUNNING 65 h 09 m: 123 trials (~40 min/trial in BoTorch so far), best D_dual 2.6779 (unchanged). 0 errors, 0 abandoned.

## 2026-11-18 08:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (2-15:15 elapsed). **40/232 trials** (12 seeds + 28 Sobol), 0 errors, 0 abandoned. Sobol trials 37–39 means 1.419 / 1.754 / 0.702. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-18 12:43 check
- Search 549114 RUNNING 69 h 09 m: 130 trials (~34 min/trial last 4 h), best D_dual 2.6779 (unchanged). 0 errors, 0 abandoned.

## 2026-11-18 12:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (2-19:15 elapsed). **42/232 trials** (12 seeds + 30 Sobol), 0 errors, 0 abandoned. Sobol trials 40–41 means 1.504 / 1.036. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-18 16:43 check
- Search 549114 RUNNING 73 h 09 m: 136 trials (~40 min/trial last 4 h), best D_dual 2.6779 (unchanged). 0 errors, 0 abandoned.

## 2026-11-18 16:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (2-23:15 elapsed). **45/232 trials** (12 seeds + 33 Sobol), 0 errors, 0 abandoned. Sobol trials 42–44 means 1.130 / 1.457 / 1.575. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-18 20:43 check
- Search 549114 RUNNING 77 h 09 m: 143 trials (~34 min/trial last 4 h), best D_dual 2.6779 (unchanged). 0 errors, 0 abandoned.

## 2026-11-18 20:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-03:15 elapsed). **48/232 trials** (12 seeds + 36 Sobol), 0 errors, 0 abandoned. Sobol trials 45–47 means 0.670 / 1.216 / 0.874. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 00:43 check
- Search 549114 RUNNING 81 h 09 m: 151 trials (~30 min/trial last 4 h), best D_dual **2.8295** (new). 0 errors, 0 abandoned.

## 2026-11-19 00:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-07:15 elapsed). **51/232 trials** (12 seeds + 39 Sobol), 0 errors, 0 abandoned. Sobol trials 48–50 means 1.191 / 0.790 / 1.263. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 04:43 check
- Search 549114 RUNNING 85 h 09 m: 157 trials (~40 min/trial last 4 h), best D_dual 2.8295 (unchanged). 0 errors, 0 abandoned.

## 2026-11-19 04:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-11:15 elapsed). **54/232 trials** (12 seeds + 42 Sobol), 0 errors, 0 abandoned. Sobol trials 51–53 means 0.867 / 1.249 / 1.532. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 08:43 check
- Search 549114 RUNNING 89 h 09 m: 163 trials (~40 min/trial last 4 h), best D_dual **3.2408** (new; 2× the trial-428 oblique reference). 0 errors, 0 abandoned.

## 2026-11-19 08:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-15:15 elapsed). **57/232 trials** (12 seeds + 45 Sobol), 0 errors, 0 abandoned. Sobol trials 54–56 means 1.052 / 1.147 / 1.577. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 12:43 check
- Search 549114 RUNNING 93 h 09 m: 169 trials (~40 min/trial last 4 h), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned.

## 2026-11-19 12:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-19:15 elapsed). **60/232 trials** (12 seeds + 48 Sobol), 0 errors, 0 abandoned. Sobol trials 57–59 means 1.676 / 1.016 / 0.695. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 16:43 check
- Search 549114 RUNNING 97 h 09 m: 175 trials (~40 min/trial last 4 h), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned.

## 2026-11-19 16:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (3-23:15 elapsed). **63/232 trials** (12 seeds + 51 Sobol), 0 errors, 0 abandoned. Sobol trials 60–62 means 1.924 (best Sobol so far: 1.880/1.870/2.021) / 1.117 / 1.237. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-19 20:43 check
- Search 549114 RUNNING 101 h 09 m: 181 trials (~40 min/trial last 4 h), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned.

## 2026-11-19 20:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (4-03:15 elapsed). **65/232 trials** (12 seeds + 53 Sobol), 0 errors, 0 abandoned. Sobol trials 63–64 means 1.035 / 1.390; trial 65 (Sobol) in progress. BoTorch handoff expected at trial 67. Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-20 00:43 check
- Search 549114 RUNNING 105 h 09 m: 187 trials (~40 min/trial last 4 h), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned. At ~40 min/trial the remaining 253 trials need ~7 days, so the search ends ~2026-11-27 (~280 h total, inside the 480 h limit).

## 2026-11-20 00:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (4-07:15 elapsed). **68/232 trials** (12 seeds + 55 Sobol + 1 BoTorch), 0 errors, 0 abandoned.
- **Sobol→BoTorch handoff clean at trial 67** (generated 2026-11-19 22:49, "using model BoTorch"; no np.Inf crash). Trial 68 (BoTorch) in progress. All 55 Sobol trials done (65: 1.975, 66: 1.154); best Sobol 1.975 (trial 65).
- First BoTorch trial 67: mean **3.6662** (4.074 / 3.846 / **3.079**), within 0.6% of the best seed but much flatter across angle (2.8° 3.08 vs 2.32 for seed #401). Best mean still 3.6890 (seed #401: 4.6963/4.0474/2.3232).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-20 04:43 check
- Search 549114 RUNNING 109 h 09 m: 192 trials (~48 min/trial last 4 h), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned.

## 2026-11-20 04:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (4-11:15 elapsed). **70/232 trials** (12 seeds + 55 Sobol + 3 BoTorch), 0 errors, 0 abandoned. BoTorch trials 68–69 means 2.803 / 3.755.
- **New best mean 3.7548 (BoTorch trial 69: 3.9595 / 3.8379 / 3.4671)**, +1.8% over seed #401 (3.6890), and much flatter across angle (2.8° 3.47 vs 2.32).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-20 08:43 check
- Search 549114 RUNNING 113 h 09 m: 197 trials (~48 min/trial last 4 h; BoTorch is exploring deeper etches), best D_dual 3.2408 (unchanged). 0 errors, 0 abandoned. At ~48 min/trial the remaining 243 need ~8 days, so the search ends ~2026-11-28 (~310 h total; 480 h limit).

## 2026-11-20 08:53 check (angle-robust run)
- Search 549257 RUNNING on node28 (4-15:15 elapsed). **72/232 trials** (12 seeds + 55 Sobol + 5 BoTorch), 0 errors, 0 abandoned. BoTorch trials 70–71 means 3.165 / 3.199. Best mean still 3.7548 (BoTorch trial 69: 3.9595/3.8379/3.4671).
- Priority rule: no eligible pending wmills jobs (all pending are on Dependency); rule holds, no change.

## 2026-11-20 ~10:40 check (angle-robust run)
- Search 549257 RUNNING on node28 (4-16:47 elapsed). **73/232 trials** (12 seeds + 55 Sobol + 6 BoTorch), 0 errors. BoTorch trial 72 mean 3.491 (3.091/3.685/3.696). Best mean still 3.7548 (BoTorch trial 69: 3.9595/3.8379/3.4671). Pace ~1.8 h/trial, so ~159 trials left ≈ 12 days, search ends ~2026-12-02 (~400 h of the 800 h limit). Rest of chain on Dependency.
- The previous monitoring session (cron `c27e9b9a`) exited unexpectedly. New monitoring cron **`8aae0c4d`**: daily at ~09:17, session-only, expires ~2026-11-27 (re-created by itself from 11-26). It copies back + md5-verifies each completed stage (and a daily search-checkpoint snapshot into `search/snapshot/`), and deletes Pod outputs only after the whole chain is done and verified.

## 2026-11-20 12:43 check
- Search 549114 RUNNING 117 h 09 m: 202 trials (~48 min/trial last 4 h), best D_dual 3.2408 (trial 160, unchanged; next 2.8625 trial 163, 2.8295 trial 150). 0 errors, 0 abandoned.

## 2026-11-20 16:43 check
- Search 549114 RUNNING 121 h 09 m: 210 trials (~30 min/trial last 4 h), best D_dual **3.2419** (trial 206, new; just above trial 160's 3.2408). 0 errors, 0 abandoned.

## 2026-11-20 20:43 check
- Search 549114 RUNNING 125 h 09 m: 217 trials (~34 min/trial last 4 h), best D_dual 3.2419 (trial 206, unchanged). 0 errors, 0 abandoned.

## 2026-11-21 00:43 check
- Search 549114 RUNNING 129 h 09 m: 223 trials (~40 min/trial last 4 h), best D_dual 3.2419 (trial 206, unchanged). 0 errors, 0 abandoned.

## 2026-11-21 04:43 check
- Search 549114 RUNNING 133 h 09 m: 230 trials (~34 min/trial last 4 h), best D_dual 3.2419 (trial 206, unchanged). 0 errors, 0 abandoned.

## 2026-11-21 08:43 check
- Search 549114 RUNNING 137 h 09 m: 237 trials (~34 min/trial last 4 h), best D_dual 3.2419 (trial 206, unchanged). 0 errors, 0 abandoned.

## 2026-11-21 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (5-16:09 elapsed). **86/232 trials** (12 seeds + 55 Sobol + 19 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 73–85 means: 2.775 / 3.703 / 3.577 / 3.702 / 2.491 / 3.891 / 3.891 / 3.973 / 3.331 / 4.018 / 2.661 / 4.012 / 3.944.
- **New best mean 4.0180 (trial 82: 4.2201 / 4.2471 / 3.5868)**, +7.0% over the best seed (#401, 3.6890). Trial 84 is close behind at 4.0121 and is flatter across angle (3.6958 / 4.3992 / 3.9414). Trial 80 has 3.9729 (3.930 / 4.288 / 3.700).
- Pace is 1.85 h/trial (trials 74→85: 11 trials in 20.3 h). The remaining 146 trials need ~270 h, so the search should end around **2026-12-02 evening** at ~406 h of the 800 h limit.
- Snapshot: checkpoint, per-angle JSON and 549257 .out/.err copied to `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-11-21 12:43 check
- Search 549114 RUNNING 141 h 09 m: 244 trials (~34 min/trial last 4 h), best D_dual 3.2419 (trial 206, unchanged). 0 errors, 0 abandoned.

## 2026-11-21 16:43 check
- Search 549114 RUNNING 145 h 09 m: 252 trials (~30 min/trial last 4 h), best D_dual **3.3907** (trial 247, new). 0 errors, 0 abandoned.

## 2026-11-21 20:43 check
- Search 549114 RUNNING 149 h 09 m: 259 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-22 00:43 check
- Search 549114 RUNNING 153 h 09 m: 266 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.
- Monitoring cron replaced before expiry: c27e9b9a deleted, new **c0e20724** (same 4 h cadence; expires ~2026-11-29).

## 2026-11-22 04:43 check
- Search 549114 RUNNING 157 h 09 m: 274 trials (~30 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-22 08:43 check
- Search 549114 RUNNING 161 h 09 m: 281 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-22 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (6-16:09 elapsed). **99/232 trials** (12 seeds + 55 Sobol + 32 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 86–98 means: 3.215 / 3.954 / 4.005 / 3.931 / 3.828 / 4.114 / 4.212 / 4.149 / 4.169 / 3.984 / 4.296 / 4.326 / 4.123. BoTorch is steadily improving, and 9 of the last 13 trials are above 4.0.
- **New best mean 4.3263 (trial 97: 4.5423 / 4.4629 / 3.9738)**, +17% over the best seed (#401, 3.6890). Trial 96 has 4.2965 (4.3309 / 4.4682 / 4.0903) and trial 92 has 4.2116 (4.1106 / 4.4978 / 4.0265). The top three are all flat across angle (2.8° within ~12% of 2.3°), whereas the 2026-10 seeds lose ~58%.
- Pace is 1.76 h/trial (trials 85→98: 13 trials in 22.9 h). The remaining 133 trials need ~234 h, so the search should end around **2026-12-02 early morning** at ~394 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-11-22 12:43 check
- Search 549114 RUNNING 165 h 09 m: 289 trials (~30 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-22 16:43 check
- Search 549114 RUNNING 169 h 09 m: 296 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-22 20:43 check
- Search 549114 RUNNING 173 h 09 m: 303 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned. ~137 left ≈ 3.3 days, so the search ends ~2026-11-26 (~250 h total).

## 2026-11-23 00:43 check
- Search 549114 RUNNING 177 h 09 m: 310 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-23 04:43 check
- Search 549114 RUNNING 181 h 09 m: 317 trials (~34 min/trial last 4 h), best D_dual 3.3907 (trial 247, unchanged). 0 errors, 0 abandoned.

## 2026-11-23 08:43 check
- Search 549114 RUNNING 185 h 09 m: 324 trials (~34 min/trial last 4 h), best D_dual **3.5600** (trial 323, new). 0 errors, 0 abandoned.

## 2026-11-23 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (7-16:09 elapsed). **113/232 trials** (12 seeds + 55 Sobol + 46 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 99–112 means: 4.381 / 1.974 / 4.196 / 4.284 / 4.174 / 4.180 / 4.227 / 4.327 / 4.136 / 4.263 / 4.100 / 1.985 / 1.992 / 4.058. BoTorch is exploiting one basin (11 of 14 trials ≥4.06). The three ~1.98 trials (100/110/111) are exploration probes, not failures.
- **New best mean 4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, +18.8% over the best seed (#401, 3.6890). It is closely followed by trial 106 at 4.3266 (4.5877 / 4.4494 / 3.9427) and trial 97 at 4.3263. Gains are flattening (+1.3% vs yesterday's best).
- Pace is 1.76 h/trial (trials 98→112: 14 trials in 24.6 h). The remaining 119 trials need ~209 h, so the search should end around **2026-12-02 ~02:00** at ~393 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-11-23 12:43 check
- Search 549114 RUNNING 189 h 09 m: 331 trials (~34 min/trial last 4 h), best D_dual **4.1809** (trial 326, new; big step up from 3.5600). 0 errors, 0 abandoned.

## 2026-11-23 16:43 check
- Search 549114 RUNNING 193 h 09 m: 339 trials (~30 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned.

## 2026-11-23 20:43 check
- Search 549114 RUNNING 197 h 09 m: 347 trials (~30 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned.

## 2026-11-24 00:43 check
- Search 549114 RUNNING 201 h 09 m: 354 trials (~34 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned.

## 2026-11-24 04:43 check
- Search 549114 RUNNING 205 h 09 m: 361 trials (~34 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned.

## 2026-11-24 08:43 check
- Search 549114 RUNNING 209 h 09 m: 369 trials (~30 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned. ~71 left ≈ 37 h, so the search ends ~2026-11-25 22:00.

## 2026-11-24 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (8-16:09 elapsed). **126/232 trials** (12 seeds + 55 Sobol + 59 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 113–125 means: 4.255 / 4.344 / 4.242 / 4.293 / 4.031 / 4.266 / 4.341 / 4.232 / 4.141 / 4.261 / 4.286 / 4.251 / 4.164. All are ≥4.03, so BoTorch is refining the same basin, and there were no exploration dips this day.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**. Two new near-ties are within 1%: trial 114 at 4.3439 (4.3853 / 4.4157 / **4.2308**, the flattest so far) and trial 119 at 4.3405 (4.4654 / 4.4234 / 4.1327). The search looks to be plateauing at ~4.3–4.4, which is the regime where the N=500 validation decides the winner.
- Pace is 1.84 h/trial (trials 112→125: 13 trials in 23.9 h). The remaining 106 trials need ~195 h, so the search should end around **2026-12-02 ~12:00** at ~403 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-11-24 12:43 check
- Search 549114 RUNNING 213 h 09 m: 376 trials (~34 min/trial last 4 h), best D_dual 4.1809 (trial 326, unchanged). 0 errors, 0 abandoned.

## 2026-11-24 16:43 check
- Search 549114 RUNNING 217 h 09 m: 384 trials (~30 min/trial last 4 h), best D_dual **4.3519** (trial 382, new). 0 errors, 0 abandoned.

## 2026-11-24 20:43 check
- Search 549114 RUNNING 221 h 09 m: 389 trials (~48 min/trial last 4 h), best D_dual **4.3917** (trial 385, new). 0 errors, 0 abandoned.

## 2026-11-25 00:43 check
- Search 549114 RUNNING 225 h 09 m: 394 trials (~48 min/trial last 8 h; BoTorch now in deeper-etch designs), best D_dual 4.3917 (trial 385, unchanged). 0 errors, 0 abandoned. ~46 left ≈ 37 h, so the search ends ~2026-11-26 14:00.

## 2026-11-25 04:43 check
- Search 549114 RUNNING 229 h 09 m: 401 trials (~34 min/trial last 4 h), best D_dual **4.5075** (trial 400, new). 0 errors, 0 abandoned.

## 2026-11-25 08:43 check
- Search 549114 RUNNING 233 h 09 m: 407 trials (~40 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned. ~33 left ≈ 22 h, so the search ends ~2026-11-26 06:00.

## 2026-11-25 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (9-16:09 elapsed). **139/232 trials** (12 seeds + 55 Sobol + 72 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 126–138 means: 4.224 / 4.162 / 4.102 / 3.629 / 4.358 / 4.311 / 4.270 / 4.291 / 4.266 / 4.298 / 4.147 / 4.268 / 4.313. Still refining the same basin.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 2 days. Near-ties within 1%: trial 130 at 4.3584 (4.5352 / 4.5018 / 4.0384), new; trial 114 at 4.3439; trial 119 at 4.3405. The plateau at ~4.3–4.4 continues.
- Pace is 1.85 h/trial (trials 125→138: 13 trials in 24.0 h). The remaining 93 trials need ~172 h, so the search should end around **2026-12-02 ~05:00** at ~404 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.
- Cron `8aae0c4d` expires ~2026-11-27; the 11-26 check re-creates it.

## 2026-11-25 12:43 check
- Search 549114 RUNNING 237 h 09 m: 413 trials (~40 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned.

## 2026-11-25 16:43 check
- Search 549114 RUNNING 241 h 09 m: 419 trials (~40 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned.

## 2026-11-25 20:43 check
- Search 549114 RUNNING 245 h 09 m: 425 trials (~40 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned. 15 left ≈ 10 h, so the search ends ~2026-11-26 07:00.

## 2026-11-26 00:43 check
- Search 549114 RUNNING 249 h 09 m: 431 trials (~40 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned. 9 left ≈ 6 h.

## 2026-11-26 04:43 check
- Search 549114 RUNNING 253 h 09 m: 438 trials (~34 min/trial last 4 h), best D_dual 4.5075 (trial 400, unchanged). 0 errors, 0 abandoned. 2 left ≈ 1 h.

## 2026-11-26 note (oblique run)
- The oblique-emission run (jobs 549113–6) now logs to `oblique_progress_log.md` in this folder. Its earlier entries above are copied there.

## 2026-11-26 09:47 check (angle-robust run)
- Search 549257 RUNNING on node28 (10-16:09 elapsed). **152/232 trials** (12 seeds + 55 Sobol + 85 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 139–151 means: 4.292 / 4.283 / 4.215 / 4.237 / 4.244 / 4.220 / 4.309 / 4.288 / 4.290 / 4.251 / 4.292 / 4.151 / 4.259. They are tightly clustered.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 3 days. Near-ties within 1%: trial 130 at 4.3584, trial 114 at 4.3439, trial 119 at 4.3405. The plateau is firm.
- Pace is 1.85 h/trial (trials 138→151: 13 trials in 24.0 h). The remaining 80 trials need ~148 h, so the search should end around **2026-12-02 ~05:00** at ~404 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.
- (FYI, not touched: the oblique search 549114 has left the queue, and its resume 549115 is gone. 549116 `val_oblique` is now PENDING (Priority).)
- Monitoring cron re-created as **`00492efa`** (daily ~09:17, same prompt; expires ~2026-12-03, re-creates itself from 12-02). The old `8aae0c4d` was deleted.

## 2026-11-27 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (11-15:40 elapsed). **165/232 trials** (12 seeds + 55 Sobol + 98 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 152–164 means: 4.310 / 4.055 / 3.763 / 4.274 / 4.335 / 3.783 / 4.309 / 4.296 / 4.278 / 4.227 / 4.249 / 4.195 / 4.347.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 4 days. Near-ties within 1%: trial 130 at 4.3584; trial 164 at 4.3474 (4.5161 / 4.4996 / 4.0266), new; trial 114 at 4.3439; trial 119 at 4.3405.
- Pace is 1.81 h/trial (trials 151→164: 13 trials in 23.5 h). The remaining 67 trials need ~121 h, so the search should end around **2026-12-02 ~09:30** at ~401 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.
- (FYI, not touched: oblique validation 549116 is RUNNING on node16, and a new oblique job 564367 `val_oblique_r` is pending on its dependency.)

## 2026-11-28 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (12-15:40 elapsed). **178/232 trials** (12 seeds + 55 Sobol + 111 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 165–177 means: 4.358 / 4.232 / 4.046 / 4.320 / 4.369 / 4.332 / 4.352 / 4.354 / 4.321 / 3.972 / 4.343 / 4.315 / 4.335. This is the best-clustered day so far: 10 of 13 trials are ≥4.31.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 5 days. Near-ties within 1% keep accumulating:
  - trial 169 at 4.3687 (4.4874 / 4.4960 / 4.1228), new
  - trial 130 at 4.3584
  - trial 165 at 4.3578 (4.4468 / 4.5594 / 4.0672), new
  - trials 172 (4.3542), 171 (4.3521), 164, 114, 175 and 119 are all ≥4.34
  The top 12 for N=500 validation will be a tight cluster.
- Pace is 1.85 h/trial (trials 164→177: 13 trials in 24.0 h). The remaining 54 trials need ~100 h, so the search should end around **2026-12-02 ~12:30** at ~403 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-11-29 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (13-15:40 elapsed). **192/232 trials** (12 seeds + 55 Sobol + 125 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 178–191 means: 4.280 / 3.735 / 1.978 / 4.290 / 4.278 / 3.601 / 4.305 / 3.879 / 4.342 / 4.352 / 4.300 / 3.470 / 4.378 / 4.357. There are more exploration probes this day (180/183/185/189), which is normal for late BoTorch.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 6 days. Trial 190 at **4.3780** (4.6372 / 4.4807 / 4.0160) is new and essentially tied (−0.06%). Other near-ties within 1%: trial 169 at 4.3687, trial 130 at 4.3584, trial 191 at 4.3565, and more.
- Pace is 1.76 h/trial (trials 177→191: 14 trials in 24.6 h). The remaining 40 trials need ~70 h, so the search should end around **2026-12-02 ~07:00** at ~398 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.
- (FYI, not touched: there are no oblique jobs in the queue any more.)

## 2026-11-30 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (14-15:40 elapsed). **205/232 trials** (12 seeds + 55 Sobol + 138 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 192–204 means: 4.310 / 4.373 / 3.558 / 3.705 / 3.773 / 4.375 / 4.349 / 4.355 / 4.362 / 3.987 / 4.347 / 4.339 / 4.373.
- Best mean is unchanged at **4.3808 (trial 99: 4.5397 / 4.4864 / 4.1163)**, now for 7 days. The top cluster is within 0.2% of it:
  - trial 190 at 4.3780
  - trial 197 at 4.3753 (4.5106 / 4.5030 / 4.1122), new
  - trial 204 at 4.3729 (4.5786 / 4.4836 / 4.0565), new
  - trial 193 at 4.3727 (4.5371 / 4.5032 / 4.0780), new
  - trial 169 at 4.3687
  The N=500 validation will decide the order.
- Pace is 1.80 h/trial (trials 191→204: 13 trials in 23.5 h). The remaining 27 trials need ~49 h, so the search should end around **2026-12-02 ~09:30** at ~400 h of the 800 h limit.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-12-01 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (15-15:40 elapsed). **218/232 trials** (12 seeds + 55 Sobol + 151 BoTorch), 0 errors, 0 abandoned. Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 205–217 means: 4.354 / 4.378 / 4.392 / 4.355 / 3.972 / 4.302 / 4.138 / 4.363 / 4.362 / 4.337 / 4.370 / 3.972 / 3.769.
- **New best mean 4.3924 (trial 207: 4.6320 / 4.4793 / 4.0658)**, +0.26% over trial 99 (4.3808, which is now 2nd). Top cluster: trial 206 at 4.3782, trial 190 at 4.3780, trial 197 at 4.3753. Everything in the top ~10 is within 0.5%.
- Pace is 1.85 h/trial (trials 204→217: 13 trials in 24.0 h). The remaining 14 trials need ~26 h, so the search should end around **2026-12-02 ~10:30** at ~402 h of the 800 h limit. 549258 (resume) will then show DependencyNeverSatisfied and gets scancelled at the next check.
- Priority rule holds: the robust chain is at nice 10000 (pending priority 220062), below the user's 5 new pending oblique follow-up jobs 566119–566123 (284613, nice 0). Not touched.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). No stage has completed yet, so there's no final copy-back. Nothing was deleted on Pod.

## 2026-12-02 09:17 check (angle-robust run)
- Search 549257 RUNNING on node28 (16-15:40 elapsed). **231/232 trials** (12 seeds + 55 Sobol + 164 BoTorch), 0 errors, 0 abandoned. The last trial (231) started at 08:23 and should finish ~10:15 today (~400 h of the 800 h limit). Rest of the chain (549258–549266) PENDING on Dependency, as expected.
- BoTorch trials 218–230 means: 4.347 / 3.723 / 4.021 / 4.358 / 3.455 / 4.221 / 3.858 / 3.875 / 4.306 / 4.018 / 4.384 / 3.696 / 1.985. There is more exploration at the end (trial 230 tried a deeper etch: nstep 9, wall 0.048–0.053 µm).
- Best mean is unchanged at **4.3924 (trial 207: 4.6320 / 4.4793 / 4.0658)**. Trial 228 at 4.3838 (4.5352 / 4.5139 / 4.1022) is new and in 2nd place. Then trial 99 at 4.3808, trial 206 at 4.3782, and trial 190 at 4.3780.
- Snapshot refreshed in `search/snapshot/`; md5 verified (4/4 OK). The search hasn't COMPLETED yet, so the final search copy-back and the scancel of 549258 (DependencyNeverSatisfied) happen at the next check. Nothing was deleted on Pod.
- Priority rule holds: the robust chain is at nice 10000 (220062), below the user's running/pending oblique follow-ups (566119–566122 running). Not touched.
- Monitoring cron re-created as **`c9e4e5b2`** (daily ~09:17; expires ~2026-12-09, re-creates itself from 12-08). The old `00492efa` was deleted.

## 2026-12-03 09:47 check (angle-robust run)
- **Search 549257 COMPLETED** 2026-12-02 10:15 (exit 0:0, 16-16:37 elapsed ≈ 401 h of 800 h). All **232/232 trials** done (12 seeds + 55 Sobol + 165 BoTorch), 0 errors, 0 abandoned. The last trial (231) has mean 3.854.
- **Final search best: trial 207, mean D_dual 4.3924 (4.6319 / 4.4793 / 4.0658)**, +19.1% over the best 2026-10 seed (#401, 3.6890) and +27.6% over trial 428 (3.4415). Search top 5 by N=300 mean:
  1. 207: 4.3924
  2. 228: 4.3838
  3. 99: 4.3808
  4. 206: 4.3782
  5. 190: 4.3780
  All within 0.33%, so the N=500 validation picks the winner.
- **Copy-back (search stage):** checkpoint JSON, per-angle JSON, results CSV and the 549257 .out/.err were copied to `search/` and md5 verified (5/5 OK; list in `search/search_pod.md5`). The Pod copies are kept, since the validation reads the checkpoint. `search/snapshot/` is now superseded but was left in place.
- **549258 (resume) scancelled**: DependencyNeverSatisfied, because its `afternotok:549257` can never fire now that 549257 COMPLETED. `sacct` confirms CANCELLED.
- Validation 549259/60/61 are now PENDING (Priority) at 289917, nice 10000. They are behind other users' jobs (top pending ~852k); SLURM's estimated start is 2026-12-04 09:47. The followup, OAT and MC jobs (549262–549266) are PENDING on Dependency. There are no other pending wmills jobs, so the priority rule holds.

## 2026-12-04 09:47 check (angle-robust run)
- **Validation RUNNING**, 0 errors:
  - 549259 (part 0, 2.3°): node24, started 12-03 15:22
  - 549260 (part 1, 2.55°): node15, started 12-03 15:22
  - 549261 (part 2, 2.8°): node22, started 16:52
  Each part does 12 trials × 1 angle at N=500, dz 0.054 (nstep 13), ~3.0 h/eval. **5/12 done in each part** (15/36 evals). Part 0 also ran its N=300 repro of trial 207: **mean 4.392376, bit-identical to the search (match: True)**.
- ~7 evals left per part at ~3 h each, so the validation should finish ~2026-12-05 06:00–08:00, well inside the 72 h limit. 549262–549266 are PENDING on Dependency.
- Interim N=500 means (search rank 1–5, all three angles in):
  | trial | 2.3° | 2.55° | 2.8° | N=500 mean | N=300 mean |
  |---|---|---|---|---|---|
  | 206 | 4.6849 | 4.4673 | 4.0714 | **4.4079** | 4.3782 |
  | 207 | 4.6329 | 4.4669 | 4.0877 | 4.3959 | 4.3924 |
  | 99 | 4.5283 | 4.4982 | 4.1526 | 4.3930 | 4.3808 |
  | 190 | 4.5583 | 4.4712 | 4.0500 | 4.3598 | 4.3780 |
  | 228 | 4.4348 | 4.5141 | 4.1108 | 4.3532 | 4.3838 |
  N=300→500 shifts are within ±0.7%, and the top 5 are within 1.3%. Ranks 6–12 are still pending.
- Nothing copied back yet: no validation part has COMPLETED. Nothing was deleted on Pod.

## 2026-12-08 10:03 check (angle-robust run) — CHAIN COMPLETE
- The daily checks of 12-05, 12-06 and 12-07 did not run (session login lapse), so this one entry covers them. **Every remaining stage COMPLETED with exit 0:0 and 0 tracebacks:**

  | job | stage | node | finished | elapsed |
  |---|---|---|---|---|
  | 549259 | validation part 0 | node24 | 12-05 05:22 | 38.0 h |
  | 549260 | validation part 1 | node15 | 12-05 04:22 | 37.0 h |
  | 549261 | validation part 2 | node22 | 12-05 04:39 | 35.8 h |
  | 549262 | angle sweep | — | 12-06 20:27 | 39.1 h |
  | 549263 | OAT part 0 | — | 12-08 01:24 | — |
  | 549264 | OAT part 1 | — | 12-08 04:27 | — |
  | 549265 | OAT part 2 | — | 12-07 23:37 | — |
  | 549266 | MC | — | 12-07 17:33 | 60.2 h |

  The stderr files only contain FutureWarning and matplotlib "more than 20 figures" warnings.
- **N=500 validation (12 trials × 3 angles), winner = trial 206, N=500 mean 4.4079** (4.6849 / 4.4673 / 4.0714; search rank 4, N=300 mean 4.3782).
  - Near-ties within 1%: 207 (4.3959, −0.27%), 99 (4.3930, −0.34%), 193 (−0.87%), 197 (−0.97%), 215 (−0.98%), 213 (−0.99%); 212 is at −1.00%.
  - All 12 lie within 1.5% (min 169: 4.3434). N=300→500 shifts are −0.6…+0.7%. They form one basin, and every parameter agrees within a few nm.
  - Trial 207 N=300 repro: bit-identical to the search.
  - Trial 206 params (µm): period 0.797/0.919, ribbon centers/widths 0.103/0.106 and 0.505/0.110, notch centers/widths 0.254/0.293 and 0.681/0.258, etched-GaN 0.663.
- **Angle sweep (N=500, dz 0.054):**

  | taper | trial 206 D_dual | trial 428 D_dual |
  |---|---|---|
  | 0° | 2.6286 | |
  | 2.05° | 4.0457 | |
  | 2.3° | 4.6849 | 4.657 (2026-10 winner) |
  | 2.55° | 4.4673 | |
  | 2.8° | 4.0714 | 2.110 |
  | 3.05° | 2.6796 | 1.1948 |
  | 3.3° | 1.5302 | 0.7393 |

  - Trial 206 at least matches trial 428 at 2.3° and is ~2× better from 2.8° up. It has a ≥4.0 plateau from ~2.05° to 2.8° (vs ±0.25° for trial 428), but is still steep beyond 3°.
  - Heatmap PNGs for every angle are in `followup/`.
- **OAT at 2.55° (±1/2/5 nm, 66 evals, baseline 4.4673), worst case per parameter:**
  - period-0 is dominant at **−11.9%** (+5 nm; −5 nm gives −5.7%) and is asymmetric (+1 nm already gives −4.4%).
  - Second tier: ribbon-centers-0 −3.1%, ribbon-widths-0 −2.4%, etched-GaN −2.1%, ribbon-centers-1 −1.9%, ribbon-widths-1 −1.8%, period-1 −1.3%.
  - Notch centers and widths are all ≤0.5%.
  - The ribbon widths are far less sensitive than in trial 394 (~28%). period-0 is the main sensitivity, as it was for trial 428 (−10.5%).
- **MC at 2.55° (20 draws, ±5 nm uniform on ribbon-widths-0/1, notch-widths-0/1, etched-GaN, period-0):** mean 4.1865 (**−6.3%**), std 0.169, min 3.9508 (**−11.6%**, draw_04), max 4.5415 (+1.7%). For comparison: trial 428 MC −2.3% / −5.2% (without period-0), and trial 394 −10.2% / −26.2%.
- **Copy-back:** all 50 output files were copied into stage subfolders `search/` (5), `validation/` (9), `followup/` (24), `oat/` (9) and `mc/` (3), and md5 verified with `md5sum -c` against Pod-side lists (`<stage>_pod.md5`). The local set matched the Pod output set exactly.
  - Note: `followup/` and `mc/` already held files from the oblique session. The robust files have distinct names (`robust_*`), so nothing was overwritten.
  - 4 robust `.py`/`.sbatch` files picked up by a pattern were removed locally; they were identical to `S4/`.
- **Pod cleanup:** the chain was confirmed absent from squeue, then the 50 verified outputs were deleted from `robust_2026-11/` (7.1 MB → 281 KB). The `.py`/`.sbatch` files, `robust_seeds.json`, the frozen modules and `__pycache__` were kept.
- Monitoring cron `c9e4e5b2` deleted: the chain is done.

## 2026-12-08 write-up
- Wrote `robust_SUMMARY.md` and `robust_winner_parameters.md`.
- Wrote the geometry sketch `robust_trial206_geometry.{png,pdf}` (`S4/plot_robust_trial206_geometry.py`; to scale, top view with base footprint at 2.55° plus an x–z side view, with the optimized parameters labelled).
- Added a CLAUDE.md status entry for this run.
