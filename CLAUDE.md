# UCSB CSC "Pod" cluster: S4 build notes

These notes exist so a fresh Claude session (or future you) doesn't have to
re-derive the working build recipe from scratch. This documents what
actually worked, not the theoretical/generic approach.

## Related work

- **Experimental counterpart**: `measurements/nano-notch_meta-LEDs/` -
  fabrication/measurement data for this notch-ribbon LED geometry, in dated
  session folders.
- **Other simulation tool, same project**: `computation/Lumerical/RCWA/meta-LED_optimization/` -
  Lumerical RCWA cross-check of this optimization.

## Stable reference

### Cluster access

- Cluster: UCSB Center for Scientific Computing (CSC), host `pod-login1.cnsi.ucsb.edu`.
- User: `wmills`. Home dir persists across sessions; no special VPN needed (confirmed working over plain SSH).
- **Key-based SSH is set up**: the local machine's `~/.ssh/id_ed25519.pub` is in Pod's
  `~/.ssh/authorized_keys`, so `ssh`/`scp wmills@pod-login1.cnsi.ucsb.edu` work non-interactively
  (no password/Duo prompt) from this local machine/session. This is what let a Claude session
  drive Pod directly — submitting/monitoring `sbatch` jobs, transferring files — without the
  user manually pasting terminal output back and forth (as the earlier build-out work required).
- **Gotcha**: after a long gap without use, the SLURM account association can lapse.
  `sacctmgr show associations user=$USER format=account,partition,qos%20 -p` returning
  empty rows means jobs will fail with `Invalid account or account/partition combination
  specified` — email `csc@grit.ucsb.edu` to get re-added to your group's allocation.
- Partitions (`sinfo -o "%P %a %l %D %t"`): `batch` (default, 58-day limit, many nodes —
  use this for interactive builds), `short` (2hr limit, only 1 node, was in `drain` state —
  don't rely on it being schedulable), `largemem`, `gpu`, `aws`.
- Build on a compute node via `srun -p batch --nodes=1 --ntasks-per-node=4 --time=1:00:00 --pty bash`,
  not on the login node — the Makefile's default `CFLAGS` include `-march=native`, which
  bakes in the *build* machine's instruction set. Build and run on the same node type.
- **Storage hygiene**: Pod's home directory storage is limited and shared across all of the
  user's projects on the cluster (not just this one — e.g. a separate `~/shg-reciprocity/`
  project directory has been observed using several GB). Once a computation's results have
  been `scp`'d back to the local machine AND verified to match (diff them, don't just assume
  the transfer succeeded), remove the redundant copy from Pod — result JSON files, and
  especially raw SLURM `.out`/`.err` logs from completed/superseded jobs. Checked
  2026-09-08: this project's own `~/meta-LED_optimization/` footprint was negligible (~200KB)
  after removing a cancelled job's dead logs and two already-locally-backed-up Fourier-N sweep
  result files — the real storage users on the account are the (unrelated) `shg-reciprocity`
  project and the multi-GB `S4-env` conda environment itself, neither of which should be
  touched from here. Do NOT delete anything belonging to a different project directory, or
  anything an actively-running job is still writing to (its checkpoint file, its `.out`/`.err`
  logs) — verify `squeue -u $USER` first. Code files (`.py`/`.sbatch`) should stay on Pod
  (they're needed to resubmit/rerun); it's computed *output* that should be cleaned up once
  it's safely duplicated locally.

### Conda environment

```bash
module load anaconda/3.13
conda create -n S4-env python=3.12 numpy pandas matplotlib -y
conda activate S4-env
conda install -c conda-forge mkl mkl-devel boost git -y
pip install ax-platform==0.4.0
```

**Gotcha**: the `conda create` above doesn't pin a numpy version, and Pod's conda-forge
default for python=3.12 resolved to numpy 2.x, whereas the local machine's `S4-env` happens
to be on numpy 1.26.4. numpy 2.0 removed `np.trapz` (renamed `np.trapezoid`), which the
optimization scripts (`directivity.py`, `symmetric_notch_dOpt.py`, `Fourier_N_sp_convergence.py`,
`Fourier_N_convergence_symmetric_notch.py`) call directly — this surfaces as
`AttributeError: module 'numpy' has no attribute 'trapz'` at runtime (not at import time,
so `import S4` alone won't catch it). Don't downgrade numpy on Pod to "fix" this — the S4
`.so` was compiled against whatever numpy C-API headers were present at build time, and
numpy's ABI compatibility is not guaranteed going backward (built against 2.x, run under
1.x). Instead, all four scripts now carry a compatibility shim right after `import numpy as np`:
```python
if not hasattr(np, "trapz"):
    np.trapz = np.trapezoid
```

Similarly, `ax-platform==0.4.0` (pinned above) predates numpy 2.0, and its own internal
BoTorch code (`ax/models/model_utils.py`'s `best_in_sample_point`) references the removed
`np.Inf` alias — this crashes in `D_opt_symmetric`'s MAIN process (not an isolated per-trial
subprocess) the moment the Sobol phase hands off to BoTorch, and would recur identically on
every resume attempt. `symmetric_notch_dOpt.py` now also shims `np.Inf`/`np.NaN`/etc.
defensively right after `import numpy as np`, for the same reason as the `trapz` shim.

No FFTW module exists on Pod and none is needed — S4 falls back to its bundled `kiss_fft`
when `FFTW3_LIB`/`FFTW3_INC` are left blank.

### Building S4 (phoebe-p/S4 fork — same fork used on the local machine)

```bash
git clone https://github.com/phoebe-p/S4
cd S4
```

Two source patches are required before building, both numpy-C-API porting fixes for
newer numpy headers (not related to UCSB/Pod specifically — would be needed on any
modern system with GCC 14+ and current numpy):

```bash
sed -i 's/PyArray_ENABLEFLAGS(Earr, NPY_ARRAY_OWNDATA)/PyArray_ENABLEFLAGS((PyArrayObject *)Earr, NPY_ARRAY_OWNDATA)/' S4/main_python.c
sed -i 's/PyArray_ENABLEFLAGS(Harr, NPY_ARRAY_OWNDATA)/PyArray_ENABLEFLAGS((PyArrayObject *)Harr, NPY_ARRAY_OWNDATA)/' S4/main_python.c
```

(GCC 14 promotes `-Wincompatible-pointer-types` to a hard error by default; setting
`CFLAGS=-Wno-error=...` does NOT reliably propagate through pip/setuptools' compile
invocation — don't waste time on that route, just patch the two lines.)

The working build command — note `boost::serialization` is a **hard, unconditional**
dependency of `S4.cpp` (not gated by an `ifdef`, despite what the Makefile's target
structure suggests), and MKL must be linked via `-lmkl_rt` ALONE — pairing it with an
explicit `-lmkl_core` causes an `undefined symbol` error at import time (two different
MKL resolution paths get linked in and disagree on symbol versions):

```bash
make S4_pyext \
  BLAS_LIB="-L$CONDA_PREFIX/lib -lmkl_rt -lstdc++ -lpthread -lm -ldl" \
  LAPACK_LIB="-L$CONDA_PREFIX/lib -lmkl_rt -lstdc++ -lpthread -lm -ldl" \
  FFTW3_LIB= FFTW3_INC= CHOLMOD_LIB= CHOLMOD_INC= \
  PTHREAD_LIB=-lpthread \
  BOOST_INC="-I$CONDA_PREFIX/include" \
  BOOST_LIBS="-L$CONDA_PREFIX/lib -lboost_serialization"
```

Verify:
```bash
python -c "import S4; print('S4 OK', S4.__file__)"
```
Confirmed working as of 2026-09-04 — imports cleanly with this recipe.

This repo does not natively read a `Makefile.local`; the flags above are passed as
`make` command-line overrides instead of editing the checked-out `Makefile`.

### Local machine's S4 build (for comparison — NOT to be copied blindly)

The user's local install (conda env `S4-env` on the dev machine) predates this cluster
work and was described by the user as "done pretty haphazardly" — don't assume its
recipe is authoritative. The `make S4_pyext` + `phoebe-p/S4` fork approach itself IS the
ecosystem-standard method (confirmed via Solcore/RayFlare docs, which depend on the same
fork), so that part was kept; the cluster build above is a cleaner, from-scratch redo of
the linking flags specifically, not a port of the local machine's config.

### SLURM job sizing gotcha (srun/sbatch task semantics)

`--ntasks-per-node=N` launches **N independent copies** of whatever command you give it —
it's built for MPI-style parallelism, not "give one process N cores." Confirmed by
`smoke_test_FoM.py` actually printing its output 4 times when submitted with
`--ntasks-per-node=4`. For a single Python process that does its own internal
`multiprocessing.Pool` fan-out (as `symmetric_notch_dOpt.py`'s `n-workers` does), the
correct SLURM shape is **`--ntasks-per-node=1 --cpus-per-task=<n-workers>`**, not
`--ntasks-per-node=<n-workers>`. Used correctly in
`S4/Fourier_N_convergence_symmetric_notch_pod.sbatch`.

Related gotcha found in `D_opt_symmetric` itself (not SLURM, but easy to conflate with the
above): its trial loop calls `p.start()` then immediately `p.join()` on each trial's
subprocess, so trials run **strictly serially**, never concurrently, regardless of Ax's
`GenerationStrategy` `max_parallelism` setting — that setting only limits how many candidates
Ax is willing to have outstanding, it does not by itself make this code dispatch them in
parallel. Since there's no cross-trial concurrency to share cores with, give each trial the
whole node (`n-workers` sized to the node's core count), not a fraction of it split across an
assumed number of concurrent trials.

### CSV results don't exactly match the geometry that was evaluated — gotcha found 2026-09-16

`D_opt_symmetric`'s `evaluate()` rounds every free parameter to 3 decimal
places (`np.round(parameterization.get(n), 3)`) before building the
structure and computing `D` — but the results-table row it appends
(`results_ls.append([D, QW_depth, parameterization])`) stores Ax's RAW,
unrounded `parameterization`, not the rounded `params` actually evaluated.
So `D_opt_symmetric_production_results.csv`'s `'variables'` column is off by
up to ±0.0005 per parameter from the geometry that actually produced that
row's `D` value.

This is not negligible for this objective landscape: re-evaluating best
trial 401 (`D`=8.0996 as reported) using the CSV's raw unrounded parameters
gave `D`=8.007-8.0066 (two independent re-checks, 2026-09-16) — a ~1.1-1.2%
gap purely from this rounding mismatch. Confirmed with the user: acceptable
to use the raw CSV values for the top-10 Fourier-N=500 validation pass and
the best-trial heatmap plot (both already run/in-progress) rather than
re-deriving/re-running with the exactly-rounded parameters — but any future
analysis that needs to exactly reproduce a specific reported `D` value should
round the CSV's parameters to 3 decimals first.

### Apodization formula (1/cos θ) — bug fixed 2026-09-10

The BFP-apodization factor applied in `directivity.py`/`symmetric_notch_dOpt.py`'s
`D_z_2d`/`D_z_2d_symmetric`/`D_z_2d_symmetric_mp` (the `apod` array multiplying
`I_kx_ky_z` before the reciprocity-mesh average) must be `1/cos θ`, with
`θ = arcsin(k_par/n)` (equivalently `cos θ = sqrt(1-(k_par/n)^2)`) — see
`~/Dropbox/research/Claude.md` for the physical justification (BFP-imaging
geometric artifact, Steven Brown PhD thesis Section 2.3/App. A.2/C.1.3).

Until 2026-09-10 the code instead used `θ ≈ (k_par/n)·(π/2)` — a **linear**
approximation to the angle, not the correct `arcsin`. For this project's actual
sapphire index (`n_measure ≈ 1.746`), this overestimated the apodization factor
by up to **71%** at the mesh edge (`k_par/n ≈ 0.745`, the highest-angle points
in the reciprocity-N=26 mesh) — see the numeric comparison table generated
2026-09-10 for the full curve (error is small near normal incidence, <1% at
`k_par/n=0.1`, but grows fast: 22% at 0.5, 57% at 0.7, ~800% at 0.99).
`I_target_z` (the on-axis numerator) is unaffected (`apod=1` exactly at k=0);
`I_avg_z` (denominator) is systematically inflated, biasing every `D` value
downward — a fixed distortion applied identically across trials, but not a
pure constant rescaling (it's geometry-dependent since it weights each trial's
own angular emission pattern), so it isn't safe to assume relative rankings
from before the fix are still valid.

Caught mid-production-run (job 468857, ~250 trials completed at Fourier-N=300).
User's call: cancel and restart from scratch rather than continue or
investigate impact first — see "Production optimization run" below. Old
checkpoint/logs archived to
`~/meta-LED_optimization/archive_biased_apod_2026-09-10/` on Pod (not deleted,
in case anyone wants to retroactively check whether the bias actually changed
which candidates ranked best). Fixed formula, all 5 occurrences (3 in
`symmetric_notch_dOpt.py`, 2 in `directivity.py`):
```python
1 / np.sqrt(1 - (np.sqrt(kx**2 + ky**2) / n_measure) ** 2)
```
Verified against `1/np.cos(np.arcsin(u))` directly (exact match) before
resubmitting.

### Wood's-anomaly-type slow k-points near period ≈ wavelength — found 2026-09-16

A handful of (kx,ky) points can solve *dramatically* slower than the typical
point in a reciprocity mesh, stalling `multiprocessing.Pool.map()`-based
heatmap/sweep jobs well past a time budget that looked generous from a
single-point timing estimate. Found generating a comparison heatmap for
"Larry's dual-pol optimized metasurface" (dOpt.py lines 577-606, an older
single-QW no-notch 3-ribbon design with **period = wavelength = 0.540um** in
a thin (0.996um) high-index-contrast GaN film): at Fourier-N=300 a hand-timed
single point took ~18s (only ~44% slower than the current notch geometry's
~12.4s/point at the same N, which would total ~12min for the full
1458-point mesh at n-workers=36) — yet the actual full-mesh job (job
481737) ran the full 1hr time budget and was killed by SLURM without
finishing. Likely cause: this design's period≈wavelength, thin-high-contrast-
film combination is a classic setup for sharp Wood's-anomaly/guided-mode
resonances at specific angles, where the RCWA eigenvalue problem becomes
near-degenerate/ill-conditioned for a few specific k-points, making those
points' solves take far longer than typical (potentially many minutes each)
-- and since `pool.map()` waits on every task, a handful of such stragglers
stall the whole job regardless of how many workers/cores are available.

Not a bug in the parallel-heatmap code itself (no errors, correct resource
allocation, single-point timing at "normal" k-points was fine) -- this is a
property of RCWA near such resonances. Symptoms: a job that should finish in
minutes based on typical per-point timing instead runs to its time limit
with zero output and zero errors. If you hit this: don't assume a bug and
start debugging the pool/worker code -- first sanity-check whether the
design is near a period≈wavelength (or similar resonance-prone) regime, and
consider whether a lower Fourier-N (this design's own original setting was
N=90, per a dOpt.py comment noting it was ~90% converged for this specific
design/wavelength) or a much longer time budget is more appropriate than
chasing full convergence at a high N that includes the resonant points.
This project's *own* notch geometry (period ~0.85-0.92um at wavelength=0.48um,
ratio ~1.8-1.9) is comfortably clear of this regime, which is presumably why
none of the earlier convergence sweeps or the 890-trial production+validation
runs (which used that geometry family exclusively) ever hit this.

Resolution confirmed: resubmitted at Fourier-N=90 (job 481766) completed in
**23:41** (vs. the N=300 attempt, job 481737, running the full 1hr budget
without finishing) — D_dual=1.495 (D_s=4.064, D_p=0.748). Heatmap shows
off-axis emission lobes rather than a clean on-axis peak (physically
sensible for this older, un-co-optimized-for-480nm design — its low D_dual
reflects that most of its emission isn't going into the k=0 direction the
FoM measures). PNGs: `results/production_run_results/2026-09-15/larry_ribbon_design_heatmap_*.png`.

### `FoM_2d_symmetric` silently defaults to 4 workers if `params['n-workers']` isn't set — found 2026-09-17

`FoM_2d_symmetric(params)` (the scalar-only FoM path, used by `validate_top10_N500.py`
and `sensitivity_trial394_oat.py`) reads its worker count from `params.get('n-workers', 1)`
(`symmetric_notch_dOpt.py:610`). The shared base dict `params_2d` bakes in `'n-workers': 4`
(`symmetric_notch_dOpt.py:880`) — a leftover tuned for a 20-core **local** dev machine, not
Pod's 40-core nodes. Any script that builds its params from `copy.deepcopy(m.params_2d)`
without explicitly overriding `'n-workers'` silently runs at 4-way parallelism instead of
the intended 36 on Pod. `validate_top10_N500.py` gets this right (`p['n-workers'] = 36`,
line 51); `plot_trial394_nm_rounded_heatmap.py`'s `build_params()` did not, until fixed
2026-09-17.

This is easy to miss because `plot_heatmap_2d_symmetric_multiQW_mp()` (the heatmap/plotting
path) takes `n_workers` as an **explicit function argument**, not read from the params dict
at all — so a script that only ever calls the heatmap function looks fine, and the bug only
bites a *different* script (`sensitivity_trial394_oat.py`) reusing the same `build_params()`
for the scalar `FoM_2d_symmetric` path. Confirmed by direct comparison: the baseline
heatmap job (481780, correct 36 workers via its explicit argument) finished in ~49min; the
OAT sweep's job 481781, evaluating the *identical* geometry/N/reciprocity-N via
`FoM_2d_symmetric` with no override, took 13155s (~3h39m) for the same baseline point
(D matched to 4 decimals: 7.83114 vs 7.8311 — confirms it's a pure performance bug, not a
correctness one). At that pace the 67-evaluation OAT sweep would need ~10 days against its
72hr budget.

Fix: `build_params()` now sets `p['n-workers'] = 36` explicitly (`plot_trial394_nm_rounded_heatmap.py`).
Job 481781 was cancelled (`scancel`, confirmed `CANCELLED by 3940` in `sacct`, no orphaned
process — the 6 entries in `sensitivity_trial394_oat_results.json` at cancellation time
(baseline + 5 `period-0` offsets, all at the slow ~13000s/eval pace) sum to ~21.8hr,
matching the job's full 22:09:30 lifetime, so they're legitimate, valid results computed
before the fix landed, just slower than necessary) and resubmitted as **job 482342** with
the fix. The resume-by-skip logic means those 6 entries are kept as-is (not recomputed);
the remaining 61 evaluations should run at the intended ~49min/eval pace.

**Takeaway for future scripts**: any new script that calls `FoM_2d_symmetric` directly
(not through a heatmap-plotting function with its own `n_workers` argument) must explicitly
set `params['n-workers']` to match the node's core count — don't rely on `params_2d`'s
baked-in default, which is a local-machine value.

### Runtime smoke test (confirmed working, not just `import S4`)

`S4/smoke_test_FoM.py` calls `FoM_2d_symmetric` on a small, fast (unconverged) structure
through both code paths — serial (`n-workers=1`) and the `multiprocessing.Pool` path
(`n-workers=4`) that real optimization runs use. Both agree on the directivity value.
Confirms S4 actually solves structures on Pod correctly, not just imports cleanly.

**Gotcha found 2026-10-06**: this script is currently broken — `base_params` sets
`ribbon-centers`/`ribbon-widths` to single-element lists (a 1-ribbon design) but never
overrides `ribbon-count`, which is inherited from `m.params_2d`'s current default of 2
(the symmetric-notch 2-ribbon design). Crashes with `IndexError: list index out of range`
in `struct_2d_symmetric_notch`'s verts-building loop the moment it tries
`params['ribbon-centers'][1]`. Pre-existing staleness (the script wasn't updated when
`params_2d` moved to a 2-ribbon default), unrelated to the sloped-sidewall work below —
not fixed yet, just documented here so a future session doesn't waste time assuming a
regression it just introduced caused this. Use `pod_sloped_sidewall_check.py`-style
ad-hoc params (built from `plot_trial394_nm_rounded_heatmap.build_params()`, which is
internally consistent) instead of this script for a quick Pod-side sanity check.

### Sloped (non-vertical) etch sidewalls — added to `struct_2d_symmetric_notch`, 2026-10-06

`struct_2d_symmetric_notch`/`QW_xy_2d_symmetric` (`S4/symmetric_notch_dOpt.py`) now take
two optional params, both default-off so every existing script/result is unaffected:
`params['sidewall-wall']` (um, default 0.0) and `params['sidewall-nstep']` (default 8).
Mirrors the etch-sidewall taper found in the SHG-from-Larrys sibling investigation
(`measurements/SHG-from-Larrys/2026-10-02/`, `measured_profile.py`'s `stack()`) — GaN/ITO
material widens by `sidewall-wall` per edge from the top (open, air-facing surface) down
to the base (etch floor), linear in height, applied isotropically: ribbon edges, mesa
edges, AND the notch's y end-walls all taper (a sloped etch doesn't pick a direction) —
so the notch band narrows toward the base by the same offset that widens the ribbon/mesa,
not just the x-facing edges. The combined etched-GaN+ITO block (today's only etched run,
sharing one footprint) is sliced into thin sub-layers spanning its thickness continuously;
`ribbon_verts(gw)` (a closure inside `struct_2d_symmetric_notch`) rebuilds the full
polygon at a given offset `gw`, so `gw=0` reproduces the exact nominal/vertical-wall
outline — confirmed by an exact (bit-for-bit) regression match, both locally and on Pod.

First pass (same day) only tapered the x-facing ribbon/mesa edges and left the notch's
y end-walls vertical — caught by the user asking "does the notch width shrink toward the
sapphire too?" Correct per the isotropic-taper physics, and the fix (notch half-width
`max(0, nw/2 - gw)`, shrinking toward the base) was applied and reverified before any
Pod run used it for a real result.

**Emitter-mask bug, fixed 2026-10-07 (local only, not yet on Pod)**: `QW_xy_2d_symmetric`
widened its emitter mask by the full *base* offset `sidewall-wall`, on the assumption that
the QWs sit below the etch floor. They don't. This project's fixed QWs (2.200/2.209/2.219um
in a 2.500um GaN stack) are always *inside* the etched block, ~0.28-0.30um below the GaN
top, so the mask placed emitters in air and inside the notch. New `qw_sidewall_offset(params)`
returns the linear-taper gw at the **middle QW** (median of `QW-depths-fixed`; user's
choice, since the 3 QWs differ by <1nm, below the ~17nm mask grid). The mask uses that
offset now. Under a fixed angle this is tanθ·((2.500-z_QW)+0.120 ITO), so it does not
depend on etch depth (16.5nm at 2.3°). The old wall0 grew with etch depth, so it would
also have biased the `etched-GaN-thickness` search axis. At trial 394, wall=0.050: old
mask 1184 emitter points, corrected 760, vertical 416 (unchanged; gw=0 exactly when
`sidewall-wall`=0). **Every sloped result computed before this fix used the old mask**:
the 1.3827 below. The Gate A sweeps (jobs 517757/517761-517763) were all still PENDING
when the fix reached Pod (md5-verified), so they run with the corrected mask.

### Trial 394 with sloped sidewalls (0.050um / ≈2.9° stand-in taper, 2026-10-06)

Reran trial 394's nm-rounded baseline (`plot_trial394_sloped_sidewall_heatmap.py`,
mirrors `plot_trial394_nm_rounded_heatmap.py`) with `sidewall-wall=0.050um` (the
SEM-observed value from `measurements/SHG-from-Larrys/2026-10-02/`, not that study's
separately-tuned 0.055um best-fit), applied continuously across the combined
etched-GaN+ITO block (0.865+0.120=0.985um), same Fourier-N=500/reciprocity-N=26/
n-workers=36 convention as the vertical-wall baseline. Single-k-point timing check
(job 517177) measured 164.1s/point at N=500 (~2.3x the vertical baseline's effective
~71s/point, from the added sub-layers: 9 vs 2) — full 1458-point-mesh job (517349) sized
at `--time=4:00:00` accordingly, actually ran 2:12:14+ (over the ~111min rough estimate,
within budget; per-point variance, not investigated further since the job succeeded).

**Slope-angle correction (2026-10-07)**: this section originally described the
0.050um wall as "~2.3° off vertical" -- wrong: atan(0.050/0.985) ≈ **2.9°**. Also, the
45° SEMs that 0.050um came from were of a *different* device (SHG-from-Larrys), not this
one, so 0.050um is a stand-in, not this device's measured taper. Per the user, **2.3°
off vertical is the trusted slope angle going forward** (tan 2.3° = 0.04016, i.e. wall
≈ 0.040um at trial 394's 0.985um etched height) -- do NOT back-calculate the angle from
the SEM `wall`. The 1.3827 result below (and the `sloped_sidewall_convergence.py`
sweeps as originally written, at wall=0.050) are therefore at ≈2.9°, a somewhat steeper taper than the
real one. Before any of those sweeps launched, `sloped_sidewall_convergence.py` was switched
to a fixed `SLOPE_DEG=2.3` (wall derived as tan2.3°·(etched+ITO); 2026-10-07), so the queued
Gate A jobs run at 2.3°; a 2.3° re-evaluation of trial 394 has not been run yet. See
`results/production_run_results/2026-10-09/Claude_plan.md` (sloped re-optimization plan).

**Minimum feature size for the sloped re-optimization (user, 2026-10-07): 55 nm**, up from
the 50 nm used by the 2026-09 production run (and therefore by trial 394). It applies to
both 50 nm dimensions in `symmetric_notch_dOpt.py`:
- `min_trench_width`: the ribbon-ribbon and ribbon-cell-edge gap, and the notch-width lower bound.
- `min-mesa-width`: the *fixed* central mesa every notch is cut down to. This is not a
  minimum; it sets every design's notch depth.

Both are measured on the as-drawn (top, air-side) outline. The sloped base trench only
needs to be ≥0, and notches may still pinch shut at the base. The code defaults stay at 50 nm
(planned: a `make_search_space(min_trench_width, min_mesa_width)` helper that only the new
production script calls with 0.055), so trial-394 scripts keep building its as-designed
50 nm-mesa geometry. A new sloped winner and the trial-394 references will therefore
differ in mesa width (55 vs 50 nm), so note this whenever they're compared.

**Result (computed with the old base-offset emitter mask, see the emitter-mask bug note
above, so it overstates the emitting area; not yet recomputed): D_s=0.7605, D_p=0.7402,
D_dual=1.3827 — an 82.3% drop from the vertical-wall
baseline (D_s=4.3088, D_p=3.9448, D_dual=7.8311, job 481780).** The heatmap
(`trial394_sloped_sidewall_heatmap_dual.png`) confirms this isn't just a scalar dip: the
clean single on-axis lobe from the vertical-wall baseline is gone entirely, replaced by
emission scattered into multiple off-axis bright spots (diffraction-like side lobes) with
no clear peak at k=0. **Unlike the SHG sibling project (where accounting for the taper
was needed to match experiment but didn't gut the signal), this design's directivity is
extremely sensitive to the taper** — consistent with the OAT/Monte-Carlo fabrication-
tolerance study (2026-09-22 above) already having found ribbon-widths-0/1 as the dominant
sensitivity drivers (~28% drop for just a 5nm single-sided perturbation): a 50nm taper
applied continuously through the full etch depth is a much larger, continuously-varying
perturbation to exactly those most-sensitive dimensions (ribbon width grows from 0.134 to
0.234um base-to-top, notch width shrinks from 0.199 to 0.099um), landing far outside the
small-signal regime the OAT sweep probed.

**Implication**: trial 394's reported directivity (and the whole production-run ranking,
which used perfectly vertical sidewalls throughout) assumes an idealized vertical etch
that this project's own GaN etch process (per the SHG sibling's SEM evidence) does not
actually produce. This result does not by itself mean the design is bad — it means the
*as-simulated* vertical-wall numbers likely overstate what the *as-fabricated* device
would achieve, and any future optimization pass or fab-readiness claim for this device
family should account for the sidewall slope rather than treat it as negligible, unlike
what the SHG project's smaller relative effect might have suggested. Not yet investigated:
whether re-optimizing with the taper included from the start would land on a
different, taper-robust basin (this run only re-evaluated the existing vertical-wall
optimum under the taper, it did not re-optimize).

Pod-side result/log files removed 2026-10-06 (timing + full heatmap job outputs, 8 files)
after md5sum-verified byte-identical to local copies in
`results/production_run_results/2026-09-15/`; `symmetric_notch_dOpt.py`,
`plot_trial394_sloped_sidewall_heatmap.py`/`.sbatch`, and `time_single_kpoint_sloped.py`/
`.sbatch` stay on Pod per the storage-hygiene note.

### Sloped-model convergence (Gate A) and optimization settings, 2026-10-08

Convergence check of the staircase sloped-sidewall model (`S4/sloped_sidewall_convergence.py`,
`sloped_sidewall_convergence_sanford.py` wrapper, `time_single_kpoint_convergence.py`; Pod jobs
517757/517761-3, 517844-7, 517986). All at 2.3° (wall 0.0396um at trial 394), corrected emitter
mask, N=300, reciprocity-N=26 unless noted. Raw JSONs:
`results/production_run_results/2026-10-09/sloped_convergence/`.

- **nstep converges by 8.** D_dual at nstep 2/4/8/16/32: Barker 1.5900/1.5046/1.5255/1.5258/1.5266;
  Sanford 1.4754/1.4422/1.4532/1.4635/1.4625. nstep=8 is within 0.1% (Barker) / 0.7% (Sanford)
  of nstep=32. Sanford D_p still moves ~3% from nstep 8 to 16.
- **Fourier-N creeps up slowly** (Barker, nstep=8): N200 1.4814, N300 1.5255, N400 1.5383,
  N600 1.5488; N=300 is ~1.5% below N=600. Sanford N sweep not run.
- **Small-wall drop is physical:** wall 0 to 0.005um cuts D_dual 43% (Barker) / 57% (Sanford)
  at nstep=8; the Sanford wall=0.005 point at nstep=16 gives 2.2988 vs 2.2904 (+0.37%), so it
  is not a staircase artifact. (Not rerun for Barker.)
- **`res` 4 vs 8 gave identical results to every digit**: uninformative (the setting likely
  doesn't reach S4 on this path), not a passed check.
- Sanford vs Barker: vertical wall N=300 D_dual 5.29 vs 7.92 (-33%); at 2.3° sloped only 5%
  apart (1.4532 vs 1.5255).
- Single full-mesh evals at nstep=8 (36 workers): N300 1788s, N400 3828s, N600 12929s;
  N=500 nstep=16 ~132 min.

**Recommendation for the sloped re-optimization**: search at **nstep=8, Fourier-N=300**
(440 trials, ~30 min/trial, ~9 days), then re-evaluate the **top 12 at nstep=16, Fourier-N=500**
(~132 min each, ~26 hr), since the N=300 to N=500 ranking shifted by up to 15% last time.
Unchecked: Sanford N sweep; GaN index set (Barker vs Sanford) not yet decided here. Full
write-up in `results/production_run_results/2026-10-09/Claude_plan.md`. Pod-side Gate A
result/log files not yet removed.

## Status / progress log

New entries go here, most work described in date order below. Stable facts
that turn out to apply beyond a single run (build recipes, gotchas) belong
in "Stable reference" above, not here.

### Fourier-N convergence: extended sweep on Pod (2026-09-04)

`S4/Fourier_N_convergence_symmetric_notch_pod.py` extended the local sweep (which only
reached N=300) up to N=500, at reciprocity-N=26, using 36 workers on a Pod `batch` node
(40 cores/node). Results: `S4/Fourier_N_convergence_symmetric_notch_pod_results.json`
(local copy — the Pod copy was removed 2026-09-08 per the storage-hygiene note above, once
confirmed to match).

**Verdict: still not converged at N=500, and it does NOT approach cleanly/monotonically.**
Looking at `D_s` and `D_p` separately (not just their difference) is what reveals this —
`D_s` climbs at a nearly *constant* ~+0.012–0.013 per 50-N step from N=400→450→500 (no
sign of decaying, i.e. still roughly linear in this range), while `D_p` is the one
actually flattening out. Net effect: `D_s − D_p`'s deltas shrink for a while (350→400:
+0.041, 400→450: +0.007) then tick back UP at 450→500 (+0.011) — don't be fooled by 3-4
points into thinking it's smoothly decelerating; the full 6-point sweep breaks that
pattern. Likely cause: the notch geometry's sharp rectangular corners give slow algebraic
Fourier convergence (Gibbs-phenomenon-adjacent), not fast exponential convergence.

Per-point cost also grows steeply and worse than quadratically in N (N=450→500 alone:
2163s→3151s, +46% wall time for +11% more N) — pushing to N=600-800 to chase a clean
asymptote would be expensive (order of hours per point).

A follow-up geometry-dependence check (`S4/Fourier_N_convergence_symmetric_notch_pod_geom_check.py`,
local results copy — Pod copy also removed 2026-09-08) tested a much thinner notch
(notch-width=0.070 vs the baseline 0.150): the N=300→500 delta was +0.0510, vs the
baseline's +0.0718 — same order of magnitude, not wildly geometry-dependent, but not a
fixed constant either (~30% swing across a >2x change in notch width).

**Practical takeaway for the real optimization run**: don't evaluate every Ax trial at
N=500 (52 min/point is too slow for a Bayesian-optimization search budget). Confirmed with
the user 2026-09-08: search phase runs at Fourier-N=300, reciprocity-N=26; top candidates
get re-validated at Fourier-N=500 separately afterward.

### Production optimization run (`D_opt_symmetric_production.py`, started 2026-09-08)

11 free variables (2 ribbons, 2 shared notches, variable etch depth into a fixed 2.500um
GaN stack, period up to 2.0*wavelength), 3 fixed real QWs (2.200/2.209/2.219 um from
sapphire, weighted 0.22/0.33/0.45 — furthest from sapphire weighted most, confirmed with
the user). 440 trials (110 Sobol + 330 BoTorch) at Fourier-N=300, reciprocity-N=26,
n-workers=36 (see the serial-trials gotcha above for why 36, not a smaller number split
across assumed concurrency). Checkpointed after every trial via Ax's own save/load
(`D_opt_symmetric`'s `checkpoint_path`/`resume` args) — safe to resubmit after any
interruption. ~61hr estimated total.

First submission (job 463488) was caught running at the wrong sizing (n-workers=10, based
on the now-corrected false assumption that Ax's parallelism setting made trials run
concurrently) and cancelled after 1 trial; resubmitted as job 463699 with the fix, reusing
the same checkpoint so the completed trial wasn't wasted. That job's time budget later
proved too tight (96hr, real-world pacing ~11-13 min/trial) and was resubmitted with a
longer budget as job 468857 (--time=120hr), again reusing the checkpoint.

Job 468857 ran to ~250 trials (through the Sobol->BoTorch handoff, confirmed working
cleanly, and into a productive BoTorch exploitation phase reaching a best directivity of
4.036) before the apodization formula bug above was caught. Cancelled 2026-09-10 per the
user's explicit choice to restart clean rather than continue or investigate first — see
the apodization section above for why continuing wasn't safe to assume valid. Old
checkpoint archived, not reused. Restarted as **job 470882** with the corrected formula,
same trial budget (440) and settings otherwise unchanged.

**Job 470882 completed all 440 trials on 2026-09-14** (started 2026-09-10, ~3.5 days wall
time, well within the 120hr budget). Sobol->BoTorch handoff at trial 110 confirmed clean
again on this run. 0 abandoned trials, 0 errors across the entire run.

Best raw-observed trial: **trial 401, Directivity = 8.0996**, parameters:
```
period-0=0.8785, period-1=0.9148, ribbon-centers-0=0.1391, ribbon-widths-0=0.1344,
ribbon-centers-1=0.5533, ribbon-widths-1=0.1324, notch-centers-0=0.1878,
notch-widths-0=0.1975, notch-centers-1=0.6511, notch-widths-1=0.2322,
etched-GaN-thickness=0.8664 (all um except thickness fraction; uniform-GaN-thickness
derived = 2.500-0.8664 = 1.6336 um)
```
Ax's own model-fitted `get_best_parameters()` estimate agrees closely (Directivity
7.823 +/- 0.007 at nearly the same point), which is reassuring — the raw best trial isn't
an isolated noise spike, the surrounding BoTorch trials from ~trial 390 onward all
converged tightly onto this same basin (top 10 raw trials, e.g. 398/401/407/394/396/414,
all sit within a few percent of each other in every one of the 11 parameters — see
`results/production_run_results/2026-09-15/D_opt_symmetric_production_results.csv` for the full table).

All results (`D_opt_symmetric_production_results.csv`, the final `AxClient` checkpoint
JSON, and the full `.out`/`.err` logs) copied back to
`results/production_run_results/2026-09-15/` locally 2026-09-14 — Pod-side copies not yet removed (see
storage-hygiene note above; do this once the Fourier-N=500 re-validation below has
consumed what it needs from the checkpoint).

### Status / next steps

- [x] SSH access confirmed, SLURM account association restored
- [x] S4 built and importable on Pod (`S4-env` conda env)
- [x] Key-based SSH set up (no more manual paste-the-terminal-output workflow needed)
- [x] Transfer `symmetric_notch_dOpt.py`, `directivity.py`, `makeS4structure.py` to Pod
      (`~/meta-LED_optimization/` on Pod)
- [x] Runtime smoke test passed (`S4/smoke_test_FoM.py`)
- [x] Extended Fourier-N convergence sweep on Pod (N=250-500) — see verdict above;
      not fully converged, but a much better-informed picture than the local N≤300 data
- [x] Decided production Fourier-N/reciprocity-N combo (300/26 for search, 500 for
      validating top candidates afterward) and geometry (2 ribbons/2 notches, variable
      etch depth, 3 fixed QWs) with the user
- [x] Wrote and fixed the production SLURM batch script (`D_opt_symmetric_production.sbatch`)
- [x] Found and fixed the apodization formula bug (see above) — caught mid-run, run
      restarted clean as job 470882, 2026-09-10
- [x] Production optimization run (job 470882) completed 2026-09-14 — all 440 trials,
      0 errors, 0 abandoned, best Directivity=8.0996 (trial 401), results copied locally
- [x] Top-10 candidates re-validated at Fourier-N=500 (job 479724, completed 2026-09-16,
      all 10 candidates, 0 errors, ~48-49 min/candidate). Uses the CSV's raw unrounded
      parameters (see rounding-mismatch note above, user confirmed acceptable). **Ranking
      changes meaningfully between N=300 and N=500** — this is the risk flagged back on
      2026-09-08 (cheap-N search could mislead ranking since Fourier-N convergence lag is
      geometry-dependent), now confirmed real:
      | N500 rank | trial | N300 (search) | N500 (validated) | delta |
      |---|---|---|---|---|
      | 1 | 394 | 7.9198 | 7.9312 | +0.1% |
      | 2 | 401 | 8.0996 | 7.9234 | -2.2% |
      | 3 | 398 | 8.0852 | 7.8560 | -2.8% |
      | 4 | 409 | 7.8448 | 7.5372 | -3.9% |
      | 5 | 396 | 7.9124 | 7.5022 | -5.2% |
      | 6 | 407 | 8.0701 | 7.4394 | -7.8% |
      | 7 | 416 | 7.8392 | 7.2698 | -7.3% |
      | 8 | 414 | 7.8695 | 6.9747 | -11.4% |
      | 9 | 411 | 7.8643 | 6.7239 | -14.5% |
      | 10 | 405 | 7.8518 | 6.6363 | -15.5% |

      Trial 394 (4th at N=300) becomes the top candidate at N=500, essentially tied with
      401 (the original N=300 "best", 2nd at N=500, within ~0.008 of 394 — not clearly
      distinguishable given the observed run-to-run/geometry-dependent Fourier-N noise
      floor). Trial 407 (3rd at N=300) drops to 6th. Every candidate except 394 dropped;
      the drop size varies by more than 10x across candidates (394: +0.1% vs 405: -15.5%),
      confirming the earlier geometry-dependence finding wasn't a fluke. Full table:
      `results/production_run_results/2026-09-15/validate_top10_N500_results.json`.
      **Decided with the user 2026-09-16: trial 394 is the best design going forward.**
- [x] Best-trial heatmaps (k_x vs k_y) plotted 2026-09-16 for both 401 and 394 — see
      `plot_heatmap_2d_symmetric_multiQW_mp()` in `symmetric_notch_dOpt.py` (new
      2026-09-16, weights across the 3-QW stack the same way the production FoM did;
      caught and fixed a Larry's-dual-pol-formula ordering bug during local smoke-testing
      before running on Pod — must apply the min-like formula PER QW-z then weight-sum,
      NOT weight-sum D_s/D_p first then apply the formula, since it's nonlinear).
      `S4/plot_best_trial_heatmap.py` + `.sbatch` (`TRIAL_TO_PLOT` selects which). Both
      show a clean single-lobe directional emission peak at normal incidence with
      symmetric diffraction side-lobes, nearly identical shape (expected, given how
      tightly the two trials cluster in parameter space): 401 D_dual=8.007, 394
      D_dual=8.007 (both vs their differing reported search values — see
      rounding-mismatch note above).
- [x] Older single-QW no-notch comparison design ("Larry's dual-pol optimized
      metasurface", dOpt.py lines 577-606) heatmap plotted 2026-09-16 — see
      `directivity.plot_at_QWz_2d_mp()` (new 2026-09-16, parallel port of the older
      single-QW `plot_at_QWz_2d` for this different structure/wavelength) and
      `S4/plot_larry_ribbon_design_heatmap.py`. Needed Fourier-N=90, not 300 (see the
      Wood's-anomaly note above) — D_dual=1.495, off-axis emission lobes rather than an
      on-axis peak, confirming the current notch-optimized design genuinely outperforms
      this older approach for normal-incidence directivity.
- [x] **Completed 2026-09-22** (started 2026-09-16): trial 394 fabrication-tolerance robustness
      study — plan at `.claude/plans/how-robust-is-the-fancy-pond.md`.
      **Baseline heatmap (job 481780) completed 2026-09-16**: nm-rounded trial 394 at
      Fourier-N=500 gives D_s=4.3088, D_p=3.9448, **D_dual=7.8311** — clean single-lobe
      on-axis peak, same shape family as the earlier N=300 heatmap. ~1.3% below the raw-CSV
      N=500 scalar validation (7.9312), consistent with the nm-rounding effect (see
      rounding-mismatch note above) plus ordinary geometry-dependent Fourier-N noise; not a
      red flag. PNGs + logs copied to `results/production_run_results/2026-09-15/
      trial394_nm_rounded_heatmap_*.png`. **OAT sensitivity sweep (job 481781) hit the
      n-workers=4-default bug** documented above — cancelled 2026-09-17 after computing 6
      of 67 evaluations (baseline + 5 `period-0` offsets, all valid, just slow) and
      resubmitted with the fix (`p['n-workers']=36`) as **job 482342**, which then failed
      in 3s with `ModuleNotFoundError: No module named 'S4'` on node40 — confirmed via a
      direct `srun -w node40` test that the S4-env/S4 import works fine on that node, so
      this looks like a one-off transient glitch (e.g. first-touch NFS delay on a node
      this project hadn't used before), not a real bug. Resubmitted again as **job
      482413**, queued ~8hr on genuine cluster-wide contention (`batch` partition fully
      saturated, zero idle nodes) before starting on node26. **Fix confirmed working**:
      every evaluation since the restart took ~2850-2930s (~48-49min), matching the
      intended pace exactly (vs. ~13000s/eval before the fix).

      **OAT sweep completed 2026-09-20** — all 67/67 evaluations done (baseline + 11
      params x 6 offsets), 0 errors across the full run. Total wall time ~2 days (job
      482413 alone ran ~2 days after the ~8hr queue wait; the 6 pre-fix entries from
      481781 added negligible extra). Results:
      `results/production_run_results/2026-09-15/sensitivity_trial394_oat_results.json`
      (scp'd and diff-verified against the Pod copy). Baseline (nm-rounded trial 394,
      Fourier-N=500) D=7.8311. Worst-case delta per parameter (script's own summary,
      most sensitive first by |delta|):
      | rank | parameter | worst offset | D | delta | delta % |
      |---|---|---|---|---|---|
      | 1 | ribbon-widths-1 | -5nm | 5.6117 | -2.2195 | -28.3% |
      | 2 | ribbon-widths-0 | -5nm | 5.6545 | -2.1766 | -27.8% |
      | 3 | period-1 | -5nm | 6.6406 | -1.1905 | -15.2% |
      | 4 | etched-GaN-thickness | -5nm | 6.9931 | -0.8381 | -10.7% |
      | 5 | notch-widths-1 | +5nm | 7.2308 | -0.6003 | -7.7% |
      | 6 | notch-widths-0 | +5nm | 7.2906 | -0.5405 | -6.9% |
      | 7 | period-0 | -5nm | 7.3966 | -0.4345 | -5.5% |
      | 8 | ribbon-centers-1 | +5nm | 7.4877 | -0.3434 | -4.4% |
      | 9 | ribbon-centers-0 | +5nm | 7.4911 | -0.3400 | -4.3% |
      | 10 | notch-centers-0 | +5nm | 7.7269 | -0.1042 | -1.3% |
      | 11 | notch-centers-1 | -5nm | 7.7290 | -0.1022 | -1.3% |

      **Takeaway**: the two ribbon widths dominate fabrication sensitivity by a wide
      margin (both >2x the third-place parameter's impact) — directivity drops ~28% for
      a 5nm ribbon-width shrink, vs. <5% for most other dimensions at the same 5nm scale.
      `period-1`, `etched-GaN-thickness`, and the two notch widths form a clear second
      tier. Ribbon/notch *centers* and `period-0` are comparatively robust. All 11
      worst-cases land at the ±5nm extreme (monotonic degradation with offset magnitude
      for every parameter — no sign of a non-monotonic optimum within ±5nm of the
      nm-rounded baseline, consistent with trial 394 sitting in/near a local optimum).

      Monte-Carlo follow-up: user chose (2026-09-21) to perturb `ribbon-widths-1`,
      `ribbon-widths-0`, `period-1`, `period-0`, and `etched-GaN-thickness`
      simultaneously (period-0 included despite ranking 7th in the OAT sweep, ahead of
      the 4th/5th-ranked `etched-GaN-thickness`/`notch-widths-1`, at the user's
      discretion). `sensitivity_trial394_montecarlo.py` written: 20 draws, each
      parameter offset independently by a uniform random value in [-5,+5]nm (fixed seed
      `MC_SEED=20260921` for deterministic, resumable draws — regenerating the draw list
      and skipping any `draw_NN` key already in `sensitivity_trial394_montecarlo_results.json`
      reproduces identical draws), same Fourier-N=500/reciprocity-N=26/n-workers=36
      settings and `is_feasible` guard as the OAT sweep (imported directly, not
      duplicated). Smoke-tested locally (determinism, feasibility, `n-workers=36`, and
      one tiny-N end-to-end eval) and re-verified on Pod before submitting — **job
      490113**, confirmed running cleanly on node5 (startup line printed, no errors).
      ~16.3hr estimated (20 x ~48-49min), `--time=24:00:00` budget.
      `sensitivity_trial394_montecarlo.sbatch` mirrors the OAT sbatch's structure.

      **Completed 2026-09-22** — all 20/20 draws succeeded, 0 errors, ~16.4hr wall time
      (right on estimate). Results:
      `results/production_run_results/2026-09-15/sensitivity_trial394_montecarlo_results.json`
      (scp'd, diff-verified). Baseline D=7.8311.
      - **D across 20 draws**: min=5.7829, max=7.9003, mean=7.0307, std=0.5378.
      - **Mean delta from baseline**: -0.8004 (-10.2%) — the *expected* degradation
        under independent random +/-5nm tolerance on these 5 dimensions.
      - **Worst draw** (`draw_07`): D=5.7829, delta=**-2.0482 (-26.2%)** — offsets
        `ribbon-widths-1=-3.0nm, ribbon-widths-0=-0.6nm, period-1=-4.6nm, period-0=+0.4nm,
        etched-GaN-thickness=+2.5nm`.
      - **Additive-floor comparison**: summing the OAT sweep's individual worst-case
        deltas for these same 5 parameters (ribbon-widths-1 -2.2195, ribbon-widths-0
        -2.1766, period-1 -1.1905, period-0 -0.4345, etched-GaN-thickness -0.8381) gives
        an extreme floor of -6.8592 (D=0.97) -- this requires all 5 parameters to
        simultaneously hit their own individual worst-case offset *and* direction, which
        independent random draws essentially never produce (probability ~3% on direction
        alone, before even matching magnitude). The actual worst observed draw's delta
        (-2.05) is only **~30% of that naive additive floor**, confirming the
        perturbations combine sub-additively, not linearly.

      **Fabrication-readiness verdict**: trial 394 tolerates realistic simultaneous
      +/-5nm fabrication error across its most sensitive dimensions reasonably well in
      the *typical* case (mean -10.2%, several draws within ~1% of baseline, e.g.
      `draw_18` D=7.9003 essentially matches baseline) but the worst-of-20 draw shows a
      -26.2% hit is achievable without needing every parameter to be simultaneously
      pessimal -- driven primarily by `ribbon-widths-1`/`ribbon-widths-0` (confirmed by
      the OAT sweep as the two most sensitive dimensions, each independently worth ~28%
      at 5nm) and secondarily `period-1`. **Practical implication**: tighter process
      control specifically on the two ribbon widths (the OAT/Monte-Carlo dominant
      drivers) would meaningfully narrow the worst-case tail, more so than tightening
      `period-0`/`etched-GaN-thickness` (comparatively minor contributors in both the
      OAT and Monte-Carlo data).

      **Fabrication-tolerance study now complete**: baseline nm-rounded heatmap + OAT
      11-parameter one-at-a-time sweep + 5-parameter Monte-Carlo combined sweep all done.
      Pod-side result/log files for this study removed 2026-09-22 (15 files: 3 baseline
      heatmap PNGs, all `.out`/`.err`/`.json` from every OAT and Monte-Carlo job
      attempt) after every one was md5sum-verified byte-identical to its local copy in
      `results/production_run_results/2026-09-15/` first -- the `.py`/`.sbatch` scripts
      stay on Pod per the storage-hygiene note.
      Monitoring cadence: ~4hr cron checks (job `a15b9378`, restarted 2026-09-21 after
      the prior OAT-monitoring cron `16c88e66` was cancelled once that sweep completed) --
      no longer needed now that this study is fully complete and no Pod job is running
      for it; should be cancelled (`CronDelete`) once confirmed, following the same
      pattern as the OAT sweep's cron.
- [x] **Completed 2026-10-06**: sloped (non-vertical) etch sidewalls added to
      `struct_2d_symmetric_notch`/`QW_xy_2d_symmetric` (default-off, regression-verified)
      and applied to trial 394 using a 0.050um (≈2.9°) taper from the SHG-from-Larrys
      sibling project's SEMs of a different device (2.3° is the trusted angle going
      forward -- see the slope-angle correction note above) — see "Sloped
      (non-vertical) etch sidewalls" and "Trial 394 with sloped sidewalls" above. **D_dual dropped 82.3% (7.8311 -> 1.3827) and the clean
      on-axis emission lobe collapsed into scattered off-axis lobes** — this design is far
      more taper-sensitive than the SHG sibling project was, consistent with the OAT
      sweep's finding that ribbon widths dominate fabrication sensitivity. Re-optimizing
      with the taper included from the start (rather than just re-evaluating the existing
      vertical-wall optimum under it) is a natural next step, not yet done. Planned for
      that re-optimization: a fixed 2.3° slope and a 55 nm minimum feature size (trench and
      mesa) -- see `results/production_run_results/2026-10-09/Claude_plan.md`.
- [ ] Remove the production run's Pod-side checkpoint/log/results files once the N=500
      re-validation is done and local copies are confirmed sufficient (see storage-hygiene
      note above)
- [x] **Completed 2026-12-08: angle-robust sloped re-optimization**: the objective is the mean D_dual over 2.3 / 2.55 / 2.8°
      taper. It was motivated by the SHG SEM re-analysis putting narrow-trench tapers at 2.6–2.8°. Otherwise it used the
      2026-10 settings, with base trench ≥ 0 at 2.8°.
      - Write-up: `results/production_run_results/2026-11-10/robust_SUMMARY.md`. Winner details are in
        `robust_winner_parameters.md`, the timeline in `progress_log.md`, and a to-scale geometry sketch in
        `robust_trial206_geometry.{png,pdf}` (`S4/plot_robust_trial206_geometry.py`). Git-tracked copies of the
        three .md files are in `docs/2026-11-robust/`; `results/` itself stays out of git.
      - Code: `S4/robust_common.py` and the `robust_*` / `D_opt_robust_production` / `validate_robust_top12_N500` scripts.
        On Pod it ran from `~/meta-LED_optimization/robust_2026-11/` with frozen module copies, so its heatmap PNGs
        have the mirrored-ky bug below.
      - Search 549257: 232 trials (2026-10 top-12 as seeds + 55 Sobol + 165 BoTorch) at N=300, 401 h, 0 errors.
        Top-12 × 3-angle N=500 validation: 549259–61.
      - **Winner trial 206, N=500 mean 4.4079** (4.685 / 4.467 / 4.071). It was search rank 4, and 207/99/193/197/215/213 are
        within 1%: all 12 form one basin within 1.5%. Parameters (µm): period 0.797/0.919, ribbon centers/widths
        0.103/0.106 and 0.505/0.110, notch centers/widths 0.254/0.293 and 0.681/0.258, etched-GaN 0.663.
      - Trial 428 (the 2026-10 winner) scores 4.657 / 3.811 / 2.110 (mean 3.526). Trial 206 is +25% on the mean,
        equal at 2.3°, and ~2× at 2.8°.
      - **Angle sweep** (549262): 0/2.05/2.3/2.55/2.8/3.05/3.3° → 2.63/4.05/4.68/4.47/4.07/2.68/1.53. D_dual stays ≥4 over
        ~2.05–2.8° (trial 428: ~0.3°), but it is still steep beyond 3°.
      - **OAT ±5 nm** at 2.55° (549263–5): period-0 −11.9% (+1 nm already −4.4%). Everything else is ≤3.1%; notch
        dimensions are ≤0.5%.
      - **MC** (549266): 20 draws, ±5 nm on ribbon/notch widths, etch and period-0. Mean −6.3%, worst −11.6%.
      - All 50 Pod outputs were copied to stage subfolders (`search/`, `validation/`, `followup/`, `oat/`, `mc/`), md5-verified,
        then removed from Pod 2026-12-08 (`.py`/`.sbatch`/frozen modules kept).

See also: `S4/symmetric_notch_dOpt.py`, `S4/smoke_test_FoM.py`, `S4/D_opt_symmetric_production.py`,
`S4/plot_best_trial_heatmap.py`, `S4/validate_top10_N500.py`,
`S4/plot_trial394_sloped_sidewall_heatmap.py` + `.sbatch`, `S4/time_single_kpoint_sloped.py`
+ `.sbatch` (sloped-sidewall rerun, 2026-10-06; result PNGs in
`results/production_run_results/2026-09-15/trial394_sloped_sidewall_heatmap_*.png`),
`results/production_run_results/2026-09-15/` (final results CSV, checkpoint JSON, full logs
from job 470882, convergence/per-trial plots, best-trial heatmap PNGs),
`S4/Fourier_N_convergence_symmetric_notch_pod.py` / `_geom_check.py` + their local results
JSON copies (Pod sweep, N=250-500, current reference), `S4/Fourier_N_convergence_symmetric_notch_mp.py`
+ `..._mp_results.json` (superseded local sweep, only reached N=300).
