#!/bin/bash
#SBATCH --job-name=validate_robust
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=72:00:00
#SBATCH --nice=510000
#SBATCH --output=validate_robust_top12_N500_%j.out
#SBATCH --error=validate_robust_top12_N500_%j.err

# Angle-robust re-optimization (2026-11, see robust_common.py). Top-12 x 3 angles at N=500 (~3.0 h/eval), --part i/3: 12 evals ~36 h per part (+ the N=300 repro check in part 0).
#
# --nice=510000 (user, 2026-11-10): these jobs must rank BELOW Pod jobs from
# other projects, including the off-normal sibling run. Age priority maxes at
# 500000 (PriorityWeightAge) and fairshare is per user, so a nice above that
# keeps every job of this run behind any same-user job, even one released
# late from a dependency (no age accrued).
#
# Runs from its own subfolder with frozen copies of symmetric_notch_dOpt.py /
# sloped_common.py / directivity.py / makeS4structure.py (shared with the
# off-normal run, which may edit them), so nothing here changes under it.
# Resumable: resubmit as-is (or pre-queue --dependency=afternotok:<job>).
# Extra args pass through to the script.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization/robust_2026-11
python -u validate_robust_top12_N500.py "$@"
