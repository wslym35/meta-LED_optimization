#!/bin/bash
#SBATCH --job-name=robust_followup
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --time=120:00:00
#SBATCH --nice=510000
#SBATCH --output=robust_winner_followup_%j.out
#SBATCH --error=robust_winner_followup_%j.err

# Angle-robust re-optimization (2026-11, see robust_common.py). Angle sweep, 7 N=500 heatmaps at 16 workers (~6 h each, ~42 h). Not --exclusive: fits on a partly used node (CR_CPU).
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
python -u robust_winner_followup.py "$@"
