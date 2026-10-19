#!/bin/bash
#SBATCH --job-name=sens_394_oat
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=72:00:00
#SBATCH --output=sensitivity_trial394_oat_%j.out
#SBATCH --error=sensitivity_trial394_oat_%j.err

# 66 perturbed evaluations + 1 baseline, Fourier-N=500/reciprocity-N=26/
# n-workers=36, ~48-49 min/evaluation (matches the top-10 validation's
# measured cost) -> ~54hr estimated. --time=72hr for margin, matching how
# the production run's budget was sized relative to its own estimate.
# Resumable: if this job is interrupted/times out, just resubmit this same
# script -- sensitivity_trial394_oat.py skips any (param, offset) pair
# already in sensitivity_trial394_oat_results.json.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python sensitivity_trial394_oat.py
