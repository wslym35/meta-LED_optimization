#!/bin/bash
#SBATCH --job-name=mc_394
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=24:00:00
#SBATCH --output=sensitivity_trial394_montecarlo_%j.out
#SBATCH --error=sensitivity_trial394_montecarlo_%j.err

# 20 draws, simultaneously perturbing ribbon-widths-1, ribbon-widths-0,
# period-1, period-0, etched-GaN-thickness (user's choice, 2026-09-21, based
# on the OAT sweep's worst-case-delta ranking) each by a uniform random
# offset in [-5,+5]nm, at Fourier-N=500/reciprocity-N=26/n-workers=36 --
# ~48-49 min/draw (matches OAT sweep's fixed-pace measurement) -> ~16.3hr
# estimated. --time=24hr for margin.
# Resumable: if this job is interrupted/times out, just resubmit this same
# script -- sensitivity_trial394_montecarlo.py regenerates the identical
# (seeded) draw set and skips any draw index already in
# sensitivity_trial394_montecarlo_results.json.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python sensitivity_trial394_montecarlo.py
