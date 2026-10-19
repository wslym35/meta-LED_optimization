#!/bin/bash
#SBATCH --job-name=validate_top10
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=14:00:00
#SBATCH --output=validate_top10_N500_%j.out
#SBATCH --error=validate_top10_N500_%j.err

# Estimated ~52 min/candidate (matches the Fourier-N=500 point from the
# earlier convergence sweep almost exactly, same reciprocity-N=26 mesh and
# n-workers=36) x 10 candidates = ~8.7hr. --time budget set with margin.
# No resume/checkpoint logic needed here (unlike the production run) --
# this script writes validate_top10_N500_results.json incrementally after
# each candidate, and rerunning from scratch on 10 points is cheap enough
# not to need it.
#
# --exclusive: guarantees sole use of the node's 40 cores for the
# n-workers=36 sizing to hold.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python validate_top10_N500.py
