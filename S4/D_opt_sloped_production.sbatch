#!/bin/bash
#SBATCH --job-name=D_opt_sloped
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=320:00:00
#SBATCH --output=D_opt_sloped_production_%j.out
#SBATCH --error=D_opt_sloped_production_%j.err

# Gate A estimate: ~30 min/trial at trial-394 etch depth (N=300, nstep=8,
# 36 workers), deeper etches slower (more fixed-dz slices) -> ~220hr +-20%
# for 440 trials. Raised 240 -> 320hr 2026-10-09 (job 518115, while pending):
# worst-case single-k-point timing (job 518288) at etched=1.10 is 1.7x the
# trial-394 depth (52 vs 30 s/point), so deep-etch-heavy BoTorch phases could
# exceed 240hr. If this hits the time limit, resubmit as-is: the script
# checkpoints after every trial and resumes automatically.
#
# --exclusive: sole use of the node's 40 cores for the n-workers=36 sizing.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python -u D_opt_sloped_production.py
