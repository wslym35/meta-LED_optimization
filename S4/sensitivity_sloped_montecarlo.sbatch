#!/bin/bash
#SBATCH --job-name=sloped_mc
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=60:00:00
#SBATCH --output=sensitivity_sloped_montecarlo_%j.out
#SBATCH --error=sensitivity_sloped_montecarlo_%j.err

# Sloped re-optimization downstream stage (see the .py docstring). Fourier-N=500,
# nstep~16: ~132 min per full-mesh evaluation at 36 workers (Gate A timing).
# Resumable: resubmit as-is if it hits the time limit. Extra args pass through
# to the script (e.g. --top 20, --part heatmaps, --part 0/3).
#
# --exclusive: sole use of the node's 40 cores for the n-workers=36 sizing.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python -u sensitivity_sloped_montecarlo.py "$@"
