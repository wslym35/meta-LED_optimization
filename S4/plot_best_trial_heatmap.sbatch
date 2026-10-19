#!/bin/bash
#SBATCH --job-name=heatmap_best
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=1:00:00
#SBATCH --output=plot_best_trial_heatmap_%j.out
#SBATCH --error=plot_best_trial_heatmap_%j.err

# Single geometry, Fourier-N=300, reciprocity-N=26, n-workers=36 -- matches
# one production trial's cost (~10-13 min based on the run's own pacing).
# --time=1hr is generous margin.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python plot_best_trial_heatmap.py
