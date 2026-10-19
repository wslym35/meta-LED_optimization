#!/bin/bash
#SBATCH --job-name=heatmap_394nm
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=1:30:00
#SBATCH --output=plot_trial394_nm_rounded_heatmap_%j.out
#SBATCH --error=plot_trial394_nm_rounded_heatmap_%j.err

# Single geometry, Fourier-N=500, reciprocity-N=26, n-workers=36. Same
# geometry family as the top-10 validation (which ran cleanly at N=500,
# ~48-49 min/evaluation) -- no Wood's-anomaly risk expected here (see
# CLAUDE.md). --time=1:30:00 for margin.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python plot_trial394_nm_rounded_heatmap.py
