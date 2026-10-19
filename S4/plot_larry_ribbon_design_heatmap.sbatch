#!/bin/bash
#SBATCH --job-name=heatmap_larry
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=1:30:00
#SBATCH --output=plot_larry_ribbon_design_heatmap_%j.out
#SBATCH --error=plot_larry_ribbon_design_heatmap_%j.err

# Fourier-N=90 (dropped from 300 after job 481737 timed out at 1hr -- see
# plot_larry_ribbon_design_heatmap.py's docstring: likely a few k-points near
# Wood's-anomaly-type resonances for this period=wavelength design stalling
# pool.map() at N=300, not a bug). --time=1:30:00 keeps extra margin since
# the same resonant points could still be somewhat slow even at N=90.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python plot_larry_ribbon_design_heatmap.py
