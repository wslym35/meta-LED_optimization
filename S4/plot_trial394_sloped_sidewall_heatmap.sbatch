#!/bin/bash
#SBATCH --job-name=heatmap_394_sloped
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=4:00:00
#SBATCH --output=plot_trial394_sloped_sidewall_heatmap_%j.out
#SBATCH --error=plot_trial394_sloped_sidewall_heatmap_%j.err

# Same geometry/Fourier-N=500/reciprocity-N=26/n-workers=36 convention as
# plot_trial394_nm_rounded_heatmap.sbatch (the vertical-wall baseline, job
# 481780, ~48-49 min), but with sidewall-wall=0.050um sloped sidewalls --
# more S4 layers in the etched block (9 sub-layers vs 2), so each k-point
# solve costs more. Measured via time_single_kpoint_sloped.sbatch (job
# 517177, 2026-10-06): single (kx=0,ky=0,s-pol) point = 164.1s, vs the
# vertical baseline's effective ~71s/point (derived from 48min*36workers/
# 1458points) -- about 2.3x slower per point. Full 1458-point mesh / 36
# workers -> ~111 min estimated. --time=4:00:00 keeps >2x margin on that.

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python plot_trial394_sloped_sidewall_heatmap.py
