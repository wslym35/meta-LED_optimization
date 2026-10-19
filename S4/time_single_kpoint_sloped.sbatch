#!/bin/bash
#SBATCH --job-name=time_sloped_kpt
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --time=0:30:00
#SBATCH --output=time_single_kpoint_sloped_%j.out
#SBATCH --error=time_single_kpoint_sloped_%j.err

# Single-point timing check -- run BEFORE submitting the full
# plot_trial394_sloped_sidewall_heatmap.sbatch job, to size its --time
# budget realistically (the sloped structure has more S4 layers than the
# vertical-wall baseline, so per-point cost will be higher than that run's
# ~48-49 min/point average).

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python time_single_kpoint_sloped.py
