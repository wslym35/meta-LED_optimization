#!/bin/bash
#SBATCH --job-name=timing_conv
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=2:00:00
#SBATCH --output=time_single_kpoint_convergence_%j.out
#SBATCH --error=time_single_kpoint_convergence_%j.err

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
# cheapest-to-costliest of the configs whose cost is uncertain
python time_single_kpoint_convergence.py 300 8 300 32 600 8 500 16
