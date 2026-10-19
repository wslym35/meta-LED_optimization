#!/bin/bash
#SBATCH --job-name=fourierN_geomcheck
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=36
#SBATCH --time=2:00:00
#SBATCH --output=fourierN_geomcheck_%j.out
#SBATCH --error=fourierN_geomcheck_%j.err

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python Fourier_N_convergence_symmetric_notch_pod_geom_check.py
