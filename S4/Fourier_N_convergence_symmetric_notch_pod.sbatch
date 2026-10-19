#!/bin/bash
#SBATCH --job-name=fourierN_pod
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=36
#SBATCH --time=16:00:00
#SBATCH --output=fourierN_pod_%j.out
#SBATCH --error=fourierN_pod_%j.err

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python Fourier_N_convergence_symmetric_notch_pod.py
