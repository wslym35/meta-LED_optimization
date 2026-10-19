#!/bin/bash
#SBATCH --job-name=pf_downstream
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --time=2:00:00
#SBATCH --output=preflight_downstream_%j.out
#SBATCH --error=preflight_downstream_%j.err

# Small (8-core, shared-node) variant of preflight_sloped.sbatch for the cheap checks.
# (see preflight_sloped.py's docstring for the checks)

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python -u preflight_downstream.py
