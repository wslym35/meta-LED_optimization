#!/bin/bash
#SBATCH --job-name=preflight_sloped
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=2:00:00
#SBATCH --output=preflight_sloped_%x_%j.out
#SBATCH --error=preflight_sloped_%x_%j.err

# Usage: sbatch [--job-name=pf_<check>] preflight_sloped.sbatch <check> [args...]
# (see preflight_sloped.py's docstring for the checks)

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python -u preflight_sloped.py "$@"
