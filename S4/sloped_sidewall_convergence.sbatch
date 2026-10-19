#!/bin/bash
# Usage: sbatch --time=H:MM:SS --job-name=conv_<sweep> sloped_sidewall_convergence.sbatch <sweep>
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --output=sloped_convergence_%x_%j.out
#SBATCH --error=sloped_convergence_%x_%j.err

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python sloped_sidewall_convergence.py --sweep "$1"
