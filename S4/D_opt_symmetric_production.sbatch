#!/bin/bash
#SBATCH --job-name=D_opt_prod
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --exclusive
#SBATCH --time=120:00:00
#SBATCH --output=D_opt_symmetric_production_%j.out
#SBATCH --error=D_opt_symmetric_production_%j.err

# Original estimate was ~61hr for the full 440-trial run at n-workers=36 (see
# D_opt_symmetric_production.py's sizing note -- trials run strictly serially,
# so each gets the whole node). Bumped from 96hr to 120hr on 2026-09-08 after
# job 463699's observed real-world pacing (~12.4-12.7 min/trial, drifting
# slightly upward over the first ~9.5hr) projected to ~92.5hr total -- only a
# ~3.5hr margin against the old 96hr budget, too thin given continued
# variance and the still-untested BoTorch phase (75% of trials, not yet
# reached). Resubmitted with this longer budget, reusing the same checkpoint
# (zero trial loss). If this job DOES still hit the time limit before
# finishing, it's safe to just resubmit again -- D_opt_symmetric_production.py
# checkpoints after every trial and resumes automatically (RESUME=True) from
# wherever it left off, rather than starting over.
#
# --exclusive: guarantees sole use of the node's 40 cores -- required for the
# n-workers=36 sizing to hold (no other job's processes competing for the
# same cores).

module load anaconda/3.13
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate S4-env
cd ~/meta-LED_optimization
python D_opt_symmetric_production.py
