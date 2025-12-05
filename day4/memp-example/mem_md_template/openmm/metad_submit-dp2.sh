#!/bin/bash
#SBATCH -J metad_dp2
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH -p batch
#SBATCH --output=/home/luxl/jobreport/out%j
#SBATCH --error=/home/luxl/jobreport/err%j

## Eq and Production 

module purge
module load mathlib/cuda/10.0.130_410.48
python=~/anaconda3/envs/omm-730/bin/python
#srun csh openmm_run.sh
    srun csh metad_dp2.sh
    
