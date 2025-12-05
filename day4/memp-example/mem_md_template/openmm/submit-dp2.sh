#!/bin/bash
#SBATCH -J dp2
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=2
#SBATCH -p batch
#SBATCH --output=/home/luxl/jobreport/out%j
#SBATCH --error=/home/luxl/jobreport/err%j

## Eq and Production 

module purge
module load mathlib/cuda/9.1.85_387.26
module load anaconda/anaconda3

#srun csh openmm_run.sh
    srun csh dp2.sh
    
