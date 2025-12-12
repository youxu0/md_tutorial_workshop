#!/bin/bash
###
 # @Date: 2025-12-11 04:09:23
 # @LastEditors: Qian, Runtong
 # @LastEditTime: 2025-12-11 04:11:26
 # @FilePath: /openmm/remd/openmm/data/subjob.sh
### 
#SBATCH -p A40
#SBATCH --mem=80G
#SBATCH -n 4
#SBATCH -J sys
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:4
#SBATCH -o log
#SBATCH -e err

module load mathlib/cuda/12.1.1_530.30.02

source ~/.bashrc
conda activate openmm

echo "CUDA DEVICES:" $CUDA_VISIBLE_DEVICES
export CUDA_CACHE_DISABLE=1
echo $SLURM_NODELIST

mpirun -np 4 python ../scripts/test.py