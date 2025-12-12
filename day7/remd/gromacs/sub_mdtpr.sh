#!/bin/bash
###
 # @Date: 2025-12-11 04:23:28
 # @LastEditors: Qian, Runtong
 # @LastEditTime: 2025-12-12 04:09:25
 # @FilePath: /openmm/remd/gromacs/sub_mdtpr.sh
### 
#SBATCH -N 1####nodes
#SBATCH -J ice
#SBATCH -p A40,gpu
#SBATCH -n 1####procode
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=6
#SBATCH -o log
#SBATCH -e err

#### load gmx env
ml purge
ml gcc/gcc-8.3.0
ml mathlib/fftw/3.3.4/float
ml mathlib/cuda/11.2.2_460.32.03
ml mpi/openmpi/3.1.2/gnu


source ~/.bashrc
conda activate /home/qianrt/soft/anaconda/build/envs/mpi_plu

################# env load done  #######################################


if [ ! -n "$1" ]; then
    echo "ERROR: No Specify replica index to generate it tpr file"
    exit
fi

repid=$1

job_dir="$(pwd)"
remd_dir="${job_dir}/remd"
mol=$2
fprex="${mol}_remd"


####  prepare tpr file to start REMD simulation
cd ${remd_dir}/${repid}/0grompp
gmx_mpi  grompp  -f  md.mdp  -c  ../equ/${mol}_equ.part0001.gro   -p  topol.top   -t  ../equ/${mol}_equ.cpt  -o  ${fprex}.tpr   -maxwarn  1    1>md.log  2>md.err
#gmx_mpi  convert-tpr  -s  t_remd.tpr  -extend  10000  -o ${fprex}.tpr
#rm t_remd.tpr
cp ${fprex}.tpr  ../




