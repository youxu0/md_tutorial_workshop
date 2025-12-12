#!/bin/bash
#SBATCH -N 1####nodes
#SBATCH -J 160
#SBATCH -p A40,gpu
#SBATCH -n 1####procode
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=12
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


##### batched run this script
###
###    for i in `seq 2 140`; do sed -i "3i#SBATCH -J $i" sub_equ.sh;  sed -i "4d" sub_equ.sh;  qsub sub_equ.sh  $i; done
###
###############################3


job_dir="$(pwd)"
remd_dir="${job_dir}/remd"

repid=$1
sysname=$2

fprex="${sysname}_equ"

cd ${remd_dir}/${repid}/equ

cd 0grompp

gmx_mpi  grompp  -f  npt.mdp  -c  aaqaa3.gro  -p  topol.top  -o  ${fprex}.tpr  -maxwarn  2  1>npt.log  2>npt.err

cp  ${fprex}.tpr  ${remd_dir}/${repid}/equ/
cd  ${remd_dir}/${repid}/equ/

export OMP_NUM_THREADS=12
gmx_mpi  mdrun -pme gpu -nb gpu  -v -deffnm $fprex   -ntomp   12  -noappend   -cpt 360 1>npt.log  2>npt.err


