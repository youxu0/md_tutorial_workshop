#!/bin/bash
################################################################################
# File Name: prot_trj.sh
# Author: qianrt
# Created time: Fri 19 May 2023 11:18:51 PM CST
################################################################################

#### load gmx env
ml purge
ml gcc/gcc-8.3.0
ml mathlib/fftw/3.3.4/float
ml mathlib/cuda/11.2.2_460.32.03
ml mpi/openmpi/3.1.2/gnu


source ~/.bashrc
conda activate mpi_plu

mol=$1
fprex="${mol}_remd"
nrep=32
job_dir="$(pwd)"
remd_dir="${job_dir}/../remd"

opt="${job_dir}/comm"
{
    echo 0
    echo 1
} > $opt

for (( i = 1 ; i <= $nrep ; i++ ))
do
    cd ${remd_dir}/${i}/equ
    grep -v TIP3 ${mol}_equ.part0001.gro > "only-${mol}_equ.gro"
    sed -i "2d" "only-${mol}_equ.gro"
    sed -i "2i  180" "only-${mol}_equ.gro"

    cd ${remd_dir}/${i}
    gmx_mpi trjconv -f ${fprex}.part0001.xtc -s ${fprex}.tpr -fit trans -pbc mol -o ${fprex}_center_pr.xtc < $opt
done

rm $opt
