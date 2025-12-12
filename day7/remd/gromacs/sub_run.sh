#!/bin/bash
###
 # @Date: 2025-12-12 04:09:32
 # @LastEditors: Qian, Runtong
 # @LastEditTime: 2025-12-12 15:26:44
 # @FilePath: /openmm/remd/gromacs/sub_run.sh
### 
#SBATCH -N 8
#SBATCH -J pemb-ex
#SBATCH -p gpu
#SBATCH -n 32
#SBATCH --gres=gpu:4
#SBATCH --cpus-per-task=6
#SBATCH --ntasks-per-node=4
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


function patch_id(){
    if [ $1 -lt 10 ]; then
        cid="000"$1
    fi
    if [[ $1 -gt 9 ]]  && [[ $1 -lt 100 ]]; then
        cid="00"$1
    fi

    echo $cid
}


mol=$1
fprex="${mol}_remd"
nrep=$2
job_dir="$(pwd)"
remd_dir="${job_dir}/remd"
rep_lst=`echo $(seq 1 $nrep)`

cd ${remd_dir}
# first run md

mpirun -np  $nrep  gmx_mpi  mdrun  -pme gpu -nb gpu -multidir  $rep_lst  -v -deffnm $fprex   -ntomp   6    -noappend   -cpt 360   -replex  1000


### continue run

#for i in `seq 2 25`
#  do
#      j=$(expr $i - 1)
#      pid=$(patch_id $j)
#      nid=$(patch_id $i)
#
#      if [ -f ${fprex}.part${nid}.log ]; then
#         echo " $nid run file exists, reset to restart"
#         exit
#      fi
#
#      sh  extend-tpr.sh  $j
#
#      mpirun -np  $nrep  gmx_mpi  mdrun   -multidir  $rep_lst  -v -deffnm $fprex   -ntomp    3     -cpi  ${fprex}.part${pid}.cpt    -noappend   -cpt 360   -replex  1000
#
#done


