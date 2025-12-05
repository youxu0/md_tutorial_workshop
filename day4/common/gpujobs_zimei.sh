#!/bin/bash

#SBATCH -N 1####nodes
#SBATCH -o /home/xuyou/jobexport/4zqk_3.out%j
#SBATCH -e /home/xuyou/jobexport/4zqk_3.err%j
#SBATCH -J 4zqk_3
#SBATCH -p gpu
#SBATCH -n 1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
####SBATCH --exclude=node37



if [ "$1" == "submitMD" ]; then
  psfname=${2}_$4
  wkdir=$3
  wkbase=$(basename "$wkdir")
  sed "s/WKBASE/$wkbase/" omm_restraints.prototype.py > omm_restraints.py

  module purge
  module load anaconda/anaconda3
  eval "$(conda shell.bash hook)"
  conda activate openmm
  export CUDA_CACHE_DISABLE=1

  neq=4
  if [ $5 -eq 1 ]; then
    for i in `seq 1 $neq`; do
      ((h=i-1))
      istep=${psfname}_eq$i
      hstep=${psfname}_eq$h
      if [ $i -eq 1 ] ; then
        input_param="-t toppar.str -p $wkdir/$psfname.psf -c $wkdir/$psfname.crd -rest $wkdir/omm_restr_pos.txt"
      else
        input_param="-t toppar.str -p $wkdir/$psfname.psf -c $wkdir/$psfname.crd -irst $wkdir/traj/$hstep.rst -rest $wkdir/omm_restr_pos.txt"
      fi
      python -u openmm_run.py -i equilibration$i.py $input_param -orst $wkdir/traj/$istep.rst -odcd $wkdir/traj/$istep.dcd -rewrap > $wkdir/equil_$psfname.$i.out
    done
  fi

  for i in `seq $5 $6`; do
    ((h=i-1))
    istep=${psfname}_$i
    hstep=${psfname}_$h
    if [ $i -eq 1 ] ; then
      input_param="-t toppar.str -p $wkdir/$psfname.psf -c $wkdir/$psfname.crd -irst $wkdir/traj/${psfname}_eq$neq.rst"
    else
      input_param="-t toppar.str -p $wkdir/$psfname.psf -c $wkdir/$psfname.crd -irst $wkdir/traj/$hstep.rst"
    fi
    python -u openmm_run.py -i production.py $input_param -orst $wkdir/traj/$istep.rst -odcd $wkdir/traj/$istep.dcd -rewrap > $wkdir/product_$psfname.$i.out
  done
fi
