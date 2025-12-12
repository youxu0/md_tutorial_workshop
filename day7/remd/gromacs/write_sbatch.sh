#!/bin/bash
###
 # @Date: 2025-12-12 04:24:21
 # @LastEditors: Qian, Runtong
 # @LastEditTime: 2025-12-12 15:26:35
 # @FilePath: /openmm/remd/gromacs/write_sbatch.sh
### 

sysname='aaqaa3'
nrep=32
t_min=278
t_max=421

sh run_remd.sh build $sysname --nrep $nrep --tmin $t_min --tmax $t_max
sh run_remd.sh prep_equ $sysname
for (( i = 1 ; i <= $nrep ; i++ ))
do
   jid=$(sbatch --parsable --job-name=${sysname}'-eq'$i sub_equ.sh $i $sysname )
done

sh run_remd.sh prep_remd $sysname
for (( i = 1 ; i <= $nrep ; i++ ))
do
   tprid=$(sbatch --parsable --dependency=afterok:${jid} --job-name=${sysname}'-tpr'$i sub_mdtpr.sh $i $sysname)
done
sbatch  --dependency=afterok:${tprid} --job-name=${sysname}'-remd' sub_run.sh $sysname $nrep