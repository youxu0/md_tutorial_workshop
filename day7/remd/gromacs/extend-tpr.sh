#/bin/bash


################################################################################
module load  openmpi/4.1.0
module load  cuda/11.4
module load  gcc/8.4.0
source ~/.bashrc
source /home/huangjingLab/qiuzongyang/soft/gromacs/gmx2104/bin/GMXRC
#################################################################################



function patch_id(){
    if [ $1 -lt 10 ]; then
        cid="000"$1
    fi
    if [[ $1 -gt 9 ]]  && [[ $1 -lt 100 ]]; then
        cid="00"$1
    fi
   
    echo $cid
}

if [ ! -n "$1" ]; then 
    echo "ERROR: No Specify replica index to generate it tpr file"   
    exit
fi


remd_dir="$(pwd)"
fprex="pd_remd"
repnum=160

### check the lastest cpt file to rename with traj index, 100 in loop is arbitary  
for i in `seq 1 100`
  do
     tid=$(patch_id $i)
     if [ -f ${remd_dir}/1/${fprex}.part${tid}.gro ]; then
        if [ ! -f ${remd_dir}/1/${fprex}.part${tid}.cpt ]; then
           cid=$tid
           break
        fi
     fi
done  

tid=$(patch_id $1)

if [ ${cid} -ne ${tid} ]; then
   echo "double check lastest traj index for restart"
   exit
fi


cid=$(patch_id $1)

for i in `seq 1 ${repnum}`
   do 
       rep_dir="${remd_dir}/$i"
       cd ${rep_dir}
       mv ${fprex}.tpr   ${fprex}.part${cid}.tpr
       mv ${fprex}.cpt   ${fprex}.part${cid}.cpt
       gmx_mpi convert-tpr -s ${fprex}.part${cid}.tpr -extend 20000 -o  ${fprex}.tpr
       cd ../
 done
