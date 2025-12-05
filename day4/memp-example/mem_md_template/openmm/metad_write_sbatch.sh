#!/bin/bash

md_system="p dp1"

for i in $md_system
do
    cp  metad_openmm_run.sh  metad_$i.sh
    sed -i "7i set system = $i" metad_$i.sh
    
    cp metad_openmm_submit.sh metad_submit-$i.sh
    sed -i "2i #SBATCH -J metad_$i" metad_submit-$i.sh
    sed -i '3d' metad_submit-$i.sh
    
    cat >> metad_submit-$i.sh << EOF
    srun csh metad_$i.sh
    
EOF
    
    sbatch metad_submit-$i.sh
    #rm metad_submit-$i.sh
done
