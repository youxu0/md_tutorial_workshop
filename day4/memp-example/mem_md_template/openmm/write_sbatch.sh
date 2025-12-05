#!/bin/bash

md_system="p dp1 dp2"

for i in $md_system
do
    cp  openmm_run.sh  $i.sh
    sed -i "7i set system = $i" $i.sh
    
    cp openmm_submit.sh submit-$i.sh
    sed -i "2i #SBATCH -J $i" submit-$i.sh
    sed -i '3d' submit-$i.sh
    
    cat >> submit-$i.sh << EOF
    srun csh $i.sh
    
EOF
    
    sbatch submit-$i.sh
    #rm submit-$i.sh
done
