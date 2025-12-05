#!/bin/bash

system='dp2 p2'

for i in $system
do
    cp  template_assembly.sh  sbatch_assambly_$i.sh
 
    sed -i "2i #SBATCH -J $i" sbatch_assambly_$i.sh
    sed -i "26i system='$i'" sbatch_assambly_$i.sh

    sbatch sbatch_assambly_$i.sh
done
