#!/bin/bash
list="step1_pdbreader step2_orient step3_size step3_packing step4_lipid step4.2_waterbox step4.3_ion step5_assembly step5_input"

system='dp2'
for job in $list
do
        charmm system=$system -i $job.inp  >& ../logfile/$system-$job.out
done
