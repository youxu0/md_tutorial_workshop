#!/bin/csh
#

# Equilibration and Production
# step6.[1-6] and step7

set system = dp2
set input = (../../input)
set output = (../../output)
set metad = (../../metad_output/$system)
set rcnt = 1
set rcntmax = 1
 
set init = $input/${system}_step5_charmm2omm

while ( $rcnt <= $rcntmax )
    @ pcnt = $rcnt - 1
    set run = metad_step7_production
    set istep = $metad/${system}_step7_$rcnt
    set prst = $metad/${system}_step7_$pcnt

    if ( $rcnt == 1 ) set prst = $output/${system}_step6.6_equilibration

    python -u metad_openmm_run.py -n $system -i $run.inp -t toppar.str -p $init.psf -c $init.crd -irst $prst.rst -orst $istep.rst -odcd $istep.dcd > $istep.out
    @ rcnt += 1
end

