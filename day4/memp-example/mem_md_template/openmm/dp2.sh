#!/bin/csh
#

# Equilibration and Production
# step6.[1-6] and step7

set system = dp2
set input = (../../input)
set output = (../../output)
set cnt = 1
set rcnt = 1
set rcntmax = 5
 
set init = $input/${system}_step5_charmm2omm

while ( $cnt <= 6 )
    @ pcnt = $cnt - 1
    set eq = step6.${cnt}_equilibration
    set pstep = $output/${system}_step6.${pcnt}_equilibration

    if ( $cnt == 1 ) then
        python -u openmm_run.py -n $system -i $eq.inp -t toppar.str -p $init.psf -c $init.crd -b $init.str -orst $output/${system}_$eq.rst -odcd $output/${system}_$eq.dcd > $output/${system}_$eq.out
    else
        python -u openmm_run.py -n $system -i $eq.inp -t toppar.str -p $init.psf -c $init.crd -irst $pstep.rst -orst $output/${system}_$eq.rst -odcd $output/${system}_$eq.dcd > $output/${system}_$eq.out
    endif
    @ cnt += 1
end


while ( $rcnt <= $rcntmax )
    @ pcnt = $rcnt - 1
    set run = step7_production
    set istep = $output/${system}_step7_$rcnt
    set prst = $output/${system}_step7_$pcnt

    if ( $rcnt == 1 ) set prst = $output/${system}_step6.6_equilibration

    python -u openmm_run.py -n $system -i $run.inp -t toppar.str -p $init.psf -c $init.crd -irst $prst.rst -orst $istep.rst -odcd $istep.dcd > $istep.out
    @ rcnt += 1
end

