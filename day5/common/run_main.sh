#!/bin/bash

ifError(){
  if [ $? -ne 0 ]; then
    echo "!!!ERROR $1 , check the output files"
    exit
  fi
}

dcd2pdb(){
  nstep=$5
  nstdcd=$6
  ((nframe=$nstep/$nstdcd))
  for i in `seq $2 $3`; do
    ((prestep=$nstep*(i-1)))
    sed "s/prestep/$prestep/; s/nstep/$nstep/; s/nstdcd/$nstdcd/; s/nframe/$nframe/" $CHM_INP/headdcd.txt > headdcd.txt
    $APP/dcd-header-manipulation/loaddcd $wkdir/traj/${name}_${solv}_$i.dcd < headdcd.txt
  done
  charmm -i dcd2pdb.inp -o $wkdir/dcd2pdb_$1.out wkdir=$wkdir name=$name solv=$solv todo=$1 nstep=$nstep nstdcd=$nstdcd i=$2 f=$3 segi=$4
  ifError $wkdir/dcd2pdb_$1.out
}

analysis(){
  charmm -i analysis.inp -o $wkdir/analysis_$1.out wkdir=$wkdir name=$name solv=$solv todo=$1
  ifError $wkdir/analysis_$1.out
}


name='1rna'
todo=analys
solv=cubi 

nstep=20000000
nstdcd=20000

cd .. ; wkdir=$(pwd)/${name} ; cd common
if [ ! -d $wkdir/traj ] ; then mkdir -p  $wkdir/traj $wkdir/stat; fi


    if [ "$todo" == "analys" ]; then
     dcd2pdb gettraj 1 2 PROA $nstep $nstdcd
#      analysis dipole
#      analysis n1n3
    fi



