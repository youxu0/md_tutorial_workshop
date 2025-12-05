#!/bin/bash

ifError(){
  if [ $? -ne 0 ]; then
    echo "!!!ERROR $1 , check the output files"
    exit
  fi
}

setup(){
  if [ "$1" == "mini" ] ; then
    mpirun -np 2 charmm -i setup.inp -o $wkdir/setup_$1.out wkdir=$wkdir name=$pdb solv=$solv todo=$1 wat=$2
    ifError $wkdir/setup_$1.out
  else
    charmm -i setup.inp -o $wkdir/setup_$1.out wkdir=$wkdir name=$pdb solv=$solv todo=$1 wat=$2
    ifError $wkdir/setup_$1.out
  fi
}


pdb='2ere'
todo=setup
solv=cubi 


cd .. ; wkdir=$(pwd)/${pdb} ; cd common
if [ ! -d $wkdir/traj ] ; then mkdir -p  $wkdir/traj $wkdir/stat; fi


if [ "$todo" == "setup" ]; then
  setup build
#  setup solv
#  setup mini
fi


