#!/bin/bash

ifError(){
  if [ $? -ne 0 ]; then
    echo "!!!ERROR $1 , check the output files"
    exit
  fi
}

subTags(){
sed -i "s/#SBATCH -J.*/#SBATCH -J $flag/; s/#SBATCH -o.*/#SBATCH -o \/home\/xuyou\/jobexport\/$flag.out%j/; s/#SBATCH -e.*/#SBATCH -e \/home\/xuyou\/jobexport\/$flag.err%j/" $1
}

subCores(){
sed -i "s/#SBATCH -n.*/#SBATCH -n $3/; s/#SBATCH -p.*/#SBATCH -p $2/; s/#SBATCH --gres.*/#SBATCH --gres=gpu:$3/" $1
}

submitMD(){
  flag=${pdb}_$idx$2
  subTags gpujobs_zimei.sh
  subCores gpujobs_zimei.sh $1 1
  sbatch gpujobs_zimei.sh $todo $pdb $wkdir $solv $2 $3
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


pdb='1rna'
todo=submitMD
solv=cubi 


cd .. ; wkdir=$(pwd)/${pdb} ; cd common
if [ ! -d $wkdir/traj ] ; then mkdir -p  $wkdir/traj $wkdir/stat; fi


if [ "$todo" == "setup" ]; then
  setup build
  setup solv
  setup mini

elif [ "$todo" == "submitMD" ]; then
  submitMD gpu 1 5
fi
