#!/bin/bash


####### User defined parameters ######### 
####### Don't forget to choose the required steps on the bottom ######### 

pdb='1rna'
todo=setup
solv=cubi 

nstep=20000000
nstdcd=20000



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

dcd2pdb(){
#  ((nframe=$nstep/$nstdcd))
#  for i in `seq $2 $3`; do
#    ((prestep=$nstep*(i-1)))
#    sed "s/prestep/$prestep/; s/nstep/$nstep/; s/nstdcd/$nstdcd/; s/nframe/$nframe/" $CHM_INP/headdcd.txt > headdcd.txt
#    loaddcd $wkdir/traj/${name}_${solv}_$i.dcd < headdcd.txt
#  done
  charmm -i dcd2pdb.inp -o $wkdir/dcd2pdb_$1.out wkdir=$wkdir name=$name solv=$solv todo=$1 nstep=$nstep nstdcd=$nstdcd i=$2 f=$3
  ifError $wkdir/dcd2pdb_$1.out
}

analysis(){
  charmm -i analysis.inp -o $wkdir/analysis_$1.out wkdir=$wkdir name=$name solv=$solv todo=$1
  ifError $wkdir/analysis_$1.out
}


####### User needs to uncomment the required steps below ######### 

cd .. ; wkdir=$(pwd)/${pdb} ; cd common
if [ ! -d $wkdir/traj ] || [ ! -d $wkdir/stat ] ; then mkdir -p  $wkdir/traj $wkdir/stat; fi


if [ "$todo" == "setup" ]; then
  setup build
  # setup solv
  # setup mini

elif [ "$todo" == "submitMD" ]; then
  submitMD gpu 1 5

elif [ "$todo" == "analys" ]; then
  dcd2pdb gettraj 1 2 $nstep $nstdcd
#   analysis dipole
#    analysis n1n3
#    analysis rmsf

fi


