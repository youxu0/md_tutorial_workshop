#/bin/bash

################# Self-define ################
if [[ $# -lt 1 ]]; then
    echo "Usage: $0 SYSNAME [--nrep NREP] [--tmin TMIN] [--tmax TMAX]"
    exit 1
fi

mol="$1"
shift

nrep=32
tmin=278
tmax=421
while [[ $# -gt 0 ]]; do
    case $1 in
        --nrep)
            nrep="$2"
            shift 2
            ;;
        --tmin)
            tmin="$2"
            shift 2
            ;;
        --tmax)
            tmax="$2"
            shift 2
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done
##############################################

job_dir="$(pwd)"
remd_dir="${job_dir}/remd"

### equ_sdir is path of gmx file needed for grompp for equilibrating
### pt_sdir is path of gmx file needed for grompp for REMD
equ_sdir="${job_dir}/gentpr_equ"
pt_sdir="${job_dir}/gentpr_md"

gro_dir="${job_dir}/gro"
mdp_dir="${job_dir}/mdp"

tlist="${job_dir}/remd_temp.dat"
rep_num=$(wc -l $tlist | awk '{printf("%d",$1)}')

ini_temp="50"

#### generate temperature list for REMD
gen_temp_lst() { 
    # build geometric progression
    list=$(
    awk -v n=$nrep \
        -v tmin=$tmin \
        -v tmax=$tmax \
    'BEGIN{for(i=0;i<n;i++){
        t=tmin*exp(i*log(tmax/tmin)/(n-1));
        printf(t); if(i<n-1)printf("\n");
    }
    }'
    )
    truncate -s 0 remd_temp.dat
    echo "$list" > remd_temp.dat
}


#### prepare equlibrium files before REMD
dir_build(){
   cd ${job_dir}
   for i in gentpr_equ  gentpr_md  gro mdp  remd  analysis
    do
      if [ ! -d $i ]; then mkdir $i; fi
   done
   echo "Prepare temperature list for REMD storing in remd_temp.dat file"
   gen_temp_lst
}


prep_equ(){

  if [ ! -d ${mdp_dir} ]; then mkdir ${mdp_dir}; fi
  if [ ! -d ${gro_dir} ]; then mkdir ${gro_dir}; fi
  if [ ! -d ${mdp_dir}/equ ]; then mkdir ${mdp_dir}/equ; fi
  if [ ! -d ${gro_dir}/equ ]; then mkdir ${gro_dir}/equ; fi

  ts="`ls $equ_sdir/*.gro`"
  inigro=${ts##*/}
  top="topol.top"
  ts="`ls $equ_sdir/*.mdp`"
  mdp=${ts##*/}

  for i in `seq 1  $rep_num`
     do
        echo "prepare $i"
        rep_dir="${remd_dir}/$i"

        if [ ! -d ${rep_dir} ]; then
            mkdir ${rep_dir}
            mkdir ${rep_dir}/equ
            mkdir ${rep_dir}/equ/0grompp
        fi

        cp ${equ_sdir}/${inigro}  ${gro_dir}/equ/${mol}-${i}.gro
        cp ${equ_sdir}/${inigro}  ${rep_dir}/equ/0grompp/
        cp ${equ_sdir}/topol*     ${rep_dir}/equ/0grompp
        cp ${equ_sdir}/${mdp}     ${rep_dir}/equ/0grompp

        cd ${rep_dir}/equ/0grompp
        itemp=$(awk '{if ( NR == i ) print $0 }' i=$i $tlist)

        lv=$(awk '{if ( $1 == "gen_temp" ) print NR}' ${mdp})
        sed -i "${lv}d" ${mdp}
        sed -i "${lv}igen_temp  = ${itemp}"  ${mdp}

        lv=$(expr ${lv} + 1)
        sed -i "${lv}d" ${mdp}
        if [ $lv -gt $(wc -l < ${mdp}) ]; then
            echo "gen_seed  = $RANDOM" >> ${mdp}
        else
            sed -i "${lv}igen_seed  = $RANDOM"  ${mdp}
        fi

        lv=$(awk '{if ( $1 == "ref_t" ) print NR}' ${mdp})
        sed -i "${lv}d" ${mdp}
        if [ $lv -gt $(wc -l < ${mdp}) ]; then
            echo "ref_t                    = ${itemp}  ${itemp}" >> ${mdp}
        else
            sed -i "${lv}iref_t                    = ${itemp}  ${itemp}"  ${mdp}
        fi

        lv=$(awk '{if ( $1 == "annealing_temp" ) print NR}' ${mdp})
        sed -i "${lv}d" ${mdp}
        if [ $lv -gt $(wc -l < ${mdp}) ]; then
            echo "annealing_temp      =   ${ini_temp}  ${itemp}   ${ini_temp}  ${itemp}" >> ${mdp}
        else
            sed -i "${lv}iannealing_temp      =   ${ini_temp}  ${itemp}   ${ini_temp}  ${itemp}"  ${mdp}
        fi


        cp  ${mdp}  ${mdp_dir}/equ/${mol}-${i}.mdp

#       gmx_mpi  grompp  -f  $mdp  -c  $inigro  -p  $top  -o  ${mol}_equ.tpr  -maxwarn  2  1>log.tpr  2>err.tpr
#       cp  ${mol}_equ.tpr  ${rep_dir}/equ/
#       cd  ${rep_dir}/equ/

  done

}


#### start ro run REMD
prep_remd() {

  ts="`ls $pt_sdir/*.mdp`"
  mdp=${ts##*/}

#   ptgro_fpre="equ/${mol}_equ.part0001"

  for i in `seq 1  $rep_num`
     do
        echo "prepare remd $i"
        rep_dir="${remd_dir}/$i"
        #ptgro="${rep_dir}/${ptgro_fpre}.gro"

        #if [ ! -f $ptgro ]; then break; fi

        if [ ! -d ${rep_dir} ]; then
           echo "warning: make sure equilibrating "
           break
        else
           if [ ! -d ${rep_dir}/0grompp ]; then mkdir ${rep_dir}/0grompp; fi
        fi

        cp ${pt_sdir}/topol*      ${rep_dir}/0grompp
        cp ${pt_sdir}/${mdp}      ${rep_dir}/0grompp

        cd ${rep_dir}/0grompp
        itemp=$(awk '{if ( NR == i ) print $0 }' i=$i $tlist)

        lv=$(awk '{if ( $1 == "ref_t" ) print NR}' ${mdp})
        sed -i "${lv}d" ${mdp}
        if [ $lv -gt $(wc -l < ${mdp}) ]; then
            echo "ref_t                    = ${itemp}  ${itemp}" >> ${mdp}
        else
            sed -i "${lv}iref_t                    = ${itemp}  ${itemp}"  ${mdp}
        fi

        cp  ${mdp}  ${mdp_dir}/${mol}-${i}.mdp

#       cd ${remd_dir}/0grompp
#       gmx_mpi  grompp  -f  $mdp  -c  $ptgro  -p  $top  -t  ./equ/${mol}_equ.cpt  -o  t_remd.tpr   1>log.tpr  2>err.tpr
#       gmx_mpi  convert-tpr  -s  t_remd.tpr  -extend 5000  -o ${mol}_remd.tpr
#       rm t_remd.tpr

   done

}

if [ "$1" == "build" ] ; then
    dir_build
elif [ "$1" == "prep_equ" ] ; then
    prep_equ
elif [ "$1" == "prep_remd" ] ; then
    prep_remd
else
    echo "Usage: sh run_remd.sh [build|prep_equ|prep_remd]"
    echo "  build      : prepare directory structure"
    echo "  prep_equ   : prepare equilibrium files for REMD"
    echo "  prep_remd : prepare tpr files to start REMD simulation"
fi