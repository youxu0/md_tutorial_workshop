#!/bin/bash
#SBATCH -J dp2
#SBATCH -t 240:00:00  # walltime
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=4
#SBATCH -p yuhuan 
#SBATCH --output=/home/luxl/jobreport/out%j
#SBATCH --error=/home/luxl/jobreport/err%j

module purge
module load intel/composer_xe_2015.2.164
module load mpi/openmpi/2.0.0/intel-slurm
module load mathlib/lapack/3.4.2/intel
module load mathlib/fftw/3.3.4/float

charmm=/home/huang/charmm/c42b2_em64t/exec/em64t_M/charmm

# mpirun="mpirun --leave-session-attached"
# ulimit -c 4

cd $SLURM_SUBMIT_DIR

list="step1_pdbreader step2_orient step3_size step3_packing step4_lipid step4.2_waterbox step4.3_ion step5_assembly step5_input"

system='dp2'
for job in $list
do
	srun --mpi=openmpi $charmm system=$system -i $job.inp  >& ../logfile/$system-$job.out
done

