<!--
 * @Date: 2025-12-12 15:42:57
 * @LastEditors: Qian, Runtong
 * @LastEditTime: 2025-12-12 15:52:03
 * @FilePath: /openmm/remd/gromacs/README.md
-->
# T-REMD using GROMACS
GROMACS is highly efficient for parallel running.

## 0. Installation
- Use my environment (included in scripts)
- If you want to install your own GROMACS, note:
  1. Create new conda environment;
  2. Compile from source with `DGMX_MPI=ON` flag;
  3. In conda environment, be careful about package versions like python and networkx (may conflict).

## 1. Usage
1. Equilibrate your system following OpenMM protocol;
2. Convert the equilibrated .pdb file to .gro file;
   - Copy `charmm36.ff` folder to current working directory (see official tutorial);
   -  `gmx pdb2gmx -f sysname.pdb -o sysname.gro -ter`;
   -  Following the prompts.
3. Config and run `write_sbatch.sh`.
