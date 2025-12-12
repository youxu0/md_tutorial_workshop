# REMD using OpenMM
## 0. Conda environment requirement
  - mpi4py
  - mpiplus
  - openmm (> 7.7)

## 1. Usage
1. Equilibrate your system following OpenMM protocol;
2. Copy psf file (`name.psf`, `name_cubi.psf`) and equilibrated .crd & box.str file to `data`;
3. Config `config.yaml`
4. `sbatch subjob.sh`
 