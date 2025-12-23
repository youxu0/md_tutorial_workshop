# Using CHARMM force fields running simulations on OpenMM
## Introduction
Hope you have setup successfully for your system using CHARMM. Next step is to run simulation using CHARMM force fields on HPC or clusters.

## Explanation to scripts
The following files can be customized by the user if needed; however, in most cases, the default settings are sufficient and no modification is required.V
- ``equilibration*.py``: Stage-wise equilibration input files that define step counts, timestep, thermostat/barostat, and restraint settings for OpenMM runs. User could edit ``nstep``(number of steps), ``nstout``(writing output frequency), ``nstdcd``(writing coordinates trajectory frequency).
- ``production.py``: Production MD input file with long-run settings. Also, User could edit ``nstep``, ``nstout``, ``nstdcd``.
- ``toppar.str``: CHARMM force field list of topology/parameter files (protein, nucleic, lipid, cgenff, water/ions) to load. User can load other force field in this file. Current ``toppar.str`` is fine with users who will run simulations on **zimei**. However, users running simulations on other clusters should update the force field paths to match the locations where the force field files are stored on their systems.
- ``gpujobs_zimei.sh``: Slurm GPU job script that loops over equilibration and production stages by calling ``openmm_run.py`` with the right inputs/outputs. If User demands more equilibration stages, ``neq=4`` could be modified to desired number of equilibration. 

Users do not need to modify these files:
- ``openmm_run.py``: Main OpenMM driver that reads inputs/topology/parameters, builds the system, runs minimization/MD, and writes trajectories/restarts.
- ``omm_barostat.py``： Adds a pressure‑coupling device (barostat) so the simulation keeps the target pressure and density.
- ``omm_readinputs.py``： Reads simple key = value input files (equilibration/production) into an inputs object.
- ``omm_readparams.py``: Loads topology/coordinates/parameters and handles periodic box setup.
- ``omm_rewrap.py``: Rewraps coordinates into the periodic box to keep molecules contiguous.
- ``omm_vfswitch.py``: Implements CHARMM‑style van der Waals “force‑switch” cutoff in OpenMM.
- ``omm_restraints.py``: Applies different types of restraints based on input setting.

## Example
You should copy the whole ``4zqk`` folder which containd those files generated during setup and ``common`` folder to HPC at the same level.
In the ``run_main.sh``, please set ``todo=submitMD`` and then ``mkdir ~/jobexport``. Modify the path below to your specific path to check err and out file when the simulation is running:

```bash
subTags(){
sed -i "s/#SBATCH -J.*/#SBATCH -J $flag/; s/#SBATCH -o.*/#SBATCH -o \/home\/xuyou\/jobexport\/$flag.out%j/; s/#SBATCH -e.*/#SBATCH -e \/home\/xuyou\/jobexport\/$flag.err%j/" $1
}
```
Here you can specify how many MD simulation you plan to run. For example, ``1 5`` means 5 dcd trajectory and 200 ns simulation will be done.

```bash
elif [ "$todo" == "submitMD" ]; then
  submitMD gpu 1 5
```

Finally, you can execute the shell script by

```bash
sbatch ./common/run_main.sh
```
The dcd files will be outputted to ``./4zqk/traj``.