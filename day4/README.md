# Using CHARMM force fields running simulations on OpenMM
## Introduction
Hope you have setup successfully for your system using CHARMM. Next step is to run simulation on HPC or clusters. You should copy the whole ``4zqk`` folder and ``common`` fodler to HPC.

## Explanantion to scripts
Firstly, the system need to run equilibration at NVT (``equilibration1.py``, ``equilibration2.py``, ``equilibration3.py``, ``equilibration4.py`` totoally 6700000 steps for equilibration) and then run production at NPT (``production.py``). In the ``production.py``, the default number of steps ``nstep=20000000`` and time step ``dt=0.002``, So in total 40 ns for one dcd output trajectory. 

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