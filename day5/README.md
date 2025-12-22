# Analysis of Trajectory
## Introduction
If your simulation is finished properly, please rsync the dcd files in the ``traj`` to your local workstation. 

## Explanantion to scripts
In the ``run_main.sh``, please set ``todo=analys`` and remember to correspond the ``nstep`` and ``nstdcd`` to your ``production.py`` setting. 

```bash
elif [ "$todo" == "analys" ]; then
  dcd2pdb gettraj 1 2 $nstep $nstdcd
#   analysis dipole
#   analysis n1n3
#   analysis rmsf
```
- The first step is ``dcd2pdb gettraj`` and its main function is to merge the chosen range of dcd files to a single dcd file by calling ``dcd2pdb.inp``. Here, ``1 2`` means you are going to merge ``4zqk_cubi_1.dcd`` and ``4zqk_cubi_2.dcd``. The water box will be removed and the target will be recentred. After merging, you can use ``vmd`` to view the movie by loading the topology and dcd file at the same time. 

- Besides, Root-Mean-Square-Deviation(RMSD) and Radius of Gyration (RG) will be calculated in terms of every segment. The results will be outputed to ``stat`` folder such as ``rmsd_4zqk_proa.dat`` and ``gyra_4zqk_proa.dat``.

- If you uncomment ``analysis rmsf``, CHARMM will call ``analysis.inp`` to calculate Root-Mean-Square-flucation in terms of every segment. ``analysis n1n3`` and ``analysis dipole`` is to give the stability of basepair and dipole but it is still under development.

The way to execute is the same :
```bash
./run_main.sh
```

### Debugging
If you encounter difficulty on merging the dcd files, the production dcd file indicates that it does not count from number 0 step but count from equilibration number of steps. You can try to uncomment the following in the ``run_main.sh`` of ``dcd2pdb`` module:
```bash
#  ((nframe=$nstep/$nstdcd))
#  for i in `seq $2 $3`; do
#    ((prestep=$nstep*(i-1)))
#    sed "s/prestep/$prestep/; s/nstep/$nstep/; s/nstdcd/$nstdcd/; s/nframe/$nframe/" $CHM_INP/headdcd.txt > headdcd.txt
#    loaddcd $wkdir/traj/${name}_${solv}_$i.dcd < headdcd.txt
#  done
```
Then, execute the ``run_main.sh`` again to see if it is merged properly.