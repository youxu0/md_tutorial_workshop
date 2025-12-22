# Using DSSR to analyze nuleic acid simulation trajectory

## Install DSSR
The newest version of DSSR can be requested through https://inventions.techventures.columbia.edu/technologies/DSSR-an-integrated-software--CU20391. However, you may encounter some difficulties to obtain licence. Therefore, I put the bundled ZIP file (v2.6.0) in this directory but also you can choose to install an older version (v1.9.10) which is obtained from x3dna forum and has most of functionalities.

Please see the ``dssr-basic-mannual.pdf`` for installation instruction.
Type ``x3dna-dssr -h`` to see if installed properly

## Explanation to commands
Normally, the command to do analysis on a single pdb (e.g 1r30.pdb) is such as:
```bash
x3dna-dssr -i=6zpf.pdb --more --json -o=6zpf.json
```

Actually, we could use DSSR to analyze simulation trajectoty by converting a single dcd file to multiple pdb files. Then, we can use DSSR to analyze those pdb files one by one to obtain corresponding json files to collect the structure information. Here is the command to do the convertion from dcd to pdbs:

```bash
cd input
python dcd2pdb.py ../traj/6zpf.pdb ../traj/6zpf.dcd -o ../pdb_frames
```
You need to load the topology file first (either pdb or psf) and load the trajectory file (dcd file). Then, all the frames will be outputted as pdbs into the ``pdb_frames`` folder.

Next step is to run DSSR extensively and it needs some time to be finished:
```bash
./run_dssr.sh ../pdb_frames ../all_jsons
```
Finally, use python script to extract bacbone torsion angle, basepair parameters, step basepair parameters, helical basepair geometry to give the histograms and consequent distributions figures:
```bash
python phase_angle_distribution.py --root ../all_jsons --title "sugar phase angle distribution" --output "../figure/sugar_phase_angle.pdf"
python backbone_distributions.py --root ../all_jsons --output "../figure/backbone_distribution.pdf"
python basepair_geometry.py --root ../all_jsons --skip-end-pairs 1 --bins 20 --output "../figure"
```
### SNAP
Please refer ``dssr-basic-mannual`` for the capability of SNAP which is a tool to analyze the Protein/DNA or RNA complex. Generally, the command is 
```bash
x3dna-dssr snap -i=xxxx.pdb --json -o=xxxx.json
```



