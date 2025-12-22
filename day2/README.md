# Using CHARMM to do system setup
## Introduction
In this readme, step by step tutorials will instruct you how to do setup, preparing fined structures with solvation for later MD simulation. You should follow the ``installation.md`` to install the neccessary softwares or libraries and refer to ``workflow.ipynb`` for structural process of setup and the link for recording given by Dr. You Xu is in this notebook.

## Explanation to scripts
For a example, we are going to do setup for ``./inputs/4zqk.pdb``. First step is to mkdir correct folders hierarchy. It is recommended to use the PDB ID to name the folder. 

```bash
mkdir ~/md_simulation
cd md_simulation
mkdir 4zpk common
mkdir 4zpk/exp
cp ~/md_tutorial_workshop/day2/inputs/4zqk.pdb ./4zpk/exp
cp  ~/md_tutorial_workshop/common/* ./common
```
The hierachy of folders has been constructed and then we are going to use ``wash_complex_general.py`` to convert the standard PDB file to CHARMM readable format, define the disulfur bond for cystein, remove water and ions (monovalent).

```bash
vi ./common/wash_complex_general.py
```
User should pay attention to the ``user-defined variables`` block:

```bash
pdbs = {'4zqk': []} # Put the PDB ID named folder inside ‘’ and if ligands in []
path = '/home/baojl/md_simulation' # Put the working directory here 
has_wat=False # Set True if there is crytallized water or water associated with divalent ions
has_ion2=False # Set True if divalent ions exist 
offsets = {} #{'PROA': 17, 'PROB': 32}
```
Before you run this python script, please ``conda activate `` the prepared environment. Next step is to run this script:

```bash
python ./common/wash_complex_general.py
```
Now, you will obtain the CHARMM format converted PDB in the ``./4zpk/mdstarting``. Then, we are going to do the setup procedure including ``Build`` , ``Solvation`` and ``Minimization`` one by one. You need to set``pdb=`4zqk`` and  ``todo=setup`` at very beginnning in the ``./common/run_main.sh``. In the run_main.sh file:
```bash
if [ "$todo" == "setup" ]; then
  setup build
  # setup solv # uncomment it until you have checked the structure ``./4zqk/4zqk.pdb`` after build is correct 
  # setup mini # uncomment it until you have checked the structure ``./4zqk/4zqk.pdb`` after build is correct
```
Basically, ``setup.inp`` is the CHARMM setup input file and call the force field list in the ``forcefields.str``. Remember to change the path in the ``forcefields.str`` that ``set toppar /u/xuyou/toppar/`` to where you store the CHARMM force fields.

```bash
./common/run_main.sh
```
The setup process may takes sometime. After it finished, you should check the ``4zqk_cubi.pdb`` if it is properly solvated and structure is properly minimized.

PS: The corrections mentioned in the ``day4/notes.md`` about change ``REPAIR_LIMIT = 0.1 ->0.2`` in the ``/home/xu/miniforge3/envs/openmm/lib/python3.13/site-packages/pdb2pqr/config.py`` is a temporary suggestion. We may have better way in the future.






