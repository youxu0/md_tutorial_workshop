# Using CHARMM to do system setup
## Introduction
In this readme, step by step tutorials will instruct you how to do setup, preparing fined structures with solvation for later MD simulation. You should follow the ``installation.md`` to install the neccessary softwares and libraries.

Now keep all the input script in ``common`` folder and creat a working folder with the same level to ``common``, which is usually named using after your system (e.g. the pdb name). Note, always using the lower case for path/file nomenclature will save your life.

```bash
mkdir xxxx/exp -p
cp your_pdb_file xxxx/exp
```
where xxxx is your pdb name, e.g. 4zqk.

You can follow my way to manage your directories, where in a project path, organize your core input files in ``common`` and build different systems (output files) in individual xxxx folders.

## Structural Preparation
- Remove water and ions (mono-valent)

- Patch missing loop (AlphaFold3 or CHARMM)

- Check titratable residues, especially histidine

- Define disulfur bond for cysteine

In this sections you need to handle two input files, ``wash_complex_general.py`` and ``setup.inp``.

## Wash the structure for CHARMM Reading

``wash_complex_general.py`` is the python script to wash the PDB file to prepare MD simulation starting structure for CHARMM.

- run pdb2pqr to protonate protein residues and rebuilds the protein with corrected atom records.
- detect protein, nucleic acids, ions, water, and ligands via MDAnalysis selections.
- Assign CHARMM segment IDs according to chain IDs and Rename residues and atoms according to CHARMM nomenclature and protonation states.
- Preserve dicovalent ions and water within cutoff.
- Remove execess water and monocolavent ions.

 User should pay attention to the ``user-defined variables`` block:

```bash
vi ./common/wash_complex_general.py
```
```python
pdbs = {'4zqk': []} # Put the PDB ID named folder inside ‘’ and if ligands in []
path = '/home/baojl/md_simulation' # Put the working directory here 
has_wat = False # Set True if there is crytallized water or water associated with divalent ions
has_ion2 = False # Set True if divalent ions exist
offsets = {} #{'PROA': 17, 'PROB': 32}
```


### Input
- ``exp/xxxx.pdb`` The PDB file you download from PDB Bank (experimentally solved structure).
where, xxxx is the pdb name of your input

### Output
- ``patch_xxxx.str``: CHARMM stream file. It includes the patch commands to create non-canonical protonated residues, including disulfur bond, metal coordinator, hisitidines and other titratable cases. You could define more such commands after it is generated if your situation was not recognized by ``wash_complex_general.py`` .
- ``seg_info_xxxx.str``: CHARMM stream file. The information of segments on which how CHARMM setups the system (read by ``setup.inp``) and how CHARMM manipulate the trajectories (read by ``dcd2pdb.inp``).
- ``mdstarting/xxxx.pdb`` the generated structure, CHARMM -readable PDB file.
- ``tmp`` will be generated as a temporary folder to store the pdb2pqr generated files.

## CHARMM setup input
``setup.inp`` CHARMM script is to setup the complex system for MDS simulation and lines by lines explanation will be given below.

### General setting
Firstly, ``setup.inp`` will load the all the standard force fields. User could also stream other non-standard force field below this line, like ligands toppar file.
```bash
stream forcefields.str
```

The following variables will be used in subsequent steps and users usually do NOT need to change them.
```bash
set solv cubi
set psfname @name_@solv
set boxname box_@name
set abg 90.
set ipot 0
set ionconc 0.15
```

### Build System
This section initializes the system build stage of the CHARMM workflow.
Starting from an input PDB structure, it prepares the information required to construct a complete molecular system, including coordinate loading, segment definitions, and topological setup.

Specifically, this part:

- Reads the starting atomic coordinates from a PDB file

- Specifies the coordinate format for subsequent CHARMM operations

- Loads segment metadata (e.g. chain IDs, segment names, terminal patches) that will later be used to generate PSF topology files
```bash
if todo eq build then

!!! Section 1: Buildup System

  open unit 21 read form name @wkdir/mdstarting/@name.pdb
  set form pdb ! card or pdb
  
  stream @wkdir/seg_info_@name.str
```
This block loops over all segments defined in ``seg_info_@name.str``.
In each iteration, segment-specific variables (segment name, chain ID, and terminal patches) are assigned and passed to a generic sequence-reading script, which generates the PSF for the current segment. The loop continues until all segments have been processed, ensuring that each molecular component in the system is properly defined at the topological level.
```bash
  set si 1
  label loop_segid
    set segm @segm@@si
    set segid @segid@@si
    set head @head@@si
    set tail @tail@@si
    stream $CHM_INP/read_sequ.str
    incr si
    if si le @nseg goto loop_segid
```
This step first applies system-specific chemical patches defined in ``patch_@name.str``. Then, PSF file is started to be written. ``define_domain.str`` is used to define domain (atom groups) such as backbone, sidechain, ligands and so on. ``read_coor.str`` is in charge of generating coordinates for missing atoms and adding hydrogens, lone pair. ``write_omm_restrs.str`` this script writes out atom index files required for applying restraints in OpenMM.
```bash
stream @wkdir/patch_@name.str

  label build_done
  bomlev 0
 
  write psf card name @wkdir/@name.psf
  
  stream $CHM_INP/define_domain.str
  stream $CHM_INP/read_coor.str
  
  !!! write the atom index for restraints used in OpenMM
  stream $CHM_INP/write_omm_restrs.str
```
User need to uncomment ``stream @wkdir/hard_cons-mini.str`` if missing loop need to be patched and it is typically used to stabilize the backbone and sidechains other than missing loop and prevent large, unphysical deformations during the early stages of minimization.

```bash
   !!!!!!!! <<<--User defined restrain-minimization strategy -->>>!!!!!!!!!
!  !!! special constraints before relaxing, usually for patching missing loop
!  stream @wkdir/hard_cons-mini.str

!  !!! special restraints during free minimization, usually for distance match
!  cons harm force 30. sele probb .or. nucbb end
!  stream @wkdir/soft_restraints.str
   !!!!!!! <<<--END user defined restrain-minimization  -->>>!!!!!!!!!!
```

``cons_mini_vac.str`` this script performs a vacuum energy minimization on the fully constructed and patched system. Besides, This block evaluates the root-mean-square deviation (RMSD) for each molecular segment after minimization and the computed RMSD values are appended to a running title string, which is later embedded as a comment in the output coordinate files for easy reference and validation. Finally, coordinate file ``@name.crd`` and ``@name.pdb`` will be written out. 
```bash
  stream $CHM_INP/cons_mini_vac.str
  
  set si 1
  set title RMSD:
  label loop_rmsd
    coor rms sele segi @segid@@si .and. heavy end
    format (f4.2)
    set rmsd @segid@@si ?rms
    format
    set title @title @rmsd
    incr si
    if si le @nseg goto loop_rmsd

  write coor card name @wkdir/@name.crd
  * @title 
  *
  write coor pdb name @wkdir/@name.pdb
  * @title 
  *
```
### Solvation
Solvation stage will firstly load the finalized PSF topology and the minimized coordinates generated during the build stage. After defining the domains, ``build_box.str`` this script:

- constructs the solvent box
- sets up periodic boundary conditions (PBC) around the molecular system
- adds ion 
- assigns grids for PME

```bash
if todo eq solv then

  read psf card name @wkdir/@name.psf
  read coor card name @wkdir/@name.crd
  stream $CHM_INP/define_domain.str

  stream $CHM_INP/build_box.str
```
``@boxname.str`` will be written out for later minimization and MD simulation running on OpenMM which includes the solvation type, box angle and size. In addtion, topology ``psf`` file is generated with water box and coordinate file is started to be written in both ``crd`` and ``pdb`` format without minimization.
```bash
  write title name @wkdir/@boxname.str
  * set solv @solv
  * set abg  @abg
  * set xsiz @xsiz
  * set ysiz @ysiz
  * set zsiz @zsiz

  write psf card name @wkdir/@psfname.psf
  * @psfname in @solv TIP3P of @xsiz @ysiz @zsiz
  *
  write coor card name @wkdir/@psfname.crd
  write coor pdb name @wkdir/@psfname.pdb
  ```
### Minimization
First of all, minimization stage will load the ``psf``, ``crd`` and box information which are generated in the solvation stage. After defining domains, ``read-cryst-nbonds.str`` this script:

- reads in and setup PBC setting
- sets parameters for nonbonding (PME, switch), and shake
- calculates energy using all nonbonding parameters

Then, ``cons_mini_solv.str`` will do energy minimization in solvent. Final ``crd`` and ``pdb`` file will be written out as the input for MD simulation.
```bash
if todo eq mini then

!!! Section 2: Energy Minimization

  stream @wkdir/@boxname.str
  read psf card name @wkdir/@psfname.psf
  read coor card name @wkdir/@psfname.crd

  stream $CHM_INP/define_domain.str
  stream $CHM_INP/read_cryst-nbonds.str
  stream $CHM_INP/cons_mini_solv.str
    
  write coor card name @wkdir/@psfname.crd
  * @name in @solv TIP3P of @xsiz @ysiz @zsiz
  *
  write coor pdb name @wkdir/@psfname.pdb
  * @name in @solv TIP3P of @xsiz @ysiz @zsiz
  *
```

## Example
For a example, we are going to do setup for ``./day2/inputs/4zqk.pdb``. First step is to mkdir correct folders hierarchy. It is recommended to use the PDB ID to name the folder. 

```bash
mkdir ~/md_simulation
cd md_simulation
mkdir 4zpk common
mkdir 4zpk/exp
cp ~/md_tutorial_workshop/day2/inputs/4zqk.pdb ./4zpk/exp
cp  ~/md_tutorial_workshop/common/* ./common
```
The hierachy of folders has been constructed and then we are going to use ``wash_complex_general.py`` to convert the standard PDB file to CHARMM readable format. Before you run this python script, please ``conda activate `` the prepared environment. Next step is to run this script:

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
Uncomment ``setup solve`` and ``setup mini``  until you have checked the structure after build is correct. Then, by executing the ``run_main.sh`` script:

```bash
./common/run_main.sh
```
The setup process may take sometime. After it finished, you should check the ``4zqk_cubi.pdb`` if it is properly solvated and structure is properly minimized.

PS: The corrections mentioned in the ``day4/notes.md`` about change ``REPAIR_LIMIT = 0.1 ->0.2`` in the ``/home/xu/miniforge3/envs/openmm/lib/python3.13/site-packages/pdb2pqr/config.py`` is a temporary suggestion. We may have better way in the future.

**workshop回放录制文件：https://meeting.tencent.com/crm/NQvDEjRj54**

**密码：FVO9**

Author: Jiaolong Bao







