# MD workshop installation links

## Miniforge 
- Please install Miniforge to manage your environments using conda or mamba.
```bash
wget "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh
source ~/.bashrc
conda --version # test conda
mamba --version # test mamba
```
## Simulation packages
### OpenMM
- OpenMM is a MD engine for biomolecular simulation and is able to run on GPUs.
- https://docs.openmm.org/8.0.0/userguide/application/01_getting_started.html
  ```bash
  conda create -n openmm # cerate an enviroment
  conda activate openmm # activate your environment
  conda install -c conda-forge openmm # Install openmm from conda-forge
  conda install -c conda-forge openmm cudatoolkit=10.0 # Or you can request a version that is compiled for a specific CUDA version
  python -m openmm.testInstallation # Verify your installation
  ```
- later in this MD workshop, you can install the relevent MD library such as MDanalysis, propka, matplotlib in this environment.

### MDAnalysis Pdb2pqr Propka Openbabel Biopython
- ``MDAnalysis`` is a widely used Python library for analyzing trajectories from molecular dynamics (MD) simulations and handling various biomolecular structure formats.
- ``pdb2pqr`` automates many of the common tasks of preparing structures for continuum solvation calculations as well as many other types of biomolecular structure modeling, analysis, and simulation. 
- ``PROPKA 3`` predicts the pKa values of ionizable groups in proteins and protein-ligand complexes based on the 3D structure.
- ``OpenBabel`` is a chemistry toolbox used to convert, analyze, and handle molecular structure data.
- ``Biopython`` provides tools to work with biological data, especially sequences, structures, alignments, and databases.
- Install these packages through conda.
```bash
  conda install -c conda-forge mdanalysis 
  conda install pdb2pqr
  conda install propka
  conda install biopython
  sudo apt install openbabel
  ```

### CHARMM
- We use CHARMM here to do system setup and trajectory analysis.
- https://wiki.wias.xyz/doku.php?id=charmm

## Molecular visualization softwares
### PyMOL
- PyMOL is a widely-used molecular visualization and analysis software in structural biology and computational chemistry. It helps researchers see and analyze the 3D structures of biomolecules such as proteins, nucleic acids, ligands, and complexes.
-  Download Pymol from https://www.pymol.org/
- Load the licence file from the `Day2` directory after installation for full functionality.

### VMD
- VMD is mostly used for visualizing molecular structures and trajectories.
- https://www.ks.uiuc.edu/Development/Download/download.cgi?PackageName=VMD

### MOE
- It is a commercial softeware for drug design.
- https://wiki.wias.xyz/doku.php?id=moe

## Remote terminal and IDE
### MobaXterm 
- MobaXterm is a popular remote computing toolbox for Windows. It provides a single application that includes many tools used to connect and work with remote servers.
- https://mobaxterm.mobatek.net/download-home-edition.html
- Download the portable edition would be fine.

### VScode
- Visual Studio Code (VS Code) is a highly customizable code editor and you also can use the terminal in VScode to ssh to your server under University WIFI.
- https://code.visualstudio.com/