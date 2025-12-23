# MD_tutorial_workshop



## Getting started

Welcome to the MD Workshop, held from December 1–12, 2025, on Mondays, Tuesdays, and Fridays.
We have prepared a structured schedule of theoretical lectures and practical tutorials on MD simulations for beginners.
Each day’s materials are organized into folders such as day1, day2, and so on.
Please feel free to make full use of these materials both during the workshop and after class.

## day1
In this day1 lecture, we introduce the core theory behind molecular dynamics simulations, including force fields, motion integration, and long-range interactions. We also discuss sampling in different ensembles and the connection to thermodynamic properties. To provide a broader perspective, we briefly touch on enhanced sampling and free-energy methods. Our goal is to equip you with the essential theoretical background before moving on to hands-on MD setup and analysis in the following sessions.

- Here is the link to the PPT for day 1: https://gitlab.wias.xyz/xuyou/md_tutorial_workshop/-/blob/main/day1/MDintro_lab-tutorial.pdf?ref_type=heads

## day2-day7
From day2 to day7, all the CHARMM input files and OpenMM input files are in the ``common`` folder. The example input PDB files are in the ``input`` folder of every ``day`` folder. In addition, the CHARMM scripts are in the ``scripts`` folder and pleae remember to add the path such as:

```bash
vi ~/.bashrc
export CHM_INP=/home/baojl/projects/md_tutorial_workshop/scripts/charmm  
source ~/.bashrc
```
Remember to change the path of ``forcefields.str`` in the ``common`` folder that ``set toppar /u/xuyou/toppar/`` to where you store the CHARMM force fields.


Please refer the ``README.md``  in every ``day`` folder for instruction how to do set up, running simulation analyzing trajectories and so on. 

- **Day 2 (Dr. You Xu)**  
  How to use CHARMM to do setup(build, solvation, minimization)

- **Day 4 (Dr. You Xu)**  
  How to use CHARMM force fields running simulations on OpenMM

- **Day 5 (Dr. You Xu)**  
  Trajectory analysis using CHARMM and MDAnalysis

- **Day 6 (Jiaolong Bao)**  
  DSSR-based analysis for nucleic-acid MD trajectories and structural characterization

- **Day 3 (Dr. Ye Ding)**  
  Advanced MD simulations with OpenMM plugins

- **Day 7 (Dr. Xiaoli Lu / Runtong Qian)**  
  Metadynamics and Replica Exchange Molecular Dynamics (REMD), two major enhanced sampling techniques


If you have questions, please don't hesitate to ask help to Dr. You Xu or other contributors.

### Contributors:
- Dr. You Xu
- Dr. Xiaoli Lu
- Dr. Jinfeng Chen
- Dr. Ye Ding
- Runtong Qian
- Jiaolong Bao



