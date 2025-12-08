# Day4: System Setup and Equilibration

## 重要的的事情说三遍：
**不要在zimei主节点运行计算程序，更禁止ssh到计算节点运行**
**不要在zimei主节点运行计算程序，更禁止ssh到计算节点运行**
**不要在zimei主节点运行计算程序，更禁止ssh到计算节点运行**

用`git pull`更新培训过的文件。后期我还会不定期更新和整理这些文件


## corrections
site-packages/pdb2pqr/config.py: adjusted repair limit from 0.1 to 0.2
if you have unrecogized "water" word when running MDAnalysis, change 'water' to 'resname HOH'

## Double check the structure
-PDB structure / experimental starting structure
-the structure after complex washer 
-CHARMM minimized in vacuum
-after solvation, before submitted to equilibration...production