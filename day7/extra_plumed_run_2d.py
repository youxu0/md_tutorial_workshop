"""
python openmm_run.py pdb 0 9 
This program is OpenMM running scripts written in python.
"""

from simtk import openmm as omm
from simtk.unit import *
from simtk.openmm import app

from sys import stdout, exit, stderr
from subprocess import call
from mdtraj.reporters import DCDReporter

import MDAnalysis
import openmmplumed
import argparse
import sys
import os

# Load parameters
pdb=sys.argv[1]
start=int(sys.argv[2]) # the number to run
stop=int(sys.argv[3]) # the number to stop
print(pdb,start,stop)
temp=310  
pressure=1.0

inPath='../input/'
mdPath='../output/'+pdb+'/'
outPath='../metad_output/'+pdb+'-2d/'

if not os.path.exists(outPath):
    os.makedirs(outPath)

psf = app.CharmmPsfFile(inPath+pdb+'_step5_charmm2omm.psf')
boxsize = 8.2  # boxsize in nanometer (87 angstrom)
zboxsize = 10.2
psf.setBox(boxsize*nanometer,boxsize*nanometer,zboxsize*nanometer)
crd = app.CharmmCrdFile(inPath+pdb+'_step5_charmm2omm.crd')
psf_file = inPath+pdb+'_step5_charmm2omm.psf'
crd_file = inPath+pdb+'_step5_charmm2omm.crd'
u = MDAnalysis.Universe(psf_file, crd_file)
pro = u.select_atoms("segid A or segid B or segid C or segid D")

# Load the parameter set.
lib = '/u/lab/param/toppar_c36_jul17/' # Also under /u/lab/param/toppar_c36_jul17
mylib='/home/luxl/static_file/toppar/'
params = app.CharmmParameterSet(mylib+'top_all36_prot.rtf', mylib+'par_all36m_prot.prm', mylib+'top_all36_lipid.rtf', mylib+'par_all36_lipid.prm', mylib+'toppar_water_ions.str',mylib+'top_all36_cgenff.rtf',mylib+'par_all36_cgenff.prm',mylib+'ligand/bad.str',mylib+'ligand/tca.str')

# Set platform
platform = omm.Platform.getPlatformByName('CUDA')
prop = dict(CudaPrecision='mixed')

nprint = 10000
nsavcrd = 5000
nstep = 50000000 # 100ns for each run (when run >=6,  run < 6 is for eq)

# Build system
integrator = omm.VerletIntegrator(0.002*picoseconds)
system = psf.createSystem(params, nonbondedMethod=app.PME, nonbondedCutoff=1.2*nanometer, ewaldErrorTolerance = 0.0005, constraints=app.HBonds)
system.addForce(omm.AndersenThermostat(temp*kelvin, 1/picosecond)) # thermostat: T and collision frequency
system.addForce(omm.MonteCarloMembraneBarostat(pressure*bar, 0*bar*nanometer, temp*kelvin, omm.MonteCarloMembraneBarostat.XYIsotropic, omm.MonteCarloMembraneBarostat.ZFree, 100))

# select ligand and protein
h_lig = u.select_atoms("segid B and (name S or name O5 or name O6 or name O7 or name C26)")
t_lig = u.select_atoms("segid B and (name C1 or name C2 or name C3 or name C4 or name C5 or name C6 or name C7 or name C8 or name C9 or name C10 or name C11 or name C12 or name C13 or name C14 or name C17 or name C19 or name C20)")
lig = u.select_atoms("segid B and not name H*")
h_lig_str = ",".join([str(i+1) for i in h_lig.ids])
t_lig_str = ",".join([str(i+1) for i in t_lig.ids])
lig_str = ",".join([str(i+1) for i in lig.ids])

pro_in = u.select_atoms("segid A and ((resid 98:106) or (resid 257:263)) and name CA")
pro_in_str = ",".join([str(i+1) for i in pro_in.ids])

# select the membrane 
mem_top  = u.select_atoms("resname POPC and name P and resid 1:80")
mem_top_str = ",".join([str(i+1) for i in mem_top.ids])

mem_bot  = u.select_atoms("resname POPC and name P and resid 81:165")
mem_bot_str = ",".join([str(i+1) for i in mem_bot.ids])

# script for metadynamics
script = """
UNITS LENGTH=nm TIME=ps  ENERGY=kj/mol
a: FIXEDATOM AT=0,0,0 
b: FIXEDATOM AT=0,0,1 
mem_top: COM ATOMS={}
mem_bot: COM ATOMS={}
mem_top_p: POSITION ATOM=mem_top NOPBC
mem_bot_p: POSITION ATOM=mem_bot NOPBC

h_lig: COM ATOMS={}
t_lig: COM ATOMS={}
lig: COM ATOMS={}
pro: COM ATOMS={}
h_lig_p: POSITION ATOM=h_lig NOPBC
t_lig_p: POSITION ATOM=t_lig NOPBC
lig_p: POSITION ATOM=lig NOPBC
pro_p: POSITION ATOM=pro NOPBC
lig_angle: ANGLE ATOMS=a,b,h_lig,t_lig

p_m_9: CENTER ATOMS=4389,4410,4427,4446
p_m_6: CENTER ATOMS=2989,3000,3011,3027
p_m_9_p: POSITION ATOM=p_m_9 NOPBC
p_m_6_p: POSITION ATOM=p_m_6 NOPBC
middle: DISTANCE ATOMS=p_m_9,p_m_6

p_ex_8: CENTER ATOMS=4047,4061,4080,4099
p_ex_1: CENTER ATOMS=213,232,242,261
p_ex_8_p: POSITION ATOM=p_ex_8 NOPBC
p_ex_1_p: POSITION ATOM=p_ex_1 NOPBC
extra: DISTANCE ATOMS=p_ex_8,p_ex_1

p_in_6: CENTER ATOMS=2668,2694,2706,2723
p_in_9: CENTER ATOMS=4656,4680,4691,4712
p_in_6_p: POSITION ATOM=p_in_6 NOPBC
p_in_9_p: POSITION ATOM=p_in_9 NOPBC
intra: DISTANCE ATOMS=p_in_6,p_in_9

rmsd_ex: RMSD REFERENCE=extra.pdb TYPE=OPTIMAL
rmsd_mid: RMSD REFERENCE=middle.pdb TYPE=OPTIMAL
rmsd_in: RMSD REFERENCE=intra.pdb TYPE=OPTIMAL

h_lig_z: MATHEVAL ARG=mem_top_p.z,mem_bot_p.z,h_lig_p.z var=mtz,mbz,lz FUNC=lz-0.5*(mtz+mbz) PERIODIC=NO
t_lig_z: MATHEVAL ARG=mem_top_p.z,mem_bot_p.z,t_lig_p.z var=mtz,mbz,lz FUNC=lz-0.5*(mtz+mbz) PERIODIC=NO
lig_z: MATHEVAL ARG=mem_top_p.z,mem_bot_p.z,lig_p.z var=mtz,mbz,lz FUNC=lz-0.5*(mtz+mbz) PERIODIC=NO
lig_xy: MATHEVAL ARG=pro_p.x,pro_p.y,lig_p.x,lig_p.y var=px,py,lx,ly FUNC=sqrt((lx-px)*(lx-px)+(ly-py)*(ly-py)) PERIODIC=NO
lig_zangle: MATHEVAL ARG=lig_angle var=zangle FUNC=zangle*57.296 PERIODIC=NO

metad: METAD ARG=h_lig_z,lig_zangle SIGMA=0.1,4 HEIGHT=5 PACE=5000 BIASFACTOR=50 TEMP=310 GRID_min=-5.0,0 GRID_max=5.0,180 GRID_bin=1000,1000 FILE={}/HILLS

ligz_uwall: UPPER_WALLS ARG=t_lig_z AT=1.5 KAPPA=20000.0 EXP=2 EPS=1 OFFSET=0
ligz_lwall: LOWER_WALLS ARG=t_lig_z AT=-1.5 KAPPA=20000.0 EXP=2 EPS=1 OFFSET=0
ligxy_uwall: UPPER_WALLS ARG=lig_xy AT=1.2 KAPPA=20000.0 EXP=2 EPS=1 OFFSET=0
rmsd_ex_uwall: UPPER_WALLS ARG=rmsd_ex AT=1.0 KAPPA=200000.0 EXP=2 EPS=1 OFFSET=0
rmsd_in_uwall: UPPER_WALLS ARG=rmsd_in AT=1.0 KAPPA=200000.0 EXP=2 EPS=1 OFFSET=0
rmsd_mid_uwall: UPPER_WALLS ARG=rmsd_mid AT=1.0 KAPPA=200000.0 EXP=2 EPS=1 OFFSET=0

PRINT ARG=metad.bias STRIDE=5000 FILE={}/BIAS
PRINT ARG=h_lig_z,lig_zangle,middle STRIDE=5000  FILE={}/COLVAR
PRINT ARG=h_lig_z,lig_zangle,t_lig_z,lig_z,lig_xy STRIDE=5000  FILE={}/lig_pos
PRINT ARG=extra,middle,intra,rmsd_ex,rmsd_mid,rmsd_in STRIDE=5000  FILE={}/pro_state
""".format(mem_top_str,mem_bot_str,h_lig_str,t_lig_str,lig_str,pro_in_str,outPath,outPath,outPath,outPath,outPath)

system.addForce(openmmplumed.PlumedForce(script))


# Build simulation context
simulation = app.Simulation(psf.topology, system, integrator, platform, prop)
simulation.context.setPositions(crd.positions)

# Run
for ii in range(start,stop+1):
    restart=str(ii-1)
    with open(mdPath+pdb+'.'+restart+'.chk', 'rb') as f:
    #with open(outPath+pdb+'.'+restart+'.chk', 'rb') as f:
        simulation.context.loadCheckpoint(f.read())
    simulation.reporters.append(app.StateDataReporter(outPath+pdb+'.'+str(ii)+'.out', nprint, step=True, time=True, kineticEnergy=True, potentialEnergy=True, totalEnergy=True, temperature=True, volume=True, speed=True))

    dcd=app.DCDReporter(outPath+pdb+'.system.'+str(ii)+'.dcd', 500000)
    simulation.reporters.append(dcd) # "reporters" aka. write out

    pro_dcd=DCDReporter(outPath+pdb+'.'+str(ii)+'.dcd', nsavcrd, pro.ids)
    simulation.reporters.append(pro_dcd) # "reporters" aka. write out

    simulation.step(nstep) # run 100ns production
    simulation.reporters.pop()
    simulation.reporters.pop()

    # write restart file
    state = simulation.context.getState( getPositions=True, getVelocities=True )
    with open(outPath+pdb+'.'+str(ii)+'.rst', 'w') as f:
        f.write(omm.XmlSerializer.serialize(state))
    with open(outPath+pdb+'.'+str(ii)+'.chk', 'wb') as f:
        f.write(simulation.context.createCheckpoint())
