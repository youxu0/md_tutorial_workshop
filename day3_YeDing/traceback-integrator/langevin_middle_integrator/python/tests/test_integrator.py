from OpenMMTracebackIntegrators import LangevinMiddleIntegrator
#from openmm import LangevinMiddleIntegrator
from openmm.app import AmberInpcrdFile, AmberPrmtopFile, PDBReporter, StateDataReporter, PME, HBonds
from openmm.app import Simulation
from openmm import unit, State
from sys import stdout

inpcrd = AmberInpcrdFile('input.inpcrd')
prmtop = AmberPrmtopFile('input.prmtop', periodicBoxVectors=inpcrd.boxVectors)
system = prmtop.createSystem(nonbondedMethod=PME, nonbondedCutoff=1*unit.nanometer, constraints=HBonds)
print(prmtop.topology.getNumAtoms())
integrator = LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.004*unit.picoseconds)
integrator.setNumFramesBuffered(20)

simulation = Simulation(prmtop.topology, system, integrator)
simulation.context.setPositions(inpcrd.positions)
simulation.minimizeEnergy()
simulation.reporters.append(PDBReporter('output.pdb', 1000))
simulation.reporters.append(StateDataReporter(stdout, 1000, step=True, potentialEnergy=True, temperature=True, speed=True))
simulation.step(100000)

state = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True)

positions = state.getPositions()
velocities = state.getVelocities()

positions_18 = simulation.context.getIntegrator().getCrashedFrame(18)
positions_17 = simulation.context.getIntegrator().getCrashedFrame(17)

simulation.context.getIntegrator().step_half_stepsize(1)
state = simulation.context.getState(getPositions=True, getVelocities=True, getEnergy=True)
positions_half_step = state.getPositions()
velocities = state.getVelocities()


dt = (positions_half_step[0][0] - positions[0][0])/(velocities[0][0])
print("dt", dt)
print("positions", positions[0])
print("positions_half_step", positions_half_step[0])
print(positions_18[0])
print(positions_17[0])
