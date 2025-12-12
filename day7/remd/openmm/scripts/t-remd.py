import mpiplus
rank = mpiplus.get_mpicomm().rank
n_proc = mpiplus.get_mpicomm().size

from openmm.app import CharmmPsfFile, CharmmParameterSet, CharmmCrdFile
from openmm.app import forcefield as ff
from openmm.app.dcdfile import DCDFile
from openmm import XmlSerializer
import openmm.unit as u
import openmm as mm

import numpy as np
np.set_printoptions(precision=3, linewidth=160)

from remd.openmm.scripts.REMD import *

import os, copy, typing, yaml
import logging
logging.basicConfig(filename='process%d.log'%(rank), level=logging.DEBUG)
logging.getLogger('MDAnalysis').setLevel(logging.WARNING)
logging.getLogger('mpiplus').setLevel(logging.WARNING)

logger = logging.getLogger(__name__)

def exp_temp(T_min: float, T_max: float, s: float) -> float:
    r""" Calculate exponential temperature scaling.

    Args:
        T_min (float): minimum temperature.
        T_max (float): maximum temperature.
        s (float): scaling factor between 0 and 1.

    Returns:
        float: scaled temperature.
    """
    return T_min + (T_max - T_min) * (np.exp(s) - 1.0) / (np.e - 1.0)

def read_box(psf: CharmmPsfFile, filename: str) -> CharmmPsfFile:
    r""" Read box dimensions from a PSF file."""
    xsize, ysize, zsize, ang = 0, 0, 0, 0
    with open(filename) as f:
        line = f.readline()
        while line:
            segments = line.split()
            if segments[0] == 'SET':
                term = segments[1]
                if   term == 'XSIZ': xsize = float(segments[2]) * u.angstrom
                elif term == 'YSIZ': ysize = float(segments[2]) * u.angstrom
                elif term == 'ZSIZ': zsize = float(segments[2]) * u.angstrom
                elif term == 'ABG':  ang   = float(segments[2]) * u.degrees
    psf.setBox(xsize, ysize, zsize, ang, ang, ang)

@mpiplus.on_single_node(rank=0, broadcast_result=True, sync_nodes=True)
def update_scales(scales: typing.List[float], sdiag) -> typing.List[float]:
    newscales = copy.deepcopy(scales)
    for i, s in enumerate(sdiag):
        l, r = scales[i], scales[i+1]
        if s < params['swap']['acceptable']:
            m = round((l+r)/2, 5)
            logger.debug(f'accept ratio between {l:.5f} and {r:.5f} is {s:.3f}, inserting {m:.5f}')
            newscales.append(m)

    newscales.sort()
    temp_new = [exp_temp(T_min, T_max, s) * u.kelvin for s in newscales]
    return newscales, temp_new

@mpiplus.on_single_node(rank=0, broadcast_result=True, sync_nodes=True)
def clear_folder():
    os.system('rm *.dcd')
    return 1


with open('configs.yaml') as f:
    params = yaml.load(f, Loader=yaml.FullLoader)

psf = CharmmPsfFile(params['system']['psf'])
read_box(psf, params['system']['box'])
solute_psf = CharmmPsfFile(params['system']['psf-small'])
crd = CharmmCrdFile(params['system']['crd'])
prm = CharmmParameterSet(*params['system']['prm'])

T_min = float(params['md']['min_temp'])
T_max = float(params['md']['max_temp'])
n_replicas = int(params['scale']['n_replicas'])
scales = [i / (n_replicas - 1) for i in range(n_replicas)]
temperatures = [exp_temp(T_min, T_max, s) * u.kelvin for s in scales]
pressure = params['md'].get('pressure')
pressure = float(pressure) * u.bar if pressure else None

reference_system = psf.createSystem(prm,
                                    nonbondedMethod=eval(params['speed']['nonbonded-method']),
                                    switchDistance=float(params['speed']['switch']),
                                    nonbondedCutoff=float(params['speed']['cutoff']),
                                    ewaldErrorTolerance=0.0001,
                                    constraints=ff.HBonds)

platform = mm.Platform.getPlatformByName('CUDA')
platform.setPropertyDefaultValue('DeviceIndex', str(rank))
platform.setPropertyDefaultValue('CudaPrecision', params['speed']['precision'])

reference_state = None
if 'rst' in params['system']:
    with open(params['system']['rst']) as f:
        reference_state = XmlSerializer.deserialize(f.read())

contexts = dict()
dcd_files = dict()
pr_dcd_files = dict()


def initialize(temperatures):
    clear_folder()
    for i, temperature in enumerate(temperatures):
        if not i in range(rank, 100, n_proc):
            continue

        logger.debug(f'===== building system with T = {temperature} in process {rank} =====')
        system = copy.deepcopy(reference_system)

        integrator = mm.LangevinMiddleIntegrator(temperature, 1.0/u.picosecond, 2.0*u.femtosecond)
        context = mm.Context(system, integrator, platform)

        if reference_state:
            context.setState(reference_state)
        else:
            context.setPositions(crd.positions)

        energy = context.getState(getEnergy=True).getPotentialEnergy()
        logger.debug(f'context {i}, T = {temperature}, '
                     f'INITIAL energy {energy.value_in_unit(u.kilocalories_per_mole)} kcal/mol')

        mm.LocalEnergyMinimizer.minimize(context, 1, 2000)
        energy = context.getState(getEnergy=True).getPotentialEnergy()
        logger.debug(f'context {i}, T = {temperature}, '
                     f'MINIMIZED energy {energy.value_in_unit(u.kilocalories_per_mole)} kcal/mol')

        context.getIntegrator().step(500)
        energy = context.getState(getEnergy=True).getPotentialEnergy()
        logger.debug(f'context {i}, T = {temperature}, '
                     f'PRE-EQUILIBRATED energy {energy.value_in_unit(u.kilocalories_per_mole)} kcal/mol')

        contexts[i] = context
        dcd_files[i] = (DCDFile(open(f'context{i}.dcd', 'wb'),
                                psf.topology, 2.0*u.femtosecond),
                        np.arange(len(psf.atom_list)), 10)
        pr_dcd_files[i] = (DCDFile(open(f'only-context{i}.dcd', 'wb'),
                                   solute_psf.topology, 2.0*u.femtosecond),
                           np.arange(len(solute_psf.atom_list)), 1)

    return REMD(contexts, len(scales), temperature=temperatures, pressure=pressure,
                dcds=[dcd_files, pr_dcd_files], ignore_velocity=False,
                swap_scheme=params['swap']['pattern'])

for i in range(10):
    logger.debug(f'initialize task with {temperatures} K')
    task = initialize(temperatures)
    task.n_step = params['md']['steps-equilibration']
    neighbor_prob = task.equilibrate(params['md']['iterations-equilibration'])
    logger.debug(f'subdiagonal is {neighbor_prob}')

    newscales, new_temp = update_scales(scales, neighbor_prob)
    if len(newscales) == len(scales):
        break
    scales, temperatures = newscales, new_temp

    if i == 9:
        logger.debug('10 times not converged')
        raise Exception

task.n_step = params['md']['steps-production']
task.run(params['md']['iterations-production'])
