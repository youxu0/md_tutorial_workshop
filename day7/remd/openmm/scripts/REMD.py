import mpiplus
rank = mpiplus.get_mpicomm().rank

import typing
import numpy as np
import openmm as mm
import openmm.unit as u
from itertools import permutations

import logging
logging.basicConfig(filename='process%d.log'%(rank), level=logging.DEBUG)
logger = logging.getLogger(__name__)

class REMD:
    def __init__(self, 
                 contexts: mm.Context, 
                 n_contexts: int, 
                 n_step: int = 500, 
                 temperature=None, 
                 pressure=None, 
                 dcds=[], 
                 ignore_velocity: bool = True,
                 swap_scheme: typing.Literal['all', 'neighbor'] = 'neighbor'):
        
        self.contexts = contexts
        self.n_contexts = n_contexts
        self.positions = [None] * n_contexts
        self.box_vectors = [None] * n_contexts
        self.box_volumes = [0.0] * n_contexts
        self.velocities = [None] * n_contexts
        self.temperature = temperature
        self.pressure = pressure
        if isinstance(temperature, (int, float)):
            self.beta = 1.0/(u.BOLTZMANN_CONSTANT_kB * temperature)
        self.n_step = n_step
        self.context2position = {k : k for k in range(self.n_contexts)}
        self.dcds = dcds
        self.ignore_velocity = ignore_velocity
        self.swap_scheme = swap_scheme
        if self.swap_scheme == 'swapall':
            self.all_pairs = list(permutations(range(n_contexts), 2))
            self.n_attempts = n_contexts ** 3
            self.n_allpairs = len(self.all_pairs)
        self.trial_matrix = np.zeros((n_contexts, n_contexts), dtype=int)
        self.accept_matrix = np.zeros((n_contexts, n_contexts), dtype=int)

    def equilibrate(self, n_iterations):                                        
        for i in range(n_iterations):                                           
            logger.debug(f'####################******************** equlibration iteration {i} *******************####################')
            self.update_state(mpiplus.distribute(self.propagate_context, range(self.n_contexts)))
            if i > n_iterations/4:                                              
                self.energy_matrix = mpiplus.distribute(self.compute_energy, range(self.n_contexts))
                self.context2position = self.swap()                             
                mpiplus.distribute(self.apply_swap, range(self.n_contexts))        
                                                                                
        return self.mixing_analysis()

    def run(self, n_iteration):
        self.trial_matrix.fill(0)
        self.accept_matrix.fill(0)
        for iteration in range(n_iteration):
            logger.debug(f'####################******************** iteration {iteration} ********************####################')
            self.update_state(mpiplus.distribute(self.propagate_context, range(self.n_contexts)))
            self.write_dcd(iteration)
            self.energy_matrix = mpiplus.distribute(self.compute_energy, range(self.n_contexts))
            self.context2position = self.swap()
            if self.swap_scheme == 'neighbor':
                logger.debug('context to position is')
                logger.debug(f'{self.context2position}')
            mpiplus.distribute(self.apply_swap, range(self.n_contexts))
            self.write_walk(iteration)

            if iteration % 1000 == 0:
                neighbor_prob = self.mixing_analysis()
                logger.debug(f'Neighbor exchange prob is: ')
                for i in range(self.n_contexts - 1):
                    logger.debug(f'{i:>3d}-{i+1:<3d} : {neighbor_prob[i]:>.4f}')

        self.save_checkpoint()

    def update_state(self, results):
        for i, result in enumerate(results):
            j = self.context2position[i]
            self.positions[j] = result[0]
            self.box_vectors[j] = result[1]
            self.box_volumes[j] = result[2]
            if not self.ignore_velocity:
                self.velocities[j] = result[3]

    def propagate_context(self, context_id):
        context = self.contexts[context_id]
        context.getIntegrator().step(self.n_step)
        if self.ignore_velocity:
            state = context.getState(getPositions=True)
            return (state.getPositions(asNumpy=True), 
                    state.getPeriodicBoxVectors(asNumpy=True), 
                    state.getPeriodicBoxVolume())
        else:
            state = context.getState(getPositions=True, getVelocities=True)
            return (state.getPositions(asNumpy=True), 
                    state.getPeriodicBoxVectors(asNumpy=True), 
                    state.getPeriodicBoxVolume(), 
                    state.getVelocities(asNumpy=True))

    def compute_energy(self, context_id):
        context = self.contexts[context_id]
        position_cached = self.positions[self.context2position[context_id]]
        box_vector_cached = self.box_vectors[self.context2position[context_id]]

        reduced_potentials = np.zeros(self.n_contexts)
        for i in range(self.n_contexts):
            position, box_vector, box_volume = self.positions[i], self.box_vectors[i], self.box_volumes[i]
            context.setPositions(position)
            context.setPeriodicBoxVectors(*box_vector)
            reduced_potential = context.getState(getEnergy=True).getPotentialEnergy()/u.AVOGADRO_CONSTANT_NA
            if self.pressure:
                reduced_potential += self.pressure * box_volume
            if isinstance(self.temperature, typing.List[float]):
                reduced_potential *= 1.0/(u.BOLTZMANN_CONSTANT_kB * self.temperature[i])
            else:
                reduced_potential *= self.beta
            reduced_potentials[i] = reduced_potential

        context.setPositions(position_cached)
        context.setPeriodicBoxVectors(*box_vector_cached)
        return reduced_potentials

    @mpiplus.on_single_node(0, broadcast_result=True)
    def swap(self):
        if self.swap_scheme == 'all':
            sampled_pairs = np.random.choice(self.n_allpairs, self.n_attempts)
            log_details = True
            log_moment = int(self.n_attempts / 3)
            for k, pair in enumerate(sampled_pairs):
                i, j = self.all_pairs[pair]
                if k % log_moment == 0:
                    log_details = True
                if not (i and j) and log_details:
                    # every 1/3 interval, log the details of the 1st attempt involving state 0
                    self.attemp_swap(i, j, log_details)
                    log_details = False
                else:
                    self.attemp_swap(i, j, log_details)
        else:
            offset = np.random.randint(2)
            for i in range(offset, self.n_contexts - 1, 2):
                j = i + 1
                self.attemp_swap(i, j)

        return self.context2position

    def attemp_swap(self, i, j, details=False):
        self.trial_matrix[i, j] += 1
        self.trial_matrix[j, i] += 1

        position_i = self.context2position[i]
        position_j = self.context2position[j]

        energy_ii = self.energy_matrix[i][position_i]
        energy_jj = self.energy_matrix[j][position_j]
        energy_ij = self.energy_matrix[i][position_j]
        energy_ji = self.energy_matrix[j][position_i]
        log_p_accept = - (energy_ij + energy_ji) + energy_ii + energy_jj

        if log_p_accept >= 0.0 or np.random.rand() < np.exp(log_p_accept):
            if self.swap_scheme == 'neighbor' or details:
                logger.debug(f'swapping the coordinates of context{i} and context{j} successed, '
                             f'gap = {log_p_accept:>.4f}')
            self.context2position[i] = position_j
            self.context2position[j] = position_i
            self.accept_matrix[i, j] += 1
            self.accept_matrix[j, i] += 1
        else:
            if self.swap_scheme == 'neighbor' or details:
                logger.debug(f'swapping the coordinates of context{i} and context{j}    failed, '
                             f'gap = {log_p_accept:>.4f}')

    def apply_swap(self, context_id):
        context = self.contexts[context_id]
        context.setPositions(self.positions[self.context2position[context_id]])
        context.setPeriodicBoxVectors(*(self.box_vectors[self.context2position[context_id]]))
        if not self.ignore_velocity:
            context.setVelocities(self.velocities[self.context2position[context_id]])

    @mpiplus.on_single_node(rank=0, broadcast_result=True, sync_nodes=True)
    def mixing_analysis(self):
        prob_matrix = np.divide(self.accept_matrix, 
                                self.trial_matrix, 
                                out  =np.zeros((self.n_contexts, self.n_contexts), dtype=float), 
                                where=self.trial_matrix != 0)
        np.savetxt(f'trial.txt', self.trial_matrix, fmt='%6d')
        np.savetxt('accept.txt', self.accept_matrix, fmt='%6d')
        np.savetxt('prob.txt', prob_matrix, fmt='%3f')

        return np.diagonal(prob_matrix, offset=-1)


    def write_dcd(self, iteration):
        for dcd in self.dcds:
            for context_id, fields in dcd.items():
                file, subset, freq = fields
                if iteration % freq == 0:
                    state = self.contexts[context_id].getState(getPositions=True)
                    positions = state.getPositions(asNumpy=True)
                    if subset:
                        positions = positions[subset]
                    file.writeModel(positions, periodicBoxVectors=state.getPeriodicBoxVectors())

    def save_checkpoint(self):
        for context_id, context in self.contexts.items():
            file = open(f'checkpoint{context_id}', 'wb')
            file.write(context.createCheckpoint())
            file.close()

    @mpiplus.on_single_node(0, broadcast_result=True)
    def write_walk(self, iteration):
        with open('walk', 'a+') as file:
            position2context = {v: k for k, v in self.context2position.items()}
            info = '%6d'%iteration
            for x in range(self.n_contexts):
                info += '%3d'%position2context[x]
            file.write('%s\n'%info)

    def write_energy(self, iteration):
        with open(f'{iteration}_process{rank}.txx', 'w') as file:
            for i, results in enumerate(self.energy_matrix):
                file.write(f'context{i} {results[0]} {results[1]} {results[2]}\n')

            for i, coors in enumerate(self.positions):
                file.write(f'positions{i} {coors[0].x} {coors[0].y} {coors[0].z}\n')