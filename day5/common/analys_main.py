#!/usr/bin/env python

''' 
analys_main.py
Basic tools to analyse the MD trajectory
dependencies:
MDAnalysis, numpy, pandas
You Xu, updated in Dec 2025
'''


import pickle, json
from pathlib import Path
import numpy as np
import pandas as pd
from collections import defaultdict
import MDAnalysis as mda
from MDAnalysis.analysis import rms, distances, align # hbonds
from MDAnalysis.lib.distances import calc_bonds, calc_angles, calc_dihedrals
from MDAnalysis.lib.util import convert_aa_code
import warnings
warnings.filterwarnings("ignore", category=DeprecationWarning, message=".*DCDReader.*")


def identify_interface_resids(crd: str, group1='segid PROA', group2='segid PROB', cutoff=6.0) -> dict[str, list]:
    crd = mda.Universe(crd)
    a1 = crd.select_atoms(group1)
    a2 = crd.select_atoms(group2)
    pos1 = a1.positions
    pos2 = a2.positions
    dist_mat = distances.distance_array(pos1, pos2)
    idx1, idx2 = np.where(dist_mat <= cutoff)
    resid1 = sorted({a1[i].resid for i in idx1})
    resid2 = sorted({a2[j].resid for j in idx2})
    return {group1: resid1, group2: resid2}

def identify_around_resids(crd, ref, tar='protein', cutoff=6.5) -> dict[str, list]:
    crd = mda.Universe(crd)
    core = crd.select_atoms(ref)
    env = crd.select_atoms(f'around {cutoff} group core', core=core)
    env = env.select_atoms(tar)
    env_resids = defaultdict(list)
    for r in env.residues:
        env_resids[f'segid {r.segid}'].append(r.resid)
    return env_resids

def get_select_string(rg_ids: dict[str, list|set]) -> list[str]:
    filters = []
    for segid, resids in rg_ids.items():
        resid_str = ' or resid '.join(map(str, sorted(set(resids))))
        filters.append(f"{segid} and (resid {resid_str})")
    return filters

def compute_residence_times(water_lists) -> defaultdict:
    '''
    Return continues frame of resident water 
    Args:
        water_lists: list per frame of water resids touching target
    '''
    presence = defaultdict(lambda: defaultdict(list))
    for ts, sel_at in enumerate(water_lists):
        for i, at_wl in enumerate(sel_at):
            for wid in at_wl:
                presence[i][wid].append(ts)
    residence_segments = defaultdict(list)
    for at, wlist in presence.items():
        for wid, frames in wlist.items():
            frames = sorted(frames)
            # find lengths of consecutive runs
            run_len = 1
            runs = []
            for a,b in zip(frames, frames[1:]):
                if b == a+1:
                    run_len += 1
                else:
                    runs.append(run_len)
                    run_len = 1
            runs.append(run_len)
            # convert to time if needed outside
            residence_segments[at].extend(runs)
    return residence_segments


class ComplexAnalyzer:
    def __init__(self, psf: str, dcd: str, group1='segid PROA', group2='segid PROB'):
        file_stem = Path(psf).stem
        path = Path(f'{Path(psf).parent}')
        self.u = mda.Universe(psf, dcd)
        self.crd = mda.Universe(f'{path}/{file_stem}.crd')
        self.dt = self.u.trajectory.dt
        self.g1 = self.u.select_atoms(group1)
        self.g2 = self.u.select_atoms(group2)
        self.datpath = f'{path}/stat'
        self.sumpath = f'{Path(self.datpath).parent.parent}/data'
        self.graphs = f'{Path(self.datpath).parent.parent}/graphs'
        self.resids = [np.unique(rg.select_atoms('protein').resids) for rg in (self.g1, self.g2)]
        self.segids = [np.unique(rg.select_atoms('protein').segids) for rg in (self.g1, self.g2)]
        self.residues = [list(dict.fromkeys([f'{convert_aa_code(n)}{r}' for n, r in zip(rg.select_atoms('protein').resnames, rg.select_atoms('protein').resids)])) for rg in (self.g1, self.g2)]

    def calc_rmsd(self, segids=['PROA', 'PROB'], selection='backbone', ext=''):
        align.AlignTraj(self.u, self.crd, select=selection, in_memory=True).run()
        df = pd.DataFrame()
        for segid in segids:
            rmsd_values, times = [], []
            for ts in self.u.trajectory:
                ag = self.u.select_atoms(f"{selection} and segid {segid}")
                ref = self.crd.select_atoms(f"{selection} and segid {segid}")
                rmsd = rms.rmsd(ag.positions, ref.positions)
                rmsd_values.append(rmsd)
                times.append(ts.time)
            df[f'rmsd_{segid.lower()}'] = rmsd_values
        df.index = times
        df.to_csv(f'{self.datpath}/rmsd{ext}.csv')
    
    def calc_rmsf(self, ext=''):
        ref = align.AverageStructure(self.u, ref=None, select="protein and name CA", groupselections=["protein"]).run()
        ref = ref.universe
        align.AlignTraj(self.u, ref, select="protein and name CA", in_memory=True).run()
        for i, rg in enumerate((self.g1, self.g2)):
            csvfile = f'{self.datpath}/rmsf{ext}_{self.segids[i][0].lower()}.csv'
            rmsfs = rms.RMSF(rg.select_atoms('backbone')).run()
            rmsf_bk = np.array([rmsfs.results.rmsf[rmsfs.atomgroup.resids == r].mean() for r in self.resids[i]])
            rmsfs = rms.RMSF(rg.select_atoms('not (backbone or name H*)')).run()
            rmsf_sc = np.array([rmsfs.results.rmsf[rmsfs.atomgroup.resids == r].mean() for r in self.resids[i]])
            df = pd.DataFrame({
            'resids': self.resids[i],
            'residues': self.residues[i],
            'rmsf_bk': rmsf_bk,
            'rmsf_sc': rmsf_sc})
            df.to_csv(csvfile, index=False)

    def get_time_pairwise(self, timeseries, atom1: str, atom2: str) -> np.ndarray:
        ids1 = self.g1.select_atoms(atom1).ids[0]
        ids2 = self.g2.select_atoms(atom2).ids[0]
        id1, id2 = self.rg1.atid_map[ids1], self.rg2.atid_map[ids2]
        print('pairwise', timeseries[:, id1, id2].shape)
        return timeseries[:, id1, id2]
    
    def create_distance_array(self, ag1='', ag2='', atom_sel='', ext='', is_com=False, tofile=True):
        npyfile = f'{self.datpath}/timeseries_resdiue_contact{ext}.npy'
        if ag1 and ag2:
            ag1 = self.u.select_atoms(ag1)
            ag2 = self.u.select_atoms(ag2)
        else:
            ag1 = self.g1
            ag2 = self.g2
        if atom_sel:
            ag1 = ag1.select_atoms(atom_sel)
            ag2 = ag2.select_atoms(atom_sel)         
        try:
            timeseries = np.load(npyfile)
            a, b, c = timeseries.shape
            assert a == len(self.u.trajectory) and b == len(ag1.resids) and c == len(ag2.resids)
            times = [self.dt * (i+1) for i in range(a)]
        except (IOError, TypeError, AssertionError):
            timeseries, times = [], []
            for ts in self.u.trajectory:
                if is_com:
                    g1_com = ag1.center_of_mass(compound='residues')
                    g2_com = ag2.center_of_mass(compound='residues')
                    dist_arr = distances.distance_array(g1_com, g2_com)
                else:
                    dist_arr = distances.distance_array(ag1.positions, ag2.positions) # shape=(n_a, n_b)
                timeseries.append(dist_arr)
                times.append(ts.time)
            timeseries = np.array(timeseries) # shape=(ts, n_a, n_b)
            if tofile:
                np.save(npyfile, timeseries)
        print('timeseries', timeseries.shape, 'times', len(times))
        return timeseries, times
    
    def measure_geometry(self, atom_sel: list[str]):
        """
        """
        atoms = [self.u.select_atoms(sel) for sel in atom_sel]
        measure_type, label, names = _string_geom(atom_sel)
        values = []
        for ts in self.u.trajectory:
            positions = [a.positions if hasattr(a, "positions") else a.position for a in atoms]
            if measure_type == "bond":
                val = calc_bonds(positions[0], positions[1])[0]
            elif measure_type == "angle":
                val = np.rad2deg(calc_angles(positions[0], positions[1], positions[2])[0])
                if val < 0:
                    val += 360
            else:
                val = np.rad2deg(calc_dihedrals(positions[0], positions[1], positions[2], positions[3])[0])
                if val < 0:
                    val += 360
            values.append(val)
        values = np.array(values)
        times = self.dt * (np.arange(len(values)) + 1)
        
        df = pd.DataFrame({'time': times, label: values})
        df.to_csv(f'{self.datpath}/{measure_type}-time_{'-'.join(names)}.csv', index=False)
        # return {"times": times, "values": values, "type": measure_type, "label": label}
        
    def calc_plane_angle(self, atom_sels: list[str], ext=''):
        angles = []
        for ts in self.u.trajectory:
            ring0, ring1= self.u.select_atoms(atom_sels[0]), self.u.select_atoms(atom_sels[1])
            coords0, coords1 = ring0.positions - ring0.center_of_geometry(), ring1.positions - ring1.center_of_geometry()
            (_, _, vh0), (_, _, vh1) = np.linalg.svd(coords0), np.linalg.svd(coords1)
            normal0, normal1 = vh0[-1], vh1[-1]
            norm0, norm1 = normal0 / np.linalg.norm(normal0), normal1 / np.linalg.norm(normal1)
            angle = np.degrees(np.arccos(np.clip(np.dot(norm0, norm1), -1.0, 1.0)))
            if angle > 90:
                angle = 180 - angle
            angles.append(angle)
        times = self.dt * (np.arange(len(angles)) + 1)
        df = pd.DataFrame({'time': times, 'angle': angles})
        df.to_csv(f'{self.datpath}/plane-angle_time.csv', index=False)
    
    
    def contact_map(self, timeseries, ext=''):
        ensmb_mean = np.mean(timeseries, axis=0)
        print('ensemble-mean', ensmb_mean.shape)
        df_mean = pd.DataFrame(data=ensmb_mean, index=self.residues[0], columns=self.residues[1])
        ensmb_min = np.min(timeseries, axis=0)
        df_min = pd.DataFrame(data=ensmb_min, index=self.residues[0], columns=self.residues[1])
        df_mean.to_csv(f'{self.datpath}/contact-mean{ext}.csv')
        df_min.to_csv(f'{self.datpath}/contact-min{ext}.csv')

        
    def contact_counts_time(self, ag1='', ag2='', cutoff=3.0, ext='', tofile=True) -> tuple[np.ndarray, list[int]]:
        """
        Arges:
        u: mda.Universe
        res_sel: str, atom selection of target residues
        Return
        counts: np.array, shape=(n_frame, n_sel_at), number of water contact
        water_lists: 3d-list, len=[n_frame[n_sel_at[n_wat]]]
        """
        if ag1 and ag2:
            ag1 = self.u.select_atoms(ag1)
            ag2 = self.u.select_atoms(ag2)
        else:
            ag1 = self.g1
            ag2 = self.g2
        pklfile = f'{self.datpath}/water-lists{ext}.pkl'
        jsonfile = f'{self.datpath}/water-segments{ext}.json'
        csvfile = f'{self.datpath}/water-counts{ext}.csv'

        n_frames = len(self.u.trajectory)
        counts = np.zeros((n_frames, len(ag1)), dtype=int)
        try:
            with open(pklfile, 'rb') as fi:
                counts, water_lists = pickle.load(fi)
            assert len(water_lists) == len(self.u.trajectory)
        except (IOError, EOFError, FileNotFoundError, TypeError, AssertionError):
            water_lists = []
            for i, ts in enumerate(self.u.trajectory):
                # _ = u.atoms.positions
                res_com = ag1.positions
                wpos = ag2.positions
                dmat = distances.distance_array(res_com, wpos, box=self.u.dimensions)
                mask = dmat <= cutoff
                counts[i] = mask.sum(axis=1)
                water_lists.append([ag2.resids[ii].tolist() for ii in mask])
            if tofile:
                with open(pklfile, 'wb') as fo:
                    pickle.dump((counts, water_lists), fo)
        residence_segments = compute_residence_times(water_lists)
        with open(jsonfile, 'w') as fo:
            json.dump(residence_segments, fo)
        pd.DataFrame(counts.mean(axis=0), columns=['Occ']).to_csv(csvfile)                   

    def ave_rmsf_repl(self, ext='', rep=3):
        """ Write averaged RMSF data to CSV files. """
        file_stem = str(Path(self.datpath).parent)[:-1]
        tag = Path(file_stem).stem
        for s in self.segids:
            csvfile = f'stat/rmsf{ext}_{s[0].lower()}.csv'
            dfs = pd.concat([pd.read_csv(f'{file_stem}{i+1}/{csvfile}') for i in range(rep)])
            df_stat = dfs.groupby(['resids', 'residues']).agg(['mean', 'std']).reset_index()
            df_stat.columns = ['resids', 'residues', 'rmsf_bk_mean', 'rmsf_bk_std', 'rmsf_sc_mean', 'rmsf_sc_std']
            df_stat.to_csv(f'{self.sumpath}/rmsf{ext}_{tag}_{s[0].lower()}.csv', index=False)          

         
    def ave_timeseries_repl(self, atom_sels: list[str], rep=3):
        file_stem = str(Path(self.datpath).parent)[:-1]
        tag = Path(file_stem).stem
        names = [a.split('name')[-1].strip().lower() for a in atom_sels]
        csvfile = f'stat/dist-time_{'-'.join(names)}.csv'
        dfs = pd.concat([pd.read_csv(f'{file_stem}{i+1}/{csvfile}') for i in range(rep)])
        df_stat = dfs.groupby(['time']).agg(['mean', 'std']).reset_index()
        df_stat.columns = ['time', 'distance_mean', 'distance_std']
        df_stat.to_csv(f'{self.sumpath}/dist-time_{'-'.join(names)}_{tag}.csv', index=False)
        
    def ave_matrix_repl(self, item: str, ext='', rep=3):
        file_stem = str(Path(self.datpath).parent)[:-1]
        tag = Path(file_stem).stem
        csvfile = f'stat/{item}{ext}.csv'
        dfs = [pd.read_csv(f'{file_stem}{i+1}/{csvfile}', index_col=0) for i in range(rep)]
        mat = [df.values for df in dfs]
        mat_mean = np.mean(mat, axis=0)
        mat_std = np.std(mat, axis=0, ddof=1)
        df_mean = pd.DataFrame(mat_mean, index=dfs[0].index, columns=dfs[0].columns)
        df_std = pd.DataFrame(mat_std, index=dfs[0].index, columns=dfs[0].columns)
        df_mean.to_csv(f'{self.sumpath}/{item}_mean{ext}_{tag}.csv')
        df_std.to_csv(f'{self.sumpath}/{item}_std{ext}_{tag}.csv')
        
    def ave_water_counts(self, rep=3):
        file_stem = str(Path(self.datpath).parent)[:-1]
        tag = Path(file_stem).stem
        csvfile = f'stat/water-counts.csv'
        dfs = pd.concat([pd.read_csv(f'{file_stem}{i+1}/{csvfile}', index_col=0) for i in range(rep)])
        df_stat = dfs.groupby(dfs.index).agg(['mean', 'std'])
        df_stat.columns = ['Occ_mean', 'Occ_std']
        # df_stat.index = ['H69_ND1', 'H69_NE2', 'L50_O', 'A51_O', 'C108_N2/C3', 'C108_C4', 'C108_C9', 'C108_O2', 'C108_O11', 'C108_O12', 'C108_F1']
        df_stat.to_csv(f'{self.sumpath}/water-counts_{tag}.csv')
            

def _string_geom(atom_sel: list[str]):
        n = len(atom_sel)
        # if n not in (2, 3, 4):
        #     raise ValueError("atoms must be a list of 2, 3, or 4 Atom/AtomGroup objects.")
        if n in (2, 3, 4):
            names = [a.split('name')[-1].strip().lower() for a in atom_sel]
            if n == 2:
                measure_type = "bond"
                label = "Bond length (Å)"
            elif n == 3:
                measure_type = "angle"
                label = "Angle (deg)"
            elif n == 4:
                measure_type = "dihedral"
                label = "Dihedral (deg)"
        else:
            measure_type = "plane"
            names = ['108', '69']
            label = 'Angle (deg)'
        return measure_type, label, names


if __name__ == "__main__":
    psf = f'/home/xu/projects/examples/md_tutorial/md_tutorial_workshop/day5/4zqk/4zqk.psf'
    dcd = f'/home/xu/projects/examples/md_tutorial/md_tutorial_workshop/day5/4zqk/traj/4zqk.dcd'
    analyzer = ComplexAnalyzer(psf, dcd)
    analyzer.calc_rmsf()

                                        



