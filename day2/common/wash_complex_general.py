#!/usr/bin/env python

#### This script processes PDB files to prepare MD simulation starting structures.
#### It handles proteins, nucleic acids, water, and ligands
#### It needs further refinement
#### You Xu, updated in Dec 2025 


import importlib, contextlib, logging
from pathlib import Path
import warnings, sys, os
import numpy as np
import MDAnalysis as mda
import ss_bond_finder

p2p = importlib.import_module("pdb2pqr.main")


###### User-defined variables ###########
pdbs = {'4zqk': []} # {pdb: [ligs]}
path = '/home/xu/projects/examples/md_tutorial/md_tutorial_workshop/day2'
# ch2seg_ids = {'A': 'B', 'B': 'A'}
offsets = {} #{'PROA': 17, 'PROB': 32}
############################


warnings.filterwarnings('ignore', module='MDAnalysis')
DEVNULL = open(os.devnull, "w")
 
@contextlib.contextmanager
def suppress_stdout_stderr():
    """
    Fully silence stdout/stderr, without supplying a closable stream to logging.
    """
    old_stdout = sys.stdout
    old_stderr = sys.stderr
    try:
        sys.stdout = DEVNULL
        sys.stderr = DEVNULL
        yield
    finally:
        sys.stdout = old_stdout
        sys.stderr = old_stderr

nucleotide_mapping = {
    'A': 'ADE', 'DA': 'ADE', '0A': 'ADE', '0DA': 'ADE',
    'T': 'THY', 'DT': 'THY', '0T': 'THY', '0DT': 'THY',
    'G': 'GUA', 'DG': 'GUA', '0G': 'GUA', '0DG': 'GUA',
    'C': 'CYT', 'DC': 'CYT', '0C': 'CYT', '0DC': 'CYT',
    'U': 'URA',              '0U': 'URA',
    'I': 'INO' 
}

nucleotide_atom_renames = {
    'OP1': 'O1P', 'OP2': 'O2P', 'OP3': 'O3P', 
    "H2'": "H2''", "HO2'": "H2'",
}
            
def rename_nucleotide_names(nucleic: mda.AtomGroup) -> mda.AtomGroup:
    '''
    Convert 1-letter nucleotide codes to 3-letter codes
    Rename nucleotide atom names to CHARMM nomenclature
    '''
    for res in nucleic.residues:
        if res.resname in nucleotide_mapping:
            res.resname = nucleotide_mapping[res.resname]
        elif len(res.resname) == 1:
            print(f"Warning: Unknown nucleotide residue {res.resname} at residue {res.resid}")
    for atom in nucleic.atoms:
        if atom.name in nucleotide_atom_renames:
            atom.name = nucleotide_atom_renames[atom.name]
    return nucleic

def get_nucleotide_type(resname: str) -> str:
    '''Determine if a residue name corresponds to DNA or RNA'''
    if resname.startswith(('D', '0D')):
        return "DNA"
    elif resname in ['A', 'G', 'C', 'U', 'I']:
        return "RNA"
    else:
        raise ValueError(f"Unknown nucleotide residue name: {resname}")
        

class WashComplex:
    
    def __init__(self, pdb_name: str, path: str, ligand: str = None):
        self.pdb_name = pdb_name
        self.pdb_inp = f'{path}/{pdb_name}.pdb'
        self.pdb_out = f'{path}/mdstarting/{pdb_name}.pdb'
        self.pqr = f'{path}/tmp/{pdb_name}.pqr'
        self.u = mda.Universe(f'{path}/{pdb_name}.pdb')
        self.protein = self.u.select_atoms('protein')
        self.nucleic = self.u.select_atoms('nucleic')
        self._make_dir(path)
        
    def _make_dir(self, path):
        Path(f'{path}/mdstarting').mkdir(exist_ok=True)
        Path(f'{path}/tmp').mkdir(exist_ok=True)
        
        
    def run_pdb2pqr(self, ph=7.4, ff='CHARMM', keep_chain=True):
        """
        call pdb2pqr.main API to run programmatically.
        Returns: (missed_residues, pka_df, biomolecule)  consistent with main_driver's return.
        """
        parser = p2p.build_main_parser()
        args_list = [
            self.pdb_inp,
            self.pqr,
            "--with-ph", str(ph),
            "--ff", ff,
        ]
        if keep_chain:
            args_list += ["--keep-chain"]
        args = parser.parse_args(args_list)
        with suppress_stdout_stderr():
            _ = p2p.main_driver(args)

    def rename_aminoacids(self):
        '''
        Rename histidine residues to HSD, HSE, or HSP directly in the molecule
        Write patch commands to change other residues through CHARMM
        '''
        for res in self.protein.select_atoms("resname HIS").residues:
            hd1 = res.atoms.select_atoms("name HD1")
            he2 = res.atoms.select_atoms("name HE2")
            if hd1 and he2:
                new_resname = "HSP"
            elif hd1:
                new_resname = "HSD"
            elif he2:
                new_resname = "HSE"
            else:
                print("Warning: Unable to determine histidine type for residue", res.resid)
            res.resname = new_resname
        
        patch_info = []
        for res in self.protein.select_atoms("resname ASP").residues:
            h = res.atoms.select_atoms("name HD*")
            if h:
                patch_info.append(f'ASPP PRO{res.segid[-1]} {res.resid}')
        for res in self.protein.select_atoms("resname GLU").residues:
            h = res.atoms.select_atoms("name HE*")
            if h:
                patch_info.append(f'GLUP PRO{res.segid[-1]} {res.resid}')
        for res in self.protein.select_atoms("resname LSY").residues:
            h = res.atoms.select_atoms("name HZ*")
            if h.natoms != 3:
                patch_info.append(f'LSN PRO{res.segid[-1]} {res.resid}')
        for res in self.protein.select_atoms("resname CYS").residues:
            h = res.atoms.select_atoms("name HG*")
            if not h:
                patch_info.append(f'CYSD PRO{res.segid[-1]} {res.resid}')
        for res in self.protein.select_atoms("resname SER").residues:
            h = res.atoms.select_atoms("name HG*")
            if not h:
                patch_info.append(f'SERD PRO{res.segid[-1]} {res.resid}')
        return patch_info
        
            
    def renumber_resids(self, offsets: dict=None):
        '''renumber residues starting from 1 or given offset'''
        if offsets is None:
            return
        for seg in self.u.segments:
            offset = offsets[seg.segid.strip()]
            for res in seg.residues:
                res.resid = res.resid + offset

    def main(self):

        
        if len(self.protein) > 0:
            self.run_pdb2pqr()
            u = mda.Universe(self.pqr)
            self.protein = u.select_atoms('protein')
            patch_info = self.rename_aminoacids()
            biomolecule = self.protein
            try:
                chainids = biomolecule.segments.chainIDs
            except mda.exceptions.NoDataError:
                chainids = biomolecule.segments.segids
            for i, seg in enumerate(biomolecule.segments):
                seg.segid = f'PRO{chainids[i][-1]}'
            
        if len(self.nucleic) > 0:
            # biomolecule = self.nucleic
            first_resname = self.nucleic.residues[0].resname
            nuc_type = get_nucleotide_type(first_resname)
            chainID = [cid[0] for cid in self.nucleic.segments.chainIDs]
            for i, seg in enumerate(self.nucleic.segments):
                seg.segid = f'{nuc_type}{chainID[i]}'
            biomolecule = rename_nucleotide_names(self.nucleic)
                
        if self.protein and self.nucleic:
            biomolecule = mda.Merge(self.protein, self.nucleic)

        complex = biomolecule
        if offsets:
            self.renumber_resids(complex, offsets)

        if np.any(ligs):
            print('ligands detected')
            # u0 = mda.Universe(f'{name}.pdb')
            for i, lig in enumerate(ligs):
                ligand = self.u.select_atoms(f'resname {lig.upper()}')
                ligand.residues[0].resid = i + 1
                ligand.segments[0].segid = 'LIG'
            complex = mda.Merge(biomolecule, ligand)

        complex.atoms.write(self.pdb_out)
        patch_info.extend(ss_bond_finder.run(self.pdb_out))
        with open(f'patch_{self.pdb_name}.str', 'w') as fout:
            for p in patch_info:
                fout.write(f'patch {p}\n')
            fout.write('return\n')
        


if __name__ == "__main__":

    for pdb, ligs in pdbs.items():
        washer = WashComplex(pdb, path)
        washer.main()
        
        # pdb_inp = f'{path}/{pdb}.pdb'
        # pdb_out = f'{output}/{pdb.lower()}.pdb'        
        # u = mda.Universe(pdb_inp)
        
        #  self.protein = u.select_atoms('protein')
        #  self.nucleic = u.select_atoms('nucleic')
        
        # if len( self.protein) > 0:
        #     pqr_out = f'{tmp}/{pdb}.pqr'
        #     run_pdb2pqr(pdb_inp, pqr_out)
        #     exit()
        #     u = mda.Universe(pqr_out)
        #     patch_info = rename_aminoacids(u)
        #     biomolecule = protein = u.select_atoms('protein')
        #     try:
        #         chainids = biomolecule.segments.chainIDs
        #     except mda.exceptions.NoDataError:
        #         chainids = biomolecule.segments.segids
        #     for i, seg in enumerate(biomolecule.segments):
        #         seg.segid = f'PRO{chainids[i][-1]}'
            
        # if len( self.nucleic) > 0:
        #     biomolecule = nucleic =  self.nucleic
        #     first_resname = nucleic.residues[0].resname
        #     nuc_type = get_nucleotide_type(first_resname)
        #     chainID = [cid[0] for cid in biomolecule.segments.chainIDs]
        #     for i, seg in enumerate(biomolecule.segments):
        #         seg.segid = f'{nuc_type}{chainID[i]}'
        #     convert_nucleotide_resnames(u)
        #     rename_nucleotide_atoms(u)
                
        # if  self.protein and  self.nucleic:
        #     biomolecule = mda.Merge(protein, nucleic)

        # complex = biomolecule
        # if offsets:
        #     renumber_resids(complex, offsets)

        # if np.any(ligs):
        #     print('ligands detected')
        #     # u0 = mda.Universe(f'{name}.pdb')
        #     for i, lig in enumerate(ligs):
        #         ligand = u.select_atoms(f'resname {lig.upper()}')
        #         ligand.residues[0].resid = i + 1
        #         ligand.segments[0].segid = 'LIG'
        #     complex = mda.Merge(biomolecule, ligand)

        # complex.atoms.write(pdb_out)
        
        # ss_bond_finder.run(pdb_out)


        # water = u.select_atoms('resname HOH')
        # act_wat = u.select_atoms('resname HOH and around 4 resname '+lig)
        # act_wat.segments.segids = 'XWAT'
        # act_wat.residues.resnames = "TIP3"
        # # print(len(act_wat))
        # for i in range(len(act_wat.atoms)):
        #     act_wat.atoms[i].residue.resid = i+1
        #     act_wat.atoms[i].name = 'OH2'
        # act_wat.write(wkfile+'_xwat.pdb')

        # # complex_xw = mda.Merge(complex.atoms, act_wat)
        # # complex_xw.atoms.write('comp_x.pdb')

