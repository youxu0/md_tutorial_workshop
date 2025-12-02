#!/usr/bin/env python

#### This script processes PDB files to prepare MD simulation starting structures.
#### It handles proteins, nucleic acids, water, and ligands
#### It needs further refinement
#### You Xu, updated in Dec 2025 


import subprocess
import numpy as np
import MDAnalysis as mda
import warnings
import ss_bond_finder


###### User-defined variables ###########
pdbs = {'1rna': []} # {pdb: [ligs]}
path = '/home/xu/projects/examples/md_tutorial/md_tutorial_workshop/day2'
tmp = f'{path}/tmp'
output = f'{path}/mdstarting'
# ch2seg_ids = {'A': 'B', 'B': 'A'}
offsets = {} #{'PROA': 17, 'PROB': 32}
############################


warnings.filterwarnings('ignore', module='MDAnalysis')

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
def run_pdb2pqr(input_pdb: str, output_pqr: str, ph=7.4, ff='CHARMM'):
    """run pdb2pqr to assign histidine proton"""
    cmd = ["pdb2pqr",
        f"--ff={ff}",
        f"--with-ph={ph}",
        '--keep-chain',
        input_pdb,
        output_pqr]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0: 
        print(result.stderr)
        raise RuntimeError("pdb2pqr execution failed.")

def rename_histidine(u):
    '''rename histidine residues to HSD, HSE, or HSP based on protonation state'''
    for res in u.select_atoms("resname HIS").residues:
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
        
def renumber_resids(u, offsets: dict=None):
    '''renumber residues starting from 1 or given offset'''
    if offsets is None:
        return
    for seg in u.segments:
        offset = offsets[seg.segid.strip()]
        for res in seg.residues:
            res.resid = res.resid + offset

def convert_nucleotide_resnames(u):
    '''to convert 1-letter nucleotide codes to 3-letter codes'''
    for res in u.select_atoms("nucleic").residues:
        if res.resname in nucleotide_mapping:
            res.resname = nucleotide_mapping[res.resname]
        elif len(res.resname) == 1:
            print(f"Warning: Unknown nucleotide residue {res.resname} at residue {res.resid}")
            
def rename_nucleotide_atoms(u):
    '''rename nucleotide atom names to CHARMM nomenclature'''
    for atom in u.select_atoms("nucleic").atoms:
        if atom.name in nucleotide_atom_renames:
            atom.name = nucleotide_atom_renames[atom.name]

def get_nucleotide_type(resname: str) -> str:
    '''Determine if a residue name corresponds to DNA or RNA'''
    if resname.startswith(('D', '0D')):
        return "DNA"
    elif resname in ['A', 'G', 'C', 'U', 'I']:
        return "RNA"
    else:
        raise ValueError(f"Unknown nucleotide residue name: {resname}")


if __name__ == "__main__":

    for pdb, ligs in pdbs.items():
        pdb_inp = f'{path}/{pdb}.pdb'
        pdb_out = f'{output}/{pdb.lower()}.pdb'        
        u = mda.Universe(pdb_inp)
        
        protein_atoms = u.select_atoms('protein')
        nucleic_atoms = u.select_atoms('nucleic')
        
        if len(protein_atoms) > 0:
            pqr_out = f'{tmp}/{pdb}.pqr'
            run_pdb2pqr(pdb_inp, pqr_out)
            u = mda.Universe(pqr_out)
            rename_histidine(u)
            biomolecule = protein = u.select_atoms('protein')
            try:
                chainids = biomolecule.segments.chainIDs
            except mda.exceptions.NoDataError:
                chainids = biomolecule.segments.segids
            for i, seg in enumerate(biomolecule.segments):
                seg.segid = f'PRO{chainids[i][-1]}'
            
        if len(nucleic_atoms) > 0:
            biomolecule = nucleic = nucleic_atoms
            first_resname = nucleic.residues[0].resname
            nuc_type = get_nucleotide_type(first_resname)
            chainID = [cid[0] for cid in biomolecule.segments.chainIDs]
            for i, seg in enumerate(biomolecule.segments):
                seg.segid = f'{nuc_type}{chainID[i]}'
            convert_nucleotide_resnames(u)
            rename_nucleotide_atoms(u)
                
        if protein_atoms and nucleic_atoms:
            biomolecule = mda.Merge(protein, nucleic)

        complex = biomolecule
        if offsets:
            renumber_resids(complex, offsets)

        if np.any(ligs):
            print('ligands detected')
            # u0 = mda.Universe(f'{name}.pdb')
            for i, lig in enumerate(ligs):
                ligand = u.select_atoms(f'resname {lig.upper()}')
                ligand.residues[0].resid = i + 1
                ligand.segments[0].segid = 'LIG'
            complex = mda.Merge(biomolecule, ligand)

        complex.atoms.write(pdb_out)
        
        ss_bond_finder.run(pdb_out)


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

