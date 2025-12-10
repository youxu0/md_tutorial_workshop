#!/usr/bin/env python

'''
This script wash PDB files to prepare MD simulation starting structures for CHARMM.
It handles proteins, nucleic acids, water, ions, and ligands
Depedencies: MDAnalysis, pdb2pqr
It needs further refinement
TODO: 
1. Auto patching missing loop
2. Auto protonation for modified nucleic acids
Author: You Xu
Contributors: Runtong Qian
Updated in Dec 2025
'''

import importlib, contextlib
from pathlib import Path
from collections import defaultdict
import warnings, sys, os
import MDAnalysis as mda
import ss_bond_finder

p2p = importlib.import_module("pdb2pqr.main")


###### User-defined variables ###########
pdbs = {'5f4n': ['5uy', '5uz']} # {pdb: [ligs]}
path = '/home/xu/projects/examples/md_tutorial/md_tutorial_workshop/day4'
has_wat=False
has_ion2=False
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
        

class ComplexWasher:
    
    def __init__(self, pdb_name: str, path: str, ligs: list[str] = None):
        self.pdb_name = pdb_name
        self.path = path
        self.pdb_out = f'{path}/mdstarting/{pdb_name}.pdb'
        self.pqr = f'{path}/tmp/{pdb_name}.pqr'
        self.lig_names = ligs
        self.u = None
        self.protein = None
        self.nucleic = None
        self._make_dir(path)
        self._protonation()
        
    def _make_dir(self, path):
        Path(f'{path}/mdstarting').mkdir(parents=True, exist_ok=True)
        Path(f'{path}/tmp').mkdir(parents=True, exist_ok=True)
        
    def _protonation(self):
        '''
        Identify protonation for protein residues
        '''
        def run_pdb2pqr(prot_in, ph=7.4, ff='CHARMM', keep_chain=True):
            """
            call pdb2pqr.main API to run programmatically.
            Returns: (missed_residues, pka_df, biomolecule)  consistent with main_driver's return.
            """
            parser = p2p.build_main_parser()
            args_list = [
                prot_in,
                self.pqr,
                "--with-ph", str(ph),
                "--ff", ff]
            if keep_chain:
                args_list += ["--keep-chain"]
            args = parser.parse_args(args_list)
            with suppress_stdout_stderr():
                _ = p2p.main_driver(args)
        
        pdb_inp = f'{self.path}/exp/{self.pdb_name}.pdb'                
        self.u = mda.Universe(pdb_inp)
        self.protein = self.u.select_atoms('protein')
        self.nucleic = self.u.select_atoms('nucleic')
        solvent = self.u.select_atoms('water or (resname NA CL K MG ZN CAL)')
        ions = self.u.select_atoms('resname NA CL K MG ZN CAL')
        if len(self.protein) > 0:
            prot_in = f'{self.path}/tmp/protein.pdb'
            if solvent:
                protein = self.protein + solvent
            protein.atoms.write(prot_in)
            run_pdb2pqr(prot_in)
            self.protein = mda.Universe(self.pqr).select_atoms('protein')
            ### including solvent to identify protonation state
            if ions:
                self.protein = mda.Merge(self.protein, ions).atoms
            
    def find_zinc_finger(self, res: mda.ResidueGroup) -> mda.AtomGroup:
        '''
        Manually define zinc fingers since pdb2pqr does not recognize them
        '''
        zn = self.protein.select_atoms('resname ZN')
        coorinator = res.atoms.select_atoms('name SG ND1 NE2')
        group  = zn + coorinator
        finger = group.select_atoms(f'around 2.8 resname ZN')
        return finger       

    def rename_aminoacids(self):
        '''
        Rename histidine residues to HSD, HSE, or HSP directly in the molecule
        Write patch commands to change other residues through CHARMM
        '''
        for res in self.protein.select_atoms("resname HIS").residues:
            finger = self.find_zinc_finger(res)
            if len(finger) == 0:
                hd1 = res.atoms.select_atoms("name HD1")
                he2 = res.atoms.select_atoms("name HE2")
                if hd1 and he2:
                    new_resname = "HSP"
                elif hd1:
                    new_resname = "HSD"
                elif he2:
                    new_resname = "HSE"
                else:
                    print("Error: Unable to determine histidine type for residue", res.segid, res.resid)
            else:
                if finger.name == 'ND1':
                    new_resname = "HSE"
                elif finger.name == 'NE2':
                    new_resname = "HSD"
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
            if not h or len(self.find_zinc_finger(res)) > 0:
                patch_info.append(f'CYSD PRO{res.segid[-1]} {res.resid}')
        for res in self.protein.select_atoms("resname SER").residues:
            h = res.atoms.select_atoms("name HG*")
            if not h:
                patch_info.append(f'SERD PRO{res.segid[-1]} {res.resid}')
        return patch_info
    
    def write_aa_patch(self, patch_info: list):
        '''
        Write patch information into a stream file
        '''
        with open(f'{self.path}/patch_{self.pdb_name}.str', 'w') as fout:
            if patch_info:
                disu = [f'{s}_{r}' for p in patch_info if p.startswith('DISU') 
                        for s, r in zip(p.split()[1::2], p.split()[2::2])]
                for p in patch_info:
                    if not (p.startswith('CYSD') and '_'.join(p.split()[1:3]) in disu):
                        fout.write(f'patch {p}\n')
            fout.write('return\n')
            
    def write_seg_for_read(self, seg_info: dict[list]):
        '''
        Write segment information being read by CHARMM into a stream file
        '''
        with open(f'{self.path}/read_seg_{self.pdb_name}.str', 'w') as fout:
            for s, ii in seg_info.items():
                if s == 'PRO':
                    caps = ['nter', 'cter']
                elif s in ('DNA', 'RNA'):
                    caps = ['5ter', '3ter']
                else:
                    caps = ['none', 'none']
                fout.write(f'set segm {s}\n')
                fout.write(f'set head {caps[0]}\n')
                fout.write(f'set tail {caps[1]}\n')
                if ii:
                    for i in ii:
                        fout.write(f'set segid {s}{i}\n')
                        fout.write(f'stream $CHM_INP/read_sequ.str\n')
                else:
                    fout.write(f'set segid {s}\n')
                    fout.write(f'stream $CHM_INP/read_sequ.str\n')
            fout.write('return\n')
            
    def write_seg_for_dcd(self, seg_info: dict[list]):
        seg = max(self.u.segments, key=lambda s: len(s.atoms))
        major_seg = seg.segid
        with open(f'{self.path}/read_dcd-seg_{self.pdb_name}.str', 'w') as fout:
            for s, ii in seg_info.items():
                if s not in ['IONS', 'SOL', 'MEMB', 'XWAT']
        
            
    def renumber_resids(self, offsets: dict=None):
        '''
        Renumber residues starting from 1 or given offset
        '''
        if offsets is None:
            return
        for seg in self.u.segments:
            offset = offsets[seg.segid.strip()]
            for res in seg.residues:
                res.resid = res.resid + offset

    def main(self, has_wat=False, has_ion2=True, cutoff=3.5):
        '''
        main function
        '''
        patch_info = []
        seg_info = defaultdict(list)
        if len(self.protein) > 0:
            patch_info = self.rename_aminoacids()
            #### exclude the solvent after proton assignment
            biomolecule = self.protein.select_atoms('protein')
            try:
                chainids = biomolecule.segments.chainIDs
            except mda.exceptions.NoDataError:
                chainids = biomolecule.segments.segids
            for i, seg in enumerate(biomolecule.segments):
                seg.segid = f'PRO{chainids[i][-1]}'
                seg_info['PRO'].append(chainids[i][-1])
            
        if len(self.nucleic) > 0:
            chainID = [cid[0] for cid in self.nucleic.segments.chainIDs]
            for i, seg in enumerate(self.nucleic.segments):
                first_resname = seg.residues[0].resname
                nuc_type = get_nucleotide_type(first_resname)
                seg.segid = f'{nuc_type}{chainID[i]}'
                seg_info[f'{nuc_type}'].append(chainID[i])
            biomolecule = rename_nucleotide_names(self.nucleic)
                
        if self.protein and self.nucleic:
            biomolecule = mda.Merge(self.protein, self.nucleic)
            
        if has_ion2:
            ions = self.u.select_atoms('resname MG ZN ')
            ions.segments.segids = 'METL'
            for i, res in enumerate(ions.residues):
                res.resid = i+1
                if res.resname == 'ZN':
                    res.resname = 'ZN2'
                    for atom in res.atoms:
                        atom.record_type = 'ATOM'
            biomolecule = mda.Merge(biomolecule.atoms, ions)
            seg_info['METL'] = []
        if has_wat:
            act_wat = self.u.select_atoms(f'resname HOH and around {cutoff} not water')
            act_wat.segments.segids = 'XWAT'
            act_wat.residues.resnames = "TIP3"
            for i, res in enumerate(act_wat.residues):
                res.resid = i+1
                res.atoms[0].name = 'OH2'
                for atom in res.atoms:
                    atom.record_type = 'ATOM'
            biomolecule = mda.Merge(biomolecule.atoms, act_wat)
            seg_info['XWAT'] = []

        complex = biomolecule
        if offsets:
            self.renumber_resids(complex, offsets)

        if self.lig_names:
            for i, lig in enumerate(self.lig_names):
                ligand = self.u.select_atoms(f'resname {lig.upper()}')
                ligand.residues[0].resid = i + 1
                ligand.segments[0].segid = 'LIGS'
                for atom in ligand.atoms:
                    atom.record_type = 'ATOM'
                complex = mda.Merge(complex.atoms, ligand)
            seg_info['LIGS'] = []

        complex.atoms.write(self.pdb_out)
        patch_info.extend(ss_bond_finder.run(self.pdb_out))
        self.write_aa_patch(patch_info)
        self.write_seg_for_read(seg_info)


if __name__ == "__main__":

    for pdb, ligs in pdbs.items():
        washer = ComplexWasher(pdb, f'{path}/{pdb}', ligs=ligs)
        washer.main(has_wat, has_ion2)
        

