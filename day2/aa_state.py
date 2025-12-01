#!/usr/bin/env python
# -*- coding: utf-8 -*-
################################################################################
# File Name: aa_state.py
# Author: qianrt
# Created time: Wed 3 Sep 2025 04:00:00 AM CST
################################################################################

import propka.input as pk_in
import pdb2pqr      as p2p

from pdb2pqr.main import setup_molecule, is_repairable, drop_water
from propka.lib import loadOptions, build_parser
from propka.molecular_container import MolecularContainer
from propka.parameters import Parameters

import sys
import numpy  as np
import pandas as pd
import subprocess, argparse


def run_propka(args: argparse.ArgumentParser) -> pd.DataFrame:
    """Run a PROPKA calculation.
       Now only the pKa values are extracted in usage, but still save all data for future.

    Args:
        pdb_name (str): PDB file name.

    Returns:
        pd.DataFrame: DataFrame-convertible table of assigned pKa values.
                      pKa information from PROPKA
    """

    pars       = build_parser(args)
    args       = pars.parse_args()  # to Namespace
    parameters = pk_in.read_parameter_file(args.parameters, Parameters())
    molecule   = MolecularContainer(parameters, args)
    molecule   = pk_in.read_molecule_file(args.pdb_file, molecule)
    molecule.calculate_pka()

    # Summarize in pKas in DataFrame for later use
    conformation  = molecule.conformations["AVR"]
    n             = len(conformation.groups)
    res_num       = np.empty(n, dtype=int)
    ins_code      = np.empty(n, dtype='U1')
    res_name      = np.empty(n, dtype='U4')
    chain_id      = np.empty(n, dtype='U1')
    group_label   = np.empty(n, dtype='U9')
    group_type    = np.empty(n, dtype='U3')
    pKa           = np.empty(n, dtype=float)
    model_pKa     = np.empty(n, dtype=float)
    buried        = np.empty(n, dtype=bool)
    coupled_group = np.empty(n, dtype='U9')

    for i, group in enumerate(conformation.groups):
        atom             = group.atom
        res_num[i]       = atom.res_num
        ins_code[i]      = atom.icode
        res_name[i]      = atom.res_name
        chain_id[i]      = atom.chain_id
        group_label[i]   = group.label
        group_type[i]    = getattr(group, "type", '')
        pKa[i]           = group.pka_value
        model_pKa[i]     = group.model_pka
        buried[i]        = group.buried
        coupled_group[i] = (group.coupled_titrating_group.label
                            if group.coupled_titrating_group else '')

    df = pd.DataFrame({
        "res_num":       res_num,
        "ins_code":      ins_code,
        "res_name":      res_name,
        "chain_id":      chain_id,
        "group_label":   group_label,
        "group_type":    group_type,
        "pKa":           pKa,
        "model_pKa":     model_pKa,
        "buried":        buried,
        "coupled_group": coupled_group,
    })
    return df

def _update_state(pdb_name: str, old: str, new: str) -> None:
    """Rename residue in PDB file.

    Args:
        pdb_name (str): PDB file name.
        old (str): old residue name with resnum and chain_id.
        new (str): new residue name with resnum and chain_id.
    """
    print(f'Set {old} to {new} in {pdb_name}.')
    subprocess.run(['sed', '-i', f's/{old}/{new}/g', pdb_name], check=True)

def _insert_patch(resname: str, pres: str, chain_id: str,
                 resnum: int, autogen: bool=True) -> None:
    """Insert patch command in step1_pdbreader.inp for special residue protonation states.

    Args:
        resname (str): residue name.
        pres (str): patch residue name.
        chain_id (str): chain ID.
        resnum (int): residue number.
        autogen (bool, optional): whether to use `autogenerate` command. Defaults to True.
    """
    print(f'Patch {resname} {chain_id} {resnum} to {pres} in patch.str')
    insert_lines = f"patch {pres} {chain_id} {resnum} setup warn\n"
    if autogen:
        insert_lines += "auto angles dihedrals\n"

    with open('../model/patch.str', 'a') as f:
        f.write(insert_lines)

def _insert_terminal_patch(chain_id: str, first: str=None, last: str=None) -> None:
    """Insert terminal patch command in step0_pdb2crd.sh for neutral termini.

    Args:
        chain_id (str): chain ID.
        first (str, optional): N-terminal patch name. Defaults to None.
        last (str, optional): C-terminal patch name. Defaults to None.
    """
    indent = ' ' * 4
    lines = [f'if [ $i == {ord(chain_id)-64} ]; then']
    if first:
        lines.append(f"{indent}first='{first}'")
    if last:
        lines.append(f"{indent}last='{last}'")
    lines.append('fi')
    text = '\\\n'.join(indent + line for line in lines)
    subprocess.run(
        ['sed', '-i', f'19a\\{text}', '../model/step0_pdb2crd.sh'],
        check=True
    )

def patch_struct(biomolecule: p2p.biomolecule.Biomolecule,
                 pdb_name: str,
                 pka_df: pd.DataFrame,
                 ph: float=7.4) -> None:
    """Patch the structure file according to the protonation states.

    Args:
        biomolecule (pk.biomolecule.Biomolecule): Biomolecule object.
        pdb_name (str): PDB file name.
        pka_df (pd.DataFrame): pKa information from PROPKA.
        ph (float, optional): pH value of environment. Defaults to 7.4.
    """
    for res in biomolecule.residues:
        resname  = res.name
        resnum   = res.res_seq
        chain_id = res.chain_id
        if not isinstance(res, (p2p.aa.Amino, p2p.na.Nucleic)):
            print(f"Non-standard residue {resname} {resnum} {chain_id}, pls process it manually.")
            continue

        ffname   = res.ffname
        if isinstance(res, p2p.na.Nucleic):
            if res.is5term:
                _insert_terminal_patch(chain_id, first='5PHO', last='3TER')
        else:
            # Terminal states
            if res.is_n_term:
#                pka_data = pka_df[pka_df['group_label'].str.startswith('N+')]
#                if not pka_data.empty:
#                    pka = pka_data['pKa'].values[0]
#                    if ph >= pka:
#                        print(f"N-terminal {resname} {resnum} {chain_id} neutral!\n"
#                                f"Patching in step 0...")
#                        first = 'NGNE' if resname == 'GLY' else 'NNEU'
#                        _insert_terminal_patch(chain_id, first=first)
#                    else:
                if resname == 'PRO':
                    first = 'PROP'
                elif resname == 'GLY':
                    first = 'GLYP'
                else:
                    first = 'NTER'
                firstn = 'NGNE' if resname == 'GLY' else 'NNEU'
                print("Set N-termial as NH3+ by default!\n"
                      "NOTE: if your N-termial is truncated and close to "
                      f"protein body, change `{first}` as `{firstn}` under "
                      f"`$i == {ord(chain_id)-64}` condition.")
                _insert_terminal_patch(chain_id, first=first)

            elif res.is_c_term:
#                pka_data = pka_df[pka_df['group_label'].str.startswith('C-')]
#                if not pka_data.empty:
#                    pka = pka_data['pKa'].values[0]
#                    if ph < pka:
#                        print(f"C-terminal {resname} {resnum} {chain_id} neutral!\n"
#                                f"Patching in step 0...")
#                        _insert_terminal_patch(chain_id, last='CNEU')
#                    else:
                print("Set C-termial as COO- by default!\n"
                      "NOTE: if your C-termial is truncated and close to "
                      "protein body, change `CTER` as `CNEU` under "
                      f"`$i == {ord(chain_id)-64}` condition.")
                    _insert_terminal_patch(chain_id, last='CTER')

            # Side chain states
            # Abnormal cases, need manual check
            label = f'{resname:<3s}{resnum:>4d}{chain_id:>2s}'
            pka_data = pka_df[pka_df['group_label'] == label]
            if not pka_data.empty:
                pka = pka_data['pKa'].values[0]
            else:
                pka = None

            if ffname in ['ARG', 'THR', 'SER'] and pka:
                if ph > pka:
                    print(f"{resname} {resnum} {chain_id} side chain deprotonated "
                        f"due to pKa={pka:.2f}!")
                    if resname == 'SER':
                        _insert_patch('SER' 'SERD', chain_id, resnum, autogen=False)
                    else:
                        print('But CHARMM lacks the force field.')
                        if resname == 'ARG':
                            print("Neutral arginines are very rare. Please double-check your setup!")

            elif ffname in ['CYM', 'LSN', 'TYM']:
                print(f"{resname} {resnum} {chain_id} side chain deprotonated "
                    f"due to pKa={pka:.2f}!")
                if ffname == 'CYM':
                    _update_state(pdb_name, f"{resname} {chain_id}{resnum:>4}",
                                        f"CYM {chain_id}{resnum:>4}")
                elif ffname == 'LYN':
                    _insert_patch('LYS', 'LSN', chain_id, resnum)
                else:  # TYM
                    print('But CHARMM lacks the force field.')
            elif ffname in ['ASH', 'GLH']:
                print(f"{resname} {resnum} {chain_id} side chain protonated "
                    f"due to pKa={pka:.2f}!")
                if ffname == 'ASH':
                    _insert_patch('ASP', 'ASPP', chain_id, resnum)
                elif ffname == 'GLH':
                    _insert_patch('GLU', 'GLUP', chain_id, resnum)
            elif resname == 'HIS' :
                if ffname == 'HIP':
                    print(f"{resname} {resnum} {chain_id} side chain double protonated "
                        f"due to pKa={pka:.2f}!")
                new_name = ffname.replace('I', 'S')
                _update_state(pdb_name, f"{resname} {chain_id}{resnum:>4}",
                                    f"{new_name} {chain_id}{resnum:>4}")


def main():
    print("--------------------------------------------")
    print("        PDB Amino Acid State Assigner       ")
    print("Based on pKa from PROPKA 3.5 and pdb2pqr 3.6")
    print("--------------------------------------------\n")
    parser = argparse.ArgumentParser(description="Assign amino acid protonation states.")
    parser.add_argument('pdb_file', type=str,
                        help='Input PDB file name')
    parser.add_argument('--with-ph', dest='pH', type=float, action="store", default=7.4,
                        help='pH value of the environment (default: 7.4, as human)')
    parser.add_argument('--ligand', type=str, default=None,
                        help='File name of ligands in MOL2 format (default: None)')
    args     = parser.parse_args()
    ph       = args.pH
    pdb_name = args.pdb_file
    ligand   = args.ligand if args.ligand != 'None' else None
    if not pdb_name.endswith('.pdb'):
        raise ValueError('Input structure file must be a PDB file.')

    definition                 = p2p.io.get_definitions()
    pdblist, _                 = p2p.io.get_molecule(pdb_name)
    # pdblist                    = drop_water(pdblist)
    biomolecule, definition, _ = setup_molecule(pdblist, definition, ligand)
    biomolecule.set_termini(neutraln=False, neutralc=False)
    biomolecule.update_bonds()

    hydrogen_handler = p2p.hydrogens.create_handler()
    debumper         = p2p.debump.Debump(biomolecule)
    if is_repairable(biomolecule, ligand is not None):
        biomolecule.repair_heavy()
    debumper.debump_biomolecule()
    biomolecule.remove_hydrogens()
    biomolecule.update_ss_bridges()
    # add pKa
    pka_df = run_propka(parser)
    mask   = np.char.startswith(pka_df['group_label'].to_numpy(dtype=str),
                              pka_df['res_name'].to_numpy(dtype=str))
    biomolecule.apply_pka_values('', ph,
                                {
                                    f"{res} {num} {chain}": pka
                                    for res, num, chain, pka in zip(
                                        pka_df.loc[mask, 'res_name'],
                                        pka_df.loc[mask, 'res_num'],
                                        pka_df.loc[mask, 'chain_id'],
                                        pka_df.loc[mask, 'pKa'],
                                    )
                                })
    biomolecule.add_hydrogens()
    debumper          = p2p.debump.Debump(biomolecule)
    hydrogen_routines = p2p.hydrogens.HydrogenRoutines(
                debumper, hydrogen_handler
            )
    hydrogen_routines.set_optimizeable_hydrogens()
    biomolecule.hold_residues(None)
    hydrogen_routines.initialize_full_optimization()
    hydrogen_routines.optimize_hydrogens()
    hydrogen_routines.cleanup()
    biomolecule.set_states()
    patch_struct(biomolecule, pdb_name, pka_df, ph)
    print('\nPlease check all modified residue states above carefully '
          'before proceeding to the next step!')
    print('Finished.')

if __name__ == "__main__":
    main()
