#!/usr/bin/env python
# -*- coding: utf-8 -*-
################################################################################
# File Name: ss_bond_finder.py
# Author: qianrt (forked from https://github.com/fjcorfel/disulfide-bond-finder.git)
# Created time: Wed 27 Aug 2025 12:56:01 AM CST
################################################################################

import sys
import requests
import numpy as np
from pdb2pqr.main import setup_molecule, is_repairable
from pdb2pqr.utilities import dihedral


def get_ss_count_from_rcsb(pdb_id: str) -> int:
    """
    Extracts the number of disulfide bonds from the RCSB PDB file header.

    Args:
        pdb_id (str): PDB file name.

    Returns:
        int: Number of disulfide bonds in the PDB file header.
    """

    url    = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    r      = requests.get(url)
    if r.status_code != 200:
        print(f"Warning: Could not retrieve data from RCSB for PDB ID '{pdb_id}'.\n"
              "If your protein has PDB ID, pls check the ID or your internet connection.")
        print("Proceeding with geometric inference ...\n")
        return None
    data = r.json()
    return data['rcsb_entry_info']['disulfide_bond_count']


def read_pdb_file(file_name: str) -> p2p.biomolecule.Biomolecule:
    """
    Returns the structure contained in a PDB file.

    Args:
        file_name (str): PDB file name.

    Returns:
        biomolecule: system structure.
    """

    definition                 = p2p.io.get_definitions()

    try:
        pdblist, _             = p2p.io.get_molecule(file_name)
    except FileNotFoundError:
        raise FileNotFoundError(f"File '{file_name}' not found.")
    except Exception as e:
        sys.exit(f"FileFormatError: Error parsing PDB file: {e}")

    for na in ['ADE', 'THY', 'URA', 'CYT', 'GUA']:
        definition.map[na] = definition.map['D'+na[0]] if na == 'THY' else definition.map['R'+na[0]]
    biomolecule, definition, _ = setup_molecule(pdblist, definition, None)
    biomolecule.set_termini(neutraln=False, neutralc=False)
    biomolecule.update_bonds()

    hydrogen_handler = p2p.hydrogens.create_handler()
    debumper         = p2p.debump.Debump(biomolecule)
    if is_repairable(biomolecule, False):
        biomolecule.repair_heavy()
    debumper.debump_biomolecule()
    biomolecule.remove_hydrogens()

    return biomolecule


def get_cysteines(biomolecule: p2p.biomolecule.Biomolecule) -> list:
    """
    Extracts CYS residues from the main structure.

    Args:
        structure (Structure): Protein structure read from a PDB file.

    Returns:
        list: List of CYS residues in the protein structure.
    """

    cysteines = []
    for residue in biomolecule.residues:
        if isinstance(residue, p2p.aa.CYS):
            cysteines.append(residue)

    return cysteines


def calculate_cysteines_distance(cys1: p2p.aa.CYS, cys2: p2p.aa.CYS) -> float:
    """
    Calculates the Euclidean distance  (angstrom) between two CYS sulfur atoms.

    Args:
        res1 (p2p.aa.CYS): First CYS residue.
        res2 (p2p.aa.CYS): Second CYS residue.

    Returns:
        float: Distance between CYS sulfur atoms.
    """

    coord1 = np.asarray(cys1.get_atom("SG").coords)
    coord2 = np.asarray(cys2.get_atom("SG").coords)

    return np.linalg.norm(coord1 - coord2)


def calculate_dihedral_angle(cys1: p2p.aa.CYS, cys2: p2p.aa.CYS) -> float:
    """
    Calculates the dihedral angle (degrees) between two CYS residues.

    Args:
        cys1 (p2p.aa.CYS): First CYS residue.
        cys2 (p2p.aa.CYS): Second CYS residue.

    Returns:
        float: Dihedral angle between CYS residues.
    """

    coord1 = np.asarray(cys1.get_atom("CB").coords)
    coord2 = np.asarray(cys1.get_atom("SG").coords)
    coord3 = np.asarray(cys2.get_atom("SG").coords)
    coord4 = np.asarray(cys2.get_atom("CB").coords)

    return dihedral(coord1, coord2, coord3, coord4)


def find_disulfide_bonds(cysteines: list) -> list[tuple]:
    """
    Finds potential disulfide bonds between cysteine residues.

    Args:
        cysteines (list): List of CYS residues.

    Returns:
        list[tuple]: List of tuples containing CYS pairs [0-1], distance [2] and
        dihedral angle [3].
    """

    disulfide_bonds = []

    for i in range(len(cysteines)):
        cys1 = cysteines[i]

        for j in range(i + 1, len(cysteines)):
            cys2 = cysteines[j]

            distance = calculate_cysteines_distance(cys1, cys2)
            if 1 <= distance <= 3:

                angle = calculate_dihedral_angle(cys1, cys2)
                # if 84 <= angle <= 96:

                disulfide_bonds.append((cys1, cys2, distance, angle))

    return disulfide_bonds


def run(file_name: str):

    # print("-----------------------------------------")
    # print("        PDB Disulfide Bond Finder        ")
    # print("Collect if SG-SG distance is within 1-3 Å")
    # print("-----------------------------------------\n")
    # parser = argparse.ArgumentParser(description="Find potential disulfide bonds in a PDB file.")
    # parser.add_argument('pdb_file', type=str,
    #                     help='Input PDB file name')
    # args      = parser.parse_args()
    # file_name = args.pdb_file
    
    pdb_id = Path(file_name).stem.lower()
    
    if not file_name.endswith('.pdb'):
        raise ValueError('Input structure file must be a PDB file.')

    ss_count = get_ss_count_from_rcsb(pdb_id)    
    if ss_count == 0:
        print(f"No disulfide bonds reported in RCSB for '{file_name}'.")
        return
    else:
        structure       = read_pdb_file(file_name)
        cysteines       = get_cysteines(structure)
        disulfide_bonds = find_disulfide_bonds(cysteines)

        with open(f'patch_{pdb_id}.str', 'w') as fout:
            if disulfide_bonds:
            # print(f"Potential disulfide bonds found in '{file_name}': ")
                for bond in disulfide_bonds:
                    info = (bond[0].atoms[0].seg_id, bond[0].res_seq,
                            bond[1].atoms[0].seg_id, bond[1].res_seq,
                            bond[2], bond[3])
                    fout.write(f"patch disu {info[0]} {info[1]} {info[2]} {info[3]}\n")
                    print(f"* CYS {info[0]:3s} {info[1]:<6d} - CYS {info[2]:3s} {info[3]:<6d} "
                        f"| Distance: {info[4]:.2f} Å | Angle: {info[5]:.2f}º")
            print(f"\nResults saved in 'patch_{pdb_id}.str'.")

            if ss_count is not None:
                # print(f"\nNote: {ss_count} disulfide bond(s) reported in RCSB.")
                if ss_count != len(disulfide_bonds):
                    print(f"Warning: Number of inferred bonds ({len(disulfide_bonds)}) does not match RCSB report ({ss_count}).")

            # print("IMPORTANT NOTE: Pls verify the results carefully by comparing with original PDB header info SSBOND!!!\n"
            #       "The residue id in your PDB file may differ from RCSB if you have made some preprocessing about reindex.\n"
            #       "The criterion is loose, so if your PDB is an experimental structure, pls remove redundant bond(s) in patch.str based on SSBOND.\n")
            else:
                print(f"Potential disulfide bonds NOT found in '{file_name}'.")
            fout.write("return\n")


if __name__ == "__main__":
    run()
