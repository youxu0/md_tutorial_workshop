#!/usr/bin/env python
# -*- coding: utf-8 -*-
################################################################################
# File Name: ss_bond_finder.py
# Author: qianrt (forked from https://github.com/fjcorfel/disulfide-bond-finder.git)
# Created time: Wed 27 Aug 2025 12:56:01 AM CST
################################################################################

import sys
import math
import requests
import argparse
from Bio.PDB import PDBParser, Structure, Residue, vectors


def get_ss_count_from_rcsb(file_name: str) -> int:
    """
    Extracts the number of disulfide bonds from the RCSB PDB file header.

    Args:
        file_name (str): PDB file name.

    Returns:
        int: Number of disulfide bonds in the PDB file header.
    """

    pdb_id = file_name.split(".")[0]
    url    = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
    r      = requests.get(url)
    if r.status_code != 200:
        print(f"Warning: Could not retrieve data from RCSB for PDB ID '{pdb_id}'.\n"
              "If your protein has PDB ID, pls check the ID or your internet connection.")
        print("Proceeding with geometric inference ...\n")
        return None
    data = r.json()
    return data['rcsb_entry_info']['disulfide_bond_count']

def read_pdb_file(file_name: str) -> Structure:
    """
    Returns the structure contained in a PDB file.

    Args:
        file_name (str): PDB file name.

    Returns:
        Structure: Protein structure.
    """

    parser = PDBParser(QUIET=True)

    try:
        structure = parser.get_structure("protein", file_name)
    except FileNotFoundError:
        raise FileNotFoundError(f"File '{file_name}' not found.")
    except Exception as e:
        sys.exit(f"FileFormatError: Error parsing PDB file: {e}")

    return structure


def discard_residue(res: Residue, model_type: str) -> bool:
    """
    Determines if a residue should be discarded based on B-factor and pLDDT,
    depending on model type (experimental or AlphaFold model).

    Args:
        res (Residue): Residue to check.
        model_type (str): Type of model ('alphafold' or 'experimental')

    Returns:
        bool: True if residue should be discarded, False otherwise.
    """

    if not model_type:
        return False

    threshold = 50 if model_type == "alphafold" else 30

    for atom in res:

        if (   (model_type == "alphafold"    and atom.get_bfactor() < threshold) 
            or (model_type == "experimental" and atom.get_bfactor() > threshold)):
            return True

    return False


def get_cysteines(structure: Structure) -> list:
    """
    Extracts CYS residues from the main structure.

    Args:
        structure (Structure): Protein structure read from a PDB file.

    Returns:
        list: List of CYS residues in the protein structure.
    """

    structure_name = structure.header.get("name")

    if structure_name:
        if "alphafold" in structure_name.strip().lower():
            model_type = "alphafold"
        else:
            model_type = "experimental"
    else:
        model_type = ""

    cysteines = []

    for model in structure:
        for chain in model:
            for res in chain:
                if (    res.get_resname() == "CYS" 
                    and not discard_residue(res, model_type)):
                    cysteines.append(res)

    return cysteines


def calculate_cysteines_distance(cys1: Residue, cys2: Residue) -> float:
    """
    Calculates the Euclidean distance  (angstrom) between two CYS sulfur atoms.

    Args:
        res1 (Residue): First CYS residue.
        res2 (Residue): Second CYS residue.

    Returns:
        float: Distance between CYS sulfur atoms.
    """

    return cys1["SG"] - cys2["SG"]


def calculate_dihedral_angle(cys1: Residue, cys2: Residue) -> float:
    """
    Calculates the dihedral angle (degrees) between two CYS residues.

    Args:
        cys1 (Residue): First CYS residue.
        cys2 (Residue): Second CYS residue.

    Returns:
        float: Dihedral angle between CYS residues.
    """

    atom1 = cys1["CB"]
    atom2 = cys1["SG"]
    atom3 = cys2["SG"]
    atom4 = cys2["CB"]

    angle_radians = vectors.calc_dihedral(
        atom1.get_vector(), atom2.get_vector(),
        atom3.get_vector(), atom4.get_vector()
        )

    angle_degrees = math.degrees(angle_radians)

    return abs(angle_degrees)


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


def main():

    print("-----------------------------------------")
    print("        PDB Disulfide Bond Finder        ")
    print("Collect if SG-SG distance is within 1-3 Å")
    print("-----------------------------------------\n")
    parser = argparse.ArgumentParser(description="Find potential disulfide bonds in a PDB file.")
    parser.add_argument('pdb_file', type=str,
                        help='Input PDB file name')
    args      = parser.parse_args()
    file_name = args.pdb_file
    if not file_name.endswith('.pdb'):
        raise ValueError('Input structure file must be a PDB file.')

    ss_count = get_ss_count_from_rcsb(file_name)
    if ss_count == 0:
        print(f"No disulfide bonds reported in RCSB for '{file_name}'.")
        return
    else:
        structure       = read_pdb_file(file_name)
        cysteines       = get_cysteines(structure)
        disulfide_bonds = find_disulfide_bonds(cysteines)

        if disulfide_bonds:
            print(f"Potential disulfide bonds found in '{file_name}': ")
            fout = open('potential_ss_bonds.txt', 'w')
            fout.write("# CYS1_chainID  CYS1_resID CYS2_chainID  CYS2_resID  Distance(Å)  Dihedral(º)\n")
            for bond in disulfide_bonds:
                info = (bond[0].get_parent().id, bond[0].id[1],
                        bond[1].get_parent().id, bond[1].id[1],
                        bond[2], bond[3])
                fout.write(f"{info[0]:8s}{info[1]:<8d}{info[2]:8s}"
                           f"{info[3]:<8d}{info[4]:<8.2f}{info[5]:<8.2f}\n")
                print(f"* CYS {info[0]:3s} {info[1]:<6d} - CYS {info[2]:3s} {info[3]:<6d} "
                      f"| Distance: {info[4]:.2f} Å | Angle: {info[5]:.2f}º")
            fout.close()
            print(f"\nResults saved in 'potential_ss_bonds.txt'.")

            if ss_count is not None:
                print(f"\nNote: {ss_count} disulfide bond(s) reported in RCSB.")
                if ss_count != len(disulfide_bonds):
                    print(f"Warning: Number of inferred bonds ({len(disulfide_bonds)}) does not match RCSB report ({ss_count}).")

            print("IMPORTANT NOTE: Pls verify the results carefully by comparing with original PDB header info SSBOND!!!\n"
                  "The residue id in your PDB file may differ from RCSB if you have made some preprocessing about reindex.\n"
                  "The criterion is loose, so if your PDB is an experimental structure, pls remove redundant bond(s) in potential_ss_bonds.txt based on SSBOND.\n")
        else:
            print(f"Potential disulfide bonds NOT found in '{file_name}'.")


if __name__ == "__main__":
    main()
