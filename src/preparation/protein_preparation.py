"""
protein_preparation.py

Validates and summarizes an input protein structure.
"""

from pathlib import Path
from Bio.PDB import PDBParser


class ProteinPreparation:

    def __init__(self, config):

        self.config = config

        self.protein = Path(
            config["paths"]["protein"]
        )

    def run(self):

        if not self.protein.exists():

            raise FileNotFoundError(
                f"Protein file not found:\n{self.protein}"
            )

        parser = PDBParser(
            QUIET=True
        )

        structure = parser.get_structure(
            "protein",
            str(self.protein),
        )

        atoms = list(
            structure.get_atoms()
        )

        residues = list(
            structure.get_residues()
        )

        chains = list(
            structure.get_chains()
        )

        hetero = sum(
            1
            for residue in residues
            if residue.id[0].startswith("H")
        )

        water = sum(
            1
            for residue in residues
            if residue.get_resname() in (
                "HOH",
                "WAT",
            )
        )

        print()

        print("=" * 60)
        print("Protein Summary")
        print("=" * 60)

        print(
            f"File       : {self.protein.name}"
        )

        print(
            f"Atoms      : {len(atoms)}"
        )

        print(
            f"Residues   : {len(residues)}"
        )

        print(
            f"Chains     : {len(chains)}"
        )

        print(
            f"HETATM     : {hetero}"
        )

        print(
            f"Water      : {water}"
        )

        print("=" * 60)

        return {
            "file": self.protein,
            "atoms": len(atoms),
            "residues": len(residues),
            "chains": len(chains),
            "hetero": hetero,
            "water": water,
        }