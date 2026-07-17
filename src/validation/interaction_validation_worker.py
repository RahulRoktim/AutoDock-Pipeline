"""
interaction_validation_worker.py

Independent ProLIF interaction fingerprint worker for crystallographic
interaction recovery validation.

The worker analyzes exactly one protein-ligand structure and writes a
normalized residue-level interaction fingerprint to JSON.

Protein structures with explicit hydrogens are analyzed directly.
Protein structures without explicit hydrogens use ProLIF's documented
implicit-hydrogen workflow.

This file is intended to execute inside the interaction_analysis
Conda environment.
"""

import argparse
import json
from pathlib import Path

import MDAnalysis as mda
import prolif as plf
from rdkit import Chem


INTERACTIONS = [
    "HBDonor",
    "HBAcceptor",
    "Hydrophobic",
    "PiStacking",
    "PiCation",
    "CationPi",
    "Cationic",
    "Anionic",
    "MetalAcceptor",
    "MetalDonor",
    "XBAcceptor",
    "XBDonor",
]


def parse_arguments():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--receptor",
        required=True,
    )

    parser.add_argument(
        "--ligand",
        required=True,
    )

    parser.add_argument(
        "--output",
        required=True,
    )

    return parser.parse_args()


def guess_element(atom_name):

    value = (
        str(atom_name)
        .strip()
        .upper()
    )

    while value and value[0].isdigit():
        value = value[1:]

    two_character = {
        "CL",
        "BR",
        "FE",
        "ZN",
        "MG",
        "MN",
        "CA",
        "NA",
        "CU",
        "CO",
        "NI",
    }

    if len(value) >= 2:

        candidate = value[:2]

        if candidate in two_character:
            return candidate.title()

    if value:
        return value[0].upper()

    return "C"


def ensure_elements(universe):

    if hasattr(
        universe.atoms,
        "elements",
    ):
        return

    elements = [
        guess_element(atom.name)
        for atom in universe.atoms
    ]

    universe.add_TopologyAttr(
        "elements",
        elements,
    )


def count_explicit_hydrogens(
    atoms,
):

    count = 0

    for atom in atoms:

        element = str(
            atom.element
        ).strip().upper()

        if element == "H":

            count += 1

    return count


def load_protein(receptor_file):

    universe = mda.Universe(
        str(receptor_file)
    )

    ensure_elements(
        universe
    )

    protein_atoms = universe.select_atoms(
        "protein"
    )

    if len(protein_atoms) == 0:

        raise RuntimeError(
            "No protein atoms were detected "
            "in the receptor structure."
        )

    explicit_hydrogen_count = (
        count_explicit_hydrogens(
            protein_atoms
        )
    )

    if explicit_hydrogen_count > 0:

        conversion_mode = (
            "EXPLICIT_HYDROGEN_TOPOLOGY"
        )

        use_implicit_hydrogens = False

        protein = plf.Molecule.from_mda(
            protein_atoms,
        )

    else:

        conversion_mode = (
            "PROLIF_IMPLICIT_HYDROGEN"
        )

        use_implicit_hydrogens = True

        protein = plf.Molecule.from_mda(
            protein_atoms,
            NoImplicit=False,
        )

    print(
        "Protein atoms      : "
        f"{len(protein_atoms)}"
    )

    print(
        "Explicit hydrogens : "
        f"{explicit_hydrogen_count}"
    )

    print(
        "Protein conversion : "
        f"{conversion_mode}"
    )

    return (
        protein,
        use_implicit_hydrogens,
        explicit_hydrogen_count,
        conversion_mode,
    )


def load_ligand(ligand_file):

    suffix = (
        ligand_file.suffix.lower()
    )

    molecule = None

    if suffix == ".sdf":

        supplier = Chem.SDMolSupplier(
            str(ligand_file),
            removeHs=False,
            sanitize=True,
        )

        for candidate in supplier:

            if candidate is not None:

                molecule = candidate
                break

    elif suffix == ".pdb":

        molecule = Chem.MolFromPDBFile(
            str(ligand_file),
            removeHs=False,
            sanitize=True,
        )

    else:

        raise RuntimeError(
            "Unsupported ligand format for "
            "interaction validation: "
            f"{suffix}"
        )

    if molecule is None:

        raise RuntimeError(
            "RDKit could not load ligand: "
            f"{ligand_file}"
        )

    if molecule.GetNumConformers() == 0:

        raise RuntimeError(
            "Ligand contains no 3D conformer: "
            f"{ligand_file}"
        )

    return plf.Molecule.from_rdkit(
        molecule
    )


def normalize_residue(
    residue,
):

    return str(
        residue
    )


def value_is_detected(
    value,
):

    try:

        return int(
            value
        ) > 0

    except (
        TypeError,
        ValueError,
    ):

        return bool(
            value
        )


def extract_fingerprint(
    dataframe,
):

    residue_interactions = {}

    if dataframe.empty:

        return {
            "residue_interactions": {},
            "interaction_pairs": [],
            "binding_residues": [],
            "interaction_type_counts": {},
            "total_interaction_pairs": 0,
        }

    for column in dataframe.columns:

        if not isinstance(
            column,
            tuple,
        ):

            continue

        if len(column) < 3:

            continue

        protein_residue = (
            normalize_residue(
                column[1]
            )
        )

        interaction_type = str(
            column[2]
        )

        values = dataframe[
            column
        ]

        detected = any(
            value_is_detected(
                value
            )
            for value in values
        )

        if not detected:

            continue

        residue_interactions.setdefault(
            protein_residue,
            set(),
        )

        residue_interactions[
            protein_residue
        ].add(
            interaction_type
        )

    normalized = {
        residue: sorted(
            interaction_types
        )
        for residue, interaction_types
        in sorted(
            residue_interactions.items()
        )
    }

    interaction_pairs = []

    interaction_type_counts = {}

    for residue, interaction_types in (
        normalized.items()
    ):

        for interaction_type in (
            interaction_types
        ):

            interaction_pairs.append(
                {
                    "residue":
                        residue,
                    "interaction_type":
                        interaction_type,
                }
            )

            interaction_type_counts[
                interaction_type
            ] = (
                interaction_type_counts.get(
                    interaction_type,
                    0,
                )
                + 1
            )

    return {
        "residue_interactions":
            normalized,
        "interaction_pairs":
            interaction_pairs,
        "binding_residues":
            sorted(
                normalized.keys()
            ),
        "interaction_type_counts":
            dict(
                sorted(
                    interaction_type_counts.items()
                )
            ),
        "total_interaction_pairs":
            len(
                interaction_pairs
            ),
    }


def main():

    args = parse_arguments()

    receptor_file = Path(
        args.receptor
    ).resolve()

    ligand_file = Path(
        args.ligand
    ).resolve()

    output_file = Path(
        args.output
    ).resolve()

    if not receptor_file.exists():

        raise FileNotFoundError(
            "Receptor file not found: "
            f"{receptor_file}"
        )

    if not ligand_file.exists():

        raise FileNotFoundError(
            "Ligand file not found: "
            f"{ligand_file}"
        )

    output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    (
        protein,
        use_implicit_hydrogens,
        explicit_hydrogen_count,
        conversion_mode,
    ) = load_protein(
        receptor_file
    )

    ligand = load_ligand(
        ligand_file
    )

    fingerprint = plf.Fingerprint(
        interactions=INTERACTIONS,
        count=True,
        implicit_hydrogens=(
            use_implicit_hydrogens
        ),
    )

    print(
        "Fingerprint H mode: "
        + (
            "IMPLICIT"
            if use_implicit_hydrogens
            else "EXPLICIT"
        )
    )

    fingerprint.run_from_iterable(
        [ligand],
        protein,
        progress=False,
        n_jobs=1,
    )

    dataframe = (
        fingerprint.to_dataframe()
    )

    print(
        "Fingerprint rows   : "
        f"{len(dataframe.index)}"
    )

    print(
        "Fingerprint columns: "
        f"{len(dataframe.columns)}"
    )

    fingerprint_result = (
        extract_fingerprint(
            dataframe
        )
    )

    result = {
        "status":
            "CALCULATED",
        "receptor_file":
            str(receptor_file),
        "ligand_file":
            str(ligand_file),
        "interaction_engine":
            "ProLIF",
        "interaction_definitions":
            INTERACTIONS,
        "protein_conversion_mode":
            conversion_mode,
        "explicit_protein_hydrogens":
            explicit_hydrogen_count,
        "fingerprint_implicit_hydrogens":
            use_implicit_hydrogens,
        **fingerprint_result,
    }

    with output_file.open(
        "w",
        encoding="utf-8",
    ) as json_file:

        json.dump(
            result,
            json_file,
            indent=4,
        )

    print(
        "Interaction fingerprint calculated."
    )

    print(
        "Binding residues : "
        f"{len(result['binding_residues'])}"
    )

    print(
        "Interaction pairs: "
        f"{result['total_interaction_pairs']}"
    )

    print(
        "Output           : "
        f"{output_file}"
    )


if __name__ == "__main__":

    main()