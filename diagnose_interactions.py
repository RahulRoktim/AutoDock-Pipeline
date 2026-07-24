from pathlib import Path

import MDAnalysis as mda
from rdkit import Chem
from rdkit.Chem import rdMolTransforms


ROOT = Path(
    r"C:\DRUG DESIGN PROJECTS\AutoDock_Pipeline"
)

RECEPTOR = (
    ROOT
    / "data"
    / "benchmark"
    / "3BBT.pdb"
)

CRYSTAL = (
    ROOT
    / "output"
    / "validation"
    / "redocking"
    / "reference_ligand.pdb"
)

CRYSTAL_SDF = (
    ROOT
    / "output"
    / "validation"
    / "redocking"
    / "reference_ligand.sdf"
)

TOP_POSE = (
    ROOT
    / "output"
    / "validation"
    / "redocking"
    / "top_redocked_pose.pdb"
)


def minimum_distance(
    receptor_file,
    ligand_file,
):

    protein = mda.Universe(
        str(receptor_file)
    )

    ligand = mda.Universe(
        str(ligand_file)
    )

    protein_atoms = protein.select_atoms(
        "protein"
    )

    ligand_atoms = ligand.atoms

    protein_xyz = (
        protein_atoms.positions
    )

    ligand_xyz = (
        ligand_atoms.positions
    )

    minimum = None

    minimum_pair = None

    for ligand_atom in ligand_atoms:

        delta = (
            protein_xyz
            - ligand_atom.position
        )

        distances = (
            (
                delta ** 2
            ).sum(
                axis=1
            )
            ** 0.5
        )

        index = distances.argmin()

        distance = float(
            distances[index]
        )

        if (
            minimum is None
            or distance < minimum
        ):

            minimum = distance

            protein_atom = (
                protein_atoms[index]
            )

            minimum_pair = (
                ligand_atom.name,
                protein_atom.resname,
                protein_atom.resid,
                protein_atom.name,
            )

    return (
        minimum,
        minimum_pair,
    )


def count_nearby_residues(
    receptor_file,
    ligand_file,
    cutoff=6.0,
):

    protein = mda.Universe(
        str(receptor_file)
    )

    ligand = mda.Universe(
        str(ligand_file)
    )

    protein_atoms = protein.select_atoms(
        "protein"
    )

    ligand_xyz = (
        ligand.atoms.positions
    )

    nearby = set()

    for atom in protein_atoms:

        delta = (
            ligand_xyz
            - atom.position
        )

        distances = (
            (
                delta ** 2
            ).sum(
                axis=1
            )
            ** 0.5
        )

        if float(
            distances.min()
        ) <= cutoff:

            nearby.add(
                (
                    atom.resname,
                    int(atom.resid),
                    str(atom.segid),
                )
            )

    return sorted(
        nearby
    )


def inspect_rdkit(
    label,
    path,
):

    print()
    print("-" * 60)
    print(label)
    print("-" * 60)

    suffix = (
        path.suffix.lower()
    )

    if suffix == ".sdf":

        supplier = Chem.SDMolSupplier(
            str(path),
            removeHs=False,
            sanitize=False,
        )

        molecule = None

        for candidate in supplier:

            if candidate is not None:

                molecule = candidate
                break

    else:

        molecule = Chem.MolFromPDBFile(
            str(path),
            removeHs=False,
            sanitize=False,
        )

    if molecule is None:

        print(
            "RDKit load       : FAILED"
        )

        return

    print(
        "RDKit load       : OK"
    )

    print(
        "Atoms            : "
        f"{molecule.GetNumAtoms()}"
    )

    print(
        "Heavy atoms      : "
        f"{molecule.GetNumHeavyAtoms()}"
    )

    print(
        "Bonds            : "
        f"{molecule.GetNumBonds()}"
    )

    print(
        "Conformers       : "
        f"{molecule.GetNumConformers()}"
    )

    aromatic_atoms = sum(
        1
        for atom in molecule.GetAtoms()
        if atom.GetIsAromatic()
    )

    aromatic_bonds = sum(
        1
        for bond in molecule.GetBonds()
        if bond.GetIsAromatic()
    )

    print(
        "Aromatic atoms   : "
        f"{aromatic_atoms}"
    )

    print(
        "Aromatic bonds   : "
        f"{aromatic_bonds}"
    )

    formal_charge = sum(
        atom.GetFormalCharge()
        for atom in molecule.GetAtoms()
    )

    print(
        "Formal charge    : "
        f"{formal_charge}"
    )

    try:

        Chem.SanitizeMol(
            molecule
        )

        print(
            "Sanitization     : PASS"
        )

    except Exception as error:

        print(
            "Sanitization     : FAIL"
        )

        print(
            "Sanitize error   : "
            f"{type(error).__name__}: "
            f"{error}"
        )


def inspect_geometry(
    label,
    ligand_file,
):

    print()
    print("-" * 60)
    print(label)
    print("-" * 60)

    minimum, pair = (
        minimum_distance(
            RECEPTOR,
            ligand_file,
        )
    )

    nearby = (
        count_nearby_residues(
            RECEPTOR,
            ligand_file,
            cutoff=6.0,
        )
    )

    print(
        "Minimum distance : "
        f"{minimum:.3f} A"
    )

    print(
        "Closest pair     : "
        f"{pair}"
    )

    print(
        "Residues <= 6 A  : "
        f"{len(nearby)}"
    )

    print(
        "Nearby residues  :"
    )

    for residue in nearby:

        print(
            "  "
            f"{residue}"
        )


print("=" * 60)
print("Interaction Validation Diagnostic")
print("=" * 60)

print(
    "Receptor : "
    f"{RECEPTOR}"
)

inspect_geometry(
    "CRYSTAL PDB GEOMETRY",
    CRYSTAL,
)

inspect_geometry(
    "TOP POSE PDB GEOMETRY",
    TOP_POSE,
)

inspect_rdkit(
    "CRYSTAL PDB CHEMISTRY",
    CRYSTAL,
)

inspect_rdkit(
    "CRYSTAL SDF CHEMISTRY",
    CRYSTAL_SDF,
)

inspect_rdkit(
    "TOP POSE PDB CHEMISTRY",
    TOP_POSE,
)

print()
print("=" * 60)
print("Diagnostic Complete")
print("=" * 60)