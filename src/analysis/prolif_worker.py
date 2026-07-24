import argparse
import json
import warnings
from pathlib import Path

from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate
import prolif as plf

# Diagnostic fix C (root cause): the native worker crash observed on some
# poses (non-zero OS exit, e.g. Windows 0xC000... codes recorded in
# interaction_failures.csv) coincided with MDAnalysis >= 2.8. Surface a clear,
# non-fatal warning so the fragile dependency is visible in the worker's own
# stderr; pin MDAnalysis < 2.8 in the interaction_analysis environment if the
# crashes persist. Wrapped so a missing/renamed MDAnalysis never breaks import.
try:
    import MDAnalysis as _mda

    _mda_major_minor = tuple(
        int(part)
        for part in str(_mda.__version__).split(".")[:2]
        if part.isdigit()
    )

    if _mda_major_minor >= (2, 8):
        warnings.warn(
            f"MDAnalysis {_mda.__version__} detected. ProLIF interaction "
            "analysis has shown intermittent native crashes with "
            "MDAnalysis >= 2.8 on some docked poses; pin MDAnalysis < 2.8 in "
            "the interaction_analysis environment if analysis fails.",
            RuntimeWarning,
        )
except Exception:
    pass


STANDARD_AMINO_ACIDS = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
    "SEC",
    "PYL",
}


def load_receptor(path):

    path = Path(path).resolve()

    molecule = Chem.MolFromPDBFile(
        str(path),
        removeHs=False,
        sanitize=True,
    )

    if molecule is None:

        raise RuntimeError(
            f"Could not load receptor: {path}"
        )

    editable = Chem.RWMol(
        molecule
    )

    atoms_to_remove = []

    for atom in editable.GetAtoms():

        residue_info = (
            atom.GetPDBResidueInfo()
        )

        if residue_info is None:

            atoms_to_remove.append(
                atom.GetIdx()
            )

            continue

        residue_name = (
            residue_info
            .GetResidueName()
            .strip()
            .upper()
        )

        if (
            residue_name
            not in STANDARD_AMINO_ACIDS
        ):

            atoms_to_remove.append(
                atom.GetIdx()
            )

    for atom_index in sorted(
        atoms_to_remove,
        reverse=True,
    ):

        editable.RemoveAtom(
            atom_index
        )

    filtered_molecule = (
        editable.GetMol()
    )

    if (
        filtered_molecule.GetNumAtoms()
        == 0
    ):

        raise RuntimeError(
            "Receptor filtering removed "
            "all atoms."
        )

    Chem.SanitizeMol(
        filtered_molecule
    )

    print(
        "Filtered receptor atoms: "
        f"{filtered_molecule.GetNumAtoms()}"
    )

    return plf.Molecule(
        filtered_molecule
    )


def load_docked_pose(path):

    path = Path(path).resolve()

    pdbqt_molecule = (
        PDBQTMolecule.from_file(
            str(path),
            skip_typing=True,
        )
    )

    rdkit_molecules = (
        RDKitMolCreate.from_pdbqt_mol(
            pdbqt_molecule
        )
    )

    valid_molecules = [
        molecule
        for molecule in rdkit_molecules
        if molecule is not None
    ]

    if not valid_molecules:

        raise RuntimeError(
            "Could not reconstruct "
            f"docked pose: {path}"
        )

    best_pose = valid_molecules[0]

    return plf.Molecule.from_rdkit(
        best_pose,
        resname="LIG",
        resnumber=1,
        chain="L",
    )


def count_interactions(dataframe):

    counts = {
        "hydrogen_bonds": 0,
        "hydrophobic_contacts": 0,
        "pi_pi_stacking": 0,
        "pi_cation": 0,
        "salt_bridges": 0,
        "metal_complexes": 0,
        "halogen_bonds": 0,
    }

    interaction_map = {
        "HBDonor":
            "hydrogen_bonds",
        "HBAcceptor":
            "hydrogen_bonds",
        "Hydrophobic":
            "hydrophobic_contacts",
        "PiStacking":
            "pi_pi_stacking",
        "PiCation":
            "pi_cation",
        "CationPi":
            "pi_cation",
        "Cationic":
            "salt_bridges",
        "Anionic":
            "salt_bridges",
        "MetalAcceptor":
            "metal_complexes",
        "MetalDonor":
            "metal_complexes",
        "XBAcceptor":
            "halogen_bonds",
        "XBDonor":
            "halogen_bonds",
    }

    for column in dataframe.columns:

        try:

            interaction_name = str(
                column[-1]
            )

            key = interaction_map.get(
                interaction_name
            )

            if key is None:

                continue

            count = int(
                dataframe[column]
                .fillna(False)
                .astype(bool)
                .sum()
            )

            counts[key] += count

        except Exception:

            continue

    return counts


def get_binding_residues(dataframe):

    residues = set()

    for column in dataframe.columns:

        try:

            active = (
                dataframe[column]
                .fillna(False)
                .astype(bool)
                .any()
            )

            if not active:

                continue

            residue = str(
                column[1]
            )

            residue_name = (
                residue[:3]
                .upper()
            )

            if (
                residue_name
                not in STANDARD_AMINO_ACIDS
            ):

                continue

            residues.add(
                residue
            )

        except Exception:

            continue

    return sorted(
        residues
    )


def get_lignetwork_path(
    output_path,
):

    return (
        output_path.parent
        / (
            output_path.stem
            .replace(
                "_interactions",
                "",
            )
            + "_lignetwork.html"
        )
    )


def save_lignetwork(
    fingerprint,
    ligand,
    output_path,
):

    network_path = (
        get_lignetwork_path(
            output_path
        )
    )

    view = (
        fingerprint.plot_lignetwork(
            ligand,
            kind="frame",
            frame=0,
            display_all=True,
            width="100%",
            height="600px",
        )
    )

    view.save(
        str(network_path)
    )

    if not network_path.exists():

        raise RuntimeError(
            "LigNetwork file was not "
            f"created: {network_path}"
        )

    return network_path


def remove_stale_lignetwork(
    output_path,
):

    network_path = (
        get_lignetwork_path(
            output_path
        )
    )

    if network_path.exists():

        network_path.unlink()

        print(
            "Removed stale LigNetwork: "
            f"{network_path.name}"
        )


def main():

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

    args = parser.parse_args()

    receptor_path = Path(
        args.receptor
    ).resolve()

    pose_path = Path(
        args.ligand
    ).resolve()

    output_path = Path(
        args.output
    ).resolve()

    if not receptor_path.exists():

        raise FileNotFoundError(
            "Receptor file does not exist: "
            f"{receptor_path}"
        )

    if not pose_path.exists():

        raise FileNotFoundError(
            "Docked pose does not exist: "
            f"{pose_path}"
        )

    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    fingerprint_path = (
        output_path.parent
        / f"{pose_path.stem}_fingerprint.pkl"
    )

    protein = load_receptor(
        receptor_path
    )

    ligand = load_docked_pose(
        pose_path
    )

    fingerprint = plf.Fingerprint(
        interactions=[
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
        ],
        count=True,
    )

    fingerprint.run_from_iterable(
        [ligand],
        protein,
        progress=False,
        n_jobs=1,
    )

    fingerprint.to_pickle(
        fingerprint_path
    )

    dataframe = (
        fingerprint.to_dataframe()
    )

    counts = count_interactions(
        dataframe
    )

    binding_residues = (
        get_binding_residues(
            dataframe
        )
    )

    interaction_score = sum(
        counts.values()
    )

    lignetwork_path = None

    if interaction_score > 0:

        lignetwork_path = (
            save_lignetwork(
                fingerprint,
                ligand,
                output_path,
            )
        )

    else:

        remove_stale_lignetwork(
            output_path
        )

        print(
            "No interactions detected."
        )

        print(
            "LigNetwork generation skipped "
            "because there are no interaction "
            "edges to visualize."
        )

    result = {
        **counts,
        "binding_residues":
            binding_residues,
        "interaction_score":
            interaction_score,
        "pose_analyzed":
            pose_path.name,
        "pose_rank":
            1,
        "receptor_analyzed":
            receptor_path.name,
        "fingerprint_file":
            str(fingerprint_path),
        "lignetwork_file":
            (
                str(lignetwork_path)
                if lignetwork_path
                is not None
                else None
            ),
        "status":
            (
                "Calculated from Vina docked pose"
                if interaction_score > 0
                else "No interactions detected"
            ),
    }

    with open(
        output_path,
        "w",
        encoding="utf-8",
    ) as file:

        json.dump(
            result,
            file,
            indent=4,
        )

    print(
        "Fingerprint saved: "
        f"{fingerprint_path.name}"
    )

    if lignetwork_path is not None:

        print(
            "LigNetwork saved: "
            f"{lignetwork_path.name}"
        )

    else:

        print(
            "LigNetwork skipped: "
            "no interactions detected"
        )

    print(
        "Total interactions: "
        f"{interaction_score}"
    )


if __name__ == "__main__":

    main()