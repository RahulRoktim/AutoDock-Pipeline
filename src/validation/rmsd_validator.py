"""
rmsd_validator.py

Target-agnostic crystallographic redocking RMSD validation.

Docked poses are reconstructed from Meeko-generated Vina PDBQT output
using Meeko's embedded SMILES and SMILES-to-PDBQT atom mapping.

The reconstructed RDKit molecules are compared directly against the
crystallographic reference ligand using symmetry-aware, in-place
heavy-atom RMSD.

No pre-alignment of the docked pose is performed.

No protein names, ligand names, residue codes, target families,
or target-specific coordinates are hard-coded.
"""

import csv
import json
import math
from pathlib import Path

from meeko import PDBQTMolecule
from meeko import RDKitMolCreate

from rdkit import Chem
from rdkit.Chem import rdMolAlign


class RMSDValidator:

    DEFAULT_PASS_THRESHOLD = 2.0

    def __init__(
        self,
        redocking_result,
        preparation_result,
        pass_threshold=None,
    ):

        self.redocking_result = redocking_result
        self.preparation_result = preparation_result

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        if pass_threshold is None:
            pass_threshold = self.DEFAULT_PASS_THRESHOLD

        self.pass_threshold = float(
            pass_threshold
        )

        if self.pass_threshold <= 0:
            raise ValueError(
                "RMSD pass threshold must be "
                "greater than zero."
            )

        self.output_dir = (
            self.project_root
            / "output"
            / "validation"
            / "redocking"
        )

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.report_file = (
            self.output_dir
            / "rmsd_validation.json"
        )

        self.csv_file = (
            self.output_dir
            / "rmsd_by_pose.csv"
        )

    def _resolve_path(
        self,
        value,
    ):

        path = Path(value)

        if not path.is_absolute():
            path = (
                self.project_root
                / path
            )

        return path.resolve()

    def _write_json_report(
        self,
        result,
    ):

        with self.report_file.open(
            "w",
            encoding="utf-8",
        ) as json_file:

            json.dump(
                result,
                json_file,
                indent=4,
            )

    def _write_csv_report(
        self,
        pose_results,
    ):

        with self.csv_file.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as csv_file:

            writer = csv.DictWriter(
                csv_file,
                fieldnames=[
                    "pose_rank",
                    "affinity_kcal_mol",
                    "rmsd_angstrom",
                    "pose_reproduced",
                ],
            )

            writer.writeheader()

            for pose in pose_results:

                writer.writerow(
                    {
                        "pose_rank":
                            pose["pose_rank"],
                        "affinity_kcal_mol":
                            pose[
                                "affinity_kcal_mol"
                            ],
                        "rmsd_angstrom":
                            pose["rmsd_angstrom"],
                        "pose_reproduced":
                            pose["pose_reproduced"],
                    }
                )

    def _build_not_applicable_result(
        self,
        reason,
    ):

        result = {
            "status":
                "NOT_APPLICABLE",
            "reason":
                reason,
            "metric":
                "symmetry-aware in-place RMSD",
            "rmsd_method":
                "RDKit rdMolAlign.CalcRMS",
            "pose_reconstruction":
                "Meeko RDKitMolCreate",
            "pass_threshold_angstrom":
                self.pass_threshold,
            "top_pose_rmsd_angstrom":
                None,
            "best_pose_rmsd_angstrom":
                None,
            "best_pose_rank":
                None,
            "top_pose_pass":
                None,
            "sampling_pass":
                None,
            "pose_count":
                0,
            "pose_results":
                [],
        }

        self._write_json_report(
            result
        )

        return result

    def _load_reference_molecule(
        self,
        reference_sdf,
    ):

        supplier = Chem.SDMolSupplier(
            str(reference_sdf),
            removeHs=False,
            sanitize=True,
        )

        molecules = [
            molecule
            for molecule in supplier
            if molecule is not None
        ]

        if len(molecules) != 1:
            raise RuntimeError(
                "RMSD validation requires "
                "exactly one valid reference "
                "ligand molecule. "
                f"Found: {len(molecules)}."
            )

        molecule = molecules[0]

        if molecule.GetNumConformers() == 0:
            raise RuntimeError(
                "Reference ligand contains "
                "no coordinate conformer."
            )

        molecule = Chem.RemoveHs(
            molecule
        )

        if molecule.GetNumAtoms() == 0:
            raise RuntimeError(
                "Reference ligand contains "
                "no heavy atoms."
            )

        return molecule

    def _load_meeko_pose_molecule(
        self,
        redocked_poses,
    ):

        try:

            pdbqt_molecule = (
                PDBQTMolecule.from_file(
                    str(redocked_poses),
                    skip_typing=True,
                )
            )

        except Exception as error:

            raise RuntimeError(
                "Meeko could not parse the "
                "redocked Vina PDBQT file."
            ) from error

        try:

            molecule_list = (
                RDKitMolCreate
                .from_pdbqt_mol(
                    pdbqt_molecule
                )
            )

        except Exception as error:

            raise RuntimeError(
                "Meeko could not reconstruct "
                "the docked ligand chemical "
                "graph and coordinates from "
                "the PDBQT SMILES mapping."
            ) from error

        valid_molecules = [
            molecule
            for molecule in molecule_list
            if molecule is not None
        ]

        if len(valid_molecules) != 1:
            raise RuntimeError(
                "Expected exactly one "
                "reconstructed docked ligand. "
                f"Found: "
                f"{len(valid_molecules)}."
            )

        molecule = valid_molecules[0]

        if molecule.GetNumConformers() == 0:
            raise RuntimeError(
                "Meeko reconstructed the "
                "docked ligand but returned "
                "no pose conformers."
            )

        molecule = Chem.RemoveHs(
            molecule
        )

        if molecule.GetNumConformers() == 0:
            raise RuntimeError(
                "Docked heavy-atom molecule "
                "contains no conformers."
            )

        return molecule

    def _get_affinities(
        self,
        pose_count,
    ):

        affinities = (
            self.redocking_result.get(
                "affinities",
                []
            )
        )

        if affinities is None:
            affinities = []

        normalized = []

        for pose_index in range(
            pose_count
        ):

            if pose_index < len(
                affinities
            ):
                normalized.append(
                    affinities[pose_index]
                )
            else:
                normalized.append(
                    None
                )

        return normalized

    def _validate_chemical_compatibility(
        self,
        docked_molecule,
        reference_molecule,
    ):

        docked_atom_count = (
            docked_molecule.GetNumAtoms()
        )

        reference_atom_count = (
            reference_molecule.GetNumAtoms()
        )

        if (
            docked_atom_count
            != reference_atom_count
        ):
            raise RuntimeError(
                "Docked/reference heavy-atom "
                "count mismatch after Meeko "
                "reconstruction. "
                f"Docked: "
                f"{docked_atom_count}. "
                f"Reference: "
                f"{reference_atom_count}."
            )

        reference_matches_docked = (
            docked_molecule.HasSubstructMatch(
                reference_molecule
            )
        )

        docked_matches_reference = (
            reference_molecule.HasSubstructMatch(
                docked_molecule
            )
        )

        if not (
            reference_matches_docked
            and docked_matches_reference
        ):
            raise RuntimeError(
                "The Meeko-reconstructed "
                "docked ligand and the "
                "crystallographic reference "
                "ligand are not chemically "
                "equivalent under RDKit "
                "substructure matching."
            )

    def _calculate_pose_rmsd(
        self,
        docked_molecule,
        reference_molecule,
        conformer_id,
    ):

        rmsd = rdMolAlign.CalcRMS(
            docked_molecule,
            reference_molecule,
            prbId=conformer_id,
            refId=0,
            maxMatches=1000000,
            symmetrizeConjugatedTerminalGroups=True,
        )

        if not math.isfinite(rmsd):
            raise RuntimeError(
                "RDKit returned a non-finite "
                "RMSD value for conformer "
                f"{conformer_id}."
            )

        return float(rmsd)

    def _determine_status(
        self,
        top_pose_pass,
        sampling_pass,
    ):

        if top_pose_pass:
            return "PASS_TOP_RANKED"

        if sampling_pass:
            return (
                "PASS_SAMPLED_NOT_TOP_RANKED"
            )

        return "FAIL"

    def run(
        self,
    ):

        print()
        print("=" * 60)
        print(
            "Crystallographic Redocking "
            "RMSD Validation"
        )
        print("=" * 60)

        redocking_status = (
            self.redocking_result.get(
                "status"
            )
        )

        redocked_poses_value = (
            self.redocking_result.get(
                "redocked_poses"
            )
        )

        reference_sdf_value = (
            self.preparation_result.get(
                "reference_sdf"
            )
        )

        if (
            redocking_status
            == "NOT_APPLICABLE"
            or redocked_poses_value is None
            or reference_sdf_value is None
        ):

            result = (
                self._build_not_applicable_result(
                    (
                        "Crystallographic "
                        "redocking RMSD validation "
                        "cannot be performed "
                        "because no redocking "
                        "experiment is available."
                    )
                )
            )

            print(
                "RMSD validation : "
                "NOT APPLICABLE"
            )

            print(
                "Reason          : "
                f"{result['reason']}"
            )

            print()
            print(
                "RMSD report:"
            )
            print(
                self.report_file
            )
            print("=" * 60)
            print()

            return result

        if redocking_status != "COMPLETED":
            raise RuntimeError(
                "RMSD validation requires "
                "a completed redocking "
                "experiment. "
                f"Received status: "
                f"{redocking_status}"
            )

        redocked_poses = (
            self._resolve_path(
                redocked_poses_value
            )
        )

        reference_sdf = (
            self._resolve_path(
                reference_sdf_value
            )
        )

        if not redocked_poses.exists():
            raise FileNotFoundError(
                "Redocked pose PDBQT "
                "not found: "
                f"{redocked_poses}"
            )

        if not reference_sdf.exists():
            raise FileNotFoundError(
                "Reference ligand SDF "
                "not found: "
                f"{reference_sdf}"
            )

        reference_molecule = (
            self._load_reference_molecule(
                reference_sdf
            )
        )

        docked_molecule = (
            self._load_meeko_pose_molecule(
                redocked_poses
            )
        )

        self._validate_chemical_compatibility(
            docked_molecule,
            reference_molecule,
        )

        pose_count = (
            docked_molecule
            .GetNumConformers()
        )

        affinities = self._get_affinities(
            pose_count
        )

        pose_results = []

        conformer_ids = [
            conformer.GetId()
            for conformer
            in docked_molecule.GetConformers()
        ]

        for pose_index, conformer_id in enumerate(
            conformer_ids
        ):

            rmsd = self._calculate_pose_rmsd(
                docked_molecule,
                reference_molecule,
                conformer_id,
            )

            reproduced = (
                rmsd
                <= self.pass_threshold
            )

            pose_results.append(
                {
                    "pose_rank":
                        pose_index + 1,
                    "conformer_id":
                        conformer_id,
                    "affinity_kcal_mol":
                        affinities[pose_index],
                    "rmsd_angstrom":
                        round(
                            rmsd,
                            6,
                        ),
                    "pose_reproduced":
                        reproduced,
                }
            )

        top_pose = pose_results[0]

        best_pose = min(
            pose_results,
            key=lambda item:
                item["rmsd_angstrom"],
        )

        top_pose_rmsd = (
            top_pose["rmsd_angstrom"]
        )

        best_pose_rmsd = (
            best_pose["rmsd_angstrom"]
        )

        top_pose_pass = (
            top_pose_rmsd
            <= self.pass_threshold
        )

        sampling_pass = (
            best_pose_rmsd
            <= self.pass_threshold
        )

        status = self._determine_status(
            top_pose_pass,
            sampling_pass,
        )

        result = {
            "status":
                status,
            "reason":
                None,
            "metric":
                (
                    "symmetry-aware "
                    "in-place RMSD"
                ),
            "rmsd_method":
                (
                    "RDKit "
                    "rdMolAlign.CalcRMS"
                ),
            "pose_reconstruction":
                (
                    "Meeko PDBQTMolecule + "
                    "RDKitMolCreate"
                ),
            "atom_correspondence":
                (
                    "Meeko embedded SMILES and "
                    "SMILES IDX mapping; "
                    "RDKit symmetry-aware "
                    "substructure matching"
                ),
            "coordinate_frame":
                (
                    "native receptor/"
                    "crystallographic coordinate "
                    "frame; no pose pre-alignment"
                ),
            "hydrogen_policy":
                "heavy atoms only",
            "symmetry_handling":
                True,
            "pass_threshold_angstrom":
                self.pass_threshold,
            "reference_heavy_atoms":
                reference_molecule.GetNumAtoms(),
            "docked_heavy_atoms":
                docked_molecule.GetNumAtoms(),
            "pose_count":
                pose_count,
            "top_pose_rmsd_angstrom":
                top_pose_rmsd,
            "best_pose_rmsd_angstrom":
                best_pose_rmsd,
            "best_pose_rank":
                best_pose["pose_rank"],
            "top_pose_pass":
                top_pose_pass,
            "sampling_pass":
                sampling_pass,
            "pose_results":
                pose_results,
            "redocked_poses":
                str(redocked_poses),
            "reference_sdf":
                str(reference_sdf),
            "csv_report":
                str(self.csv_file),
        }

        self._write_csv_report(
            pose_results
        )

        self._write_json_report(
            result
        )

        print(
            "Pose reconstruction : "
            "MEEKO SMILES MAPPING"
        )

        print(
            "RMSD method         : "
            "SYMMETRY-AWARE IN-PLACE"
        )

        print(
            "Hydrogen policy     : "
            "HEAVY ATOMS ONLY"
        )

        print(
            "Pass threshold      : "
            f"{self.pass_threshold} A"
        )

        print(
            "Reference atoms     : "
            f"{reference_molecule.GetNumAtoms()}"
        )

        print(
            "Docked atoms        : "
            f"{docked_molecule.GetNumAtoms()}"
        )

        print(
            "Evaluated poses     : "
            f"{pose_count}"
        )

        print()

        print(
            "Top pose RMSD       : "
            f"{top_pose_rmsd:.3f} A"
        )

        print(
            "Best pose RMSD      : "
            f"{best_pose_rmsd:.3f} A"
        )

        print(
            "Best pose rank      : "
            f"{best_pose['pose_rank']}"
        )

        print()

        print(
            "Top-ranked pass     : "
            f"{top_pose_pass}"
        )

        print(
            "Sampling pass       : "
            f"{sampling_pass}"
        )

        print(
            "Validation status   : "
            f"{status}"
        )

        print()

        if status == "PASS_TOP_RANKED":

            print("Interpretation:")

            print(
                "The docking protocol "
                "reproduced the "
                "crystallographic pose within "
                "the predefined RMSD threshold "
                "and ranked the reproduced "
                "pose first."
            )

        elif (
            status
            == "PASS_SAMPLED_NOT_TOP_RANKED"
        ):

            print("Interpretation:")

            print(
                "The docking protocol sampled "
                "a crystallographic-like pose "
                "within the predefined RMSD "
                "threshold but did not rank "
                "that pose first."
            )

            print(
                "Pose sampling passed; "
                "ranking performance requires "
                "review."
            )

        else:

            print("Interpretation:")

            print(
                "No returned docking pose "
                "reproduced the "
                "crystallographic pose within "
                "the predefined RMSD threshold."
            )

            print(
                "The redocking protocol failed "
                "the current pose-reproduction "
                "criterion."
            )

        print()

        print("Pose RMSD CSV:")
        print(self.csv_file)

        print()

        print("RMSD validation report:")
        print(self.report_file)

        print("=" * 60)
        print()

        return result