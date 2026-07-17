"""
redocking_preparation.py

Target-agnostic preparation of a crystallographic reference ligand
for redocking validation.

The extracted crystallographic ligand PDB is read with RDKit.
Explicit hydrogens are added while preserving the original
heavy-atom crystallographic coordinates. The resulting molecule is
written to SDF and prepared using the same configured Meeko ligand
command used by the main docking workflow.

APO structures are handled as NOT_APPLICABLE.
"""

import json
import shutil
import subprocess
from pathlib import Path

from rdkit import Chem


class RedockingPreparation:

    def __init__(
        self,
        extraction_result,
        config,
    ):

        self.extraction_result = extraction_result
        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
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

        self.reference_sdf = (
            self.output_dir
            / "reference_ligand.sdf"
        )

        self.prepared_dir = (
            self.output_dir
            / "prepared"
        )

        self.prepared_ligand = (
            self.prepared_dir
            / "reference_ligand.pdbqt"
        )

        self.report_file = (
            self.output_dir
            / "redocking_preparation.json"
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

    def _write_report(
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

    def _build_not_applicable_result(
        self,
    ):

        result = {
            "status": "NOT_APPLICABLE",
            "reason": (
                "No crystallographic reference "
                "ligand is available for "
                "redocking preparation."
            ),
            "reference_pdb": None,
            "reference_sdf": None,
            "prepared_ligand": None,
            "heavy_atoms_before": 0,
            "heavy_atoms_after": 0,
            "explicit_hydrogens": 0,
            "preparation_command": None,
        }

        self._write_report(result)

        return result

    def _get_meeko_command(
        self,
    ):

        command = (
            self.config[
                "tools"
            ][
                "meeko"
            ][
                "ligand_command"
            ]
        )

        if not command:

            raise RuntimeError(
                "Configured Meeko ligand "
                "preparation command is empty."
            )

        return str(command)

    def _count_heavy_atoms(
        self,
        molecule,
    ):

        return sum(
            1
            for atom in molecule.GetAtoms()
            if atom.GetAtomicNum() > 1
        )

    def _count_explicit_hydrogens(
        self,
        molecule,
    ):

        return sum(
            1
            for atom in molecule.GetAtoms()
            if atom.GetAtomicNum() == 1
        )

    def _build_reference_sdf(
        self,
        reference_pdb,
    ):

        molecule = Chem.MolFromPDBFile(
            str(reference_pdb),
            sanitize=True,
            removeHs=False,
        )

        if molecule is None:

            raise RuntimeError(
                "RDKit could not parse the "
                "extracted crystallographic "
                "reference ligand PDB."
            )

        if molecule.GetNumConformers() == 0:

            raise RuntimeError(
                "Reference ligand has no "
                "3D coordinate conformer."
            )

        heavy_atoms_before = (
            self._count_heavy_atoms(
                molecule
            )
        )

        if heavy_atoms_before == 0:

            raise RuntimeError(
                "Reference ligand contains "
                "no heavy atoms."
            )

        molecule = Chem.AddHs(
            molecule,
            addCoords=True,
        )

        heavy_atoms_after = (
            self._count_heavy_atoms(
                molecule
            )
        )

        explicit_hydrogens = (
            self._count_explicit_hydrogens(
                molecule
            )
        )

        if (
            heavy_atoms_before
            != heavy_atoms_after
        ):

            raise RuntimeError(
                "Heavy-atom count changed while "
                "adding explicit hydrogens. "
                f"Before: {heavy_atoms_before}. "
                f"After: {heavy_atoms_after}."
            )

        if explicit_hydrogens == 0:

            raise RuntimeError(
                "RDKit preparation produced "
                "zero explicit hydrogen atoms."
            )

        for atom in molecule.GetAtoms():

            if (
                atom.GetAtomicNum() > 1
                and atom.GetNumImplicitHs() > 0
            ):

                raise RuntimeError(
                    "Reference molecule still "
                    "contains implicit hydrogens "
                    "after explicit hydrogen "
                    "addition. "
                    f"Atom index: "
                    f"{atom.GetIdx()}."
                )

        molecule.SetProp(
            "_Name",
            "reference_ligand",
        )

        writer = Chem.SDWriter(
            str(self.reference_sdf)
        )

        if writer is None:

            raise RuntimeError(
                "RDKit could not create the "
                "reference ligand SDF writer."
            )

        try:

            writer.write(molecule)

        finally:

            writer.close()

        if not self.reference_sdf.exists():

            raise RuntimeError(
                "Reference ligand SDF was "
                "not created."
            )

        if (
            self.reference_sdf.stat().st_size
            == 0
        ):

            raise RuntimeError(
                "Reference ligand SDF is empty."
            )

        verification_molecule = (
            Chem.MolFromMolFile(
                str(self.reference_sdf),
                sanitize=True,
                removeHs=False,
            )
        )

        if verification_molecule is None:

            raise RuntimeError(
                "RDKit could not read back the "
                "generated reference ligand SDF."
            )

        verified_heavy_atoms = (
            self._count_heavy_atoms(
                verification_molecule
            )
        )

        verified_hydrogens = (
            self._count_explicit_hydrogens(
                verification_molecule
            )
        )

        if (
            verified_heavy_atoms
            != heavy_atoms_before
        ):

            raise RuntimeError(
                "Reference SDF heavy-atom "
                "integrity check failed. "
                f"Expected: "
                f"{heavy_atoms_before}. "
                f"Read back: "
                f"{verified_heavy_atoms}."
            )

        if verified_hydrogens == 0:

            raise RuntimeError(
                "Reference SDF read-back "
                "contains zero explicit "
                "hydrogens."
            )

        return {
            "heavy_atoms_before":
                heavy_atoms_before,
            "heavy_atoms_after":
                heavy_atoms_after,
            "explicit_hydrogens":
                explicit_hydrogens,
            "verified_heavy_atoms":
                verified_heavy_atoms,
            "verified_hydrogens":
                verified_hydrogens,
        }

    def _prepare_with_meeko(
        self,
    ):

        if self.prepared_dir.exists():

            shutil.rmtree(
                self.prepared_dir
            )

        self.prepared_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        meeko_command = (
            self._get_meeko_command()
        )

        command = [
            meeko_command,
            "-i",
            str(self.reference_sdf),
            "--multimol_outdir",
            str(self.prepared_dir),
        ]

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(self.project_root),
        )

        if process.returncode != 0:

            raise RuntimeError(
                "\n"
                "Reference ligand Meeko "
                "preparation failed.\n\n"
                f"Command: "
                f"{' '.join(command)}\n\n"
                f"STDOUT:\n"
                f"{process.stdout.strip()}\n\n"
                f"STDERR:\n"
                f"{process.stderr.strip()}"
            )

        generated_files = sorted(
            self.prepared_dir.glob(
                "*.pdbqt"
            )
        )

        if len(generated_files) != 1:

            raise RuntimeError(
                "Redocking preparation expected "
                "exactly one PDBQT ligand, but "
                f"found {len(generated_files)}."
            )

        generated_ligand = (
            generated_files[0]
        )

        if (
            generated_ligand.resolve()
            != self.prepared_ligand.resolve()
        ):

            generated_ligand.replace(
                self.prepared_ligand
            )

        if not self.prepared_ligand.exists():

            raise RuntimeError(
                "Prepared reference ligand "
                "PDBQT was not created."
            )

        if (
            self.prepared_ligand.stat().st_size
            == 0
        ):

            raise RuntimeError(
                "Prepared reference ligand "
                "PDBQT is empty."
            )

        return {
            "command": command,
            "stdout":
                process.stdout.strip(),
            "stderr":
                process.stderr.strip(),
        }

    def run(
        self,
    ):

        print()
        print("=" * 60)
        print(
            "Reference Ligand Redocking Preparation"
        )
        print("=" * 60)

        extraction_status = (
            self.extraction_result.get(
                "status"
            )
        )

        reference_value = (
            self.extraction_result.get(
                "reference_ligand_file"
            )
        )

        if (
            extraction_status
            == "NOT_APPLICABLE"
            or reference_value is None
        ):

            result = (
                self._build_not_applicable_result()
            )

            print(
                "Redocking preparation : "
                "NOT APPLICABLE"
            )

            print(
                "Reason                : "
                f"{result['reason']}"
            )

            print()
            print(
                "Preparation report:"
            )
            print(
                self.report_file
            )
            print("=" * 60)
            print()

            return result

        reference_pdb = (
            self._resolve_path(
                reference_value
            )
        )

        if not reference_pdb.exists():

            raise FileNotFoundError(
                "Extracted reference ligand "
                "PDB not found: "
                f"{reference_pdb}"
            )

        chemistry_result = (
            self._build_reference_sdf(
                reference_pdb
            )
        )

        meeko_result = (
            self._prepare_with_meeko()
        )

        result = {
            "status": "PREPARED",
            "reason": None,
            "reference_pdb":
                str(reference_pdb),
            "reference_sdf":
                str(self.reference_sdf),
            "prepared_ligand":
                str(self.prepared_ligand),
            "conversion_method": (
                "RDKit PDB parsing and "
                "explicit hydrogen addition"
            ),
            "heavy_atoms_before":
                chemistry_result[
                    "heavy_atoms_before"
                ],
            "heavy_atoms_after":
                chemistry_result[
                    "heavy_atoms_after"
                ],
            "explicit_hydrogens":
                chemistry_result[
                    "explicit_hydrogens"
                ],
            "verified_heavy_atoms":
                chemistry_result[
                    "verified_heavy_atoms"
                ],
            "verified_hydrogens":
                chemistry_result[
                    "verified_hydrogens"
                ],
            "preparation_method": (
                "Configured Meeko ligand "
                "preparation command"
            ),
            "preparation_command":
                meeko_result[
                    "command"
                ],
            "meeko_stdout":
                meeko_result[
                    "stdout"
                ],
            "meeko_stderr":
                meeko_result[
                    "stderr"
                ],
        }

        self._write_report(result)

        print(
            "Reference PDB       : "
            f"{reference_pdb.name}"
        )

        print(
            "Reference SDF       : "
            f"{self.reference_sdf.name}"
        )

        print(
            "Heavy atoms before  : "
            f"{result['heavy_atoms_before']}"
        )

        print(
            "Heavy atoms after   : "
            f"{result['heavy_atoms_after']}"
        )

        print(
            "Explicit hydrogens  : "
            f"{result['explicit_hydrogens']}"
        )

        print(
            "Verified heavy atoms: "
            f"{result['verified_heavy_atoms']}"
        )

        print(
            "Verified hydrogens  : "
            f"{result['verified_hydrogens']}"
        )

        print(
            "Prepared ligand     : "
            f"{self.prepared_ligand.name}"
        )

        print(
            "Preparation status  : PREPARED"
        )

        print()

        print(
            "Reference ligand preparation "
            "validation PASSED."
        )

        print()

        print(
            "Preparation report:"
        )

        print(self.report_file)

        print("=" * 60)
        print()

        return result