"""
redocking_validator.py

Target-agnostic crystallographic ligand redocking execution.

This module performs reference-ligand redocking using a docking box
derived directly from the crystallographic reference ligand heavy-atom
coordinates.

Purpose
-------
The redocking experiment isolates docking pose-reproduction ability.

The redocking box is NOT taken from blind pocket prediction. Instead,
it is calculated from the experimental ligand coordinates:

    reference heavy atoms
            ↓
    coordinate minimum / maximum
            ↓
    geometric center
            ↓
    molecular span
            ↓
    configurable padding
            ↓
    redocking search box

This keeps crystallographic redocking validation separate from blind
pocket-detection validation.

The module is target-agnostic and ligand-agnostic. It contains no
protein names, ligand names, residue codes, target-family assumptions,
or target-specific coordinates.

This module performs docking only. RMSD calculation is intentionally
handled by a separate validation module.
"""

import json
import re
import subprocess
from pathlib import Path

from rdkit import Chem


class RedockingValidator:

    DEFAULT_BOX_PADDING = 8.0
    MINIMUM_BOX_SIZE = 18.0

    def __init__(
        self,
        preparation_result,
        config,
        receptor_pdbqt=None,
        box_padding=None,
    ):

        self.preparation_result = (
            preparation_result
        )

        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        if receptor_pdbqt is None:

            receptor_pdbqt = (
                self.project_root
                / "output"
                / "pdbqt"
                / "receptor.pdbqt"
            )

        self.receptor_pdbqt = Path(
            receptor_pdbqt
        )

        if not self.receptor_pdbqt.is_absolute():

            self.receptor_pdbqt = (
                self.project_root
                / self.receptor_pdbqt
            )

        self.receptor_pdbqt = (
            self.receptor_pdbqt.resolve()
        )

        validation_cfg = (
            self.config.get("validation", {}) or {}
        )

        if box_padding is None:

            box_padding = float(
                validation_cfg.get(
                    "redocking_box_padding",
                    self.DEFAULT_BOX_PADDING,
                )
            )

        self.box_padding = float(
            box_padding
        )

        # Configurable box floor (was the hardcoded MINIMUM_BOX_SIZE). A tighter
        # floor gives Vina less room to drift to a decoy sub-site, a defensible
        # lever toward a top-ranked (not just sampled) sub-2 A redocking pose.
        self.min_box_size = float(
            validation_cfg.get(
                "redocking_box_min",
                self.MINIMUM_BOX_SIZE,
            )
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

        self.redocked_poses = (
            self.output_dir
            / "redocked_poses.pdbqt"
        )

        self.vina_log = (
            self.output_dir
            / "redocking_vina.log"
        )

        self.report_file = (
            self.output_dir
            / "redocking_execution.json"
        )

    def _resolve_path(
        self,
        value,
    ):

        path = Path(
            value
        )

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
            "status":
                "NOT_APPLICABLE",
            "reason":
                (
                    "No prepared crystallographic "
                    "reference ligand is available "
                    "for redocking."
                ),
            "receptor_pdbqt":
                None,
            "prepared_ligand":
                None,
            "redocked_poses":
                None,
            "vina_log":
                None,
            "box":
                None,
            "docking_parameters":
                None,
            "vina_command":
                None,
            "pose_count":
                0,
            "best_affinity":
                None,
        }

        self._write_report(
            result
        )

        return result

    def _get_vina_executable(
        self,
    ):

        value = (
            self.config
            .get(
                "tools",
                {}
            )
            .get(
                "vina",
                {}
            )
        )

        if isinstance(
            value,
            dict,
        ):

            value = value.get(
                "executable"
            )

        if not value:

            raise RuntimeError(
                "Vina executable is not "
                "configured."
            )

        executable = Path(
            str(value)
        )

        if not executable.is_absolute():

            executable = (
                self.project_root
                / executable
            )

        executable = executable.resolve()

        if not executable.exists():

            raise FileNotFoundError(
                "Configured Vina executable "
                "was not found: "
                f"{executable}"
            )

        return executable

    def _get_docking_parameters(
        self,
    ):

        docking_config = (
            self.config.get(
                "docking",
                {}
            )
        )

        parameters = {
            "cpu":
                int(
                    docking_config.get(
                        "cpu",
                        1,
                    )
                ),
            "exhaustiveness":
                int(
                    docking_config.get(
                        "exhaustiveness",
                        8,
                    )
                ),
            "num_modes":
                int(
                    docking_config.get(
                        "num_modes",
                        9,
                    )
                ),
            "energy_range":
                float(
                    docking_config.get(
                        "energy_range",
                        3,
                    )
                ),
            "seed":
                int(
                    docking_config.get(
                        "seed",
                        42,
                    )
                ),
        }

        if parameters["cpu"] < 1:

            raise ValueError(
                "Docking CPU count must be "
                "at least 1."
            )

        if (
            parameters["exhaustiveness"]
            < 1
        ):

            raise ValueError(
                "Docking exhaustiveness must "
                "be at least 1."
            )

        if parameters["num_modes"] < 1:

            raise ValueError(
                "Docking num_modes must be "
                "at least 1."
            )

        if parameters["energy_range"] < 0:

            raise ValueError(
                "Docking energy_range cannot "
                "be negative."
            )

        return parameters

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
                "Redocking box calculation "
                "requires exactly one valid "
                "reference molecule. "
                f"Found: {len(molecules)}."
            )

        molecule = molecules[0]

        if molecule.GetNumConformers() == 0:

            raise RuntimeError(
                "Reference molecule contains "
                "no coordinate conformer."
            )

        return molecule

    def _get_heavy_atom_coordinates(
        self,
        molecule,
    ):

        conformer = molecule.GetConformer()

        coordinates = []

        for atom in molecule.GetAtoms():

            if atom.GetAtomicNum() <= 1:

                continue

            position = (
                conformer.GetAtomPosition(
                    atom.GetIdx()
                )
            )

            coordinates.append(
                (
                    float(position.x),
                    float(position.y),
                    float(position.z),
                )
            )

        if not coordinates:

            raise RuntimeError(
                "Reference molecule contains "
                "no heavy-atom coordinates."
            )

        return coordinates

    def _calculate_box(
        self,
        coordinates,
    ):

        x_values = [
            coordinate[0]
            for coordinate in coordinates
        ]

        y_values = [
            coordinate[1]
            for coordinate in coordinates
        ]

        z_values = [
            coordinate[2]
            for coordinate in coordinates
        ]

        minimum_x = min(x_values)
        maximum_x = max(x_values)

        minimum_y = min(y_values)
        maximum_y = max(y_values)

        minimum_z = min(z_values)
        maximum_z = max(z_values)

        span_x = (
            maximum_x
            - minimum_x
        )

        span_y = (
            maximum_y
            - minimum_y
        )

        span_z = (
            maximum_z
            - minimum_z
        )

        center_x = (
            minimum_x
            + maximum_x
        ) / 2.0

        center_y = (
            minimum_y
            + maximum_y
        ) / 2.0

        center_z = (
            minimum_z
            + maximum_z
        ) / 2.0

        size_x = max(
            span_x
            + self.box_padding,
            self.min_box_size,
        )

        size_y = max(
            span_y
            + self.box_padding,
            self.min_box_size,
        )

        size_z = max(
            span_z
            + self.box_padding,
            self.min_box_size,
        )

        return {
            "center_x":
                round(
                    center_x,
                    6,
                ),
            "center_y":
                round(
                    center_y,
                    6,
                ),
            "center_z":
                round(
                    center_z,
                    6,
                ),
            "size_x":
                round(
                    size_x,
                    6,
                ),
            "size_y":
                round(
                    size_y,
                    6,
                ),
            "size_z":
                round(
                    size_z,
                    6,
                ),
            "ligand_span_x":
                round(
                    span_x,
                    6,
                ),
            "ligand_span_y":
                round(
                    span_y,
                    6,
                ),
            "ligand_span_z":
                round(
                    span_z,
                    6,
                ),
            "padding":
                self.box_padding,
            "minimum_box_size":
                self.min_box_size,
            "box_source":
                (
                    "crystallographic reference "
                    "ligand heavy-atom coordinates"
                ),
        }

    def _build_vina_command(
        self,
        vina_executable,
        prepared_ligand,
        box,
        parameters,
    ):

        return [
            str(
                vina_executable
            ),
            "--receptor",
            str(
                self.receptor_pdbqt
            ),
            "--ligand",
            str(
                prepared_ligand
            ),
            "--center_x",
            str(
                box["center_x"]
            ),
            "--center_y",
            str(
                box["center_y"]
            ),
            "--center_z",
            str(
                box["center_z"]
            ),
            "--size_x",
            str(
                box["size_x"]
            ),
            "--size_y",
            str(
                box["size_y"]
            ),
            "--size_z",
            str(
                box["size_z"]
            ),
            "--cpu",
            str(
                parameters["cpu"]
            ),
            "--exhaustiveness",
            str(
                parameters[
                    "exhaustiveness"
                ]
            ),
            "--num_modes",
            str(
                parameters["num_modes"]
            ),
            "--energy_range",
            str(
                parameters[
                    "energy_range"
                ]
            ),
            "--seed",
            str(
                parameters["seed"]
            ),
            "--out",
            str(
                self.redocked_poses
            ),
        ]

    def _run_vina(
        self,
        command,
    ):

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(
                self.project_root
            ),
        )

        combined_log = ""

        if process.stdout:

            combined_log += (
                process.stdout
            )

        if process.stderr:

            if combined_log:

                combined_log += "\n"

            combined_log += (
                process.stderr
            )

        with self.vina_log.open(
            "w",
            encoding="utf-8",
        ) as log_file:

            log_file.write(
                combined_log
            )

        if process.returncode != 0:

            raise RuntimeError(
                "\n"
                "Reference ligand redocking "
                "failed.\n\n"
                f"Command:\n"
                f"{' '.join(command)}\n\n"
                f"Return code: "
                f"{process.returncode}\n\n"
                f"STDOUT:\n"
                f"{process.stdout.strip()}\n\n"
                f"STDERR:\n"
                f"{process.stderr.strip()}\n\n"
                f"Vina log:\n"
                f"{self.vina_log}"
            )

        if not self.redocked_poses.exists():

            raise RuntimeError(
                "Vina completed without "
                "creating redocked poses."
            )

        if (
            self.redocked_poses.stat().st_size
            == 0
        ):

            raise RuntimeError(
                "Redocked pose output is empty."
            )

        return process

    def _parse_pose_affinities(
        self,
    ):

        affinities = []

        pattern = re.compile(
            r"^REMARK\s+VINA\s+RESULT:\s+"
            r"([-+]?\d+(?:\.\d+)?)"
        )

        with self.redocked_poses.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as pose_file:

            for line in pose_file:

                match = pattern.search(
                    line
                )

                if match:

                    affinities.append(
                        float(
                            match.group(1)
                        )
                    )

        return affinities

    def _count_models(
        self,
    ):

        model_count = 0

        with self.redocked_poses.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as pose_file:

            for line in pose_file:

                if line.startswith(
                    "MODEL"
                ):

                    model_count += 1

        if model_count > 0:

            return model_count

        affinities = (
            self._parse_pose_affinities()
        )

        if affinities:

            return len(
                affinities
            )

        return 1

    def run(
        self,
    ):

        print()
        print("=" * 60)
        print(
            "Crystallographic Ligand Redocking"
        )
        print("=" * 60)

        preparation_status = (
            self.preparation_result.get(
                "status"
            )
        )

        prepared_ligand_value = (
            self.preparation_result.get(
                "prepared_ligand"
            )
        )

        reference_sdf_value = (
            self.preparation_result.get(
                "reference_sdf"
            )
        )

        if (
            preparation_status
            == "NOT_APPLICABLE"
            or prepared_ligand_value is None
            or reference_sdf_value is None
        ):

            result = (
                self._build_not_applicable_result()
            )

            print(
                "Redocking : NOT APPLICABLE"
            )

            print(
                "Reason    : "
                f"{result['reason']}"
            )

            print()
            print(
                "Redocking report:"
            )
            print(
                self.report_file
            )
            print("=" * 60)
            print()

            return result

        prepared_ligand = (
            self._resolve_path(
                prepared_ligand_value
            )
        )

        reference_sdf = (
            self._resolve_path(
                reference_sdf_value
            )
        )

        if not self.receptor_pdbqt.exists():

            raise FileNotFoundError(
                "Prepared receptor PDBQT "
                "not found: "
                f"{self.receptor_pdbqt}"
            )

        if not prepared_ligand.exists():

            raise FileNotFoundError(
                "Prepared reference ligand "
                "PDBQT not found: "
                f"{prepared_ligand}"
            )

        if not reference_sdf.exists():

            raise FileNotFoundError(
                "Reference ligand SDF "
                "not found: "
                f"{reference_sdf}"
            )

        vina_executable = (
            self._get_vina_executable()
        )

        parameters = (
            self._get_docking_parameters()
        )

        molecule = (
            self._load_reference_molecule(
                reference_sdf
            )
        )

        coordinates = (
            self._get_heavy_atom_coordinates(
                molecule
            )
        )

        box = self._calculate_box(
            coordinates
        )

        if self.redocked_poses.exists():

            self.redocked_poses.unlink()

        if self.vina_log.exists():

            self.vina_log.unlink()

        command = (
            self._build_vina_command(
                vina_executable,
                prepared_ligand,
                box,
                parameters,
            )
        )

        process = self._run_vina(
            command
        )

        affinities = (
            self._parse_pose_affinities()
        )

        pose_count = (
            self._count_models()
        )

        best_affinity = None

        if affinities:

            best_affinity = min(
                affinities
            )

        result = {
            "status":
                "COMPLETED",
            "reason":
                None,
            "receptor_pdbqt":
                str(
                    self.receptor_pdbqt
                ),
            "prepared_ligand":
                str(
                    prepared_ligand
                ),
            "reference_sdf":
                str(
                    reference_sdf
                ),
            "redocked_poses":
                str(
                    self.redocked_poses
                ),
            "vina_log":
                str(
                    self.vina_log
                ),
            "box":
                box,
            "docking_parameters":
                parameters,
            "vina_command":
                command,
            "vina_return_code":
                process.returncode,
            "pose_count":
                pose_count,
            "affinities":
                affinities,
            "best_affinity":
                best_affinity,
        }

        self._write_report(
            result
        )

        print(
            "Box source       : "
            "REFERENCE LIGAND"
        )

        print()

        print(
            "Center X         : "
            f"{box['center_x']}"
        )

        print(
            "Center Y         : "
            f"{box['center_y']}"
        )

        print(
            "Center Z         : "
            f"{box['center_z']}"
        )

        print()

        print(
            "Size X           : "
            f"{box['size_x']}"
        )

        print(
            "Size Y           : "
            f"{box['size_y']}"
        )

        print(
            "Size Z           : "
            f"{box['size_z']}"
        )

        print()

        print(
            "Exhaustiveness   : "
            f"{parameters['exhaustiveness']}"
        )

        print(
            "Requested modes  : "
            f"{parameters['num_modes']}"
        )

        print(
            "Seed             : "
            f"{parameters['seed']}"
        )

        print()

        print(
            "Returned poses   : "
            f"{pose_count}"
        )

        print(
            "Best affinity    : "
            f"{best_affinity}"
        )

        print(
            "Redocking status : COMPLETED"
        )

        print()

        print(
            "IMPORTANT:"
        )

        print(
            "Docking execution completed, "
            "but redocking validation has "
            "NOT passed yet."
        )

        print(
            "Pose reproduction must still "
            "be evaluated by RMSD."
        )

        print()

        print(
            "Redocking report:"
        )

        print(
            self.report_file
        )

        print("=" * 60)
        print()

        return result