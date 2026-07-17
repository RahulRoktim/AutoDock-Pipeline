"""
interaction_recovery_validator.py

Crystallographic interaction recovery validation.

Compares residue-level ProLIF interaction fingerprints between:
1. the crystallographic reference ligand
2. the top-ranked redocked ligand pose

Receptor provenance is resolved from validation evidence.
Silent fallback to the normal production receptor is forbidden.
"""

import json
import subprocess
from pathlib import Path


class InteractionRecoveryValidator:

    def __init__(
        self,
        redocking_result,
        preparation_result,
        extraction_result=None,
        config=None,
    ):

        self.redocking_result = (
            redocking_result or {}
        )

        self.preparation_result = (
            preparation_result or {}
        )

        self.extraction_result = (
            extraction_result or {}
        )

        self.config = config or {}

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.validation_dir = (
            self.project_root
            / "output"
            / "validation"
            / "redocking"
        )

        self.validation_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.worker = (
            self.project_root
            / "src"
            / "validation"
            / "interaction_validation_worker.py"
        )

        self.interaction_python = (
            Path.home()
            / "miniconda3"
            / "envs"
            / "interaction_analysis"
            / "python.exe"
        )

        self.crystal_output = (
            self.validation_dir
            / "crystal_interactions.json"
        )

        self.redocked_output = (
            self.validation_dir
            / "redocked_interactions.json"
        )

        self.report_file = (
            self.validation_dir
            / "interaction_recovery_validation.json"
        )

    def _resolve_existing_path(
        self,
        value,
    ):

        if not value:

            return None

        candidate = Path(
            str(value)
        )

        if candidate.is_absolute():

            if candidate.exists():

                return candidate.resolve()

            return None

        project_candidate = (
            self.project_root
            / candidate
        )

        if project_candidate.exists():

            return project_candidate.resolve()

        return None

    def _find_receptor(
        self,
    ):

        receptor_identity = (
            self.extraction_result.get(
                "receptor"
            )
        )

        if not receptor_identity:

            raise RuntimeError(
                "\nRECEPTOR PROVENANCE ERROR\n"
                "The co-crystal extraction report "
                "does not record receptor identity."
            )

        direct_path = (
            self._resolve_existing_path(
                receptor_identity
            )
        )

        if direct_path is not None:

            print(
                "Receptor provenance : DIRECT PATH"
            )

            print(
                "Resolved receptor   : "
                f"{direct_path}"
            )

            return direct_path

        receptor_name = Path(
            str(receptor_identity)
        ).name

        search_directories = [
            (
                self.project_root
                / "data"
                / "benchmark"
            ),
            (
                self.project_root
                / "data"
                / "proteins"
            ),
        ]

        matches = []

        for directory in search_directories:

            if not directory.exists():

                continue

            for candidate in directory.rglob(
                "*"
            ):

                if not candidate.is_file():

                    continue

                if (
                    candidate.name.lower()
                    == receptor_name.lower()
                ):

                    matches.append(
                        candidate.resolve()
                    )

        unique_matches = []

        seen = set()

        for match in matches:

            normalized = str(
                match
            ).lower()

            if normalized in seen:

                continue

            seen.add(
                normalized
            )

            unique_matches.append(
                match
            )

        if len(unique_matches) == 0:

            raise RuntimeError(
                "\nRECEPTOR PROVENANCE ERROR\n"
                "The receptor recorded by "
                "co-crystal extraction could not "
                "be resolved.\n\n"
                "Recorded receptor: "
                f"{receptor_identity}"
            )

        if len(unique_matches) > 1:

            raise RuntimeError(
                "\nRECEPTOR PROVENANCE ERROR\n"
                "Multiple structures match the "
                "recorded receptor filename.\n"
                "Exact receptor provenance is "
                "ambiguous.\n\n"
                "Recorded receptor: "
                f"{receptor_identity}\n\n"
                "Matches:\n"
                + "\n".join(
                    str(match)
                    for match in unique_matches
                )
            )

        receptor = (
            unique_matches[0]
        )

        print(
            "Receptor provenance : "
            "EXACT FILENAME MATCH"
        )

        print(
            "Recorded receptor   : "
            f"{receptor_identity}"
        )

        print(
            "Resolved receptor   : "
            f"{receptor}"
        )

        return receptor

    def _find_crystal_ligand(
        self,
    ):

        candidate_values = [
            self.extraction_result.get(
                "reference_ligand_file"
            ),
            self.preparation_result.get(
                "reference_ligand_pdb"
            ),
            self.preparation_result.get(
                "reference_pdb"
            ),
        ]

        for value in candidate_values:

            path = (
                self._resolve_existing_path(
                    value
                )
            )

            if path is not None:

                return path

        candidates = [
            (
                self.validation_dir
                / "reference_ligand.pdb"
            ),
            (
                self.validation_dir
                / "reference_ligand.sdf"
            ),
        ]

        for candidate in candidates:

            if candidate.exists():

                return candidate.resolve()

        raise FileNotFoundError(
            "Crystallographic reference "
            "ligand could not be resolved."
        )

    def _find_redocked_pose(
        self,
    ):

        pose_value = (
            self.redocking_result.get(
                "redocked_poses"
            )
        )

        pose_path = (
            self._resolve_existing_path(
                pose_value
            )
        )

        if pose_path is None:

            raise FileNotFoundError(
                "The exact redocked pose file "
                "recorded by redocking execution "
                "could not be resolved.\n\n"
                "Recorded value: "
                f"{pose_value}"
            )

        return pose_path

    def _pdbqt_element(
        self,
        line,
    ):

        fields = line.split()

        atom_type = ""

        if fields:

            atom_type = (
                fields[-1]
                .strip()
                .upper()
            )

        atom_type_map = {
            "C": "C",
            "A": "C",
            "N": "N",
            "NA": "N",
            "NS": "N",
            "OA": "O",
            "OS": "O",
            "O": "O",
            "S": "S",
            "SA": "S",
            "P": "P",
            "F": "F",
            "CL": "Cl",
            "BR": "Br",
            "I": "I",
            "HD": "H",
            "H": "H",
            "MG": "Mg",
            "MN": "Mn",
            "ZN": "Zn",
            "CA": "Ca",
            "FE": "Fe",
        }

        if atom_type in atom_type_map:

            return atom_type_map[
                atom_type
            ]

        atom_name = (
            line[12:16]
            .strip()
            .upper()
        )

        while (
            atom_name
            and atom_name[0].isdigit()
        ):

            atom_name = atom_name[1:]

        if atom_name.startswith(
            "CL"
        ):

            return "Cl"

        if atom_name.startswith(
            "BR"
        ):

            return "Br"

        if atom_name:

            return atom_name[0]

        return "C"

    def _extract_top_pose_to_pdb(
        self,
        pdbqt_file,
    ):

        output_file = (
            self.validation_dir
            / "top_redocked_pose.pdb"
        )

        lines = pdbqt_file.read_text(
            encoding="utf-8",
            errors="ignore",
        ).splitlines()

        atom_lines = []

        inside_first_model = False

        model_found = False

        for line in lines:

            record = (
                line[:6]
                .strip()
                .upper()
            )

            if record == "MODEL":

                if model_found:

                    break

                model_found = True

                inside_first_model = True

                continue

            if record == "ENDMDL":

                if inside_first_model:

                    break

                continue

            if (
                model_found
                and not inside_first_model
            ):

                continue

            if record not in {
                "ATOM",
                "HETATM",
            }:

                continue

            element = (
                self._pdbqt_element(
                    line
                )
            )

            base = (
                f"{line[:66]:<66}"
            )

            pdb_line = (
                f"{base}"
                f"{'':10}"
                f"{element:>2}"
            )

            atom_lines.append(
                pdb_line
            )

        if not atom_lines:

            raise RuntimeError(
                "No ligand atoms could be "
                "extracted from the top-ranked "
                "redocked pose."
            )

        output_file.write_text(
            "\n".join(
                atom_lines
            )
            + "\nEND\n",
            encoding="utf-8",
        )

        print(
            "Top pose atoms     : "
            f"{len(atom_lines)}"
        )

        print(
            "Top pose PDB       : "
            f"{output_file}"
        )

        return output_file.resolve()

    def _run_worker(
        self,
        receptor,
        ligand,
        output,
        label,
    ):

        if not self.worker.exists():

            raise FileNotFoundError(
                "Interaction validation worker "
                f"not found: {self.worker}"
            )

        if not self.interaction_python.exists():

            raise FileNotFoundError(
                "interaction_analysis Python "
                f"not found: "
                f"{self.interaction_python}"
            )

        command = [
            str(
                self.interaction_python
            ),
            str(
                self.worker
            ),
            "--receptor",
            str(
                receptor
            ),
            "--ligand",
            str(
                ligand
            ),
            "--output",
            str(
                output
            ),
        ]

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(
                self.project_root
            ),
        )

        if process.stdout:

            print(
                process.stdout.strip()
            )

        if process.returncode != 0:

            raise RuntimeError(
                "\n"
                f"{label} interaction fingerprint "
                "calculation failed.\n\n"
                "STDOUT:\n"
                f"{process.stdout}\n\n"
                "STDERR:\n"
                f"{process.stderr}"
            )

        if not output.exists():

            raise RuntimeError(
                f"{label} interaction worker "
                "completed without producing "
                "JSON output."
            )

        with output.open(
            "r",
            encoding="utf-8",
        ) as json_file:

            return json.load(
                json_file
            )

    def _pair_set(
        self,
        result,
    ):

        return {
            (
                item["residue"],
                item["interaction_type"],
            )
            for item in result.get(
                "interaction_pairs",
                [],
            )
        }

    def _metric(
        self,
        reference_set,
        predicted_set,
    ):

        recovered = (
            reference_set
            & predicted_set
        )

        recall = None

        precision = None

        f1 = None

        if reference_set:

            recall = (
                len(recovered)
                / len(reference_set)
            )

        if predicted_set:

            precision = (
                len(recovered)
                / len(predicted_set)
            )

        if (
            recall is not None
            and precision is not None
            and (
                recall + precision
            ) > 0
        ):

            f1 = (
                2
                * recall
                * precision
                / (
                    recall
                    + precision
                )
            )

        return {
            "reference_count":
                len(reference_set),
            "predicted_count":
                len(predicted_set),
            "recovered_count":
                len(recovered),
            "recall":
                recall,
            "precision":
                precision,
            "f1":
                f1,
            "recovered":
                sorted(
                    recovered
                ),
            "missed":
                sorted(
                    reference_set
                    - predicted_set
                ),
            "additional":
                sorted(
                    predicted_set
                    - reference_set
                ),
        }

    def _percent(
        self,
        value,
    ):

        if value is None:

            return "N/A"

        return (
            f"{value * 100:.1f}%"
        )

    def run(
        self,
    ):

        print()
        print("=" * 60)

        print(
            "Crystallographic Interaction "
            "Recovery Validation"
        )

        print("=" * 60)

        receptor = (
            self._find_receptor()
        )

        crystal_ligand = (
            self._find_crystal_ligand()
        )

        redocked_pdbqt = (
            self._find_redocked_pose()
        )

        print()

        print(
            "Crystal ligand     : "
            f"{crystal_ligand}"
        )

        print(
            "Redocked poses     : "
            f"{redocked_pdbqt}"
        )

        redocked_pose = (
            self._extract_top_pose_to_pdb(
                redocked_pdbqt
            )
        )

        print()

        print(
            "Calculating crystallographic "
            "interaction fingerprint..."
        )

        crystal_result = (
            self._run_worker(
                receptor,
                crystal_ligand,
                self.crystal_output,
                "Crystallographic ligand",
            )
        )

        print()

        print(
            "Calculating redocked interaction "
            "fingerprint..."
        )

        redocked_result = (
            self._run_worker(
                receptor,
                redocked_pose,
                self.redocked_output,
                "Redocked ligand",
            )
        )

        crystal_residues = set(
            crystal_result.get(
                "binding_residues",
                [],
            )
        )

        redocked_residues = set(
            redocked_result.get(
                "binding_residues",
                [],
            )
        )

        crystal_pairs = (
            self._pair_set(
                crystal_result
            )
        )

        redocked_pairs = (
            self._pair_set(
                redocked_result
            )
        )

        residue_metrics = (
            self._metric(
                crystal_residues,
                redocked_residues,
            )
        )

        pair_metrics = (
            self._metric(
                crystal_pairs,
                redocked_pairs,
            )
        )

        residue_recall = (
            residue_metrics["recall"]
        )

        pair_recall = (
            pair_metrics["recall"]
        )

        if (
            residue_recall is None
            or pair_recall is None
        ):

            validation_status = (
                "NOT_EVALUABLE"
            )

        elif (
            residue_recall >= 0.70
            and pair_recall >= 0.50
        ):

            validation_status = (
                "PASS"
            )

        else:

            validation_status = (
                "FAIL"
            )

        report = {
            "validation_route":
                "CRYSTALLOGRAPHIC_INTERACTION_RECOVERY",
            "interaction_engine":
                "ProLIF",
            "receptor_identity":
                self.extraction_result.get(
                    "receptor"
                ),
            "resolved_receptor_file":
                str(receptor),
            "crystal_ligand_file":
                str(crystal_ligand),
            "redocked_pdbqt_file":
                str(redocked_pdbqt),
            "redocked_pose_file":
                str(redocked_pose),
            "crystal_fingerprint_file":
                str(self.crystal_output),
            "redocked_fingerprint_file":
                str(self.redocked_output),
            "residue_metrics":
                residue_metrics,
            "exact_interaction_pair_metrics":
                pair_metrics,
            "thresholds": {
                "minimum_residue_recall":
                    0.70,
                "minimum_exact_pair_recall":
                    0.50,
            },
            "validation_status":
                validation_status,
        }

        with self.report_file.open(
            "w",
            encoding="utf-8",
        ) as json_file:

            json.dump(
                report,
                json_file,
                indent=4,
            )

        print()

        print(
            "Crystal binding residues : "
            f"{len(crystal_residues)}"
        )

        print(
            "Redocked binding residues: "
            f"{len(redocked_residues)}"
        )

        print(
            "Recovered residues        : "
            f"{residue_metrics['recovered_count']}"
        )

        print(
            "Residue recovery          : "
            f"{self._percent(residue_metrics['recall'])}"
        )

        print(
            "Residue precision         : "
            f"{self._percent(residue_metrics['precision'])}"
        )

        print(
            "Residue F1                : "
            f"{self._percent(residue_metrics['f1'])}"
        )

        print()

        print(
            "Crystal interaction pairs : "
            f"{len(crystal_pairs)}"
        )

        print(
            "Redocked interaction pairs: "
            f"{len(redocked_pairs)}"
        )

        print(
            "Recovered exact pairs     : "
            f"{pair_metrics['recovered_count']}"
        )

        print(
            "Exact pair recovery       : "
            f"{self._percent(pair_metrics['recall'])}"
        )

        print(
            "Exact pair precision      : "
            f"{self._percent(pair_metrics['precision'])}"
        )

        print(
            "Exact pair F1             : "
            f"{self._percent(pair_metrics['f1'])}"
        )

        print()

        print(
            "Interaction validation    : "
            f"{validation_status}"
        )

        print()

        if validation_status == "PASS":

            print(
                "Interpretation:"
            )

            print(
                "The top-ranked redocked pose "
                "recovered the predefined minimum "
                "fraction of crystallographic "
                "binding residues and exact "
                "residue-interaction pairs."
            )

        elif validation_status == "FAIL":

            print(
                "Interpretation:"
            )

            print(
                "The top-ranked redocked pose did "
                "not recover the predefined minimum "
                "fraction of crystallographic "
                "interactions."
            )

        else:

            print(
                "Interpretation:"
            )

            print(
                "Interaction recovery could not "
                "be evaluated because the reference "
                "or predicted interaction set "
                "was empty."
            )

        print()

        print(
            "Interaction recovery report:"
        )

        print(
            self.report_file
        )

        print("=" * 60)

        return report