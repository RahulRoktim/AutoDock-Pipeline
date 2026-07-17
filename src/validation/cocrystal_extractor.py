"""
cocrystal_extractor.py

Target-agnostic crystallographic reference ligand extraction.

This module extracts the exact HETATM records belonging to the
representative co-crystallized ligand instance selected by the
CocrystalDetector.

The extractor does not contain protein-specific, ligand-specific,
target-family-specific, or residue-code-specific logic.

For APO structures, extraction is skipped and recorded as
NOT_APPLICABLE.
"""

import json
from pathlib import Path


class CocrystalExtractor:

    def __init__(
        self,
        receptor,
        detection_result,
        config=None,
    ):

        self.config = config
        self.detection_result = detection_result

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.receptor = Path(
            receptor
        )

        if not self.receptor.is_absolute():

            self.receptor = (
                self.project_root
                / self.receptor
            )

        self.receptor = (
            self.receptor.resolve()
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

        self.reference_ligand_file = (
            self.output_dir
            / "reference_ligand.pdb"
        )

        self.report_file = (
            self.output_dir
            / "cocrystal_extraction.json"
        )

    def _normalize_field(
        self,
        value,
    ):

        if value is None:

            return ""

        return str(
            value
        ).strip()

    def _record_matches_instance(
        self,
        line,
        selected_instance,
    ):

        if not line.startswith(
            "HETATM"
        ):

            return False

        residue_name = (
            line[17:20]
            .strip()
            .upper()
        )

        chain = (
            line[21:22]
            .strip()
        )

        residue_number = (
            line[22:26]
            .strip()
        )

        insertion_code = (
            line[26:27]
            .strip()
        )

        expected_residue_name = (
            self._normalize_field(
                selected_instance.get(
                    "residue_name"
                )
            )
            .upper()
        )

        expected_chain = (
            self._normalize_field(
                selected_instance.get(
                    "chain"
                )
            )
        )

        expected_residue_number = (
            self._normalize_field(
                selected_instance.get(
                    "residue_number"
                )
            )
        )

        expected_insertion_code = (
            self._normalize_field(
                selected_instance.get(
                    "insertion_code"
                )
            )
        )

        return (
            residue_name
            == expected_residue_name
            and chain
            == expected_chain
            and residue_number
            == expected_residue_number
            and insertion_code
            == expected_insertion_code
        )

    def _extract_records(
        self,
        selected_instance,
    ):

        records = []

        with self.receptor.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as pdb_file:

            for line in pdb_file:

                if self._record_matches_instance(
                    line,
                    selected_instance,
                ):

                    records.append(
                        line.rstrip(
                            "\n"
                        )
                    )

        return records

    def _infer_element(
        self,
        line,
    ):

        element = (
            line[76:78]
            .strip()
            .upper()
        )

        if element:

            return element

        atom_name = (
            line[12:16]
            .strip()
        )

        letters = "".join(
            character
            for character in atom_name
            if character.isalpha()
        )

        if not letters:

            return "UNKNOWN"

        return letters[0].upper()

    def _count_heavy_atoms(
        self,
        records,
    ):

        heavy_atom_count = 0

        for line in records:

            element = (
                self._infer_element(
                    line
                )
            )

            if element not in {
                "H",
                "D",
            }:

                heavy_atom_count += 1

        return heavy_atom_count

    def _write_reference_ligand(
        self,
        records,
    ):

        with self.reference_ligand_file.open(
            "w",
            encoding="utf-8",
            newline="\n",
        ) as output_file:

            for line in records:

                output_file.write(
                    line
                    + "\n"
                )

            output_file.write(
                "END\n"
            )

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
            "receptor":
                self.receptor.name,
            "status":
                "NOT_APPLICABLE",
            "reason":
                (
                    "No co-crystallized reference "
                    "ligand was selected."
                ),
            "selected_instance":
                None,
            "reference_ligand_file":
                None,
            "extracted_atom_count":
                0,
            "extracted_heavy_atom_count":
                0,
        }

        self._write_report(
            result
        )

        return result

    def run(
        self,
    ):

        print()
        print("=" * 60)
        print(
            "Crystallographic Reference "
            "Ligand Extraction"
        )
        print("=" * 60)

        if not self.receptor.exists():

            raise FileNotFoundError(
                "Receptor PDB not found: "
                f"{self.receptor}"
            )

        mode = (
            self.detection_result.get(
                "mode"
            )
        )

        selected_instance = (
            self.detection_result.get(
                "selected_instance"
            )
        )

        if (
            mode == "APO"
            or selected_instance is None
        ):

            result = (
                self._build_not_applicable_result()
            )

            print(
                "Reference ligand : "
                "NOT APPLICABLE"
            )

            print(
                "Reason           : "
                f"{result['reason']}"
            )

            print(
                "Redocking extraction skipped."
            )

            print()

            print(
                "Extraction report:"
            )

            print(
                self.report_file
            )

            print("=" * 60)
            print()

            return result

        records = self._extract_records(
            selected_instance
        )

        if not records:

            raise RuntimeError(
                "Selected crystallographic "
                "ligand instance could not be "
                "found in the receptor PDB. "
                f"Instance: "
                f"{selected_instance.get('instance_id')}"
            )

        extracted_atom_count = len(
            records
        )

        extracted_heavy_atom_count = (
            self._count_heavy_atoms(
                records
            )
        )

        expected_atom_count = (
            selected_instance.get(
                "atom_count"
            )
        )

        expected_heavy_atom_count = (
            selected_instance.get(
                "heavy_atom_count"
            )
        )

        if (
            expected_atom_count is not None
            and extracted_atom_count
            != expected_atom_count
        ):

            raise RuntimeError(
                "Extracted atom count does not "
                "match detector result. "
                f"Expected: {expected_atom_count}. "
                f"Extracted: {extracted_atom_count}."
            )

        if (
            expected_heavy_atom_count is not None
            and extracted_heavy_atom_count
            != expected_heavy_atom_count
        ):

            raise RuntimeError(
                "Extracted heavy-atom count does "
                "not match detector result. "
                f"Expected: "
                f"{expected_heavy_atom_count}. "
                f"Extracted: "
                f"{extracted_heavy_atom_count}."
            )

        self._write_reference_ligand(
            records
        )

        if not self.reference_ligand_file.exists():

            raise RuntimeError(
                "Reference ligand output file "
                "was not created."
            )

        if (
            self.reference_ligand_file.stat().st_size
            == 0
        ):

            raise RuntimeError(
                "Reference ligand output file "
                "is empty."
            )

        result = {
            "receptor":
                self.receptor.name,
            "status":
                "EXTRACTED",
            "reason":
                None,
            "selected_instance":
                selected_instance,
            "reference_ligand_file":
                str(
                    self.reference_ligand_file
                ),
            "extracted_atom_count":
                extracted_atom_count,
            "extracted_heavy_atom_count":
                extracted_heavy_atom_count,
        }

        self._write_report(
            result
        )

        print(
            "Reference ligand : EXTRACTED"
        )

        print(
            "Instance         : "
            f"{selected_instance['instance_id']}"
        )

        print(
            "Atoms            : "
            f"{extracted_atom_count}"
        )

        print(
            "Heavy atoms      : "
            f"{extracted_heavy_atom_count}"
        )

        print(
            "Output           : "
            f"{self.reference_ligand_file}"
        )

        print()

        print(
            "Extraction integrity validation "
            "PASSED."
        )

        print()

        print(
            "Extraction report:"
        )

        print(
            self.report_file
        )

        print("=" * 60)
        print()

        return result