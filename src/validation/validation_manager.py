"""
validation_manager.py

Target-agnostic docking validation orchestration.

This module coordinates crystallographic redocking validation without
containing target-specific or ligand-specific assumptions.

Validation route
----------------
Protein structure
    ->
Co-crystallized ligand detection
    ->
If a credible crystallographic ligand is available:
    extraction
    preparation
    controlled redocking
    symmetry-aware RMSD validation

If no credible crystallographic ligand is available:
    crystallographic redocking is marked NOT_APPLICABLE

The manager does not convert absence of a co-crystal ligand into a
validation failure.

Alternative validation strategies for non-co-crystallized structures
are intentionally handled separately.
"""

import json
from pathlib import Path

from src.validation.cocrystal_detector import CocrystalDetector
from src.validation.cocrystal_extractor import CocrystalExtractor
from src.validation.redocking_preparation import RedockingPreparation
from src.validation.redocking_validator import RedockingValidator
from src.validation.rmsd_validator import RMSDValidator


class ValidationManager:

    def __init__(
        self,
        config,
        protein_file=None,
    ):

        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        if protein_file is None:

            protein_file = (
                self.config
                .get("paths", {})
                .get("protein")
            )

        if not protein_file:

            raise RuntimeError(
                "No protein structure is configured "
                "for validation."
            )

        self.protein_file = Path(
            protein_file
        )

        if not self.protein_file.is_absolute():

            self.protein_file = (
                self.project_root
                / self.protein_file
            )

        self.protein_file = (
            self.protein_file.resolve()
        )

        self.output_dir = (
            self.project_root
            / "output"
            / "validation"
        )

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.summary_file = (
            self.output_dir
            / "validation_summary.json"
        )

    def _write_summary(
        self,
        result,
    ):

        with self.summary_file.open(
            "w",
            encoding="utf-8",
        ) as json_file:

            json.dump(
                result,
                json_file,
                indent=4,
            )

    def _determine_cocrystal_availability(
        self,
        detection_result,
    ):

        detection_status = (
            detection_result.get(
                "status"
            )
        )

        validation_mode = (
            detection_result.get(
                "mode"
            )
        )

        selected_candidate = (
            detection_result.get(
                "selected_candidate"
            )
        )

        selected_instance = (
            detection_result.get(
                "selected_instance"
            )
        )

        if detection_status != "DETECTED":

            return False

        if validation_mode in {
            "NO_COCRYSTAL",
            "NOT_APPLICABLE",
        }:

            return False

        if selected_candidate is None:

            return False

        if selected_instance is None:

            return False

        return True

    def _build_not_applicable_summary(
        self,
        detection_result,
    ):

        result = {
            "status":
                "NOT_APPLICABLE",
            "validation_route":
                "NO_COCRYSTAL_REDOCKING",
            "reason":
                (
                    "No credible co-crystallized "
                    "reference ligand was detected. "
                    "Crystallographic redocking "
                    "cannot be performed for this "
                    "structure."
                ),
            "protein_file":
                str(self.protein_file),
            "cocrystal_available":
                False,
            "cocrystal_detection":
                detection_result,
            "cocrystal_extraction":
                None,
            "redocking_preparation":
                None,
            "redocking_execution":
                None,
            "rmsd_validation":
                None,
            "redocking_validated":
                None,
            "alternative_validation_required":
                True,
        }

        self._write_summary(
            result
        )

        return result

    def _determine_final_status(
        self,
        rmsd_result,
    ):

        rmsd_status = (
            rmsd_result.get(
                "status"
            )
        )

        if rmsd_status == "PASS_TOP_RANKED":

            return (
                "VALIDATED_TOP_RANKED"
            )

        if (
            rmsd_status
            == "PASS_SAMPLED_NOT_TOP_RANKED"
        ):

            return (
                "VALIDATED_SAMPLING_ONLY"
            )

        if rmsd_status == "FAIL":

            return (
                "VALIDATION_FAILED"
            )

        if rmsd_status == "NOT_APPLICABLE":

            return (
                "NOT_APPLICABLE"
            )

        return "VALIDATION_INDETERMINATE"

    def run(
        self,
    ):

        print()
        print("=" * 70)
        print(
            "Docking Validation Manager"
        )
        print("=" * 70)

        if not self.protein_file.exists():

            raise FileNotFoundError(
                "Protein structure not found: "
                f"{self.protein_file}"
            )

        print(
            "Protein : "
            f"{self.protein_file.name}"
        )

        print()

        detection_result = (
            CocrystalDetector(
                self.protein_file,
                self.config,
            ).run()
        )

        cocrystal_available = (
            self._determine_cocrystal_availability(
                detection_result
            )
        )

        if not cocrystal_available:

            result = (
                self._build_not_applicable_summary(
                    detection_result
                )
            )

            print()
            print("=" * 70)
            print(
                "Validation Summary"
            )
            print("=" * 70)

            print(
                "Co-crystal available : False"
            )

            print(
                "Redocking validation : "
                "NOT APPLICABLE"
            )

            print(
                "Alternative route     : REQUIRED"
            )

            print()

            print(
                "The absence of a "
                "co-crystallized ligand is "
                "not treated as docking "
                "validation failure."
            )

            print()

            print(
                "Validation summary:"
            )

            print(
                self.summary_file
            )

            print("=" * 70)
            print()

            return result

        extraction_result = (
            CocrystalExtractor(
                self.protein_file,
                detection_result,
                self.config,
            ).run()
        )

        preparation_result = (
            RedockingPreparation(
                extraction_result,
                self.config,
            ).run()
        )

        redocking_result = (
            RedockingValidator(
                preparation_result,
                self.config,
            ).run()
        )

        rmsd_result = (
            RMSDValidator(
                redocking_result,
                preparation_result,
            ).run()
        )

        final_status = (
            self._determine_final_status(
                rmsd_result
            )
        )

        redocking_validated = (
            final_status
            in {
                "VALIDATED_TOP_RANKED",
                "VALIDATED_SAMPLING_ONLY",
            }
        )

        result = {
            "status":
                final_status,
            "validation_route":
                "COCRYSTAL_REDOCKING",
            "reason":
                None,
            "protein_file":
                str(self.protein_file),
            "cocrystal_available":
                True,
            "cocrystal_detection":
                detection_result,
            "cocrystal_extraction":
                extraction_result,
            "redocking_preparation":
                preparation_result,
            "redocking_execution":
                redocking_result,
            "rmsd_validation":
                rmsd_result,
            "redocking_validated":
                redocking_validated,
            "alternative_validation_required":
                False,
        }

        self._write_summary(
            result
        )

        print()
        print("=" * 70)
        print(
            "Validation Summary"
        )
        print("=" * 70)

        print(
            "Validation route      : "
            "COCRYSTAL REDOCKING"
        )

        print(
            "Co-crystal available  : True"
        )

        print(
            "RMSD status           : "
            f"{rmsd_result['status']}"
        )

        print(
            "Top pose RMSD         : "
            f"{rmsd_result['top_pose_rmsd_angstrom']} A"
        )

        print(
            "Best pose RMSD        : "
            f"{rmsd_result['best_pose_rmsd_angstrom']} A"
        )

        print(
            "Redocking validated   : "
            f"{redocking_validated}"
        )

        print(
            "Final status          : "
            f"{final_status}"
        )

        print()

        print(
            "Validation summary:"
        )

        print(
            self.summary_file
        )

        print("=" * 70)
        print()

        return result