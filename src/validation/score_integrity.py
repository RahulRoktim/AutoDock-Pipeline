"""
score_integrity.py

Docking score integrity validation.

This module independently reads AutoDock Vina docking output files
and compares the raw best-pose affinity against the docking score
reported by the automated pipeline.

Purpose
-------
This validation checks data integrity between:

    AutoDock Vina raw output
            ↓
    pipeline score parser
            ↓
    ranked docking results

This module does NOT validate the biological accuracy of the
AutoDock Vina scoring function.

It validates that the pipeline preserves and reports the numerical
Vina score correctly.
"""

import csv
import re
from pathlib import Path


class ScoreIntegrityValidator:

    SCORE_TOLERANCE = 1e-6

    def __init__(
        self,
        results,
        config=None,
    ):

        self.results = results
        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.validation_dir = (
            self.project_root
            / "output"
            / "validation"
        )

        self.validation_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.report_file = (
            self.validation_dir
            / "score_integrity.csv"
        )

    def _resolve_pose_path(
        self,
        pose_value,
    ):

        if pose_value is None:

            raise ValueError(
                "Docked pose path is missing."
            )

        pose_path = Path(
            pose_value
        )

        if not pose_path.is_absolute():

            pose_path = (
                self.project_root
                / pose_path
            )

        return pose_path.resolve()

    def _extract_raw_vina_score(
        self,
        pose_path,
    ):

        if not pose_path.exists():

            raise FileNotFoundError(
                "Docked pose file not found: "
                f"{pose_path}"
            )

        score_pattern = re.compile(
            r"^REMARK\s+VINA\s+RESULT:\s+"
            r"(-?\d+(?:\.\d+)?)"
        )

        with pose_path.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as pose_file:

            for line in pose_file:

                match = score_pattern.search(
                    line.strip()
                )

                if match:

                    return float(
                        match.group(1)
                    )

        raise RuntimeError(
            "Raw Vina score was not found "
            f"in pose file: {pose_path}"
        )

    def _get_pipeline_score(
        self,
        result,
    ):

        candidate_keys = [
            "score",
            "affinity",
            "binding_affinity",
            "docking_score",
            "vina_score",
        ]

        for key in candidate_keys:

            if key not in result:

                continue

            value = result[key]

            if value is None:

                continue

            try:

                return (
                    key,
                    float(value),
                )

            except (
                TypeError,
                ValueError,
            ):

                raise RuntimeError(
                    "Pipeline docking score "
                    f"is not numeric for "
                    f"{result.get('ligand', 'Unknown')}. "
                    f"Field: {key}. "
                    f"Value: {value}"
                )

        raise KeyError(
            "No recognized docking score field "
            "was found for ligand "
            f"{result.get('ligand', 'Unknown')}."
        )

    def _get_pose_value(
        self,
        result,
    ):

        candidate_keys = [
            "pose",
            "pose_file",
            "output_file",
        ]

        for key in candidate_keys:

            value = result.get(
                key
            )

            if value is not None:

                return (
                    key,
                    value,
                )

        raise KeyError(
            "No recognized docked pose field "
            "was found for ligand "
            f"{result.get('ligand', 'Unknown')}."
        )

    def _validate_result(
        self,
        result,
    ):

        ligand_name = result.get(
            "ligand",
            "Unknown",
        )

        (
            pose_field,
            pose_value,
        ) = self._get_pose_value(
            result
        )

        pose_path = (
            self._resolve_pose_path(
                pose_value
            )
        )

        raw_vina_score = (
            self._extract_raw_vina_score(
                pose_path
            )
        )

        (
            score_field,
            pipeline_score,
        ) = self._get_pipeline_score(
            result
        )

        absolute_difference = abs(
            raw_vina_score
            - pipeline_score
        )

        passed = (
            absolute_difference
            <= self.SCORE_TOLERANCE
        )

        return {
            "ligand":
                ligand_name,
            "pose_file":
                pose_path.name,
            "pose_field":
                pose_field,
            "score_field":
                score_field,
            "raw_vina_score":
                raw_vina_score,
            "pipeline_score":
                pipeline_score,
            "absolute_difference":
                absolute_difference,
            "tolerance":
                self.SCORE_TOLERANCE,
            "status":
                (
                    "PASS"
                    if passed
                    else "FAIL"
                ),
        }

    def _write_report(
        self,
        validation_results,
    ):

        fieldnames = [
            "ligand",
            "pose_file",
            "pose_field",
            "score_field",
            "raw_vina_score",
            "pipeline_score",
            "absolute_difference",
            "tolerance",
            "status",
        ]

        with self.report_file.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as csv_file:

            writer = csv.DictWriter(
                csv_file,
                fieldnames=fieldnames,
            )

            writer.writeheader()

            writer.writerows(
                validation_results
            )

    def run(self):

        print()
        print("=" * 60)
        print(
            "Docking Score Integrity Validation"
        )
        print("=" * 60)

        if not self.results:

            raise RuntimeError(
                "No docking results were provided "
                "for score integrity validation."
            )

        validation_results = []

        validation_errors = []

        for result in self.results:

            ligand_name = result.get(
                "ligand",
                "Unknown",
            )

            try:

                validation_result = (
                    self._validate_result(
                        result
                    )
                )

                validation_results.append(
                    validation_result
                )

                print(
                    f"{ligand_name}: "
                    f"raw="
                    f"{validation_result['raw_vina_score']:.6f} "
                    f"pipeline="
                    f"{validation_result['pipeline_score']:.6f} "
                    f"[{validation_result['status']}]"
                )

            except Exception as error:

                validation_errors.append(
                    f"{ligand_name}: {error}"
                )

                print(
                    f"{ligand_name}: ERROR"
                )

        self._write_report(
            validation_results
        )

        passed_results = [
            result
            for result in validation_results
            if result["status"] == "PASS"
        ]

        failed_results = [
            result
            for result in validation_results
            if result["status"] == "FAIL"
        ]

        total_expected = len(
            self.results
        )

        total_validated = len(
            validation_results
        )

        total_passed = len(
            passed_results
        )

        total_failed = len(
            failed_results
        )

        print()
        print("-" * 60)

        print(
            f"Expected   : {total_expected}"
        )

        print(
            f"Validated  : {total_validated}"
        )

        print(
            f"Passed     : {total_passed}"
        )

        print(
            f"Failed     : {total_failed}"
        )

        print(
            f"Errors     : "
            f"{len(validation_errors)}"
        )

        print(
            "Report     : "
            f"{self.report_file}"
        )

        print("-" * 60)
        print()

        if validation_errors:

            error_report = "\n".join(
                validation_errors
            )

            raise RuntimeError(
                "\n"
                "SCORE INTEGRITY VALIDATION "
                "COULD NOT ANALYZE ALL RESULTS\n\n"
                f"{error_report}"
            )

        if (
            total_validated
            != total_expected
        ):

            raise RuntimeError(
                "Score integrity validation count "
                "does not match docking result count."
            )

        if failed_results:

            failure_lines = []

            for result in failed_results:

                failure_lines.append(
                    f"{result['ligand']}: "
                    f"raw="
                    f"{result['raw_vina_score']} "
                    f"pipeline="
                    f"{result['pipeline_score']} "
                    f"difference="
                    f"{result['absolute_difference']}"
                )

            raise RuntimeError(
                "\n"
                "DOCKING SCORE INTEGRITY "
                "VALIDATION FAILED\n\n"
                + "\n".join(
                    failure_lines
                )
            )

        print(
            "Docking score integrity "
            "validation PASSED."
        )

        print(
            f"{total_passed} / "
            f"{total_expected} raw Vina scores "
            "exactly matched pipeline-reported "
            "scores within tolerance."
        )

        print()

        return validation_results