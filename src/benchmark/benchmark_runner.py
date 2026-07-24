"""
benchmark_runner.py

Isolated execution of docking validation benchmark cases.

Each benchmark structure is passed independently through the existing
ValidationManager.

Validation outputs are archived immediately after each case so that
subsequent benchmark cases cannot overwrite earlier validation evidence.

The runner records both successful validation results and execution
failures. One failed benchmark case does not terminate the entire suite.
"""

import csv
import json
import shutil
import traceback
from copy import deepcopy
from pathlib import Path

from src.benchmark.benchmark_manifest import BenchmarkManifest
from src.benchmark.benchmark_structure_fetcher import (
    BenchmarkStructureFetcher,
)
from src.validation.validation_manager import ValidationManager


class BenchmarkRunner:

    def __init__(
        self,
        config,
        manifest_file="config/benchmark.json",
    ):

        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.manifest_file = manifest_file

        self.output_dir = (
            self.project_root
            / "output"
            / "benchmark"
        )

        self.cases_dir = (
            self.output_dir
            / "cases"
        )

        self.results_file = (
            self.output_dir
            / "benchmark_results.csv"
        )

        self.summary_file = (
            self.output_dir
            / "benchmark_summary.json"
        )

        self.cases_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

    def _case_directory(
        self,
        benchmark_id,
    ):

        return (
            self.cases_dir
            / benchmark_id
        )

    def _clear_case_directory(
        self,
        case_directory,
    ):

        if case_directory.exists():

            shutil.rmtree(
                case_directory
            )

        case_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    def _reset_shared_validation_output(
        self,
    ):
        """Wipe the shared, transient validation working tree between cases.

        ValidationManager / RedockingValidator / CocrystalExtractor all write
        to the single global ``output/validation`` tree. If it is not reset
        between benchmark cases, a case that does NOT regenerate a given
        artifact silently inherits the previous case's evidence. In particular
        an APO case short-circuits before redocking, so the stale
        ``output/validation/redocking`` directory from the preceding co-crystal
        case is still present and _archive_validation_output copies it into the
        APO case's folder. That is the root cause of two structurally distinct
        cases (e.g. ERBB4_3BBT and the APO EGFR_7SI1) producing byte-identical
        redocking results.
        """

        validation_directory = (
            self.project_root
            / "output"
            / "validation"
        )

        if validation_directory.exists():

            shutil.rmtree(
                validation_directory
            )

    def _archive_validation_output(
        self,
        case_directory,
    ):

        validation_directory = (
            self.project_root
            / "output"
            / "validation"
        )

        archived_validation_directory = (
            case_directory
            / "validation"
        )

        if not validation_directory.exists():

            return None

        shutil.copytree(
            validation_directory,
            archived_validation_directory,
            dirs_exist_ok=True,
        )

        return str(
            archived_validation_directory
        )

    def _expected_mode_matches(
        self,
        expected_mode,
        validation_result,
    ):

        if expected_mode == "AUTO":

            return True

        cocrystal_available = (
            validation_result.get(
                "cocrystal_available"
            )
        )

        if expected_mode == "COCRYSTAL":

            return (
                cocrystal_available is True
            )

        if expected_mode == "APO":

            return (
                cocrystal_available is False
            )

        return False

    def _extract_result_row(
        self,
        benchmark_entry,
        validation_result,
        archive_directory,
    ):

        rmsd_result = (
            validation_result.get(
                "rmsd_validation"
            )
            or {}
        )

        redocking_result = (
            validation_result.get(
                "redocking_execution"
            )
            or {}
        )

        expected_mode_match = (
            self._expected_mode_matches(
                benchmark_entry[
                    "expected_mode"
                ],
                validation_result,
            )
        )

        return {
            "benchmark_id":
                benchmark_entry[
                    "benchmark_id"
                ],
            "pdb_id":
                benchmark_entry[
                    "pdb_id"
                ],
            "target_name":
                benchmark_entry.get(
                    "target_name"
                ),
            "expected_mode":
                benchmark_entry[
                    "expected_mode"
                ],
            "expected_mode_match":
                expected_mode_match,
            "execution_status":
                "COMPLETED",
            "validation_status":
                validation_result.get(
                    "status"
                ),
            "validation_route":
                validation_result.get(
                    "validation_route"
                ),
            "cocrystal_available":
                validation_result.get(
                    "cocrystal_available"
                ),
            "redocking_validated":
                validation_result.get(
                    "redocking_validated"
                ),
            "rmsd_status":
                rmsd_result.get(
                    "status"
                ),
            "top_pose_rmsd_angstrom":
                rmsd_result.get(
                    "top_pose_rmsd_angstrom"
                ),
            "best_pose_rmsd_angstrom":
                rmsd_result.get(
                    "best_pose_rmsd_angstrom"
                ),
            "best_pose_rank":
                rmsd_result.get(
                    "best_pose_rank"
                ),
            "best_affinity":
                redocking_result.get(
                    "best_affinity"
                ),
            "archive_directory":
                archive_directory,
            "error_type":
                None,
            "error_message":
                None,
        }

    def _build_failure_row(
        self,
        benchmark_entry,
        error,
        archive_directory,
    ):

        return {
            "benchmark_id":
                benchmark_entry[
                    "benchmark_id"
                ],
            "pdb_id":
                benchmark_entry[
                    "pdb_id"
                ],
            "target_name":
                benchmark_entry.get(
                    "target_name"
                ),
            "expected_mode":
                benchmark_entry[
                    "expected_mode"
                ],
            "expected_mode_match":
                None,
            "execution_status":
                "FAILED",
            "validation_status":
                None,
            "validation_route":
                None,
            "cocrystal_available":
                None,
            "redocking_validated":
                None,
            "rmsd_status":
                None,
            "top_pose_rmsd_angstrom":
                None,
            "best_pose_rmsd_angstrom":
                None,
            "best_pose_rank":
                None,
            "best_affinity":
                None,
            "archive_directory":
                archive_directory,
            "error_type":
                type(error).__name__,
            "error_message":
                str(error),
        }

    def _write_case_result(
        self,
        case_directory,
        result_row,
    ):

        case_result_file = (
            case_directory
            / "benchmark_case_result.json"
        )

        with case_result_file.open(
            "w",
            encoding="utf-8",
        ) as json_file:

            json.dump(
                result_row,
                json_file,
                indent=4,
        )

    def _write_failure_traceback(
        self,
        case_directory,
    ):

        traceback_file = (
            case_directory
            / "failure_traceback.txt"
        )

        traceback_file.write_text(
            traceback.format_exc(),
            encoding="utf-8",
        )

    def _write_results_csv(
        self,
        results,
    ):

        if not results:

            return

        fieldnames = list(
            results[0].keys()
        )

        with self.results_file.open(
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
                results
            )

    def _calculate_summary(
        self,
        manifest,
        results,
    ):

        completed_results = [
            result
            for result in results
            if result[
                "execution_status"
            ] == "COMPLETED"
        ]

        failed_results = [
            result
            for result in results
            if result[
                "execution_status"
            ] == "FAILED"
        ]

        cocrystal_results = [
            result
            for result in completed_results
            if result[
                "cocrystal_available"
            ] is True
        ]

        apo_results = [
            result
            for result in completed_results
            if result[
                "cocrystal_available"
            ] is False
        ]

        validated_results = [
            result
            for result in cocrystal_results
            if result[
                "redocking_validated"
            ] is True
        ]

        rmsd_values = [
            result[
                "best_pose_rmsd_angstrom"
            ]
            for result in cocrystal_results
            if result[
                "best_pose_rmsd_angstrom"
            ] is not None
        ]

        top_ranked_successes = [
            result
            for result in cocrystal_results
            if result[
                "rmsd_status"
            ] == "PASS_TOP_RANKED"
        ]

        mode_match_results = [
            result
            for result in completed_results
            if result[
                "expected_mode_match"
            ] is True
        ]

        mean_rmsd = None

        median_rmsd = None

        if rmsd_values:

            mean_rmsd = (
                sum(rmsd_values)
                / len(rmsd_values)
            )

            sorted_rmsd = sorted(
                rmsd_values
            )

            count = len(
                sorted_rmsd
            )

            midpoint = (
                count // 2
            )

            if count % 2 == 1:

                median_rmsd = (
                    sorted_rmsd[
                        midpoint
                    ]
                )

            else:

                median_rmsd = (
                    (
                        sorted_rmsd[
                            midpoint - 1
                        ]
                        + sorted_rmsd[
                            midpoint
                        ]
                    )
                    / 2
                )

        redocking_success_rate = None

        top_ranked_success_rate = None

        if cocrystal_results:

            redocking_success_rate = (
                len(validated_results)
                / len(cocrystal_results)
                * 100
            )

            top_ranked_success_rate = (
                len(top_ranked_successes)
                / len(cocrystal_results)
                * 100
            )

        expected_mode_match_rate = None

        if completed_results:

            expected_mode_match_rate = (
                len(mode_match_results)
                / len(completed_results)
                * 100
            )

        return {
            "benchmark_name":
                manifest[
                    "benchmark_name"
                ],
            "total_cases":
                len(results),
            "completed_cases":
                len(completed_results),
            "failed_cases":
                len(failed_results),
            "cocrystal_cases":
                len(cocrystal_results),
            "apo_cases":
                len(apo_results),
            "validated_redocking_cases":
                len(validated_results),
            "top_ranked_successes":
                len(top_ranked_successes),
            "mean_best_pose_rmsd_angstrom":
                mean_rmsd,
            "median_best_pose_rmsd_angstrom":
                median_rmsd,
            "redocking_success_rate_percent":
                redocking_success_rate,
            "top_ranked_success_rate_percent":
                top_ranked_success_rate,
            "expected_mode_match_rate_percent":
                expected_mode_match_rate,
        }

    def _write_summary(
        self,
        summary,
    ):

        with self.summary_file.open(
            "w",
            encoding="utf-8",
        ) as json_file:

            json.dump(
                summary,
                json_file,
                indent=4,
            )

    def run(
        self,
    ):

        print()
        print("=" * 70)
        print(
            "Docking Validation Benchmark Runner"
        )
        print("=" * 70)

        manifest = (
            BenchmarkManifest(
                self.manifest_file
            ).load()
        )

        fetcher = (
            BenchmarkStructureFetcher()
        )

        fetch_results = (
            fetcher.fetch_manifest(
                manifest
            )
        )

        fetched_structures = {
            result["pdb_id"]:
                result["structure_file"]
            for result in fetch_results
        }

        results = []

        total_cases = len(
            manifest["complexes"]
        )

        for case_number, benchmark_entry in enumerate(
            manifest["complexes"],
            start=1,
        ):

            benchmark_id = (
                benchmark_entry[
                    "benchmark_id"
                ]
            )

            pdb_id = (
                benchmark_entry[
                    "pdb_id"
                ]
            )

            case_directory = (
                self._case_directory(
                    benchmark_id
                )
            )

            self._clear_case_directory(
                case_directory
            )

            print()
            print("=" * 70)
            print(
                f"Benchmark Case "
                f"{case_number}/{total_cases}"
            )
            print("=" * 70)

            print(
                "Benchmark ID : "
                f"{benchmark_id}"
            )

            print(
                "PDB ID       : "
                f"{pdb_id}"
            )

            print(
                "Expected mode: "
                f"{benchmark_entry['expected_mode']}"
            )

            print("=" * 70)
            print()

            archive_directory = None

            try:

                # Isolate this case: wipe the shared validation working tree so
                # it cannot inherit a previous case's redocking evidence (the
                # cause of byte-identical benchmark outputs across cases).
                self._reset_shared_validation_output()

                case_config = deepcopy(
                    self.config
                )

                structure_file = (
                    fetched_structures[
                        pdb_id
                    ]
                )

                validation_result = (
                    ValidationManager(
                        case_config,
                        protein_file=structure_file,
                    ).run()
                )

                archive_directory = (
                    self._archive_validation_output(
                        case_directory
                    )
                )

                result_row = (
                    self._extract_result_row(
                        benchmark_entry,
                        validation_result,
                        archive_directory,
                    )
                )

                self._write_case_result(
                    case_directory,
                    result_row,
                )

                results.append(
                    result_row
                )

                print(
                    "Benchmark case status : "
                    "COMPLETED"
                )

                print(
                    "Validation status     : "
                    f"{result_row['validation_status']}"
                )

                print(
                    "Expected mode match   : "
                    f"{result_row['expected_mode_match']}"
                )

            except Exception as error:

                archive_directory = (
                    self._archive_validation_output(
                        case_directory
                    )
                )

                result_row = (
                    self._build_failure_row(
                        benchmark_entry,
                        error,
                        archive_directory,
                    )
                )

                self._write_case_result(
                    case_directory,
                    result_row,
                )

                self._write_failure_traceback(
                    case_directory
                )

                results.append(
                    result_row
                )

                print(
                    "Benchmark case status : FAILED"
                )

                print(
                    "Error type            : "
                    f"{type(error).__name__}"
                )

                print(
                    "Error message         : "
                    f"{error}"
                )

            self._write_results_csv(
                results
            )

        summary = (
            self._calculate_summary(
                manifest,
                results,
            )
        )

        self._write_results_csv(
            results
        )

        self._write_summary(
            summary
        )

        print()
        print("=" * 70)
        print(
            "Benchmark Summary"
        )
        print("=" * 70)

        print(
            "Total cases             : "
            f"{summary['total_cases']}"
        )

        print(
            "Completed cases         : "
            f"{summary['completed_cases']}"
        )

        print(
            "Failed cases            : "
            f"{summary['failed_cases']}"
        )

        print(
            "Co-crystal cases        : "
            f"{summary['cocrystal_cases']}"
        )

        print(
            "Apo cases               : "
            f"{summary['apo_cases']}"
        )

        print(
            "Validated redockings    : "
            f"{summary['validated_redocking_cases']}"
        )

        print(
            "Top-ranked successes    : "
            f"{summary['top_ranked_successes']}"
        )

        print(
            "Mean best-pose RMSD     : "
            f"{summary['mean_best_pose_rmsd_angstrom']}"
        )

        print(
            "Median best-pose RMSD   : "
            f"{summary['median_best_pose_rmsd_angstrom']}"
        )

        print(
            "Redocking success rate  : "
            f"{summary['redocking_success_rate_percent']}%"
        )

        print(
            "Top-ranked success rate : "
            f"{summary['top_ranked_success_rate_percent']}%"
        )

        print(
            "Expected mode match rate: "
            f"{summary['expected_mode_match_rate_percent']}%"
        )

        print()

        print(
            "Results CSV:"
        )

        print(
            self.results_file
        )

        print()

        print(
            "Summary JSON:"
        )

        print(
            self.summary_file
        )

        print("=" * 70)
        print()

        return {
            "manifest":
                manifest,
            "results":
                results,
            "summary":
                summary,
        }