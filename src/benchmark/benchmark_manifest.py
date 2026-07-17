"""
benchmark_manifest.py

Validation and normalization of docking benchmark manifests.

A benchmark manifest defines a collection of experimentally determined
protein structures that will be evaluated independently through the
existing docking validation framework.

The manifest layer contains no target-specific docking logic.

Each benchmark entry describes the structure to test and optional
metadata used for reporting and provenance.
"""

import json
from pathlib import Path


class BenchmarkManifest:

    SUPPORTED_EXPECTED_MODES = {
        "COCRYSTAL",
        "APO",
        "AUTO",
    }

    def __init__(
        self,
        manifest_file,
    ):

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.manifest_file = Path(
            manifest_file
        )

        if not self.manifest_file.is_absolute():

            self.manifest_file = (
                self.project_root
                / self.manifest_file
            )

        self.manifest_file = (
            self.manifest_file.resolve()
        )

    def _load_json(
        self,
    ):

        if not self.manifest_file.exists():

            raise FileNotFoundError(
                "Benchmark manifest not found: "
                f"{self.manifest_file}"
            )

        if not self.manifest_file.is_file():

            raise RuntimeError(
                "Benchmark manifest path is "
                "not a file: "
                f"{self.manifest_file}"
            )

        try:

            with self.manifest_file.open(
                "r",
                encoding="utf-8",
            ) as json_file:

                data = json.load(
                    json_file
                )

        except json.JSONDecodeError as error:

            raise RuntimeError(
                "Benchmark manifest contains "
                "invalid JSON. "
                f"Line {error.lineno}, "
                f"column {error.colno}: "
                f"{error.msg}"
            ) from error

        return data

    def _validate_root(
        self,
        data,
    ):

        if not isinstance(
            data,
            dict,
        ):

            raise RuntimeError(
                "Benchmark manifest root "
                "must be a JSON object."
            )

        benchmark_name = data.get(
            "benchmark_name"
        )

        complexes = data.get(
            "complexes"
        )

        if not isinstance(
            benchmark_name,
            str,
        ) or not benchmark_name.strip():

            raise RuntimeError(
                "Benchmark manifest requires "
                "a non-empty benchmark_name."
            )

        if not isinstance(
            complexes,
            list,
        ):

            raise RuntimeError(
                "Benchmark manifest requires "
                "a complexes list."
            )

        if not complexes:

            raise RuntimeError(
                "Benchmark manifest contains "
                "no benchmark complexes."
            )

    def _normalize_identifier(
        self,
        value,
        field_name,
        entry_number,
    ):

        if not isinstance(
            value,
            str,
        ) or not value.strip():

            raise RuntimeError(
                "Benchmark entry "
                f"{entry_number} requires "
                f"a non-empty {field_name}."
            )

        return value.strip()

    def _normalize_expected_mode(
        self,
        value,
        entry_number,
    ):

        if value is None:

            return "AUTO"

        if not isinstance(
            value,
            str,
        ):

            raise RuntimeError(
                "Benchmark entry "
                f"{entry_number} has an "
                "invalid expected_mode."
            )

        value = (
            value
            .strip()
            .upper()
        )

        if (
            value
            not in self.SUPPORTED_EXPECTED_MODES
        ):

            supported = ", ".join(
                sorted(
                    self.SUPPORTED_EXPECTED_MODES
                )
            )

            raise RuntimeError(
                "Benchmark entry "
                f"{entry_number} has unsupported "
                f"expected_mode '{value}'. "
                f"Supported modes: {supported}."
            )

        return value

    def _resolve_structure_file(
        self,
        value,
        entry_number,
    ):

        structure_value = (
            self._normalize_identifier(
                value,
                "structure_file",
                entry_number,
            )
        )

        structure_file = Path(
            structure_value
        )

        if not structure_file.is_absolute():

            structure_file = (
                self.project_root
                / structure_file
            )

        structure_file = (
            structure_file.resolve()
        )

        if not structure_file.exists():

            raise FileNotFoundError(
                "Benchmark structure not found "
                f"for entry {entry_number}: "
                f"{structure_file}"
            )

        if not structure_file.is_file():

            raise RuntimeError(
                "Benchmark structure path is "
                "not a file for entry "
                f"{entry_number}: "
                f"{structure_file}"
            )

        return structure_file

    def _validate_entry(
        self,
        entry,
        entry_number,
        seen_ids,
    ):

        if not isinstance(
            entry,
            dict,
        ):

            raise RuntimeError(
                "Benchmark entry "
                f"{entry_number} must be "
                "a JSON object."
            )

        benchmark_id = (
            self._normalize_identifier(
                entry.get(
                    "benchmark_id"
                ),
                "benchmark_id",
                entry_number,
            )
        )

        normalized_id = (
            benchmark_id.lower()
        )

        if normalized_id in seen_ids:

            raise RuntimeError(
                "Duplicate benchmark_id "
                f"detected: {benchmark_id}"
            )

        seen_ids.add(
            normalized_id
        )

        pdb_id = (
            self._normalize_identifier(
                entry.get(
                    "pdb_id"
                ),
                "pdb_id",
                entry_number,
            )
            .upper()
        )

        structure_file = (
            self._resolve_structure_file(
                entry.get(
                    "structure_file"
                ),
                entry_number,
            )
        )

        expected_mode = (
            self._normalize_expected_mode(
                entry.get(
                    "expected_mode"
                ),
                entry_number,
            )
        )

        target_name = entry.get(
            "target_name"
        )

        if target_name is not None:

            if not isinstance(
                target_name,
                str,
            ):

                raise RuntimeError(
                    "Benchmark entry "
                    f"{entry_number} has an "
                    "invalid target_name."
                )

            target_name = (
                target_name.strip()
                or None
            )

        notes = entry.get(
            "notes"
        )

        if notes is not None:

            if not isinstance(
                notes,
                str,
            ):

                raise RuntimeError(
                    "Benchmark entry "
                    f"{entry_number} has "
                    "invalid notes."
                )

            notes = (
                notes.strip()
                or None
            )

        return {
            "benchmark_id":
                benchmark_id,
            "pdb_id":
                pdb_id,
            "structure_file":
                str(structure_file),
            "expected_mode":
                expected_mode,
            "target_name":
                target_name,
            "notes":
                notes,
        }

    def load(
        self,
    ):

        data = self._load_json()

        self._validate_root(
            data
        )

        seen_ids = set()

        normalized_complexes = []

        for entry_number, entry in enumerate(
            data["complexes"],
            start=1,
        ):

            normalized_entry = (
                self._validate_entry(
                    entry,
                    entry_number,
                    seen_ids,
                )
            )

            normalized_complexes.append(
                normalized_entry
            )

        result = {
            "benchmark_name":
                data[
                    "benchmark_name"
                ].strip(),
            "description":
                data.get(
                    "description"
                ),
            "complex_count":
                len(
                    normalized_complexes
                ),
            "complexes":
                normalized_complexes,
            "manifest_file":
                str(
                    self.manifest_file
                ),
        }

        print()
        print("=" * 70)
        print(
            "Benchmark Manifest"
        )
        print("=" * 70)

        print(
            "Benchmark : "
            f"{result['benchmark_name']}"
        )

        print(
            "Complexes : "
            f"{result['complex_count']}"
        )

        print()

        for benchmark_entry in (
            normalized_complexes
        ):

            print(
                f"[{benchmark_entry['benchmark_id']}] "
                f"{benchmark_entry['pdb_id']} | "
                f"expected="
                f"{benchmark_entry['expected_mode']}"
            )

        print()

        print(
            "Manifest validation PASSED."
        )

        print("=" * 70)
        print()

        return result