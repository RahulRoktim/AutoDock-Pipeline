"""
protein_converter.py

Automatic receptor PDB -> PDBQT conversion using Meeko.

Features:
- Detects alternate-location residues directly from the PDB.
- Selects one altloc per residue using occupancy.
- Uses atom coverage as the first tie-break.
- Uses alphabetical altloc ID as the final deterministic tie-break.
- Passes residue-specific selections to Meeko with --wanted_altloc.
- Does not hardcode protein IDs, chains, residue numbers, or altloc IDs.
- Preserves preparation provenance in JSON.
"""

import json
import subprocess

from collections import defaultdict
from pathlib import Path


class ProteinConverter:

    def __init__(self, config, input_pdb=None):

        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        # Accept an already-prepared (e.g. protonated) receptor PDB. Falls back
        # to the configured raw path so existing callers keep working.
        self.input_pdb = Path(
            input_pdb
            if input_pdb is not None
            else config["paths"]["protein"]
        )

        if not self.input_pdb.is_absolute():

            self.input_pdb = (
                self.project_root
                / self.input_pdb
            )

        self.input_pdb = (
            self.input_pdb.resolve()
        )

        self.output_directory = Path(
            config["paths"]["pdbqt"]
        )

        if not self.output_directory.is_absolute():

            self.output_directory = (
                self.project_root
                / self.output_directory
            )

        self.output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.output_basename = (
            self.output_directory
            / "receptor"
        )

        self.output_pdbqt = Path(
            str(self.output_basename)
            + ".pdbqt"
        )

        self.provenance_file = (
            self.output_directory
            / "receptor_preparation.json"
        )

    def _inspect_altlocs(self):

        altlocs = defaultdict(
            lambda: defaultdict(
                lambda: {
                    "atoms": set(),
                    "occupancies": [],
                }
            )
        )

        with self.input_pdb.open(
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as handle:

            for line in handle:

                if not line.startswith(
                    ("ATOM  ", "HETATM")
                ):

                    continue

                altloc = (
                    line[16]
                    .strip()
                )

                if not altloc:

                    continue

                chain = (
                    line[21]
                    .strip()
                )

                residue_number = (
                    line[22:26]
                    .strip()
                )

                insertion_code = (
                    line[26]
                    .strip()
                )

                atom_name = (
                    line[12:16]
                    .strip()
                )

                residue_id = (
                    f"{chain}:"
                    f"{residue_number}"
                    f"{insertion_code}"
                )

                try:

                    occupancy = float(
                        line[54:60]
                        .strip()
                    )

                except ValueError:

                    occupancy = 0.0

                altlocs[
                    residue_id
                ][
                    altloc
                ][
                    "atoms"
                ].add(
                    atom_name
                )

                altlocs[
                    residue_id
                ][
                    altloc
                ][
                    "occupancies"
                ].append(
                    occupancy
                )

        return altlocs

    def _select_altlocs(self):

        altlocs = (
            self._inspect_altlocs()
        )

        selections = {}

        diagnostics = {}

        for residue_id in sorted(
            altlocs
        ):

            variants = (
                altlocs[
                    residue_id
                ]
            )

            ranked = []

            variant_report = {}

            for altloc, data in (
                variants.items()
            ):

                atom_count = len(
                    data["atoms"]
                )

                total_occupancy = sum(
                    data["occupancies"]
                )

                mean_occupancy = (
                    total_occupancy
                    / len(
                        data["occupancies"]
                    )
                    if data[
                        "occupancies"
                    ]
                    else 0.0
                )

                variant_report[
                    altloc
                ] = {
                    "atom_count":
                        atom_count,
                    "total_occupancy":
                        round(
                            total_occupancy,
                            6,
                        ),
                    "mean_occupancy":
                        round(
                            mean_occupancy,
                            6,
                        ),
                }

                ranked.append(
                    (
                        total_occupancy,
                        atom_count,
                        altloc,
                    )
                )

            ranked.sort(
                key=lambda item: (
                    -item[0],
                    -item[1],
                    item[2],
                )
            )

            selected_altloc = (
                ranked[0][2]
            )

            selections[
                residue_id
            ] = selected_altloc

            diagnostics[
                residue_id
            ] = {
                "variants":
                    variant_report,
                "selected_altloc":
                    selected_altloc,
                "selection_policy":
                    (
                        "highest_total_occupancy"
                        "_then_atom_coverage"
                        "_then_alphabetical"
                    ),
            }

        return (
            selections,
            diagnostics,
        )

    def _wanted_altloc_argument(
        self,
        selections,
    ):

        if not selections:

            return None

        assignments = []

        for residue_id in sorted(
            selections
        ):

            altloc = (
                selections[
                    residue_id
                ]
            )

            assignments.append(
                f"{residue_id}={altloc}"
            )

        return ",".join(
            assignments
        )

    def _build_command(
        self,
        wanted_altloc,
    ):

        command = [
            self.config[
                "tools"
            ][
                "meeko"
            ][
                "receptor_command"
            ],

            "--read_pdb",
            str(
                self.input_pdb
            ),

            "-o",
            str(
                self.output_basename
            ),

            "-p",
        ]

        allow_bad_residues = (
            self.config[
                "protein"
            ].get(
                "allow_bad_residues",
                False,
            )
        )

        if allow_bad_residues:

            command.append(
                "-a"
            )

        if wanted_altloc:

            command.extend(
                [
                    "--wanted_altloc",
                    wanted_altloc,
                ]
            )

        return command

    def _write_provenance(
        self,
        selections,
        diagnostics,
        wanted_altloc,
        command,
        status,
    ):

        report = {
            "status":
                status,
            "input_receptor":
                str(
                    self.input_pdb
                ),
            "prepared_receptor":
                str(
                    self.output_pdbqt
                ),
            "altloc_policy":
                (
                    "PER_RESIDUE_OCCUPANCY_AWARE"
                ),
            "altloc_residue_count":
                len(
                    selections
                ),
            "selected_altlocs":
                selections,
            "altloc_diagnostics":
                diagnostics,
            "meeko_wanted_altloc":
                wanted_altloc,
            "allow_bad_residues":
                self.config[
                    "protein"
                ].get(
                    "allow_bad_residues",
                    False,
                ),
            "meeko_command":
                command,
        }

        with self.provenance_file.open(
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                report,
                handle,
                indent=4,
            )

    def run(self):

        print()
        print("=" * 60)

        print(
            "Receptor PDBQT Preparation"
        )

        print("=" * 60)

        if not self.input_pdb.exists():

            raise FileNotFoundError(
                f"Input receptor not found: "
                f"{self.input_pdb}"
            )

        print(
            "Input receptor : "
            f"{self.input_pdb}"
        )

        (
            selections,
            diagnostics,
        ) = self._select_altlocs()

        wanted_altloc = (
            self._wanted_altloc_argument(
                selections
            )
        )

        print(
            "Altloc policy  : "
            "PER-RESIDUE OCCUPANCY-AWARE"
        )

        print(
            "Altloc residues: "
            f"{len(selections)}"
        )

        if selections:

            print()

            print(
                "Selected alternate locations:"
            )

            for residue_id in sorted(
                selections
            ):

                print(
                    f"  {residue_id}"
                    f" -> "
                    f"{selections[residue_id]}"
                )

        command = (
            self._build_command(
                wanted_altloc
            )
        )

        allow_bad_residues = (
            self.config[
                "protein"
            ].get(
                "allow_bad_residues",
                False,
            )
        )

        print()

        print(
            "Bad residues   : "
            f"{'ALLOW REMOVAL' if allow_bad_residues else 'STRICT'}"
        )

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(
                self.project_root
            ),
        )

        if result.returncode != 0:

            self._write_provenance(
                selections,
                diagnostics,
                wanted_altloc,
                command,
                "FAILED",
            )

            combined_output = (
                f"{result.stdout}\n"
                f"{result.stderr}"
            )

            raise RuntimeError(
                "\n".join(
                    [
                        "",
                        "Protein preparation failed.",
                        "",
                        "Automatic per-residue "
                        "alternate-location selection "
                        "was applied.",
                        "",
                        "Meeko output:",
                        "",
                        combined_output,
                    ]
                )
            )

        if not self.output_pdbqt.exists():

            self._write_provenance(
                selections,
                diagnostics,
                wanted_altloc,
                command,
                "OUTPUT_MISSING",
            )

            raise FileNotFoundError(
                "Meeko completed but receptor "
                "PDBQT was not created: "
                f"{self.output_pdbqt}"
            )

        self._write_provenance(
            selections,
            diagnostics,
            wanted_altloc,
            command,
            "PREPARED",
        )

        print()

        print(
            "Prepared receptor: "
            f"{self.output_pdbqt}"
        )

        print(
            "Preparation      : SUCCESS"
        )

        print()

        print(
            "Preparation provenance:"
        )

        print(
            self.provenance_file
        )

        print("=" * 60)

        return self.output_pdbqt