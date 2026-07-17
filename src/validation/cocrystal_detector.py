"""
cocrystal_detector.py

Target-agnostic co-crystallized ligand detection.

This module inspects a PDB receptor structure and identifies
credible non-polymer ligand candidates without relying on known
protein names, ligand names, target families, residue codes, or
target-specific coordinates.

Candidate instances are grouped by chemical-component residue name.
Repeated crystallographic copies of the same component are treated
as equivalent ligand instances rather than automatically creating
manual ambiguity.

Structural validation modes
---------------------------

AUTO_COCRYSTAL
    One credible chemical-component group is detected. A
    representative crystallographic instance is selected
    deterministically.

AUTO_RANKED_COCRYSTAL
    Multiple chemical-component groups are detected. Candidates are
    ranked using generic structural heuristics and the highest-ranked
    group is selected automatically.

APO
    No credible non-polymer ligand candidate is detected.

The detector performs structural classification only. It does not
perform ligand extraction, redocking, or RMSD calculation.
"""

import json
from collections import defaultdict
from pathlib import Path


class CocrystalDetector:

    MIN_HEAVY_ATOMS = 8

    COMMON_SOLVENT_AND_ION_CODES = {
        "HOH",
        "WAT",
        "DOD",
        "NA",
        "K",
        "CL",
        "CA",
        "MG",
        "ZN",
        "MN",
        "FE",
        "CU",
        "CO",
        "NI",
        "CD",
        "HG",
        "SO4",
        "PO4",
        "NO3",
        "ACT",
        "ACE",
        "EDO",
        "GOL",
        "PEG",
        "PG4",
        "PGE",
        "MPD",
        "DMS",
        "FMT",
        "TRS",
        "MES",
        "HEP",
        "BME",
    }

    def __init__(
        self,
        receptor,
        config=None,
    ):

        self.config = config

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

        self.report_file = (
            self.validation_dir
            / "cocrystal_detection.json"
        )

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

    def _parse_hetatm_groups(
        self,
    ):

        groups = defaultdict(
            lambda: {
                "atom_count": 0,
                "heavy_atom_count": 0,
                "elements": set(),
                "records": [],
            }
        )

        with self.receptor.open(
            "r",
            encoding="utf-8",
            errors="replace",
        ) as pdb_file:

            for line in pdb_file:

                if not line.startswith(
                    "HETATM"
                ):

                    continue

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

                element = (
                    self._infer_element(
                        line
                    )
                )

                group_key = (
                    residue_name,
                    chain,
                    residue_number,
                    insertion_code,
                )

                group = groups[
                    group_key
                ]

                group[
                    "atom_count"
                ] += 1

                if element not in {
                    "H",
                    "D",
                }:

                    group[
                        "heavy_atom_count"
                    ] += 1

                group[
                    "elements"
                ].add(
                    element
                )

                group[
                    "records"
                ].append(
                    line.rstrip(
                        "\n"
                    )
                )

        return groups

    def _is_candidate(
        self,
        residue_name,
        group,
    ):

        if not residue_name:

            return False

        if (
            residue_name
            in self.COMMON_SOLVENT_AND_ION_CODES
        ):

            return False

        if (
            group["heavy_atom_count"]
            < self.MIN_HEAVY_ATOMS
        ):

            return False

        return True

    def _build_instance(
        self,
        group_key,
        group,
    ):

        (
            residue_name,
            chain,
            residue_number,
            insertion_code,
        ) = group_key

        instance_id = (
            f"{residue_name}:"
            f"{chain or '_'}:"
            f"{residue_number}"
            f"{insertion_code}"
        )

        return {
            "instance_id":
                instance_id,
            "residue_name":
                residue_name,
            "chain":
                chain,
            "residue_number":
                residue_number,
            "insertion_code":
                insertion_code,
            "atom_count":
                group[
                    "atom_count"
                ],
            "heavy_atom_count":
                group[
                    "heavy_atom_count"
                ],
            "elements":
                sorted(
                    group[
                        "elements"
                    ]
                ),
        }

    def _group_instances(
        self,
        instances,
    ):

        component_groups = defaultdict(
            list
        )

        for instance in instances:

            component_groups[
                instance[
                    "residue_name"
                ]
            ].append(
                instance
            )

        grouped_candidates = []

        for (
            component_code,
            component_instances,
        ) in component_groups.items():

            heavy_atom_counts = [
                instance[
                    "heavy_atom_count"
                ]
                for instance
                in component_instances
            ]

            maximum_heavy_atoms = max(
                heavy_atom_counts
            )

            minimum_heavy_atoms = min(
                heavy_atom_counts
            )

            average_heavy_atoms = (
                sum(
                    heavy_atom_counts
                )
                / len(
                    heavy_atom_counts
                )
            )

            all_elements = set()

            for instance in component_instances:

                all_elements.update(
                    instance[
                        "elements"
                    ]
                )

            grouped_candidates.append(
                {
                    "component_code":
                        component_code,
                    "instance_count":
                        len(
                            component_instances
                        ),
                    "maximum_heavy_atoms":
                        maximum_heavy_atoms,
                    "minimum_heavy_atoms":
                        minimum_heavy_atoms,
                    "average_heavy_atoms":
                        average_heavy_atoms,
                    "elements":
                        sorted(
                            all_elements
                        ),
                    "instances":
                        sorted(
                            component_instances,
                            key=lambda item: (
                                -item[
                                    "heavy_atom_count"
                                ],
                                item[
                                    "chain"
                                ],
                                item[
                                    "residue_number"
                                ],
                            ),
                        ),
                }
            )

        return grouped_candidates

    def _calculate_candidate_score(
        self,
        candidate,
    ):

        heavy_atom_score = (
            candidate[
                "maximum_heavy_atoms"
            ]
        )

        repeated_instance_bonus = min(
            candidate[
                "instance_count"
            ],
            4,
        ) * 2.0

        element_diversity_bonus = min(
            len(
                candidate[
                    "elements"
                ]
            ),
            8,
        ) * 0.25

        score = (
            heavy_atom_score
            + repeated_instance_bonus
            + element_diversity_bonus
        )

        return round(
            score,
            6,
        )

    def _rank_candidates(
        self,
        grouped_candidates,
    ):

        ranked_candidates = []

        for candidate in grouped_candidates:

            candidate = dict(
                candidate
            )

            candidate[
                "candidate_score"
            ] = (
                self._calculate_candidate_score(
                    candidate
                )
            )

            ranked_candidates.append(
                candidate
            )

        return sorted(
            ranked_candidates,
            key=lambda candidate: (
                -candidate[
                    "candidate_score"
                ],
                -candidate[
                    "maximum_heavy_atoms"
                ],
                candidate[
                    "component_code"
                ],
            ),
        )

    def _select_representative_instance(
        self,
        candidate,
    ):

        instances = candidate[
            "instances"
        ]

        if not instances:

            return None

        return sorted(
            instances,
            key=lambda instance: (
                -instance[
                    "heavy_atom_count"
                ],
                instance[
                    "chain"
                ],
                instance[
                    "residue_number"
                ],
                instance[
                    "insertion_code"
                ],
            ),
        )[0]

    def _determine_mode(
        self,
        ranked_candidates,
    ):

        if not ranked_candidates:

            return "APO"

        if len(
            ranked_candidates
        ) == 1:

            return "AUTO_COCRYSTAL"

        return "AUTO_RANKED_COCRYSTAL"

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

    def run(
        self,
    ):

        print()
        print("=" * 60)
        print(
            "Co-crystallized Ligand Detection"
        )
        print("=" * 60)

        if not self.receptor.exists():

            raise FileNotFoundError(
                "Receptor PDB not found: "
                f"{self.receptor}"
            )

        hetatm_groups = (
            self._parse_hetatm_groups()
        )

        candidate_instances = []

        for (
            group_key,
            group,
        ) in hetatm_groups.items():

            residue_name = (
                group_key[0]
            )

            if not self._is_candidate(
                residue_name,
                group,
            ):

                continue

            candidate_instances.append(
                self._build_instance(
                    group_key,
                    group,
                )
            )

        grouped_candidates = (
            self._group_instances(
                candidate_instances
            )
        )

        ranked_candidates = (
            self._rank_candidates(
                grouped_candidates
            )
        )

        mode = self._determine_mode(
            ranked_candidates
        )

        selected_candidate = None
        selected_instance = None

        if ranked_candidates:

            selected_candidate = (
                ranked_candidates[0]
            )

            selected_instance = (
                self._select_representative_instance(
                    selected_candidate
                )
            )

        result = {
            "receptor":
                self.receptor.name,
            "mode":
                mode,
            "candidate_instance_count":
                len(
                    candidate_instances
                ),
            "chemical_component_count":
                len(
                    ranked_candidates
                ),
            "selected_candidate":
                selected_candidate,
            "selected_instance":
                selected_instance,
            "ranked_candidates":
                ranked_candidates,
            "minimum_heavy_atoms":
                self.MIN_HEAVY_ATOMS,
            "status":
                (
                    "DETECTED"
                    if selected_instance
                    is not None
                    else "NOT_DETECTED"
                ),
        }

        self._write_report(
            result
        )

        print(
            f"Receptor              : "
            f"{self.receptor.name}"
        )

        print(
            "Candidate instances    : "
            f"{len(candidate_instances)}"
        )

        print(
            "Chemical components    : "
            f"{len(ranked_candidates)}"
        )

        print(
            f"Validation mode        : "
            f"{mode}"
        )

        print()

        if mode == "APO":

            print(
                "No credible non-polymer "
                "ligand candidate detected."
            )

            print(
                "Redocking RMSD validation "
                "is not applicable."
            )

        else:

            print(
                "Selected chemical component:"
            )

            print(
                "Component code : "
                f"{selected_candidate['component_code']}"
            )

            print(
                "Instances      : "
                f"{selected_candidate['instance_count']}"
            )

            print(
                "Candidate score: "
                f"{selected_candidate['candidate_score']}"
            )

            print()

            print(
                "Representative instance:"
            )

            print(
                "Instance : "
                f"{selected_instance['instance_id']}"
            )

            print(
                "Heavy atoms : "
                f"{selected_instance['heavy_atom_count']}"
            )

            if (
                len(
                    ranked_candidates
                )
                > 1
            ):

                print()

                print(
                    "Other ranked chemical "
                    "components:"
                )

                for candidate in (
                    ranked_candidates[1:]
                ):

                    print(
                        "- "
                        f"{candidate['component_code']} "
                        "| score="
                        f"{candidate['candidate_score']} "
                        "| instances="
                        f"{candidate['instance_count']}"
                    )

        print()

        print(
            "Detection report:"
        )

        print(
            self.report_file
        )

        print("=" * 60)
        print()

        return result