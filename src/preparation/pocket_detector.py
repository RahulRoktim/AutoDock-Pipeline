"""
pocket_detector.py

Binding-pocket detection using P2Rank.

Supports both absolute and project-relative P2Rank executable paths.

Project-relative tool paths are resolved to absolute paths before
subprocess execution. This allows portable GitHub configuration while
maintaining reliable execution on Windows.
"""

from pathlib import Path
import subprocess

import pandas as pd


class PocketDetector:

    def __init__(self, config):

        self.config = config

        self.project_root = Path.cwd().resolve()

        self.receptor = Path(
            config["paths"]["protein"]
        )

        if not self.receptor.is_absolute():

            self.receptor = (
                self.project_root
                / self.receptor
            )

        self.receptor = self.receptor.resolve()

        self.output = (
            self.project_root
            / "output"
            / "pockets"
        ).resolve()

        self.output.mkdir(
            parents=True,
            exist_ok=True,
        )

        configured_p2rank = Path(
            config[
                "tools"
            ][
                "p2rank"
            ][
                "executable"
            ]
        )

        if configured_p2rank.is_absolute():

            self.p2rank = (
                configured_p2rank.resolve()
            )

        else:

            self.p2rank = (
                self.project_root
                / configured_p2rank
            ).resolve()

    def validate_p2rank(self):

        if not self.p2rank.exists():

            raise FileNotFoundError(
                "\n".join(
                    [
                        "P2Rank executable not found.",
                        "",
                        (
                            f"Configured executable:"
                        ),
                        str(self.p2rank),
                        "",
                        (
                            "Check config/tools.yaml "
                            "and verify the local "
                            "P2Rank installation."
                        ),
                    ]
                )
            )

        if not self.p2rank.is_file():

            raise RuntimeError(
                "\n".join(
                    [
                        (
                            "Configured P2Rank path "
                            "is not a file."
                        ),
                        "",
                        str(self.p2rank),
                    ]
                )
            )

    def run_p2rank(self):

        self.validate_p2rank()

        command = [

            str(self.p2rank),

            "predict",

            "-f",

            str(self.receptor),

            "-o",

            str(self.output),

        ]

        print()
        print("=" * 60)
        print("P2Rank Pocket Detection")
        print("=" * 60)

        print(
            f"Executable : {self.p2rank}"
        )

        print(
            f"Receptor   : {self.receptor}"
        )

        print(
            f"Output      : {self.output}"
        )

        print("=" * 60)
        print()

        result = subprocess.run(

            command,

            cwd=str(self.p2rank.parent),

            capture_output=True,

            text=True,

        )

        if result.stdout:

            print(result.stdout)

        if result.returncode != 0:

            raise RuntimeError(
                "\n".join(
                    [
                        "P2Rank execution failed.",
                        "",
                        (
                            f"Return code: "
                            f"{result.returncode}"
                        ),
                        "",
                        "Executable:",
                        str(self.p2rank),
                        "",
                        "P2Rank stdout:",
                        result.stdout or "",
                        "",
                        "P2Rank stderr:",
                        result.stderr or "",
                    ]
                )
            )

    def load_predictions(self):

        csv_file = (
            self.output
            / (
                f"{self.receptor.name}"
                "_predictions.csv"
            )
        )

        if not csv_file.exists():

            csv_files = sorted(
                self.output.glob(
                    "*_predictions.csv"
                )
            )

            if not csv_files:

                raise FileNotFoundError(
                    "\n".join(
                        [
                            (
                                "No P2Rank prediction "
                                "CSV found."
                            ),
                            "",
                            "Search directory:",
                            str(self.output),
                        ]
                    )
                )

            csv_file = csv_files[0]

        dataframe = pd.read_csv(
            csv_file
        )

        dataframe.columns = (
            dataframe.columns.str.strip()
        )

        if dataframe.empty:

            raise RuntimeError(
                "P2Rank prediction table is empty."
            )

        required_columns = {

            "center_x",
            "center_y",
            "center_z",

        }

        missing_columns = (
            required_columns
            - set(dataframe.columns)
        )

        if missing_columns:

            raise RuntimeError(
                "\n".join(
                    [
                        (
                            "P2Rank prediction table "
                            "is missing required "
                            "columns."
                        ),
                        "",
                        (
                            "Missing columns: "
                            + ", ".join(
                                sorted(
                                    missing_columns
                                )
                            )
                        ),
                        "",
                        (
                            "Available columns: "
                            + ", ".join(
                                dataframe.columns
                            )
                        ),
                    ]
                )
            )

        return dataframe

    def best_pocket(
        self,
        dataframe,
    ):

        return dataframe.iloc[0]

    # -- adaptive search-box derivation (audit finding C2) ------------------

    @staticmethod
    def _clamp(value, low, high):
        return max(low, min(value, high))

    @staticmethod
    def box_from_coordinates(coordinates, padding, min_size, max_size):
        """Axis-aligned box enclosing the given atom coordinates.

        Pure and unit-testable. The center is the midpoint of the coordinate
        extent; each edge is the span plus 2 * padding, clamped to
        [min_size, max_size] so the box is neither degenerate nor unbounded.
        """
        def axis(values):
            low, high = min(values), max(values)
            center = (low + high) / 2.0
            size = PocketDetector._clamp(
                (high - low) + 2.0 * padding, min_size, max_size
            )
            return round(center, 3), round(size, 3)

        center_x, size_x = axis([c[0] for c in coordinates])
        center_y, size_y = axis([c[1] for c in coordinates])
        center_z, size_z = axis([c[2] for c in coordinates])

        return {
            "center_x": center_x, "center_y": center_y, "center_z": center_z,
            "size_x": size_x, "size_y": size_y, "size_z": size_z,
        }

    @staticmethod
    def parse_residue_ids(raw):
        """Parse a P2Rank ``residue_ids`` field ('A_123 A_124') to {(chain, num)}."""
        residues = set()
        if raw is None:
            return residues
        for token in str(raw).split():
            if "_" not in token:
                continue
            chain, _, resnum = token.partition("_")
            digits = "".join(ch for ch in resnum if ch.isdigit() or ch == "-")
            if digits:
                residues.add((chain.strip(), int(digits)))
        return residues

    def pocket_residue_coordinates(self, residue_ids):
        """Atom coordinates of the given residues, read from the receptor PDB."""
        coordinates = []
        with self.receptor.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.startswith(("ATOM  ", "HETATM")):
                    continue
                chain = line[21].strip()
                try:
                    resnum = int(line[22:26])
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                if (chain, resnum) in residue_ids:
                    coordinates.append((x, y, z))
        return coordinates

    def _resolve_box(self, pocket):
        """Return the docking box: adaptive from pocket residues, else fixed cube."""
        docking_cfg = self.config.get("docking", {}) or {}
        mode = str(docking_cfg.get("box_mode", "adaptive")).lower()
        fixed_size = float(docking_cfg.get("box_size", 25.0))

        fallback = {
            "center_x": float(pocket["center_x"]),
            "center_y": float(pocket["center_y"]),
            "center_z": float(pocket["center_z"]),
            "size_x": fixed_size, "size_y": fixed_size, "size_z": fixed_size,
            "box_source": "fixed_cube",
        }

        if mode != "adaptive" or "residue_ids" not in pocket.index:
            return fallback

        residues = self.parse_residue_ids(pocket.get("residue_ids"))
        coordinates = (
            self.pocket_residue_coordinates(residues) if residues else []
        )
        if len(coordinates) < 3:
            return fallback

        box = self.box_from_coordinates(
            coordinates,
            padding=float(docking_cfg.get("box_padding", 5.0)),
            min_size=float(docking_cfg.get("box_min", 16.0)),
            max_size=float(docking_cfg.get("box_max", 30.0)),
        )
        box["box_source"] = "p2rank_pocket_residues"
        return box

    def run(self):

        self.run_p2rank()

        dataframe = (
            self.load_predictions()
        )

        pocket = self.best_pocket(
            dataframe
        )

        docking_box = self._resolve_box(pocket)

        print()
        print("=" * 60)
        print("Selected P2Rank Pocket")
        print("=" * 60)

        print(
            "Center X : "
            f"{docking_box['center_x']}"
        )

        print(
            "Center Y : "
            f"{docking_box['center_y']}"
        )

        print(
            "Center Z : "
            f"{docking_box['center_z']}"
        )

        print(
            "Box Size : "
            f"{docking_box['size_x']} x "
            f"{docking_box['size_y']} x "
            f"{docking_box['size_z']}"
        )

        print(
            "Box Source: "
            f"{docking_box.get('box_source', 'n/a')}"
        )

        print("=" * 60)
        print()

        return docking_box