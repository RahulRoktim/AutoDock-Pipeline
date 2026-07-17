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

    def run(self):

        self.run_p2rank()

        dataframe = (
            self.load_predictions()
        )

        pocket = self.best_pocket(
            dataframe
        )

        docking_box = {

            "center_x": float(
                pocket["center_x"]
            ),

            "center_y": float(
                pocket["center_y"]
            ),

            "center_z": float(
                pocket["center_z"]
            ),

            "size_x": 25.0,

            "size_y": 25.0,

            "size_z": 25.0,

        }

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

        print("=" * 60)
        print()

        return docking_box