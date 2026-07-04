from pathlib import Path
import subprocess
import pandas as pd


class PocketDetector:

    def __init__(self, config):

        self.config = config

        self.receptor = Path(
            config["paths"]["protein"]
        )

        self.output = Path(
            "output/pockets"
        )

        self.output.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.p2rank = config["tools"]["p2rank"]["executable"]

    def run_p2rank(self):

        command = [

            self.p2rank,

            "predict",

            "-f",

            str(self.receptor.resolve()),

            "-o",

            str(self.output.resolve()),

        ]

        subprocess.run(

            command,

            cwd=Path(self.p2rank).parent,

            check=True,

        )

    def load_predictions(self):

        csv_file = self.output / f"{self.receptor.name}_predictions.csv"

        if not csv_file.exists():

            csv_files = list(self.output.glob("*_predictions.csv"))

            if not csv_files:

                raise FileNotFoundError(
                    f"No P2Rank prediction CSV found in:\n{self.output}"
                )

            csv_file = csv_files[0]

        dataframe = pd.read_csv(csv_file)

        dataframe.columns = dataframe.columns.str.strip()

        return dataframe

    def best_pocket(self, dataframe):

        return dataframe.iloc[0]

    def run(self):

        self.run_p2rank()

        dataframe = self.load_predictions()

        pocket = self.best_pocket(dataframe)

        return {

            "center_x": float(pocket["center_x"]),

            "center_y": float(pocket["center_y"]),

            "center_z": float(pocket["center_z"]),

            "size_x": 25.0,

            "size_y": 25.0,

            "size_z": 25.0,

        }