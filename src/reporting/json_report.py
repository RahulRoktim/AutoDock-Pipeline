"""
json_report.py

Generates JSON report.
"""

from pathlib import Path
import json


class JSONReport:

    def __init__(
        self,
        ranked_results,
        statistics,
        ligand_efficiency,
        interactions,
        config,
    ):

        self.results = ranked_results
        self.statistics = statistics
        self.ligand_efficiency = ligand_efficiency
        self.interactions = interactions

        self.output = (
            Path(
                config["paths"]["reports"]
            ) /
            "Docking_Report.json"
        )

        self.output.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    def generate(self):

        report = {

            "statistics": self.statistics,

            "results": self.results,

        }

        with open(
            self.output,
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(

                report,

                file,

                indent=4,

                default=str,

            )

        return self.output