from pathlib import Path
import csv


class CSVReport:

    def __init__(

        self,

        ranked_results,

        config,

    ):

        self.results = ranked_results

        self.output = Path(

            "output/reports"

        )

        self.output.mkdir(

            parents=True,

            exist_ok=True,

        )

    def generate(self):

        csv_file = self.output / "ranked_results.csv"

        with open(

            csv_file,

            "w",

            newline="",

            encoding="utf-8",

        ) as file:

            writer = csv.writer(file)

            writer.writerow(

                [

                    "Rank",

                    "Ligand",

                    "Affinity (kcal/mol)",

                    "Pose",

                ]

            )

            for result in self.results:

                writer.writerow(

                    [

                        result["rank"],

                        result["ligand"],

                        result["affinity"],

                        result["pose"],

                    ]

                )

        print()

        print("=" * 60)

        print("CSV Report Generated")

        print("=" * 60)

        print(csv_file)

        print()

        return csv_file