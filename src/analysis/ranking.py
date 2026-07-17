class Ranking:

    def __init__(self, parsed_results):

        self.results = parsed_results

    def run(self):

        valid = [

            result

            for result in self.results

            if result["affinity"] is not None

        ]

        ranked = sorted(

            valid,

            key=lambda x: x["affinity"]

        )

        for i, result in enumerate(ranked, start=1):

            result["rank"] = i

        print()

        print("=" * 60)

        print("Docking Ranking")

        print("=" * 60)

        for result in ranked:

            print(

                f'{result["rank"]:>2}. '

                f'{result["ligand"]:<20} '

                f'{result["affinity"]:>8.3f} kcal/mol'

            )

        print()

        return ranked