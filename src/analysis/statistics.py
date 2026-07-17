"""
statistics.py

Computes summary statistics for docking results.
"""

from statistics import mean
from statistics import median
from statistics import stdev


class DockingStatistics:

    def __init__(self, ranked_results):

        self.results = ranked_results

    def run(self):

        if not self.results:

            return {}

        scores = [

            result["affinity"]

            for result in self.results

        ]

        return {

            "total_ligands": len(scores),

            "best_score": min(scores),

            "worst_score": max(scores),

            "average_score": round(
                mean(scores),
                3,
            ),

            "median_score": round(
                median(scores),
                3,
            ),

            "std_deviation": round(
                stdev(scores),
                3,
            ) if len(scores) > 1 else 0.0,

            "score_range": round(
                max(scores) - min(scores),
                3,
            ),

            "best_ligand": self.results[0]["ligand"],

            "top5_average": round(

                mean(

                    [

                        result["affinity"]

                        for result in self.results[
                            : min(
                                5,
                                len(self.results),
                            )
                        ]

                    ]

                ),

                3,

            ),

            "successful_docking": len(scores),

        }