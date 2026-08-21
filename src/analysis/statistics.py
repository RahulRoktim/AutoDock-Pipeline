"""
statistics.py

Computes summary statistics for docking results.

Every field is derived from the scores themselves rather than from the order
rows happen to be in. The constructor is named ``ranked_results`` but nothing
enforces that the caller sorted them, and a summary whose "best score" and
"best ligand" refer to different molecules is worse than no summary at all.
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

        # Sort by score here rather than trusting input order, so best_score,
        # best_ligand and top5_average can never disagree with one another.
        by_score = sorted(
            self.results,
            key=lambda result: result["affinity"],
        )

        top5 = by_score[: min(5, len(by_score))]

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

            "best_ligand": by_score[0]["ligand"],

            "top5_average": round(

                mean(

                    [

                        result["affinity"]

                        for result in top5

                    ]

                ),

                3,

            ),

            "successful_docking": len(scores),

        }