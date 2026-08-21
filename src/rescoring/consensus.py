"""
consensus.py

Consensus ranking across independent scoring functions.

A single docking score is an unreliable ranker; combining several independent
scores and ranking on agreement is an established way to improve enrichment and
pose selection. This module is deliberately pure (no I/O, no external tools) so
it is fully unit-testable.

Two aggregation methods are provided:

- ``ecr`` - Exponential Consensus Ranking (Palacio-Rodriguez et al., 2019).
  For each molecule i, ECR_i = sum_k exp(-rank_{i,k} / sigma). Higher is better.
  sigma controls how strongly top ranks are weighted; smaller sigma rewards
  molecules that rank near the top in at least one method.

- ``average_rank`` - mean rank across methods (lower is better). Simple and
  robust; a sensible default when only two methods are available.

Scoring convention: every input score is "lower is better" (kcal/mol-like).
Missing scores (None) are ranked last within their method, so a pose that a
given scorer could not evaluate is penalised but never crashes the aggregation.

Ties receive averaged ranks, so consensus scores are independent of the order
rows were supplied. Entries that end up with an identical consensus score keep
their input order relative to one another (Python's sort is stable); if you
need a total order that is stable across reorderings, sort the input by a
compound identifier before calling.
"""

from __future__ import annotations

import math


class ConsensusRanker:

    def __init__(
        self,
        method: str = "ecr",
        sigma_fraction: float = 0.1,
        min_sigma: float = 5.0,
    ):
        """
        Parameters
        ----------
        method : "ecr" or "average_rank"
        sigma_fraction : ECR sigma is max(min_sigma, sigma_fraction * N).
        min_sigma : floor for ECR sigma so tiny screens stay well-behaved.
        """
        method = str(method).lower()
        if method not in ("ecr", "average_rank"):
            raise ValueError(
                f"Unknown consensus method: {method!r}. "
                "Use 'ecr' or 'average_rank'."
            )
        self.method = method
        self.sigma_fraction = float(sigma_fraction)
        self.min_sigma = float(min_sigma)

    @staticmethod
    def _method_ranks(entries, score_key):
        """Rank entries by one score column (lower score = better = rank 1).

        None scores are ordered last. Tied scores receive the average of the
        ranks they span, so the ranking does not depend on input order.
        Returns a list of ranks aligned with ``entries``.
        """
        count = len(entries)
        order = sorted(
            range(count),
            key=lambda i: (
                entries[i].get(score_key) is None,
                (
                    entries[i].get(score_key)
                    if entries[i].get(score_key) is not None
                    else 0.0
                ),
            ),
        )
        ranks = [0.0] * count
        position = 0
        while position < count:
            end = position
            while (
                end + 1 < count
                and entries[order[end + 1]].get(score_key)
                == entries[order[position]].get(score_key)
            ):
                end += 1

            # Tied scores share the average of the ranks they span. Assigning
            # sequential ranks instead would make the result depend on the
            # order rows happened to arrive: the same compounds fed in a
            # different order would produce a different consensus score, and
            # for a screen reporting scores to one decimal place ties are
            # common rather than exotic.
            average = ((position + 1) + (end + 1)) / 2.0
            for k in range(position, end + 1):
                ranks[order[k]] = average
            position = end + 1

        return ranks

    def rank(self, entries, score_keys):
        """Attach per-method ranks and a consensus ranking to ``entries``.

        Parameters
        ----------
        entries : list[dict]
            Each dict holds one candidate; ``score_keys`` map to floats or None
            (lower is better).
        score_keys : list[str]
            The score columns to aggregate (e.g. ["vina", "gnina", "smina"]).

        Returns
        -------
        list[dict]
            A new list (the same dict objects, enriched in place) sorted best
            first, with added keys: ``rank_<key>`` per method,
            ``consensus_score``, ``consensus_method``, and ``consensus_rank``.
        """
        if not entries:
            return []

        usable_keys = [
            key
            for key in score_keys
            if any(entry.get(key) is not None for entry in entries)
        ]
        if not usable_keys:
            # Nothing to rank on; leave a defined, honest result.
            for position, entry in enumerate(entries, start=1):
                # Define rank_<key> even here: downstream readers should get a
                # defined "unranked" marker rather than a KeyError because a
                # scorer happened to return nothing for the whole set.
                for key in score_keys:
                    entry[f"rank_{key}"] = None
                entry["consensus_score"] = None
                entry["consensus_method"] = self.method
                entry["consensus_rank"] = position
            return list(entries)

        count = len(entries)
        ranks_by_key = {
            key: self._method_ranks(entries, key) for key in usable_keys
        }
        for key in score_keys:
            for index, entry in enumerate(entries):
                entry[f"rank_{key}"] = (
                    ranks_by_key[key][index] if key in ranks_by_key else None
                )

        if self.method == "ecr":
            sigma = max(self.min_sigma, self.sigma_fraction * count)
            for index, entry in enumerate(entries):
                entry["consensus_score"] = sum(
                    math.exp(-ranks_by_key[key][index] / sigma)
                    for key in usable_keys
                )
            # Higher ECR is better.
            ordered = sorted(
                entries, key=lambda e: e["consensus_score"], reverse=True
            )
        else:  # average_rank
            for index, entry in enumerate(entries):
                entry["consensus_score"] = sum(
                    ranks_by_key[key][index] for key in usable_keys
                ) / len(usable_keys)
            # Lower mean rank is better.
            ordered = sorted(entries, key=lambda e: e["consensus_score"])

        for position, entry in enumerate(ordered, start=1):
            entry["consensus_method"] = self.method
            entry["consensus_rank"] = position

        return ordered
