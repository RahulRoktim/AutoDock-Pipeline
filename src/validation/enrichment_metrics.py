"""
enrichment_metrics.py

Retrospective virtual-screening enrichment metrics.

Redocking proves a protocol can reproduce a known pose; it does NOT prove the
score ranks true binders above non-binders. That is what enrichment measures,
and it is the validation reviewers expect for a virtual-screening study. This
module scores a labelled set (known actives + decoys) that has been docked
through the same protocol and reports:

- ROC-AUC          - overall ranking power (0.5 = random, 1.0 = perfect).
- EF at 1/5/10%    - enrichment factor: how many more actives appear in the top
                     x% than random.
- BEDROC (alpha=20) - early-recognition metric (weights the very top of the list).

Design: pure Python, no external dependencies, fully deterministic. Convention:
scores are "lower is better" (kcal/mol-like), matching Vina/consensus output.
labels are 1 for active, 0 for decoy.
"""

from __future__ import annotations

import math


def _validate(labels, scores):
    if len(labels) != len(scores):
        raise ValueError("labels and scores must be the same length")
    n = len(labels)
    n_active = sum(1 for value in labels if value == 1)
    n_decoy = n - n_active
    return n, n_active, n_decoy


def roc_auc(labels, scores):
    """Area under the ROC curve (Mann-Whitney form, tie-aware).

    Equivalent to P(active scores better than decoy) + 0.5 * P(tie). Lower score
    is better, so the predictor is -score.
    """
    n, n_active, n_decoy = _validate(labels, scores)
    if n_active == 0 or n_decoy == 0:
        return None

    predictor = [-s for s in scores]
    order = sorted(range(n), key=lambda i: predictor[i])

    # Average ranks (1-based), handling ties.
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and predictor[order[j + 1]] == predictor[order[i]]:
            j += 1
        average_rank = ((i + 1) + (j + 1)) / 2.0
        for k in range(i, j + 1):
            ranks[order[k]] = average_rank
        i = j + 1

    rank_sum_actives = sum(
        ranks[idx] for idx in range(n) if labels[idx] == 1
    )
    return (
        rank_sum_actives - n_active * (n_active + 1) / 2.0
    ) / (n_active * n_decoy)


def enrichment_factor(labels, scores, fraction):
    """EF at the top ``fraction`` (e.g. 0.01 for EF1%). None if undefined.

    ``fraction`` is a proportion, not a percentage: pass 0.01 for EF1%. Values
    of 1.0 or greater select the entire list and therefore return 1.0.
    """
    n, n_active, _ = _validate(labels, scores)
    if n == 0 or n_active == 0 or fraction <= 0:
        return None
    # Clamp to the list length. A caller writing EF at "1%" as fraction=1
    # instead of 0.01 is an easy slip; without the clamp k exceeds n and the
    # lookup below raises IndexError from inside a comprehension, which says
    # nothing about what went wrong. fraction >= 1 now means the whole list,
    # for which EF is 1.0 by definition.
    k = min(n, max(1, int(round(fraction * n))))
    order = sorted(range(n), key=lambda i: scores[i])  # best (lowest) first
    actives_in_top = sum(labels[order[i]] for i in range(k))
    return (actives_in_top / k) / (n_active / n)


def bedroc(labels, scores, alpha=20.0):
    """BEDROC (Truchon & Bayly, 2007). Early-recognition score in [0, 1]."""
    n, n_active, n_decoy = _validate(labels, scores)
    if n_active == 0 or n_decoy == 0:
        return None

    order = sorted(range(n), key=lambda i: scores[i])  # best first
    active_ranks = [
        position + 1
        for position, idx in enumerate(order)
        if labels[idx] == 1
    ]

    ratio = n_active / n
    sum_exp = sum(math.exp(-alpha * r / n) for r in active_ranks)
    # Random-expectation normaliser for the RIE.
    rie_random = ratio * (1 - math.exp(-alpha)) / (math.exp(alpha / n) - 1)
    rie = sum_exp / rie_random

    factor = (
        ratio * math.sinh(alpha / 2.0)
        / (math.cosh(alpha / 2.0) - math.cosh(alpha / 2.0 - alpha * ratio))
    )
    value = rie * factor + 1.0 / (1.0 - math.exp(alpha * (1.0 - ratio)))

    # BEDROC is provably bounded by [0, 1], but the closed form sums many
    # exponentials and a perfect or worst-case ranking lands a few ulps outside
    # it (1.0000000000000013 for a perfect set). Clamp so the function honours
    # the range it documents rather than printing an impossible metric into a
    # report; the excursion is float error, not signal.
    return min(1.0, max(0.0, value))


def evaluate(labels, scores, fractions=(0.01, 0.05, 0.10), alpha=20.0):
    """Full metrics dict for a labelled, scored set."""
    n, n_active, n_decoy = _validate(labels, scores)
    result = {
        "n_total": n,
        "n_active": n_active,
        "n_decoy": n_decoy,
        "roc_auc": roc_auc(labels, scores),
        "bedroc_alpha20": bedroc(labels, scores, alpha=alpha),
        "enrichment_factor": {
            f"EF{int(round(f * 100))}pct": enrichment_factor(labels, scores, f)
            for f in fractions
        },
    }
    return result
