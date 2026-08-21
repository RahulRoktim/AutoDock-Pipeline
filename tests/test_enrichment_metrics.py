"""Tests for retrospective virtual-screening enrichment metrics.

These are the numbers a virtual-screening paper reports and a reviewer checks,
so every expectation here is derived analytically - from the definition of the
metric or from a case whose answer is known by construction - never copied from
a previous run of this code.

Convention under test: lower score is better (kcal/mol-like); label 1 = active.
"""

import math

import pytest

from src.validation.enrichment_metrics import (
    bedroc,
    enrichment_factor,
    evaluate,
    roc_auc,
)


def ranked_set(n_active, n_decoy, order="perfect"):
    """Build a labelled, scored set whose ideal metrics are known."""
    labels = [1] * n_active + [0] * n_decoy

    if order == "perfect":          # every active outscores every decoy
        scores = list(range(n_active)) + list(range(n_active, n_active + n_decoy))
    elif order == "worst":          # every decoy outscores every active
        scores = list(range(n_decoy, n_decoy + n_active)) + list(range(n_decoy))
    elif order == "interleaved":    # actives at every other position
        scores = [i * 2 for i in range(n_active)] + [i * 2 + 1 for i in range(n_decoy)]
    else:
        raise ValueError(order)

    return labels, [float(s) for s in scores]


class TestRocAuc:
    def test_perfect_separation_is_one(self):
        labels, scores = ranked_set(10, 990, "perfect")

        assert roc_auc(labels, scores) == pytest.approx(1.0)

    def test_inverted_separation_is_zero(self):
        labels, scores = ranked_set(10, 990, "worst")

        assert roc_auc(labels, scores) == pytest.approx(0.0)

    def test_a_tie_between_one_active_and_one_decoy_is_one_half(self):
        # AUC = P(active better) + 0.5 * P(tie); a single tied pair gives 0.5.
        assert roc_auc([1, 0], [-7.0, -7.0]) == pytest.approx(0.5)

    def test_lower_score_counts_as_better(self):
        # The whole convention hangs on this: -9 must beat -5.
        assert roc_auc([1, 0], [-9.0, -5.0]) == pytest.approx(1.0)
        assert roc_auc([1, 0], [-5.0, -9.0]) == pytest.approx(0.0)

    def test_equals_the_mann_whitney_probability(self):
        # 2 actives, 2 decoys; enumerate all 4 active/decoy pairs by hand.
        # actives score -9, -3 ; decoys score -5, -1
        # pairs won by the active: (-9,-5) (-9,-1) (-3,-1)  -> 3 of 4
        labels = [1, 1, 0, 0]
        scores = [-9.0, -3.0, -5.0, -1.0]

        assert roc_auc(labels, scores) == pytest.approx(3 / 4)

    def test_undefined_without_both_classes(self):
        assert roc_auc([1, 1], [1.0, 2.0]) is None
        assert roc_auc([0, 0], [1.0, 2.0]) is None

    def test_length_mismatch_is_rejected(self):
        with pytest.raises(ValueError, match="same length"):
            roc_auc([1, 0], [1.0])


class TestEnrichmentFactor:
    def test_perfect_ranking_hits_the_theoretical_ceiling(self):
        # EF cannot exceed N / n_active; with 10 actives in 1000 that is 100.
        labels, scores = ranked_set(10, 990, "perfect")

        assert enrichment_factor(labels, scores, 0.01) == pytest.approx(100.0)

    def test_whole_list_is_always_one(self):
        # Taking everything reproduces the background rate by definition.
        labels, scores = ranked_set(10, 90, "perfect")

        assert enrichment_factor(labels, scores, 1.0) == pytest.approx(1.0)

    def test_inverted_ranking_finds_nothing_early(self):
        labels, scores = ranked_set(10, 990, "worst")

        assert enrichment_factor(labels, scores, 0.01) == pytest.approx(0.0)

    def test_hand_computed_case(self):
        # 100 compounds, 10 active. Top 10% holds 5 actives.
        # EF = (5/10) / (10/100) = 5.0
        labels = [1] * 5 + [0] * 5 + [1] * 5 + [0] * 85
        scores = [float(i) for i in range(100)]

        assert enrichment_factor(labels, scores, 0.10) == pytest.approx(5.0)

    def test_fraction_above_one_does_not_overrun(self):
        """Regression: fraction=1 meaning '1%' used to raise IndexError.

        EF is universally spoken about as "EF at 1%", so passing 1 instead of
        0.01 is an easy slip. It previously computed k > N and indexed off the
        end of the list, raising from inside a comprehension with no indication
        of the real problem. Values >= 1 now mean the whole list.
        """
        labels, scores = ranked_set(10, 90, "perfect")

        assert enrichment_factor(labels, scores, 2.0) == pytest.approx(1.0)
        assert enrichment_factor(labels, scores, 100.0) == pytest.approx(1.0)

    def test_non_positive_fraction_is_undefined(self):
        labels, scores = ranked_set(10, 90, "perfect")

        assert enrichment_factor(labels, scores, 0.0) is None
        assert enrichment_factor(labels, scores, -0.1) is None

    def test_undefined_without_actives(self):
        assert enrichment_factor([0, 0], [1.0, 2.0], 0.5) is None

    def test_top_slice_is_at_least_one_compound(self):
        # 1% of 10 rounds to 0; the metric must still look at one compound.
        labels, scores = ranked_set(1, 9, "perfect")

        assert enrichment_factor(labels, scores, 0.01) == pytest.approx(10.0)


class TestBedroc:
    def test_perfect_early_recognition_is_one(self):
        labels, scores = ranked_set(10, 990, "perfect")

        assert bedroc(labels, scores) == pytest.approx(1.0, abs=1e-6)

    def test_worst_ranking_is_zero(self):
        labels, scores = ranked_set(10, 990, "worst")

        assert bedroc(labels, scores) == pytest.approx(0.0, abs=1e-6)

    def test_stays_within_unit_interval(self):
        for order in ("perfect", "worst", "interleaved"):
            labels, scores = ranked_set(10, 990, order)
            value = bedroc(labels, scores)

            assert 0.0 <= value <= 1.0, order

    def test_rewards_early_actives_more_than_auc_does(self):
        """BEDROC's purpose: separate two sets with identical AUC.

        Front-loaded and back-loaded actives can share an AUC; the whole point
        of an early-recognition metric is that they must not share a BEDROC.
        """
        n = 200
        early_labels = [1] * 10 + [0] * (n - 10)
        early_scores = [float(i) for i in range(n)]

        # Same 10 actives, moved to positions 90-99 instead of 0-9.
        late_labels = [0] * 90 + [1] * 10 + [0] * (n - 100)
        late_scores = [float(i) for i in range(n)]

        assert bedroc(early_labels, early_scores) > bedroc(late_labels, late_scores)

    def test_alpha_controls_how_sharply_the_top_is_weighted(self):
        labels, scores = ranked_set(10, 990, "interleaved")

        sharp = bedroc(labels, scores, alpha=100.0)
        broad = bedroc(labels, scores, alpha=2.0)

        assert sharp != pytest.approx(broad)

    def test_undefined_without_both_classes(self):
        assert bedroc([1, 1], [1.0, 2.0]) is None
        assert bedroc([0, 0], [1.0, 2.0]) is None


class TestEvaluate:
    def test_reports_every_metric_and_the_set_composition(self):
        labels, scores = ranked_set(10, 90, "perfect")

        result = evaluate(labels, scores)

        assert result["n_total"] == 100
        assert result["n_active"] == 10
        assert result["n_decoy"] == 90
        assert result["roc_auc"] == pytest.approx(1.0)
        assert result["bedroc_alpha20"] == pytest.approx(1.0, abs=1e-6)
        assert set(result["enrichment_factor"]) == {"EF1pct", "EF5pct", "EF10pct"}

    def test_enrichment_keys_are_named_by_percentage(self):
        labels, scores = ranked_set(5, 95, "perfect")

        result = evaluate(labels, scores, fractions=(0.02, 0.25))

        assert set(result["enrichment_factor"]) == {"EF2pct", "EF25pct"}

    def test_degenerate_set_reports_none_rather_than_crashing(self):
        result = evaluate([0, 0, 0], [1.0, 2.0, 3.0])

        assert result["roc_auc"] is None
        assert result["bedroc_alpha20"] is None
        assert result["n_active"] == 0

    def test_is_deterministic(self):
        labels, scores = ranked_set(10, 90, "interleaved")

        assert evaluate(labels, scores) == evaluate(labels, scores)
