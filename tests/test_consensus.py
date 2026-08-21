"""Tests for consensus ranking across scoring functions.

Consensus ranking decides which compounds are carried forward to MD and,
eventually, to a bench. A defect here does not crash anything - it quietly
promotes the wrong molecule - so these tests pin the ordering rules, the
handling of scorers that returned nothing, and reproducibility under input
reordering.

Convention under test: every score is "lower is better" (kcal/mol-like).
"""

import pytest

from src.rescoring.consensus import ConsensusRanker


def make(rows):
    """rows: (id, vina, gnina) -> list of candidate dicts."""
    return [{"id": i, "vina": v, "gnina": g} for i, v, g in rows]


def ids(ranked):
    return [entry["id"] for entry in ranked]


class TestConstruction:
    @pytest.mark.parametrize("method", ["ecr", "average_rank", "ECR", "Average_Rank"])
    def test_accepts_the_supported_methods_case_insensitively(self, method):
        assert ConsensusRanker(method=method).method == method.lower()

    def test_rejects_an_unknown_method_by_name(self):
        with pytest.raises(ValueError, match="borda"):
            ConsensusRanker(method="borda")


class TestOrdering:
    @pytest.mark.parametrize("method", ["ecr", "average_rank"])
    def test_best_in_every_method_ranks_first(self, method):
        entries = make([("bad", -4.0, -4.0), ("good", -11.0, -11.0), ("mid", -8.0, -8.0)])

        assert ids(ConsensusRanker(method=method).rank(entries, ["vina", "gnina"])) == [
            "good", "mid", "bad",
        ]

    @pytest.mark.parametrize("method", ["ecr", "average_rank"])
    def test_more_negative_score_is_better(self, method):
        """The convention is the easiest thing to invert and the hardest to notice."""
        entries = make([("weak", -5.0, -5.0), ("strong", -12.0, -12.0)])

        assert ids(ConsensusRanker(method=method).rank(entries, ["vina", "gnina"]))[0] == "strong"

    def test_consensus_rank_is_dense_and_one_based(self):
        entries = make([("a", -9.0, -8.0), ("b", -7.0, -9.5), ("c", -5.0, -4.0)])

        ranked = ConsensusRanker().rank(entries, ["vina", "gnina"])

        assert [e["consensus_rank"] for e in ranked] == [1, 2, 3]

    def test_disagreement_between_scorers_is_averaged_not_ignored(self):
        # 'split' is best on vina and worst on gnina; 'steady' is second on both.
        entries = make([
            ("split", -12.0, -3.0),
            ("steady", -9.0, -9.0),
            ("poor", -4.0, -4.0),
        ])

        ranked = ConsensusRanker(method="average_rank").rank(entries, ["vina", "gnina"])
        by_id = {e["id"]: e["consensus_score"] for e in ranked}

        assert by_id["split"] == pytest.approx((1 + 3) / 2)
        assert by_id["steady"] == pytest.approx((2 + 1) / 2)
        assert ids(ranked)[0] == "steady"


class TestTiesAreOrderIndependent:
    """Regression: tied compounds used to rank by the order rows arrived.

    Sequential ranks meant the same compounds submitted in a different order
    produced a different consensus score, so re-running a screen with the
    compound list sorted differently could change the top hit. Scores are
    rounded in practice, which makes exact ties common rather than exotic.
    """

    @pytest.mark.parametrize("method", ["ecr", "average_rank"])
    def test_tied_compounds_receive_identical_consensus_scores(self, method):
        entries = make([("A", -9.0, -9.0), ("B", -9.0, -9.0), ("C", -5.0, -5.0)])

        ranked = ConsensusRanker(method=method).rank(entries, ["vina", "gnina"])
        by_id = {e["id"]: e["consensus_score"] for e in ranked}

        assert by_id["A"] == pytest.approx(by_id["B"])
        assert by_id["C"] != pytest.approx(by_id["A"])

    @pytest.mark.parametrize("method", ["ecr", "average_rank"])
    def test_reordering_the_input_does_not_change_any_score(self, method):
        forward = make([("A", -9.0, -9.0), ("B", -9.0, -9.0), ("C", -5.0, -5.0)])
        reversed_ = make([("B", -9.0, -9.0), ("A", -9.0, -9.0), ("C", -5.0, -5.0)])

        a = {e["id"]: e["consensus_score"] for e in ConsensusRanker(method=method).rank(forward, ["vina", "gnina"])}
        b = {e["id"]: e["consensus_score"] for e in ConsensusRanker(method=method).rank(reversed_, ["vina", "gnina"])}

        assert a == pytest.approx(b)

    def test_tied_pair_shares_the_average_of_the_ranks_it_spans(self):
        # Two compounds tied for ranks 1 and 2 both get 1.5.
        entries = make([("A", -9.0, None), ("B", -9.0, None), ("C", -5.0, None)])

        ranked = ConsensusRanker(method="average_rank").rank(entries, ["vina"])
        by_id = {e["id"]: e["rank_vina"] for e in ranked}

        assert by_id["A"] == pytest.approx(1.5)
        assert by_id["B"] == pytest.approx(1.5)
        assert by_id["C"] == pytest.approx(3.0)

    def test_a_worse_compound_never_outranks_a_better_one_after_the_fix(self):
        entries = make([("tie1", -9.0, -9.0), ("tie2", -9.0, -9.0), ("clear", -12.0, -12.0)])

        assert ids(ConsensusRanker().rank(entries, ["vina", "gnina"]))[0] == "clear"


class TestMissingScores:
    def test_a_scorer_that_returned_nothing_ranks_last_within_its_method(self):
        entries = make([("has", -9.0, -9.0), ("lacks", None, -9.5)])

        ranked = ConsensusRanker(method="average_rank").rank(entries, ["vina", "gnina"])
        by_id = {e["id"]: e for e in ranked}

        assert by_id["lacks"]["rank_vina"] == 2
        assert by_id["has"]["rank_vina"] == 1

    def test_a_column_that_is_entirely_missing_is_dropped_not_counted(self):
        entries = make([("a", -9.0, None), ("b", -5.0, None)])

        ranked = ConsensusRanker(method="average_rank").rank(entries, ["vina", "gnina"])

        # Ranking falls back to vina alone: mean rank equals the vina rank.
        assert {e["id"]: e["consensus_score"] for e in ranked} == pytest.approx(
            {"a": 1.0, "b": 2.0}
        )

    def test_rank_key_is_defined_even_when_no_scorer_produced_anything(self):
        """Regression: rank_<key> was absent, so readers got a KeyError."""
        entries = make([("a", None, None), ("b", None, None)])

        ranked = ConsensusRanker().rank(entries, ["vina", "gnina"])

        for entry in ranked:
            assert entry["rank_vina"] is None
            assert entry["rank_gnina"] is None
            assert entry["consensus_score"] is None
            assert entry["consensus_method"] == "ecr"

    def test_rank_key_is_defined_for_a_dropped_column(self):
        entries = make([("a", -9.0, None), ("b", -5.0, None)])

        ranked = ConsensusRanker().rank(entries, ["vina", "gnina"])

        assert all("rank_gnina" in e for e in ranked)
        assert all(e["rank_gnina"] is None for e in ranked)


class TestEcrSpecifics:
    def test_higher_ecr_is_better(self):
        entries = make([("good", -11.0, -11.0), ("bad", -4.0, -4.0)])

        ranked = ConsensusRanker(method="ecr").rank(entries, ["vina", "gnina"])

        assert ranked[0]["consensus_score"] > ranked[1]["consensus_score"]

    def test_sigma_never_falls_below_its_floor(self):
        """On a tiny screen sigma_fraction * N would be near zero and the
        exponential would collapse to a step function."""
        entries = make([("a", -9.0, -9.0), ("b", -8.0, -8.0)])

        ranked = ConsensusRanker(method="ecr", sigma_fraction=0.1, min_sigma=5.0).rank(
            entries, ["vina", "gnina"]
        )

        assert all(e["consensus_score"] > 0 for e in ranked)
        assert ranked[0]["consensus_score"] != pytest.approx(ranked[1]["consensus_score"])

    def test_method_is_recorded_on_every_entry(self):
        entries = make([("a", -9.0, -9.0), ("b", -5.0, -5.0)])

        for method in ("ecr", "average_rank"):
            ranked = ConsensusRanker(method=method).rank(
                make([("a", -9.0, -9.0), ("b", -5.0, -5.0)]), ["vina", "gnina"]
            )
            assert {e["consensus_method"] for e in ranked} == {method}


class TestDegenerateInput:
    def test_empty_input_returns_empty(self):
        assert ConsensusRanker().rank([], ["vina"]) == []

    def test_single_entry_ranks_first(self):
        ranked = ConsensusRanker().rank(make([("only", -9.0, -9.0)]), ["vina", "gnina"])

        assert ranked[0]["consensus_rank"] == 1

    def test_is_deterministic_across_repeated_calls(self):
        rows = [("a", -9.0, -8.0), ("b", -7.0, -9.5), ("c", -5.0, -4.0)]

        first = ids(ConsensusRanker().rank(make(rows), ["vina", "gnina"]))
        second = ids(ConsensusRanker().rank(make(rows), ["vina", "gnina"]))

        assert first == second
