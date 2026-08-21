"""Tests for score parsing, ranking and summary statistics.

This is the chain that turns Vina output into the table a reader sees. Nothing
here can crash in a way you would notice: every failure mode is a plausible
wrong number in a report.
"""

import pytest

from src.analysis.ranking import Ranking
from src.analysis.score_parser import ScoreParser
from src.analysis.statistics import DockingStatistics


def pose_file(tmp_path, name, remark_line):
    path = tmp_path / name
    path.write_text(
        "MODEL 1\n" + remark_line + "\nATOM      1  C   LIG A   1\nENDMDL\n",
        encoding="utf-8",
    )
    return path


class TestScoreParsing:
    def test_reads_the_affinity_from_a_standard_vina_remark(self, tmp_path):
        path = pose_file(tmp_path, "p.pdbqt", "REMARK VINA RESULT:    -9.4      0.000      0.000")

        assert ScoreParser([]).parse_pose(path) == pytest.approx(-9.4)

    def test_whole_number_affinity_is_not_read_as_the_rmsd_column(self, tmp_path):
        """Regression: '-9' used to parse as 0.0.

        The old pattern required a decimal point, so a whole-number affinity was
        skipped and the 0.000 in the RMSD column was returned instead. A score
        of 0.0 kcal/mol reads as "does not bind", so the compound quietly falls
        to the bottom of the ranking instead of the top.
        """
        path = pose_file(tmp_path, "p.pdbqt", "REMARK VINA RESULT:      -9      0.000      0.000")

        assert ScoreParser([]).parse_pose(path) == pytest.approx(-9.0)

    def test_takes_the_first_model_which_is_the_best_pose(self, tmp_path):
        path = tmp_path / "multi.pdbqt"
        path.write_text(
            "MODEL 1\nREMARK VINA RESULT:    -9.4  0.000  0.000\nENDMDL\n"
            "MODEL 2\nREMARK VINA RESULT:    -8.1  1.234  2.345\nENDMDL\n",
            encoding="utf-8",
        )

        assert ScoreParser([]).parse_pose(path) == pytest.approx(-9.4)

    def test_a_positive_affinity_is_preserved(self, tmp_path):
        # Positive affinities are real and mean a bad pose; clamping or
        # mis-signing them would hide a failed docking.
        path = pose_file(tmp_path, "p.pdbqt", "REMARK VINA RESULT:     1.2      0.000      0.000")

        assert ScoreParser([]).parse_pose(path) == pytest.approx(1.2)

    def test_missing_file_returns_none_rather_than_raising(self, tmp_path):
        assert ScoreParser([]).parse_pose(tmp_path / "absent.pdbqt") is None

    def test_file_without_a_result_line_returns_none(self, tmp_path):
        path = tmp_path / "empty.pdbqt"
        path.write_text("MODEL 1\nATOM      1  C\nENDMDL\n", encoding="utf-8")

        assert ScoreParser([]).parse_pose(path) is None

    def test_run_preserves_the_ligand_and_pose_association(self, tmp_path):
        a = pose_file(tmp_path, "a.pdbqt", "REMARK VINA RESULT:    -9.4  0.000  0.000")
        b = pose_file(tmp_path, "b.pdbqt", "REMARK VINA RESULT:    -5.1  0.000  0.000")

        parsed = ScoreParser([
            {"ligand": "ligA", "pose": str(a)},
            {"ligand": "ligB", "pose": str(b)},
        ]).run()

        assert {p["ligand"]: p["affinity"] for p in parsed} == pytest.approx(
            {"ligA": -9.4, "ligB": -5.1}
        )

    def test_a_failed_pose_becomes_none_not_zero(self, tmp_path):
        """None and 0.0 must stay distinguishable: 0.0 is a real, terrible
        score, while None means the pose could not be read at all."""
        good = pose_file(tmp_path, "g.pdbqt", "REMARK VINA RESULT:    -9.4  0.000  0.000")

        parsed = ScoreParser([
            {"ligand": "ok", "pose": str(good)},
            {"ligand": "broken", "pose": str(tmp_path / "missing.pdbqt")},
        ]).run()

        assert parsed[1]["affinity"] is None


class TestRanking:
    def test_orders_most_negative_first(self, capsys):
        ranked = Ranking([
            {"ligand": "mid", "affinity": -8.0},
            {"ligand": "best", "affinity": -11.0},
            {"ligand": "worst", "affinity": -4.0},
        ]).run()

        assert [r["ligand"] for r in ranked] == ["best", "mid", "worst"]

    def test_rank_numbers_are_one_based_and_contiguous(self, capsys):
        ranked = Ranking([
            {"ligand": "a", "affinity": -8.0},
            {"ligand": "b", "affinity": -11.0},
        ]).run()

        assert [r["rank"] for r in ranked] == [1, 2]

    def test_unscored_ligands_are_excluded_from_the_ranking(self, capsys):
        """Documents current behaviour: ligands whose pose could not be parsed
        are dropped. The count of what was dropped is not reported anywhere, so
        a caller comparing input and output lengths is the only way to notice."""
        ranked = Ranking([
            {"ligand": "ok", "affinity": -9.0},
            {"ligand": "failed", "affinity": None},
        ]).run()

        assert [r["ligand"] for r in ranked] == ["ok"]
        assert len(ranked) == 1

    def test_empty_input_produces_an_empty_ranking(self, capsys):
        assert Ranking([]).run() == []


class TestStatistics:
    @pytest.fixture
    def unsorted_rows(self):
        return [
            {"ligand": "weak", "affinity": -5.0},
            {"ligand": "strong", "affinity": -11.0},
            {"ligand": "mid", "affinity": -8.0},
        ]

    def test_best_score_and_best_ligand_describe_the_same_molecule(self, unsorted_rows):
        """Regression: they could disagree.

        best_score came from min() while best_ligand came from row zero, so an
        unsorted input produced a summary reporting the best score against the
        wrong compound - a sentence like "Best compound: weak, -11.0 kcal/mol"
        that is entirely plausible and entirely wrong.
        """
        stats = DockingStatistics(unsorted_rows).run()

        assert stats["best_score"] == pytest.approx(-11.0)
        assert stats["best_ligand"] == "strong"

    def test_top5_average_uses_the_five_best_scores_not_the_first_five_rows(self):
        rows = [
            {"ligand": f"L{i}", "affinity": a}
            for i, a in enumerate([-3.0, -12.0, -11.0, -10.0, -9.0, -8.0])
        ]

        stats = DockingStatistics(rows).run()

        # Five best are -12, -11, -10, -9, -8 -> mean -10.0
        assert stats["top5_average"] == pytest.approx(-10.0)

    def test_sorted_and_unsorted_input_give_the_same_summary(self, unsorted_rows):
        ordered = sorted(unsorted_rows, key=lambda r: r["affinity"])

        assert DockingStatistics(unsorted_rows).run() == DockingStatistics(ordered).run()

    def test_reports_the_score_extremes_and_spread(self, unsorted_rows):
        stats = DockingStatistics(unsorted_rows).run()

        assert stats["best_score"] == pytest.approx(-11.0)
        assert stats["worst_score"] == pytest.approx(-5.0)
        assert stats["score_range"] == pytest.approx(6.0)
        assert stats["average_score"] == pytest.approx(-8.0)
        assert stats["median_score"] == pytest.approx(-8.0)

    def test_single_result_has_zero_standard_deviation(self):
        stats = DockingStatistics([{"ligand": "only", "affinity": -9.0}]).run()

        assert stats["std_deviation"] == 0.0
        assert stats["total_ligands"] == 1

    def test_empty_input_returns_an_empty_summary(self):
        assert DockingStatistics([]).run() == {}

    def test_fewer_than_five_results_average_what_exists(self):
        rows = [{"ligand": "a", "affinity": -9.0}, {"ligand": "b", "affinity": -7.0}]

        assert DockingStatistics(rows).run()["top5_average"] == pytest.approx(-8.0)
