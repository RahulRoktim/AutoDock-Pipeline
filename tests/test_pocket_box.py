"""
Tests for adaptive search-box derivation (audit finding C2).

The production box is now derived from the P2Rank pocket's residues (bounding
box + padding, clamped) instead of a magic fixed cube. These tests lock in the
geometry and the fixed-mode fallback.
"""

import pandas as pd

from src.preparation.pocket_detector import PocketDetector


def _atom(serial, name, res, chain, resseq, x, y, z):
    """PDB ATOM line with spec-exact column positions."""
    return (
        f"ATOM  {serial:>5} {name:^4} {res:>3} {chain}{resseq:>4}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
    )


def test_box_from_coordinates_center_and_size():
    box = PocketDetector.box_from_coordinates(
        [(0, 0, 0), (10, 10, 10), (4, 2, 6)],
        padding=5.0, min_size=16.0, max_size=30.0,
    )
    assert box["center_x"] == 5.0
    assert box["size_x"] == 20.0     # span 10 + 2*5


def test_box_size_is_clamped():
    small = PocketDetector.box_from_coordinates(
        [(0, 0, 0), (1, 1, 1), (0, 1, 0)], 5.0, 16.0, 30.0
    )
    assert small["size_x"] == 16.0   # 1 + 10 = 11 -> floored to 16
    big = PocketDetector.box_from_coordinates(
        [(0, 0, 0), (40, 0, 0), (0, 0, 0)], 5.0, 16.0, 30.0
    )
    assert big["size_x"] == 30.0     # 40 + 10 = 50 -> capped to 30


def test_parse_residue_ids():
    assert PocketDetector.parse_residue_ids("A_123 A_124 B_45") == {
        ("A", 123), ("A", 124), ("B", 45)
    }


def test_resolve_box_adaptive_from_receptor(tmp_path):
    pdb = tmp_path / "rec.pdb"
    pdb.write_text(
        _atom(1, "CA", "ALA", "A", 123, 0.0, 0.0, 0.0)
        + _atom(2, "CA", "ALA", "A", 124, 10.0, 10.0, 10.0)
        + _atom(3, "CA", "GLY", "B", 45, 4.0, 2.0, 6.0)
    )
    det = PocketDetector.__new__(PocketDetector)
    det.config = {"docking": {"box_mode": "adaptive", "box_padding": 5.0,
                              "box_min": 16.0, "box_max": 30.0}}
    det.receptor = pdb

    pocket = pd.Series({"center_x": 5.0, "center_y": 5.0, "center_z": 5.0,
                        "residue_ids": "A_123 A_124 B_45"})
    box = det._resolve_box(pocket)

    assert box["box_source"] == "p2rank_pocket_residues"
    assert box["center_x"] == 5.0
    assert box["size_x"] == 20.0


def test_resolve_box_fixed_mode(tmp_path):
    det = PocketDetector.__new__(PocketDetector)
    det.config = {"docking": {"box_mode": "fixed", "box_size": 22.0}}
    det.receptor = tmp_path / "absent.pdb"

    pocket = pd.Series({"center_x": 1.0, "center_y": 2.0, "center_z": 3.0,
                        "residue_ids": "A_1"})
    box = det._resolve_box(pocket)

    assert box["box_source"] == "fixed_cube"
    assert box["size_x"] == 22.0
    assert box["center_x"] == 1.0
