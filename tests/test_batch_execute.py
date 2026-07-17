"""
Tests for the parallel docking executor (audit finding 4.3).

Docking is now parallel across ligands (threads over I/O-bound Vina
subprocesses). These tests verify the executor aggregates results correctly in
both serial and parallel modes and that per-ligand exceptions are contained.
"""

from pathlib import Path

from src.docking.batch_docking import BatchDocking


def _instance(workers, dock_one):
    """Build a BatchDocking without filesystem side effects for driver tests."""
    bd = BatchDocking.__new__(BatchDocking)
    bd.workers = workers
    bd.dock_one = dock_one
    return bd


def _fake_dock_one(ligand):
    name = Path(ligand).name
    if "bad" in name:
        return {"status": "FAILED", "ligand": name, "ligand_path": str(ligand),
                "pose": None, "return_code": 1, "failure_type": "X",
                "atom_types": [], "stdout": "", "stderr": ""}
    return {"status": "SUCCESS", "ligand": name, "ligand_path": str(ligand),
            "pose": f"{name}.pose", "return_code": 0, "failure_type": None,
            "atom_types": [], "stdout": "", "stderr": ""}


def test_execute_serial_aggregates():
    successes, failures = _instance(1, _fake_dock_one)._execute(
        ["a.pdbqt", "bad1.pdbqt", "c.pdbqt"]
    )
    assert len(successes) == 2
    assert len(failures) == 1


def test_execute_parallel_matches_serial():
    ligands = ["a.pdbqt", "bad1.pdbqt", "bad2.pdbqt", "d.pdbqt"]
    successes, failures = _instance(4, _fake_dock_one)._execute(ligands)
    assert len(successes) == 2
    assert len(failures) == 2
    assert {s["ligand"] for s in successes} == {"a.pdbqt", "d.pdbqt"}


def test_dock_one_safe_contains_exceptions():
    def boom(_ligand):
        raise ValueError("engine exploded")

    result = _instance(1, boom)._dock_one_safe("x.pdbqt")
    assert result["status"] == "FAILED"
    assert result["failure_type"] == "PIPELINE_DOCKING_EXCEPTION"
    assert "ValueError" in result["stderr"]
