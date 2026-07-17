"""
Regression tests for the single Vina command builder.

These lock in the fix for the most serious defect found in the audit:
production docking previously omitted ``--seed`` and every sampling parameter,
making runs non-reproducible and executing them at Vina's defaults. If anyone
reintroduces a second, parameter-dropping command path, these tests fail.
"""

import pytest

from src.docking.batch_docking import BatchDocking
from src.docking.vina_engine import VinaEngine

CONFIG = {
    "tools": {"vina": {"executable": "vina"}},
    "docking": {
        "cpu": 4,
        "exhaustiveness": 16,
        "num_modes": 20,
        "energy_range": 5,
        "seed": 42,
    },
}

BOX = {
    "center_x": 1.0, "center_y": 2.0, "center_z": 3.0,
    "size_x": 25.0, "size_y": 25.0, "size_z": 25.0,
}


def _flag_value(cmd, flag):
    """Return the argument immediately following ``flag`` in argv."""
    return cmd[cmd.index(flag) + 1]


def test_build_command_includes_seed_and_all_sampling_params():
    cmd = VinaEngine(CONFIG).build_command(
        "receptor.pdbqt", "ligand.pdbqt", BOX, "out.pdbqt"
    )
    assert _flag_value(cmd, "--seed") == "42"
    assert _flag_value(cmd, "--exhaustiveness") == "16"
    assert _flag_value(cmd, "--num_modes") == "20"
    assert _flag_value(cmd, "--energy_range") == "5"
    assert _flag_value(cmd, "--cpu") == "4"


def test_build_command_includes_full_box():
    cmd = VinaEngine(CONFIG).build_command(
        "receptor.pdbqt", "ligand.pdbqt", BOX, "out.pdbqt"
    )
    for axis in ("x", "y", "z"):
        assert f"--center_{axis}" in cmd
        assert f"--size_{axis}" in cmd


def test_build_command_rejects_incomplete_box():
    with pytest.raises(ValueError):
        VinaEngine(CONFIG).build_command(
            "receptor.pdbqt", "ligand.pdbqt", {"center_x": 0.0}, "out.pdbqt"
        )


def test_production_batch_path_carries_the_seed():
    """The real screening path (BatchDocking) must include the seed.

    Constructed without touching the filesystem so the test is hermetic.
    """
    bd = BatchDocking.__new__(BatchDocking)
    bd.receptor = "receptor.pdbqt"
    bd.box = BOX
    bd.engine = VinaEngine(CONFIG)

    cmd = bd._build_command(ligand="ligand.pdbqt", output_pose="out.pdbqt")

    assert "--seed" in cmd
    assert _flag_value(cmd, "--seed") == "42"
    assert _flag_value(cmd, "--exhaustiveness") == "16"
