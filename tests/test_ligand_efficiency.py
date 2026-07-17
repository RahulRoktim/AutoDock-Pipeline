"""
Tests for ligand-efficiency metrics.

Verifies the conventional (positive) sign of LE and that LE/LLE/BEI are now
real numbers when descriptors are present.
"""

from src.analysis.ligand_efficiency import LigandEfficiency


def test_le_uses_positive_convention_and_is_computed():
    results = [
        {
            "ligand": "x",
            "affinity": -8.0,
            "heavy_atoms": 16,
            "logp": 2.0,
            "molecular_weight": 300.0,
        }
    ]

    out = LigandEfficiency(results).run()[0]

    # LE = -(-8.0) / 16 = 0.5  (positive, kcal/mol per heavy atom)
    assert out["ligand_efficiency"] == 0.5
    # LLE = -(-8.0) - 2.0 = 6.0
    assert out["lipophilic_ligand_efficiency"] == 6.0
    # BEI = -(-8.0) * 1000 / 300 = 26.667
    assert out["binding_efficiency_index"] == round(8000 / 300, 3)


def test_metrics_are_null_without_descriptors():
    # No heavy_atoms/logp/MW -> metrics must be None (documents the dependency)
    results = [{"ligand": "x", "affinity": -8.0}]
    out = LigandEfficiency(results).run()[0]
    assert out["ligand_efficiency"] is None
    assert out["lipophilic_ligand_efficiency"] is None
    assert out["binding_efficiency_index"] is None
