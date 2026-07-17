"""
Tests for descriptor calculation and its attachment to docking results.

Locks in the fix for the "ligand efficiency is always null" defect: descriptors
must actually be computed from the ligand SDF and attached to result records.
"""

from rdkit import Chem
from rdkit.Chem import AllChem

from src.chemistry.descriptor_calculator import DescriptorCalculator

ASPIRIN_SMILES = "CC(=O)Oc1ccccc1C(=O)O"


def _write_sdf(path, name, smiles):
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    AllChem.EmbedMolecule(mol, randomSeed=42)
    mol.SetProp("_Name", name)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def test_descriptors_computed_from_sdf(tmp_path):
    sdf = tmp_path / "ligands.sdf"
    _write_sdf(sdf, "aspirin", ASPIRIN_SMILES)

    table = DescriptorCalculator({"paths": {"ligands": str(sdf)}}).run()

    assert "aspirin" in table
    desc = table["aspirin"]
    assert desc["heavy_atoms"] == 13
    assert 179 < desc["molecular_weight"] < 181  # aspirin ~180.16
    # every promised key is present
    for key in DescriptorCalculator.DESCRIPTOR_KEYS:
        assert key in desc


def test_attach_populates_results_and_reports_gaps(tmp_path):
    sdf = tmp_path / "ligands.sdf"
    _write_sdf(sdf, "aspirin", ASPIRIN_SMILES)

    calc = DescriptorCalculator({"paths": {"ligands": str(sdf)}})
    results = [
        {"ligand": "aspirin", "affinity": -8.0},
        {"ligand": "not_in_sdf", "affinity": -6.0},
    ]

    results, unmatched = calc.attach(results)

    assert results[0]["heavy_atoms"] == 13   # populated
    assert unmatched == ["not_in_sdf"]        # gap surfaced, not silent
    assert "heavy_atoms" not in results[1]
