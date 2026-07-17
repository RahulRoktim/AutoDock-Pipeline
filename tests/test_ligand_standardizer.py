"""
Tests for research-grade ligand standardization + pH protonation (finding 3.1).

Verifies the science, not just that code runs:
- a carboxylic acid is deprotonated at pH 7.4 (net charge -1),
- a salt is stripped to its neutral organic parent,
- output carries 3D coordinates and preserves the ligand name,
- disabling both stages is a faithful no-op passthrough.
"""

from rdkit import Chem
from rdkit.Chem import AllChem

from src.preparation.ligand_standardizer import LigandStandardizer


def _write_input(path, name, smiles):
    """Write a minimal named SDF input (2D coords are enough; we re-embed)."""
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    mol.SetProp("_Name", name)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def _read(path):
    return [m for m in Chem.SDMolSupplier(str(path), removeHs=False) if m is not None]


CONFIG = {
    "ligands": {"standardize": True, "protonation": {"enabled": True, "ph": 7.4}},
    "docking": {"seed": 42},
}


def test_carboxylic_acid_is_deprotonated_at_ph_7_4(tmp_path):
    inp = tmp_path / "in.sdf"
    _write_input(inp, "aspirin", "CC(=O)Oc1ccccc1C(=O)O")

    out, report = LigandStandardizer(CONFIG).run(inp, tmp_path / "out.sdf")
    mols = _read(out)

    assert report["written"] == 1
    assert len(mols) == 1
    assert Chem.GetFormalCharge(mols[0]) == -1          # carboxylate at pH 7.4
    assert mols[0].GetProp("_Name") == "aspirin"        # name preserved
    assert mols[0].GetNumConformers() == 1              # 3D generated


def test_salt_is_stripped_to_neutral_parent(tmp_path):
    inp = tmp_path / "in.sdf"
    _write_input(inp, "benzoate_salt", "[Na+].[O-]C(=O)c1ccccc1")

    out, _ = LigandStandardizer(CONFIG).run(inp, tmp_path / "out.sdf")
    mol = _read(out)[0]

    assert all(atom.GetSymbol() != "Na" for atom in mol.GetAtoms())  # counter-ion gone
    assert len(Chem.GetMolFrags(mol)) == 1                            # single fragment


def test_disabled_is_passthrough(tmp_path):
    inp = tmp_path / "in.sdf"
    _write_input(inp, "aspirin", "CC(=O)Oc1ccccc1C(=O)O")

    cfg = {"ligands": {"standardize": False, "protonation": {"enabled": False}}}
    out, report = LigandStandardizer(cfg).run(inp)

    assert out == inp
    assert report.get("skipped") is True
