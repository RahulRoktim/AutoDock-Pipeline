"""
Tests for reference-ligand bond-order reconstruction in redocking validation.

Root cause of the spurious ~11 A redocking RMSD: a PDB stores no bond orders,
so rebuilding the co-crystal reference with Chem.MolFromPDBFile alone mangles
the chemistry (sulfonyl S(=O)(=O) -> S(O)(O)). The fix assigns bond orders from
the authoritative RCSB CCD template, matched by component code, with a safe
fallback.
"""

from rdkit import Chem
from rdkit.Chem import AllChem

from src.validation.redocking_preparation import RedockingPreparation

SULFONAMIDE = "CCCS(=O)(=O)Nc1ccccc1"  # propyl phenyl sulfonamide


def _sulfonamide_pdb(path):
    mol = Chem.AddHs(Chem.MolFromSmiles(SULFONAMIDE))
    AllChem.EmbedMolecule(mol, randomSeed=1)
    Chem.MolToPDBFile(mol, str(path))
    return path


def test_component_code_read_from_pdb(tmp_path):
    pdb = tmp_path / "lig.pdb"
    pdb.write_text(
        "HETATM    1  C1  032 A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    assert RedockingPreparation._component_code_from_pdb(pdb) == "032"


def test_bond_orders_restored_from_template(tmp_path):
    pdb = _sulfonamide_pdb(tmp_path / "sulf.pdb")

    rp = RedockingPreparation.__new__(RedockingPreparation)
    rp._fetch_ccd_template = lambda code: Chem.RemoveHs(
        Chem.MolFromSmiles(SULFONAMIDE)
    )

    fixed, provenance = rp._read_reference_molecule(str(pdb))
    restored = Chem.MolToSmiles(Chem.RemoveHs(fixed))

    assert provenance["bond_orders"] == "ccd_template"
    assert "S(=O)(=O)" in restored          # sulfonamide correctly rebuilt


def test_fallback_when_template_unavailable(tmp_path):
    pdb = _sulfonamide_pdb(tmp_path / "sulf.pdb")

    rp = RedockingPreparation.__new__(RedockingPreparation)

    def boom(code):
        raise RuntimeError("network down")

    rp._fetch_ccd_template = boom

    _, provenance = rp._read_reference_molecule(str(pdb))
    assert provenance["bond_orders"] == "pdb_perception_fallback"
    assert provenance.get("warning")        # flagged as lower-confidence
