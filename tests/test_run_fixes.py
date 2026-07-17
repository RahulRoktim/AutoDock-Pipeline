"""
Regression tests for two issues found on the first full production run:

1. Descriptors must attach even when results key ligands by pose filename
   ("216239.pdbqt") while the descriptor table is keyed by molecule name
   ("216239") - otherwise every ligand-efficiency value is null.
2. The interaction stage must NOT abort the whole pipeline when a few ligands
   fail (e.g. a native ProLIF worker crash); it must preserve docking results.
"""

from rdkit import Chem
from rdkit.Chem import AllChem

from src.analysis.interaction_analyzer import InteractionAnalyzer
from src.chemistry.descriptor_calculator import DescriptorCalculator


def _write_sdf(path, name, smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    mol.SetProp("_Name", name)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def test_descriptor_attach_matches_pose_filenames(tmp_path):
    sdf = tmp_path / "ligands.sdf"
    _write_sdf(sdf, "216239", "CC(=O)Oc1ccccc1C(=O)O")

    calc = DescriptorCalculator({"paths": {"ligands": str(sdf)}})
    results = [{"ligand": "216239.pdbqt", "affinity": -8.0}]
    results, unmatched = calc.attach(results)

    assert results[0]["heavy_atoms"] == 13   # matched via stem
    assert unmatched == []


def test_interaction_stage_is_fault_tolerant(tmp_path):
    ia = InteractionAnalyzer.__new__(InteractionAnalyzer)
    ia.output_dir = tmp_path
    ia.results = [
        {"ligand": "good.pdbqt", "pose": "good_pose.pdbqt"},
        {"ligand": "bad.pdbqt", "pose": "bad_pose.pdbqt"},
    ]
    ia.validate_paths = lambda: None

    def fake_analyze(pose):
        if "bad" in str(pose):
            raise RuntimeError("native worker crash")
        return {"interaction_score": 2, "status": "ok"}

    ia.analyze_pose = fake_analyze

    out = ia.run()  # must NOT raise

    assert len(out) == 2                                  # both preserved
    statuses = {r["ligand"]: r.get("status") for r in out}
    assert statuses["bad.pdbqt"] == "ANALYSIS_FAILED"     # failure marked
    assert (tmp_path / "interaction_failures.csv").exists()
