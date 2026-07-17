"""
ligand_standardizer.py

Research-grade ligand standardization and pH-based protonation.

Why this stage exists (audit finding 3.1)
-----------------------------------------
The pipeline previously fed PubChem structures straight into Meeko with no
control over protonation state. Ligands were docked in whatever (usually
neutral) form they were drawn in, even though binding happens at physiological
pH where carboxylates are deprotonated and most amines are protonated. Docking
the wrong charge state changes electrostatics and hydrogen-bonding and can move
both the pose and the score by more than the differences being ranked on.

What this stage does, per molecule
-----------------------------------
1. Standardize to the neutral, largest-fragment parent (removes salts /
   counter-ions and normalizes charges) via RDKit ``rdMolStandardize``.
2. Assign the dominant protonation state at the configured pH (default 7.4)
   with Dimorphite-DL. Optionally enumerate all relevant protomers.
3. Regenerate clean 3D coordinates deterministically (ETKDGv3 with a fixed
   seed) and MMFF-optimize, preserving the original ligand name.

The result is a new SDF consumed by ``LigandPreparation``. The original
fetched SDF is left untouched, so provenance is preserved. Failures are
recorded per-molecule and returned to the caller rather than crashing the run.

Design note: regenerating 3D coordinates means we no longer rely on PubChem's
conformer. This is intentional and, for docking, an improvement: Vina performs
its own conformational search over ligand torsions, so the input only needs a
chemically valid 3D structure with the correct protonation state — and this
way that structure is reproducible and consistently protonated.
"""

from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Chem.MolStandardize import rdMolStandardize

from dimorphite_dl import protonate_smiles


class LigandStandardizer:
    """Standardize + protonate ligands from an SDF into a docking-ready SDF."""

    def __init__(self, config):
        self.config = config

        ligands_cfg = config.get("ligands", {}) or {}
        self.standardize_enabled = bool(ligands_cfg.get("standardize", True))

        protonation_cfg = ligands_cfg.get("protonation", {}) or {}
        self.protonate_enabled = bool(protonation_cfg.get("enabled", True))
        self.ph = float(protonation_cfg.get("ph", 7.4))
        self.enumerate_protomers = bool(protonation_cfg.get("enumerate", False))

        # Reuse the global docking seed so 3D embedding is reproducible.
        self.seed = int((config.get("docking", {}) or {}).get("seed", 42))

    # -- per-molecule steps ------------------------------------------------

    def _neutral_parent_smiles(self, mol):
        """Largest-fragment, charge-neutral parent as canonical SMILES."""
        if self.standardize_enabled:
            mol = rdMolStandardize.ChargeParent(mol)
        return Chem.MolToSmiles(mol)

    def _protomers(self, smiles):
        """Return the protonation state(s) for the configured pH."""
        if not self.protonate_enabled:
            return [smiles]
        # Dimorphite-DL probes candidate protomers, some of which RDKit rejects
        # (noisy but harmless "Explicit valence" errors). Silence them around
        # this call only, then restore logging.
        RDLogger.DisableLog("rdApp.error")
        try:
            states = list(
                protonate_smiles(smiles, ph_min=self.ph, ph_max=self.ph)
            )
        except Exception:
            states = []
        finally:
            RDLogger.EnableLog("rdApp.error")
        if not states:
            return [smiles]
        return states if self.enumerate_protomers else states[:1]

    def _embed_3d(self, smiles, name):
        """Deterministic 3D structure for one (protonated) SMILES."""
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None

        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = self.seed

        if AllChem.EmbedMolecule(mol, params) != 0:
            # retry with random coordinates before giving up
            if AllChem.EmbedMolecule(mol, useRandomCoords=True) != 0:
                return None

        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception:
            # optimization is best-effort; a valid embedded structure still docks
            pass

        mol.SetProp("_Name", name)
        return mol

    # -- driver ------------------------------------------------------------

    def run(self, input_sdf, output_sdf=None):
        """Transform ``input_sdf`` into a standardized, protonated SDF.

        Returns ``(output_path, report)``. If both standardization and
        protonation are disabled, this is a no-op that returns the input path
        unchanged (preserving legacy behavior).
        """
        input_sdf = Path(input_sdf)
        if not input_sdf.exists():
            raise FileNotFoundError(f"Ligand SDF not found: {input_sdf}")

        if not self.standardize_enabled and not self.protonate_enabled:
            return input_sdf, {
                "skipped": True,
                "input": str(input_sdf),
                "output": str(input_sdf),
            }

        if output_sdf is None:
            output_sdf = input_sdf.with_name(input_sdf.stem + "_standardized.sdf")
        output_sdf = Path(output_sdf)
        output_sdf.parent.mkdir(parents=True, exist_ok=True)

        report = {
            "input": str(input_sdf),
            "output": str(output_sdf),
            "ph": self.ph,
            "written": 0,
            "failed": [],
        }

        writer = Chem.SDWriter(str(output_sdf))
        supplier = Chem.SDMolSupplier(str(input_sdf), removeHs=False)

        for index, mol in enumerate(supplier):
            if mol is None:
                report["failed"].append(
                    {"index": index, "reason": "unreadable_record"}
                )
                continue

            name = (
                mol.GetProp("_Name").strip()
                if mol.HasProp("_Name") and mol.GetProp("_Name").strip()
                else f"ligand_{index}"
            )

            try:
                neutral = self._neutral_parent_smiles(mol)
                protomers = self._protomers(neutral)
            except Exception as error:
                report["failed"].append(
                    {
                        "index": index,
                        "name": name,
                        "reason": f"{type(error).__name__}: {error}",
                    }
                )
                continue

            for protomer_index, smiles in enumerate(protomers):
                out_name = (
                    name
                    if len(protomers) == 1
                    else f"{name}_prot{protomer_index + 1}"
                )
                mol_3d = self._embed_3d(smiles, out_name)
                if mol_3d is None:
                    report["failed"].append(
                        {"index": index, "name": out_name, "reason": "embed_failed"}
                    )
                    continue
                writer.write(mol_3d)
                report["written"] += 1

        writer.close()
        return output_sdf, report
