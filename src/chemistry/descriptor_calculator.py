"""
descriptor_calculator.py

Physicochemical descriptor calculation with RDKit.

Why this module exists
----------------------
The ligand-efficiency stage (``analysis/ligand_efficiency.py``) needs each
ligand's heavy-atom count, LogP and molecular weight. This module was
previously an empty stub, so those values were never populated and every
ligand-efficiency / LLE / BEI value written to the reports was silently
``None``. This implementation reads the prepared ligand SDF, computes the
descriptors with RDKit, and attaches them to the result records.

Descriptors are keyed by molecule title (the SDF ``_Name``), matching how the
rest of the pipeline identifies ligands. Molecules that RDKit cannot parse are
skipped and reported by the caller rather than crashing the run.
"""

from pathlib import Path

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors


class DescriptorCalculator:
    """Compute RDKit descriptors for every ligand in the prepared SDF."""

    #: descriptor keys this class guarantees to produce for a valid molecule
    DESCRIPTOR_KEYS = (
        "heavy_atoms",
        "molecular_weight",
        "logp",
        "hbd",
        "hba",
        "tpsa",
        "rotatable_bonds",
    )

    def __init__(self, config):
        self.config = config
        self.ligand_sdf = Path(config["paths"]["ligands"])

    @staticmethod
    def compute(mol):
        """Return the descriptor dict for a single RDKit molecule."""
        return {
            "heavy_atoms": mol.GetNumHeavyAtoms(),
            "molecular_weight": round(Descriptors.MolWt(mol), 3),
            "logp": round(Crippen.MolLogP(mol), 3),
            "hbd": Lipinski.NumHDonors(mol),
            "hba": Lipinski.NumHAcceptors(mol),
            "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 3),
            "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
        }

    def run(self):
        """Return ``{ligand_name: descriptor_dict}`` for all readable molecules.

        Raises ``FileNotFoundError`` if the ligand SDF is missing. Unnamed or
        unparseable records are skipped (not fatal).
        """
        if not self.ligand_sdf.exists():
            raise FileNotFoundError(
                f"Ligand SDF not found for descriptor calculation: "
                f"{self.ligand_sdf}"
            )

        descriptors = {}

        supplier = Chem.SDMolSupplier(str(self.ligand_sdf), removeHs=False)
        for mol in supplier:
            if mol is None:
                continue

            name = (
                mol.GetProp("_Name").strip()
                if mol.HasProp("_Name")
                else ""
            )
            if not name:
                continue

            descriptors[name] = self.compute(mol)

        return descriptors

    def attach(self, results):
        """Attach descriptors to result dicts, matched by the ``ligand`` key.

        Returns ``(results, unmatched)`` where ``unmatched`` is the list of
        ligand names present in the results but absent from the descriptor
        table, so the caller can log/report them instead of silently emitting
        null efficiencies.
        """
        table = self.run()
        unmatched = []

        for record in results:
            name = record.get("ligand")
            descriptor = table.get(name)
            if descriptor is None and isinstance(name, str):
                # Downstream results key ligands by pose filename
                # (e.g. "216239.pdbqt"), while the descriptor table is keyed by
                # the SDF molecule name ("216239"). Fall back to the stem.
                descriptor = table.get(Path(name).stem)
            if descriptor:
                record.update(descriptor)
            else:
                unmatched.append(name)

        return results, unmatched
