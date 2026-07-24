"""
admet_filter.py

Target-agnostic ADMET / drug-likeness profiling for the ligand library.

Three layers, mirroring the rescoring design (solid deterministic core + optional
ML augmentation that degrades gracefully):

  1. Physicochemical descriptors + QED (RDKit).
  2. Drug-likeness rules (Lipinski/Veber/Egan/Ghose/Muegge) via druglikeness.py,
     and medicinal-chemistry structural alerts (PAINS / Brenk / NIH) via RDKit's
     FilterCatalog. PAINS is especially relevant for natural-product libraries,
     which frequently trigger assay-interference alerts.
  3. Optional ADMET endpoint predictions (solubility, Caco-2, BBB, CYP panel,
     hERG, AMES, clearance, ...) via ADMET-AI, used only if installed.

Ligand-only, so it is target-agnostic by construction. Writes
output/reports/admet_report.csv. Any failure profiling one molecule is recorded,
never fatal.
"""

import csv
from pathlib import Path

from src.chemistry import druglikeness


class AdmetProfiler:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        cfg = self.config.get("admet", {}) or {}
        self.enabled = bool(cfg.get("enabled", True))
        self.rules = cfg.get(
            "rules", ["lipinski", "veber", "egan", "ghose", "muegge"]
        )
        self.alert_sets = [
            str(a).upper()
            for a in cfg.get("structural_alerts", ["PAINS", "BRENK", "NIH"])
        ]
        self.use_admet_ai = bool(cfg.get("admet_ai", True))

        ligands = self.config.get("paths", {}).get(
            "ligands", "data/ligands/ligands.sdf"
        )
        self.ligand_sdf = Path(ligands)
        if not self.ligand_sdf.is_absolute():
            self.ligand_sdf = self.project_root / self.ligand_sdf

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        reports_dir = Path(reports)
        if not reports_dir.is_absolute():
            reports_dir = self.project_root / reports_dir
        reports_dir.mkdir(parents=True, exist_ok=True)
        self.report_file = reports_dir / "admet_report.csv"

    # ---- RDKit-backed computation (runs on the user's machine) -----------

    def _build_catalog(self):
        from rdkit.Chem import FilterCatalog

        params = FilterCatalog.FilterCatalogParams()
        catalogs = FilterCatalog.FilterCatalogParams.FilterCatalogs
        mapping = {
            "PAINS": catalogs.PAINS,
            "BRENK": catalogs.BRENK,
            "NIH": catalogs.NIH,
        }
        for name in self.alert_sets:
            if name in mapping:
                params.AddCatalog(mapping[name])
        return FilterCatalog.FilterCatalog(params)

    @staticmethod
    def descriptors(mol):
        from rdkit import Chem
        from rdkit.Chem import (
            Descriptors, Crippen, Lipinski, rdMolDescriptors, QED,
        )

        mol_with_h = Chem.AddHs(mol)
        carbons = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
        heteroatoms = sum(
            1 for a in mol.GetAtoms() if a.GetAtomicNum() not in (1, 6)
        )
        return {
            "mw": round(Descriptors.MolWt(mol), 3),
            "logp": round(Crippen.MolLogP(mol), 3),
            "hbd": Lipinski.NumHDonors(mol),
            "hba": Lipinski.NumHAcceptors(mol),
            "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 3),
            "rotatable_bonds": Lipinski.NumRotatableBonds(mol),
            "molar_refractivity": round(Crippen.MolMR(mol), 3),
            "atom_count": mol_with_h.GetNumAtoms(),
            "heavy_atoms": mol.GetNumHeavyAtoms(),
            "num_rings": rdMolDescriptors.CalcNumRings(mol),
            "num_carbons": carbons,
            "num_heteroatoms": heteroatoms,
            "fraction_csp3": round(rdMolDescriptors.CalcFractionCSP3(mol), 3),
            "qed": round(QED.qed(mol), 3),
        }

    @staticmethod
    def _alerts(mol, catalog):
        return [entry.GetDescription() for entry in catalog.GetMatches(mol)]

    def profile(self, mol, catalog):
        descriptors = self.descriptors(mol)
        rules = druglikeness.evaluate(descriptors, self.rules)
        alerts = self._alerts(mol, catalog) if catalog is not None else []
        return {
            "descriptors": descriptors,
            "druglikeness": rules,
            "structural_alerts": alerts,
            "n_structural_alerts": len(alerts),
        }

    def _admet_ai(self, name_smiles):
        """Optional ADMET-AI endpoint predictions. Returns {name: {endpoint: v}}
        or None if ADMET-AI is not installed / fails."""
        try:
            from admet_ai import ADMETModel

            model = ADMETModel()
            smiles = [s for _, s in name_smiles]
            frame = model.predict(smiles=smiles)
            records = frame.to_dict(orient="records")
            return {
                name_smiles[i][0]: records[i]
                for i in range(min(len(name_smiles), len(records)))
            }
        except Exception:
            return None

    def run(self):
        if not self.enabled:
            return {"status": "disabled"}

        from rdkit import Chem

        print()
        print("=" * 60)
        print("ADMET / Drug-likeness Profiling")
        print("=" * 60)

        if not self.ligand_sdf.exists():
            print(f"Ligand SDF not found: {self.ligand_sdf} - ADMET skipped.")
            return {"status": "no_ligands"}

        catalog = self._build_catalog()
        profiles = {}
        name_smiles = []
        failures = 0

        for mol in Chem.SDMolSupplier(str(self.ligand_sdf)):
            if mol is None:
                failures += 1
                continue
            name = (
                mol.GetProp("_Name").strip()
                if mol.HasProp("_Name") and mol.GetProp("_Name").strip()
                else Chem.MolToSmiles(mol)
            )
            try:
                profiles[name] = self.profile(mol, catalog)
                name_smiles.append((name, Chem.MolToSmiles(mol)))
            except Exception as error:
                failures += 1
                profiles[name] = {"error": f"{type(error).__name__}: {error}"}

        admet_ai = None
        if self.use_admet_ai:
            admet_ai = self._admet_ai(name_smiles)

        self._write_report(profiles, admet_ai)

        druglike = sum(
            1
            for p in profiles.values()
            if p.get("druglikeness", {}).get("druglike")
        )
        flagged = sum(
            1 for p in profiles.values() if p.get("n_structural_alerts")
        )
        print(f"Profiled          : {len(profiles)} ligand(s)")
        print(f"Drug-like (Lip+Veb): {druglike}")
        print(f"Structural alerts  : {flagged} ligand(s) flagged")
        print(
            "ADMET-AI endpoints : "
            + ("included" if admet_ai else "not installed (rules-only)")
        )
        print(f"Report            : {self.report_file}")
        print("=" * 60)
        return {
            "status": "ok",
            "profiled": len(profiles),
            "druglike": druglike,
            "flagged": flagged,
            "admet_ai": bool(admet_ai),
            "report": str(self.report_file),
        }

    def _write_report(self, profiles, admet_ai):
        base_fields = [
            "ligand", "mw", "logp", "hbd", "hba", "tpsa", "rotatable_bonds",
            "molar_refractivity", "fraction_csp3", "qed",
            "druglike", "rules_passed", "lipinski", "veber", "egan",
            "ghose", "muegge", "n_structural_alerts", "structural_alerts",
        ]
        admet_ai_fields = []
        if admet_ai:
            for values in admet_ai.values():
                admet_ai_fields = [f"admetai_{k}" for k in values.keys()]
                break

        with self.report_file.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=base_fields + admet_ai_fields,
                extrasaction="ignore",
            )
            writer.writeheader()
            for name, profile in profiles.items():
                if "descriptors" not in profile:
                    writer.writerow({"ligand": name})
                    continue
                d = profile["descriptors"]
                rules = profile["druglikeness"]
                row = {
                    "ligand": name,
                    **{k: d.get(k) for k in (
                        "mw", "logp", "hbd", "hba", "tpsa", "rotatable_bonds",
                        "molar_refractivity", "fraction_csp3", "qed")},
                    "druglike": rules.get("druglike"),
                    "rules_passed": rules.get("rules_passed"),
                    "n_structural_alerts": profile["n_structural_alerts"],
                    "structural_alerts": "; ".join(
                        profile["structural_alerts"]
                    ),
                }
                for rule_name in ("lipinski", "veber", "egan", "ghose", "muegge"):
                    verdict = rules.get(rule_name)
                    if verdict is not None:
                        row[rule_name] = (
                            "pass" if verdict["pass"]
                            else f"fail({verdict['violations']})"
                        )
                if admet_ai and name in admet_ai:
                    for key, value in admet_ai[name].items():
                        row[f"admetai_{key}"] = value
                writer.writerow(row)
