"""
enrichment_validator.py

Retrospective enrichment validation: dock a labelled set of known actives and
decoys through the SAME receptor, box and protocol as the screen, then measure
how well the score separates them (ROC-AUC, EF, BEDROC).

Reproducible and target-agnostic: point ``enrichment.actives`` and
``enrichment.decoys`` in the config at SDF/SMILES files for any target; docking
uses the fixed seed, so the same inputs always give the same numbers.

The docking orchestration reuses the exact production components (receptor prep,
pocket/box, ligand prep, Vina batch), so what is validated is what is screened.
The labelling and metrics are pure and unit-tested.
"""

import csv
import json
from pathlib import Path

from src.validation import enrichment_metrics as metrics_engine


class EnrichmentValidator:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        cfg = self.config.get("enrichment", {}) or {}
        self.actives_path = cfg.get("actives")
        self.decoys_path = cfg.get("decoys")
        self.fractions = tuple(cfg.get("fractions", [0.01, 0.05, 0.10]))

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        reports_dir = Path(reports)
        if not reports_dir.is_absolute():
            reports_dir = self.project_root / reports_dir
        self.output_dir = reports_dir / "enrichment"
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.report_file = self.output_dir / "enrichment_report.json"
        self.scores_csv = self.output_dir / "enrichment_scores.csv"
        self.combined_sdf = self.output_dir / "actives_decoys.sdf"

    # ---- pure, unit-tested core -----------------------------------------

    @staticmethod
    def _norm(name):
        return Path(str(name)).stem

    def label_results(self, results, label_map):
        """(labels, scores, rows) for docked results with a known label.

        label_map: {normalised_name: "active"|"decoy"}. Results missing a label
        or a score are skipped (reported via the returned counts).
        """
        labels, scores, rows = [], [], []
        for record in results:
            name = self._norm(record.get("ligand"))
            label = label_map.get(name)
            score = record.get("affinity")
            if label is None or score is None:
                continue
            labels.append(1 if label == "active" else 0)
            scores.append(float(score))
            rows.append(
                {"ligand": name, "label": label, "score": float(score)}
            )
        return labels, scores, rows

    def evaluate(self, results, label_map):
        """Compute enrichment metrics for docked, labelled results."""
        labels, scores, rows = self.label_results(results, label_map)
        metrics = metrics_engine.evaluate(
            labels, scores, fractions=self.fractions
        )
        metrics["interpretation"] = self._interpret(metrics)
        return metrics, rows

    @staticmethod
    def _interpret(metrics):
        auc = metrics.get("roc_auc")
        if auc is None:
            return "Undetermined (need both actives and decoys)."
        if auc >= 0.8:
            band = "strong"
        elif auc >= 0.7:
            band = "acceptable"
        elif auc >= 0.6:
            band = "weak"
        else:
            band = "no better than random"
        return (
            f"ROC-AUC {auc:.3f} ({band}). Publishable virtual screening "
            "typically wants AUC >= 0.7 and EF1% clearly above 1."
        )

    def _write_reports(self, metrics, rows):
        with self.report_file.open("w", encoding="utf-8") as handle:
            json.dump(metrics, handle, indent=4)
        with self.scores_csv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=["ligand", "label", "score"]
            )
            writer.writeheader()
            writer.writerows(
                sorted(rows, key=lambda r: r["score"])
            )

    # ---- SDF preparation + orchestration --------------------------------

    def _build_labeled_sdf(self):
        """Merge actives + decoys into one SDF, tagging each with a label.

        Returns (combined_sdf_path, label_map). Requires RDKit. Accepts SDF or
        SMILES (.smi/.txt: 'SMILES name' per line) inputs.
        """
        from rdkit import Chem

        def read(path):
            path = Path(path)
            if not path.is_absolute():
                path = self.project_root / path
            if not path.exists():
                raise FileNotFoundError(f"Enrichment input not found: {path}")
            suffix = path.suffix.lower()
            mols = []
            if suffix in (".smi", ".txt", ".ism"):
                for line in path.read_text().splitlines():
                    line = line.strip()
                    if not line:
                        continue
                    parts = line.split()
                    mol = Chem.MolFromSmiles(parts[0])
                    if mol is None:
                        continue
                    if len(parts) > 1:
                        mol.SetProp("_Name", parts[1])
                    mols.append(mol)
            else:
                for mol in Chem.SDMolSupplier(str(path)):
                    if mol is not None:
                        mols.append(mol)
            return mols

        label_map = {}
        writer = Chem.SDWriter(str(self.combined_sdf))
        for group, path in (("active", self.actives_path),
                            ("decoy", self.decoys_path)):
            for index, mol in enumerate(read(path)):
                name = (
                    mol.GetProp("_Name").strip()
                    if mol.HasProp("_Name") and mol.GetProp("_Name").strip()
                    else f"{group}_{index}"
                )
                mol.SetProp("_Name", name)
                mol.SetProp("enrichment_label", group)
                label_map[self._norm(name)] = group
                writer.write(mol)
        writer.close()
        return self.combined_sdf, label_map

    def run(self):
        """Full enrichment validation: prepare receptor/box, dock actives +
        decoys, and report metrics. Reuses the production docking components.
        """
        if not self.actives_path or not self.decoys_path:
            raise ValueError(
                "enrichment.actives and enrichment.decoys must be set in the "
                "config to run enrichment validation."
            )

        print()
        print("=" * 70)
        print("Retrospective Enrichment Validation")
        print("=" * 70)

        # Reuse the exact production preparation + docking components.
        from src.preparation.protein_preparation import ProteinPreparation
        from src.preparation.protein_converter import ProteinConverter
        from src.preparation.ligand_standardizer import LigandStandardizer
        from src.preparation.ligand_preparation import LigandPreparation
        from src.preparation.pocket_detector import PocketDetector
        from src.docking.batch_docking import BatchDocking
        from src.analysis.score_parser import ScoreParser

        combined_sdf, label_map = self._build_labeled_sdf()
        print(
            f"Actives + decoys : {sum(1 for v in label_map.values() if v=='active')}"
            f" actives / {sum(1 for v in label_map.values() if v=='decoy')} decoys"
        )

        prepared_receptor, _ = ProteinPreparation(self.config).run()
        receptor = ProteinConverter(
            self.config, input_pdb=prepared_receptor
        ).run()

        standardized_sdf, _ = LigandStandardizer(self.config).run(combined_sdf)
        ligands = LigandPreparation(
            self.config, input_sdf=standardized_sdf
        ).run()

        docking_box = PocketDetector(self.config).run()

        docking_results = BatchDocking(
            self.config, receptor, ligands, docking_box
        ).run()
        parsed = ScoreParser(docking_results).run()

        metrics, rows = self.evaluate(parsed, label_map)
        self._write_reports(metrics, rows)

        print()
        print("Enrichment results")
        print("-" * 40)
        print(f"  Actives / decoys scored : "
              f"{metrics['n_active']} / {metrics['n_decoy']}")
        print(f"  ROC-AUC                 : {metrics['roc_auc']}")
        print(f"  BEDROC (alpha=20)       : {metrics['bedroc_alpha20']}")
        for key, value in metrics["enrichment_factor"].items():
            print(f"  {key:24}: {value}")
        print(f"  {metrics['interpretation']}")
        print(f"  Report: {self.report_file}")
        print("=" * 70)
        return metrics
