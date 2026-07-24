"""
rescoring_manager.py

Orchestrates the additive rescoring + consensus layer:

    docked poses (Vina ranking, unchanged)
        -> optional PoseBusters physical-validity check per pose
        -> each available rescorer scores each pose (Vina always; smina/gnina if
           their binaries are configured and present)
        -> ConsensusRanker aggregates the score columns
        -> consensus_report.csv

This never mutates the primary ranked_results and is wrapped by the caller so
any failure is non-fatal. If only the Vina scorer is available the consensus is
identical to the Vina ranking (a safe no-op) and the report is still written,
so turning the layer on can never degrade or break an existing run.
"""

import csv
from pathlib import Path

from src.rescoring.consensus import ConsensusRanker
from src.rescoring.vina_rescorer import VinaRescorer
from src.rescoring.vina_scoring_rescorer import VinaScoringRescorer
from src.rescoring.smina_rescorer import SminaRescorer
from src.rescoring.gnina_rescorer import GninaRescorer
from src.validation.posebusters_gate import PoseBustersGate


class RescoringManager:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        self.cfg = (self.config.get("rescoring", {}) or {})
        self.methods = [
            str(m).lower() for m in self.cfg.get("methods", ["vina", "smina", "gnina"])
        ]
        self.consensus_method = self.cfg.get("consensus", "ecr")
        self.sigma_fraction = float(self.cfg.get("sigma_fraction", 0.1))
        self.drop_invalid = bool(self.cfg.get("drop_invalid", False))
        self.use_posebusters = bool(self.cfg.get("posebusters", True))

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        reports_dir = Path(reports)
        if not reports_dir.is_absolute():
            reports_dir = self.project_root / reports_dir
        self.report_file = reports_dir / "consensus_report.csv"
        reports_dir.mkdir(parents=True, exist_ok=True)

        self.rescorers = self._build_rescorers()
        self.gate = PoseBustersGate() if self.use_posebusters else None

    def _build_rescorers(self):
        tools = self.config.get("tools", {}) or {}
        rescorers = [VinaRescorer()]  # always available

        # Zero-install second opinion: rescore with a different function
        # (Vinardo) using the SAME vina.exe already configured for docking.
        # Requires AutoDock Vina >= 1.2; auto-skips otherwise.
        if "vinardo" in self.methods:
            vinardo = VinaScoringRescorer(
                executable=(tools.get("vina", {}) or {}).get("executable"),
                scoring=self.cfg.get("vinardo_scoring", "vinardo"),
            )
            if vinardo.is_available():
                rescorers.append(vinardo)

        if "smina" in self.methods:
            smina = SminaRescorer(
                executable=(tools.get("smina", {}) or {}).get("executable"),
                scoring=self.cfg.get("smina_scoring", "vinardo"),
            )
            if smina.is_available():
                rescorers.append(smina)

        if "gnina" in self.methods:
            gnina = GninaRescorer(
                executable=(tools.get("gnina", {}) or {}).get("executable"),
                metric=self.cfg.get("gnina_metric", "cnnaffinity"),
                cnn_scoring=self.cfg.get("gnina_cnn_scoring", "rescore"),
            )
            if gnina.is_available():
                rescorers.append(gnina)

        return rescorers

    def _resolve_pose(self, entry):
        pose = entry.get("pose") or entry.get("pose_file") or entry.get("Pose")
        if not pose:
            return None
        pose = Path(pose)
        if not pose.is_absolute():
            pose = self.project_root / pose
        return pose

    def _receptor_pdb_for_validity(self, receptor):
        """An RDKit-readable protein PDB for PoseBusters (not the .pdbqt).

        Prefers the ligand-free protein PDB written during preparation, then the
        prepared receptor, then the configured input protein.
        """
        receptor = Path(receptor)
        candidates = [
            receptor.parent / "receptor_protein_only.pdb",
            self.project_root / "output" / "prepared" / "receptor_prepared.pdb",
        ]
        protein = (self.config.get("paths", {}) or {}).get("protein")
        if protein:
            protein_path = Path(protein)
            if not protein_path.is_absolute():
                protein_path = self.project_root / protein_path
            candidates.append(protein_path)
        for candidate in candidates:
            if candidate.exists():
                return candidate
        return None

    @staticmethod
    def _pose_to_mol(pose):
        """Reconstruct an RDKit Mol from a docked PDBQT pose via Meeko.

        PoseBusters cannot read PDBQT; the top model is converted to an RDKit
        Mol (with 3D coordinates). Returns None on any failure.
        """
        try:
            from meeko import PDBQTMolecule, RDKitMolCreate

            pdbqt = PDBQTMolecule.from_file(str(pose), skip_typing=True)
            mols = [
                mol
                for mol in RDKitMolCreate.from_pdbqt_mol(pdbqt)
                if mol is not None
            ]
            return mols[0] if mols else None
        except Exception:
            return None

    def run(self, ranked_results, receptor):
        """Score, (optionally) validity-check, and consensus-rank all poses.

        Returns a summary dict; also writes consensus_report.csv. Does not
        modify ``ranked_results``.
        """
        print()
        print("=" * 60)
        print("Consensus Rescoring")
        print("=" * 60)

        rescorer_names = [r.name for r in self.rescorers]
        print("Active scorers   : " + ", ".join(rescorer_names))
        print(
            "PoseBusters gate : "
            + (
                "available"
                if (self.gate and self.gate.is_available())
                else "unavailable (skipped)"
            )
        )

        receptor_pdb = (
            self._receptor_pdb_for_validity(receptor)
            if self.gate is not None
            else None
        )

        entries = []
        for source in ranked_results:
            pose = self._resolve_pose(source)
            affinity = source.get("affinity")
            row = {
                "ligand": source.get("ligand", "Unknown"),
                "affinity": affinity,
                "pose": str(pose) if pose else "",
            }

            for rescorer in self.rescorers:
                try:
                    row[rescorer.name] = rescorer.score(
                        receptor, pose, affinity=affinity
                    )
                except Exception:
                    row[rescorer.name] = None

            row["posebusters_valid"] = None
            row["posebusters_reason"] = None
            if self.gate is not None and pose is not None:
                mol = self._pose_to_mol(pose)
                verdict = self.gate.check(
                    mol if mol is not None else pose,
                    receptor_pdb,
                )
                row["posebusters_valid"] = verdict["valid"]
                row["posebusters_reason"] = verdict["reason"]

            entries.append(row)

        # Diagnostic: a scorer that produced nothing is auto-excluded from the
        # consensus, but say so (and why) instead of leaving a silent blank.
        for rescorer in self.rescorers:
            if rescorer.name == "vina":
                continue
            produced = sum(
                1 for entry in entries if entry.get(rescorer.name) is not None
            )
            if produced == 0:
                reason = getattr(rescorer, "last_error", None)
                print(
                    f"NOTE: scorer '{rescorer.name}' produced no scores"
                    + (f" (reason: {reason})" if reason else "")
                    + " - excluded from consensus."
                )

        score_keys = rescorer_names

        if self.drop_invalid:
            valid = [e for e in entries if e.get("posebusters_valid") is not False]
            invalid = [e for e in entries if e.get("posebusters_valid") is False]
        else:
            valid, invalid = entries, []

        ranked = ConsensusRanker(
            method=self.consensus_method,
            sigma_fraction=self.sigma_fraction,
        ).rank(valid, score_keys)

        for entry in invalid:
            entry["consensus_rank"] = None
            entry["consensus_score"] = None

        all_rows = ranked + invalid
        self._write_report(all_rows, score_keys)

        n_valid = sum(1 for e in entries if e.get("posebusters_valid") is True)
        n_invalid = sum(1 for e in entries if e.get("posebusters_valid") is False)

        n_undetermined = len(entries) - n_valid - n_invalid

        print(f"Ligands rescored : {len(entries)}")
        if self.gate is not None and self.gate.is_available():
            print(
                f"Physically valid : {n_valid}  |  invalid: {n_invalid}"
                f"  |  undetermined: {n_undetermined}"
            )
        print(f"Consensus report : {self.report_file}")
        print("=" * 60)

        return {
            "report": str(self.report_file),
            "scorers": rescorer_names,
            "consensus_method": self.consensus_method,
            "ranked": ranked,
            "n_ligands": len(entries),
            "n_valid": n_valid,
            "n_invalid": n_invalid,
            "posebusters_available": bool(
                self.gate and self.gate.is_available()
            ),
        }

    def _write_report(self, rows, score_keys):
        rank_keys = [f"rank_{k}" for k in score_keys]
        fieldnames = (
            ["consensus_rank", "ligand", "affinity"]
            + score_keys
            + rank_keys
            + ["consensus_score", "consensus_method",
               "posebusters_valid", "posebusters_reason", "pose"]
        )
        with self.report_file.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=fieldnames, extrasaction="ignore"
            )
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
