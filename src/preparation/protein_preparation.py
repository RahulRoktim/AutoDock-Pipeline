"""
protein_preparation.py

Real receptor preparation (audit findings 3.1 receptor-side and 3.3).

Previously this module only *summarized* the input structure - it did no actual
preparation despite its name, and the ``remove_water`` config flag was inert.
It now performs:

1. pKa-aware protonation at physiological pH using PDB2PQR + PROPKA, so
   ionizable residues (Asp/Glu/His/Lys/Cys/...) get physically sensible
   charge states instead of Meeko's geometry-only hydrogens.
2. Optional water removal (wires the previously-decorative ``remove_water``).
3. Structural QC - backbone gaps (missing residues/loops), unknown/hetero
   residues and missing-atom warnings are parsed from PDB2PQR and recorded.

Design: protonation is optional and *degrades gracefully*. If PDB2PQR is not
installed, or fails on a pathological structure, the raw receptor is passed
through unchanged with a clear status in the QC report rather than crashing the
run. This keeps the module honest (it never silently claims a preparation it
did not perform) while keeping the pipeline runnable.

The prepared PDB is handed to ``ProteinConverter`` (Meeko) for PDBQT conversion.
"""

from pathlib import Path
import json
import subprocess
import sys

from Bio.PDB import PDBParser


class ProteinPreparation:
    """Protonate + QC a receptor PDB, returning a docking-ready structure."""

    def __init__(self, config):
        self.config = config

        protein_cfg = config.get("protein", {}) or {}
        self.remove_water = bool(protein_cfg.get("remove_water", True))

        protonation_cfg = protein_cfg.get("protonation", {}) or {}
        self.protonate_enabled = bool(protonation_cfg.get("enabled", True))
        self.ph = float(protonation_cfg.get("ph", 7.4))
        self.forcefield = str(protonation_cfg.get("forcefield", "AMBER"))

        self.input_pdb = Path(config["paths"]["protein"])

        prepared_dir = (config.get("paths", {}) or {}).get(
            "prepared", "output/prepared"
        )
        self.output_dir = Path(prepared_dir)
        self.output_pdb = self.output_dir / "receptor_prepared.pdb"
        self.output_pqr = self.output_dir / "receptor.pqr"
        self.qc_file = self.output_dir / "receptor_preparation_qc.json"

    # -- pure, unit-testable helpers --------------------------------------

    def build_pdb2pqr_command(self, input_pdb, output_pdb, output_pqr):
        """Return the PDB2PQR argv. Pure -> unit-testable."""
        command = [
            sys.executable, "-m", "pdb2pqr",
            f"--ff={self.forcefield}",
            "--titration-state-method", "propka",
            "--with-ph", str(self.ph),
            "--keep-chain",
            "--pdb-output", str(output_pdb),
        ]
        if self.remove_water:
            command.append("--drop-water")
        command += [str(input_pdb), str(output_pqr)]
        return command

    @staticmethod
    def parse_qc(log_text):
        """Extract structural QC signals from PDB2PQR log output."""
        backbone_gaps = []
        unknown_residues = []
        missing_atom_lines = 0

        for line in log_text.splitlines():
            if "Gap in backbone detected" in line:
                backbone_gaps.append(
                    line.split("detected", 1)[1].strip(" :!.")
                )
            elif "Unable to find amino or nucleic acid definition" in line:
                token = line.split("for", 1)[1].strip()
                if token:
                    unknown_residues.append(token.split()[0].strip(".:!"))
            elif "missing lines" in line.lower():
                for token in line.split():
                    if token.isdigit():
                        missing_atom_lines = max(missing_atom_lines, int(token))

        return {
            "backbone_gaps": backbone_gaps,
            "unknown_residues": sorted(set(unknown_residues)),
            "missing_atom_lines": missing_atom_lines,
        }

    def _structure_summary(self, pdb_path):
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("receptor", str(pdb_path))
        residues = list(structure.get_residues())
        return {
            "atoms": sum(1 for _ in structure.get_atoms()),
            "residues": len(residues),
            "chains": len(list(structure.get_chains())),
            "water": sum(
                1 for r in residues if r.get_resname() in ("HOH", "WAT")
            ),
            "hetero": sum(
                1 for r in residues if r.id[0].strip() not in ("", "W")
            ),
        }

    def _pdb2pqr_available(self):
        try:
            subprocess.run(
                [sys.executable, "-m", "pdb2pqr", "--help"],
                capture_output=True, check=False, timeout=120,
            )
            return True
        except Exception:
            return False

    def _write_qc(self, report):
        self.output_dir.mkdir(parents=True, exist_ok=True)
        with self.qc_file.open("w", encoding="utf-8") as handle:
            json.dump(report, handle, indent=4)

    # -- driver ------------------------------------------------------------

    def run(self):
        """Prepare the receptor. Returns ``(prepared_pdb_path, qc_report)``."""
        self.output_dir.mkdir(parents=True, exist_ok=True)

        if not self.input_pdb.exists():
            raise FileNotFoundError(
                f"Protein file not found: {self.input_pdb}"
            )

        report = {
            "input_receptor": str(self.input_pdb),
            "raw_summary": self._structure_summary(self.input_pdb),
            "protonation": {"ph": self.ph, "forcefield": self.forcefield},
        }

        if not self.protonate_enabled:
            report["protonation"]["status"] = "DISABLED"
            self._write_qc(report)
            return self.input_pdb, report

        if not self._pdb2pqr_available():
            report["protonation"]["status"] = "SKIPPED_PDB2PQR_UNAVAILABLE"
            report["protonation"]["note"] = (
                "Install pdb2pqr for pKa-aware protonation. Proceeding with the "
                "raw structure (Meeko will add geometry-only hydrogens)."
            )
            self._write_qc(report)
            return self.input_pdb, report

        command = self.build_pdb2pqr_command(
            self.input_pdb, self.output_pdb, self.output_pqr
        )
        result = subprocess.run(command, capture_output=True, text=True)
        log_text = f"{result.stdout}\n{result.stderr}"

        report["protonation"].update(self.parse_qc(log_text))
        report["protonation"]["returncode"] = result.returncode
        report["pdb2pqr_command"] = command

        if result.returncode != 0 or not self.output_pdb.exists():
            report["protonation"]["status"] = "FAILED_FALLBACK_TO_RAW"
            self._write_qc(report)
            return self.input_pdb, report

        report["protonation"]["status"] = "PREPARED"
        report["prepared_receptor"] = str(self.output_pdb)
        report["prepared_summary"] = self._structure_summary(self.output_pdb)
        self._write_qc(report)
        return self.output_pdb, report
