"""
smina_rescorer.py

Rescore a docked pose with smina (a Vina fork) using an alternate scoring
function such as Vinardo. Runs the external ``smina`` binary in a subprocess
with ``--score_only`` (no re-docking), so it is isolated from the core Python
environment. Auto-skips (is_available -> False) when no binary is configured or
found. Never raises on a per-pose failure; returns None instead.

Output convention: smina "Affinity: X (kcal/mol)" is already lower-is-better.
"""

import shutil
import subprocess
from pathlib import Path

from src.rescoring.base_rescorer import BaseRescorer


class SminaRescorer(BaseRescorer):

    def __init__(self, executable=None, scoring="vinardo", timeout=120):
        # Fall back to PATH so a conda-installed smina is auto-detected with no
        # config edit.
        self.executable = (
            str(executable) if executable else shutil.which("smina")
        )
        self.scoring = str(scoring) if scoring else None
        self.timeout = int(timeout)
        self.name = (
            f"smina_{self.scoring}" if self.scoring else "smina"
        )

    def is_available(self) -> bool:
        return bool(self.executable) and Path(self.executable).exists()

    @staticmethod
    def parse_affinity(text):
        """First 'Affinity: <number>' value (the top-ranked pose)."""
        for line in str(text).splitlines():
            stripped = line.strip()
            if stripped.lower().startswith("affinity:"):
                try:
                    return float(stripped.split(":", 1)[1].split()[0])
                except (IndexError, ValueError):
                    continue
        return None

    def score(self, receptor, pose, affinity=None):
        if not self.is_available():
            return None
        command = [
            self.executable,
            "--receptor", str(receptor),
            "--ligand", str(pose),
            "--score_only",
        ]
        if self.scoring:
            command += ["--scoring", self.scoring]
        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=self.timeout,
            )
        except Exception:
            return None
        if result.returncode != 0:
            return None
        return self.parse_affinity(
            f"{result.stdout}\n{result.stderr}"
        )
