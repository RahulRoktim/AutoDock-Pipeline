"""
vina_scoring_rescorer.py

Rescore a docked pose with a DIFFERENT scoring function using the SAME AutoDock
Vina binary already configured for docking - no extra software to install.

AutoDock Vina >= 1.2 supports ``--score_only`` with ``--scoring vinardo`` (and
``vina``/``ad4``). Vinardo is a re-parameterised function, so scoring the docked
pose with it gives an independent second opinion for consensus ranking on any
platform (including Windows), with zero new dependencies.

Fails soft: if the binary is missing, is an older version without ``--scoring``,
or errors on a pose, ``score`` returns None and the scorer is simply skipped.
Output is already lower-is-better (kcal/mol).
"""

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from src.rescoring.base_rescorer import BaseRescorer


class VinaScoringRescorer(BaseRescorer):

    def __init__(self, executable=None, scoring="vinardo", timeout=120):
        self.executable = (
            str(executable) if executable else shutil.which("vina")
        )
        self.scoring = str(scoring)
        self.timeout = int(timeout)
        self.name = f"vina_{self.scoring}"
        #: reason the most recent score() returned None (for diagnostics)
        self.last_error = None

    def is_available(self) -> bool:
        return bool(self.executable) and Path(self.executable).exists()

    @staticmethod
    def parse_energy(text):
        """Parse the binding energy from Vina/smina --score_only output.

        Handles both Vina's 'Estimated Free Energy of Binding : X' and the
        'Affinity: X' style, returning the first value found.
        """
        for line in str(text).splitlines():
            lowered = line.strip().lower()
            if "estimated free energy of binding" in lowered:
                try:
                    return float(line.split(":", 1)[1].split()[0])
                except (IndexError, ValueError):
                    continue
            if lowered.startswith("affinity:"):
                try:
                    return float(line.split(":", 1)[1].split()[0])
                except (IndexError, ValueError):
                    continue
        return None

    @staticmethod
    def _extract_top_model(pose_path):
        """Write the first MODEL..ENDMDL block to a single-model temp PDBQT.

        Vina --score_only is defined on a single pose; a docked file holds many
        models. Returns (ligand_path, temp_path_to_cleanup). If the file has no
        MODEL records it is already single-model and is used as-is.
        """
        try:
            text = Path(pose_path).read_text(errors="ignore")
        except Exception:
            return str(pose_path), None
        if "MODEL" not in text:
            return str(pose_path), None

        block = []
        capturing = False
        for line in text.splitlines():
            if line.startswith("MODEL"):
                capturing = True
                block = []
                continue
            if line.startswith("ENDMDL"):
                break
            if capturing:
                block.append(line)
        if not block:
            return str(pose_path), None

        handle = tempfile.NamedTemporaryFile(
            "w", suffix=".pdbqt", delete=False, newline="\n"
        )
        handle.write("\n".join(block) + "\n")
        handle.close()
        return handle.name, handle.name

    @staticmethod
    def _autobox(ligand_path, padding=10.0, min_size=15.0):
        """Box enclosing the pose's own atoms (Vina --score_only requires a
        box with positive dimensions). Self-contained: the pose is by
        definition inside its own bounding box, so no external box is needed.
        """
        xs, ys, zs = [], [], []
        try:
            for line in Path(ligand_path).read_text(errors="ignore").splitlines():
                if line.startswith(("ATOM", "HETATM")):
                    try:
                        xs.append(float(line[30:38]))
                        ys.append(float(line[38:46]))
                        zs.append(float(line[46:54]))
                    except ValueError:
                        continue
        except Exception:
            return None
        if not xs:
            return None

        def axis(values):
            low, high = min(values), max(values)
            return (
                round((low + high) / 2.0, 3),
                round(max((high - low) + padding, min_size), 3),
            )

        cx, sx = axis(xs)
        cy, sy = axis(ys)
        cz, sz = axis(zs)
        return {
            "center_x": cx, "center_y": cy, "center_z": cz,
            "size_x": sx, "size_y": sy, "size_z": sz,
        }

    def score(self, receptor, pose, affinity=None):
        self.last_error = None
        if not self.is_available():
            self.last_error = "vina executable not found"
            return None

        ligand_path, temp_path = self._extract_top_model(pose)
        command = [
            self.executable,
            "--receptor", str(receptor),
            "--ligand", str(ligand_path),
            "--scoring", self.scoring,
            "--score_only",
        ]
        box = self._autobox(ligand_path)
        if box is not None:
            command += [
                "--center_x", str(box["center_x"]),
                "--center_y", str(box["center_y"]),
                "--center_z", str(box["center_z"]),
                "--size_x", str(box["size_x"]),
                "--size_y", str(box["size_y"]),
                "--size_z", str(box["size_z"]),
            ]
        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                timeout=self.timeout,
            )
        except Exception as error:
            self.last_error = f"{type(error).__name__}: {error}"
            return None
        finally:
            if temp_path:
                try:
                    os.unlink(temp_path)
                except OSError:
                    pass

        if result.returncode != 0:
            self.last_error = (
                (result.stderr.strip() or result.stdout.strip()
                 or "non-zero exit")[:300]
            )
            return None

        value = self.parse_energy(f"{result.stdout}\n{result.stderr}")
        if value is None:
            self.last_error = (
                "no 'Estimated Free Energy of Binding' line in Vina output"
            )
        return value
