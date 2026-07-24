"""
gnina_rescorer.py

Rescore a docked pose with gnina's CNN scoring. Runs the external ``gnina``
binary with ``--score_only`` in a subprocess (isolated from the core env; GPU
used automatically if present). Auto-skips when no binary is configured/found,
and returns None on any per-pose failure rather than raising.

gnina emits several metrics; the default ``cnnaffinity`` is a pKd-like value
where HIGHER means a stronger predicted binder. To honour the layer-wide
"lower is better" convention it is negated. Plain ``affinity`` (the Vina/AD4
term) is already lower-is-better and is passed through unchanged.
"""

import shutil
import subprocess
from pathlib import Path

from src.rescoring.base_rescorer import BaseRescorer


class GninaRescorer(BaseRescorer):

    #: metrics whose native orientation is "higher is better"
    _HIGHER_IS_BETTER = {"cnnaffinity", "cnnscore"}

    def __init__(
        self,
        executable=None,
        metric="cnnaffinity",
        cnn_scoring="rescore",
        timeout=300,
    ):
        # Fall back to PATH so a conda-installed gnina is auto-detected with no
        # config edit.
        self.executable = (
            str(executable) if executable else shutil.which("gnina")
        )
        self.metric = str(metric).lower()
        self.cnn_scoring = str(cnn_scoring) if cnn_scoring else None
        self.timeout = int(timeout)
        self.name = f"gnina_{self.metric}"

    def is_available(self) -> bool:
        return bool(self.executable) and Path(self.executable).exists()

    @staticmethod
    def parse_metric(text, metric):
        """First '<metric>: <number>' value (the top-ranked pose)."""
        prefix = f"{metric.lower()}:"
        for line in str(text).splitlines():
            stripped = line.strip().lower()
            if stripped.startswith(prefix):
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
        if self.cnn_scoring:
            command += ["--cnn_scoring", self.cnn_scoring]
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

        raw = self.parse_metric(
            f"{result.stdout}\n{result.stderr}", self.metric
        )
        if raw is None:
            return None
        # Normalise to "lower is better".
        return -raw if self.metric in self._HIGHER_IS_BETTER else raw
