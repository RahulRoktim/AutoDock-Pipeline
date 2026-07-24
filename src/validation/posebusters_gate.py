"""
posebusters_gate.py

Physical-validity gate for docked poses, wrapping the PoseBusters checks
(bond lengths and angles, aromatic-ring flatness, internal steric clashes,
protein-ligand clashes, volume overlap, ...).

Why this exists
---------------
Search-based and especially deep-learning docking can produce poses with
excellent scores but physically impossible geometry. Filtering these before
scoring/consensus is what makes a downstream ML-docking option (e.g. DiffDock)
defensible to reviewers.

Graceful degradation
--------------------
PoseBusters (and its RDKit dependency) is optional. If it cannot be imported the
gate reports ``available=False`` and returns ``valid=None`` (undetermined), so
the pipeline continues unchanged. A per-pose exception also yields
``valid=None`` rather than raising: a validity check must never abort a screen.
Only an explicit ``valid=False`` means "physically invalid".
"""

import contextlib
import io
from pathlib import Path


class PoseBustersGate:

    def __init__(self, config_name="dock"):
        #: PoseBusters config: "dock" (with receptor), "redock", or "mol"
        self.config_name = config_name
        self._buster = None
        self._checked_import = False
        self._import_error = None

    def _load(self):
        """Import PoseBusters lazily; cache the buster or the import error."""
        if self._checked_import:
            return self._buster
        self._checked_import = True
        try:
            from posebusters import PoseBusters

            self._buster = PoseBusters(config=self.config_name)
        except Exception as error:  # ImportError or construction failure
            self._buster = None
            self._import_error = f"{type(error).__name__}: {error}"
        return self._buster

    def is_available(self) -> bool:
        return self._load() is not None

    def check(self, pose, receptor=None):
        """Validate a single docked pose.

        ``pose`` may be an RDKit Mol (preferred - PoseBusters cannot read PDBQT)
        or a path to an RDKit-readable file (SDF/MOL/PDB). ``receptor`` should be
        an RDKit-readable protein file (PDB), not PDBQT.

        Returns a dict:
            available : bool  - could the checker run at all
            valid     : bool or None  - True/False, or None if undetermined
            n_failed  : int or None
            checks    : dict[str, bool] or None
            reason    : str or None
        """
        buster = self._load()
        if buster is None:
            return {
                "available": False,
                "valid": None,
                "n_failed": None,
                "checks": None,
                "reason": (
                    self._import_error
                    or "PoseBusters is not installed"
                ),
            }

        # Accept either an RDKit Mol or a file path.
        if hasattr(pose, "GetNumAtoms"):
            mol_pred = [pose]
        else:
            pose_path = Path(pose)
            if not pose_path.exists():
                return {
                    "available": True,
                    "valid": None,
                    "n_failed": None,
                    "checks": None,
                    "reason": f"pose not found: {pose_path}",
                }
            mol_pred = [str(pose_path)]

        try:
            kwargs = {}
            if receptor is not None:
                kwargs["mol_cond"] = str(receptor)
            # PoseBusters/RDKit print parse chatter to stdout; keep it out of the
            # pipeline console.
            with contextlib.redirect_stdout(io.StringIO()), \
                    contextlib.redirect_stderr(io.StringIO()):
                frame = buster.bust(mol_pred, **kwargs)

            # PoseBusters returns a DataFrame of boolean check columns.
            bool_columns = [
                column
                for column in frame.columns
                if frame[column].dtype == bool
            ]
            checks = {
                column: bool(frame[column].iloc[0])
                for column in bool_columns
            }
            n_failed = sum(1 for passed in checks.values() if not passed)
            return {
                "available": True,
                "valid": (n_failed == 0),
                "n_failed": n_failed,
                "checks": checks,
                "reason": None,
            }
        except Exception as error:
            # Undetermined (e.g. PDBQT the RDKit reader could not parse) -
            # record, do not drop, do not crash.
            return {
                "available": True,
                "valid": None,
                "n_failed": None,
                "checks": None,
                "reason": f"{type(error).__name__}: {error}",
            }
