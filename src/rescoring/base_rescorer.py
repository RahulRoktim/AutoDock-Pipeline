"""
base_rescorer.py

Abstract rescorer interface.

A rescorer assigns a score to an already-docked pose. The convention across the
whole rescoring layer is LOWER IS BETTER (kcal/mol-like), so consensus can treat
every column identically. Scorers whose native output is "higher is better"
(e.g. a CNN affinity) must negate internally.

Every rescorer must fail soft: ``is_available`` reports whether it can run at
all (e.g. its binary exists), and ``score`` returns None on any per-pose failure
rather than raising, so one bad pose never aborts a screen.
"""

from abc import ABC, abstractmethod


class BaseRescorer(ABC):

    #: short, stable identifier used as the score-column/rank name
    name = "base"

    @abstractmethod
    def is_available(self) -> bool:
        """True if this rescorer can run in the current environment."""

    @abstractmethod
    def score(self, receptor, pose, affinity=None):
        """Score one docked pose.

        Parameters
        ----------
        receptor : path-like
            Prepared receptor (e.g. PDBQT).
        pose : path-like
            Single docked pose file.
        affinity : float or None
            The primary Vina affinity already computed for this pose, provided
            so an identity/passthrough scorer needs no recomputation.

        Returns
        -------
        float or None
            Lower is better. None if scoring failed or is not applicable.
        """
