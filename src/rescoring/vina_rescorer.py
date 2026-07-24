"""
vina_rescorer.py

Identity rescorer: surfaces the AutoDock Vina affinity already computed during
docking as a consensus column. Always available and never recomputes anything,
so consensus always has at least the primary Vina score to work with.
"""

from src.rescoring.base_rescorer import BaseRescorer


class VinaRescorer(BaseRescorer):

    name = "vina"

    def is_available(self) -> bool:
        return True

    def score(self, receptor, pose, affinity=None):
        # The Vina affinity is already "lower is better".
        if affinity is None:
            return None
        try:
            return float(affinity)
        except (TypeError, ValueError):
            return None
