"""
ligand_efficiency.py

Calculates ligand efficiency metrics.
"""


class LigandEfficiency:

    def __init__(self, ranked_results):

        self.results = ranked_results

    @staticmethod
    def calculate_le(binding_energy, heavy_atoms):
        """Ligand efficiency: LE = -dG_bind / N_heavy (kcal/mol per heavy atom).

        Vina reports affinity as a negative binding free energy (more negative
        = stronger), so the sign is flipped here to report LE in its
        conventional positive form.
        """
        if heavy_atoms is None or heavy_atoms <= 0:
            return None

        return round(
            (-binding_energy) / heavy_atoms,
            3,
        )

    @staticmethod
    def calculate_lle(binding_energy, logp=None):

        if logp is None:
            return None

        return round(
            (-binding_energy) - logp,
            3,
        )

    def run(self):

        for result in self.results:

            affinity = result.get("affinity")

            heavy_atoms = result.get(
                "heavy_atoms"
            )

            logp = result.get(
                "logp"
            )

            molecular_weight = result.get(
                "molecular_weight"
            )

            result["ligand_efficiency"] = self.calculate_le(
                affinity,
                heavy_atoms,
            )

            result["lipophilic_ligand_efficiency"] = (
                self.calculate_lle(
                    affinity,
                    logp,
                )
            )

            if (
                affinity is not None
                and molecular_weight
            ):

                result["binding_efficiency_index"] = round(
                    (-affinity * 1000)
                    / molecular_weight,
                    3,
                )

            else:

                result["binding_efficiency_index"] = None

        return self.results