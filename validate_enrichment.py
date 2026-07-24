#!/usr/bin/env python3
"""
validate_enrichment.py

Standalone retrospective enrichment validation. Docks a labelled set of known
actives and decoys through the same receptor/box/protocol as the screen, then
reports ROC-AUC, EF (1/5/10%) and BEDROC - the evidence that the docking score
actually separates binders from non-binders.

Usage
-----
1. Put your inputs anywhere and point the config at them, in config/config.yaml:

    enrichment:
      actives: data/enrichment/actives.smi   # SDF or 'SMILES name' per line
      decoys:  data/enrichment/decoys.smi

   Actives: known binders (e.g. ChEMBL, IC50/Ki below a threshold).
   Decoys:  property-matched presumed-inactives (e.g. DUD-E, DeepCoy, ZINC).

2. Run:

    python validate_enrichment.py

Outputs output/reports/enrichment/enrichment_report.json and
enrichment_scores.csv. Deterministic: the same inputs give the same numbers.
"""

import sys

from src.core.config_loader import ConfigLoader
from src.validation.enrichment_validator import EnrichmentValidator


def main():
    config = ConfigLoader("config").get()
    enrichment_cfg = config.get("enrichment", {}) or {}
    if not enrichment_cfg.get("actives") or not enrichment_cfg.get("decoys"):
        print(
            "Enrichment inputs are not configured.\n\n"
            "Add to config/config.yaml:\n"
            "  enrichment:\n"
            "    actives: data/enrichment/actives.smi\n"
            "    decoys:  data/enrichment/decoys.smi\n\n"
            "actives = known binders; decoys = property-matched inactives."
        )
        return 1

    EnrichmentValidator(config).run()
    return 0


if __name__ == "__main__":
    sys.exit(main())
