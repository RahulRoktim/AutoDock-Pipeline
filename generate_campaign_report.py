#!/usr/bin/env python3
"""
generate_campaign_report.py

Regenerate the single interpreted campaign PDF from the existing outputs of a
run - without re-docking. Merges the ranking, consensus, ADMET, interaction and
validation reports, interprets them (MD-readiness tiers, greasy/alert/pose
flags, best-candidate rationale, validation meaning, pocket caveats), and writes
output/reports/Campaign_Report.pdf.

    python generate_campaign_report.py
"""

import sys

from src.core.config_loader import ConfigLoader
from src.reporting.campaign_report import CampaignReport


def main():
    config = ConfigLoader("config").get()
    output = CampaignReport(config).generate()
    if not output:
        print("No result data found - run the pipeline first.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
