"""
excel_report.py

Generates a structured scientific Excel workbook containing:

- Docking Results
- Interaction Analysis
- Ligand Efficiency
- Statistics
- Metadata
"""

from pathlib import Path

import pandas as pd

from openpyxl import load_workbook
from openpyxl.styles import (
    Font,
    PatternFill,
    Alignment,
    Border,
    Side,
)


class ExcelReport:

    def __init__(
        self,
        ranked_results,
        statistics,
        ligand_efficiency,
        interactions,
        config,
    ):

        self.results = ranked_results
        self.statistics = statistics
        self.ligand_efficiency = ligand_efficiency
        self.interactions = interactions
        self.config = config

        self.output = (
            Path(
                config["paths"]["reports"]
            )
            / "Docking_Report.xlsx"
        )

        self.output.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.header_fill = PatternFill(
            fill_type="solid",
            fgColor="17365D",
        )

        self.header_font = Font(
            bold=True,
            color="FFFFFF",
        )

        self.section_fill = PatternFill(
            fill_type="solid",
            fgColor="D9EAF7",
        )

        self.thin_border = Border(
            left=Side(
                style="thin",
                color="B7C9D6",
            ),
            right=Side(
                style="thin",
                color="B7C9D6",
            ),
            top=Side(
                style="thin",
                color="B7C9D6",
            ),
            bottom=Side(
                style="thin",
                color="B7C9D6",
            ),
        )

    @staticmethod
    def ligand_name(result):

        ligand = str(
            result.get(
                "ligand",
                result.get(
                    "pose_analyzed",
                    "Unknown",
                ),
            )
        )

        ligand = Path(
            ligand
        ).stem

        ligand = ligand.replace(
            "_pose",
            "",
        )

        return ligand

    def style_sheet(
        self,
        worksheet,
    ):

        worksheet.freeze_panes = "A2"

        worksheet.auto_filter.ref = (
            worksheet.dimensions
        )

        for cell in worksheet[1]:

            cell.font = self.header_font

            cell.fill = self.header_fill

            cell.alignment = Alignment(
                horizontal="center",
                vertical="center",
            )

            cell.border = self.thin_border

        for row in worksheet.iter_rows(
            min_row=2
        ):

            for cell in row:

                cell.border = self.thin_border

                cell.alignment = Alignment(
                    vertical="center",
                )

        for column_cells in (
            worksheet.columns
        ):

            maximum_length = 0

            column_letter = (
                column_cells[0]
                .column_letter
            )

            for cell in column_cells:

                try:

                    value_length = len(
                        str(
                            cell.value
                            if cell.value
                            is not None
                            else ""
                        )
                    )

                    maximum_length = max(
                        maximum_length,
                        value_length,
                    )

                except Exception:

                    continue

            worksheet.column_dimensions[
                column_letter
            ].width = min(
                maximum_length + 3,
                50,
            )

    def docking_dataframe(self):

        rows = []

        for result in self.results:

            rows.append(
                {
                    "Rank":
                        result.get(
                            "rank",
                            "",
                        ),
                    "Ligand":
                        self.ligand_name(
                            result
                        ),
                    "Affinity (kcal/mol)":
                        result.get(
                            "affinity",
                            "",
                        ),
                    "Pose":
                        result.get(
                            "pose",
                            result.get(
                                "pose_file",
                                "",
                            ),
                        ),
                }
            )

        return pd.DataFrame(
            rows
        )

    def interaction_dataframe(self):

        rows = []

        for result in self.interactions:

            rows.append(
                {
                    "Rank":
                        result.get(
                            "rank",
                            "",
                        ),
                    "Ligand":
                        self.ligand_name(
                            result
                        ),
                    "Affinity (kcal/mol)":
                        result.get(
                            "affinity",
                            "",
                        ),
                    "Hydrogen Bonds":
                        result.get(
                            "hydrogen_bonds",
                            0,
                        ),
                    "Hydrophobic Contacts":
                        result.get(
                            "hydrophobic_contacts",
                            0,
                        ),
                    "Pi-Pi Stacking":
                        result.get(
                            "pi_pi_stacking",
                            0,
                        ),
                    "Pi-Cation":
                        result.get(
                            "pi_cation",
                            0,
                        ),
                    "Salt Bridges":
                        result.get(
                            "salt_bridges",
                            0,
                        ),
                    "Metal Complexes":
                        result.get(
                            "metal_complexes",
                            0,
                        ),
                    "Halogen Bonds":
                        result.get(
                            "halogen_bonds",
                            0,
                        ),
                    "Total Interactions":
                        result.get(
                            "interaction_score",
                            0,
                        ),
                    "Binding Residues":
                        "; ".join(
                            result.get(
                                "binding_residues",
                                [],
                            )
                        ),
                    "Pose Analyzed":
                        result.get(
                            "pose_analyzed",
                            "",
                        ),
                    "Status":
                        result.get(
                            "status",
                            "",
                        ),
                }
            )

        return pd.DataFrame(
            rows
        )

    def ligand_efficiency_dataframe(
        self,
    ):

        if isinstance(
            self.ligand_efficiency,
            list,
        ):

            return pd.DataFrame(
                self.ligand_efficiency
            )

        if isinstance(
            self.ligand_efficiency,
            dict,
        ):

            rows = []

            for key, value in (
                self.ligand_efficiency.items()
            ):

                if isinstance(
                    value,
                    dict,
                ):

                    row = {
                        "Ligand": key,
                        **value,
                    }

                else:

                    row = {
                        "Ligand": key,
                        "Ligand Efficiency":
                            value,
                    }

                rows.append(
                    row
                )

            return pd.DataFrame(
                rows
            )

        raise RuntimeError(
            "Unsupported ligand efficiency "
            "data structure: "
            f"{type(self.ligand_efficiency)}"
        )

    def write_statistics(
        self,
        workbook,
    ):

        worksheet = (
            workbook.create_sheet(
                "Statistics"
            )
        )

        worksheet.append(
            [
                "Statistic",
                "Value",
            ]
        )

        for key, value in (
            self.statistics.items()
        ):

            worksheet.append(
                [
                    key,
                    value,
                ]
            )

        self.style_sheet(
            worksheet
        )

    def write_metadata(
        self,
        workbook,
    ):

        worksheet = (
            workbook.create_sheet(
                "Metadata"
            )
        )

        project = self.config.get(
            "project",
            {}
        )

        docking = self.config.get(
            "docking",
            {}
        )

        metadata = [
            [
                "Property",
                "Value",
            ],
            [
                "Project",
                project.get(
                    "name",
                    "AutoDock Pipeline",
                ),
            ],
            [
                "Version",
                project.get(
                    "version",
                    "",
                ),
            ],
            [
                "Docking Engine",
                docking.get(
                    "engine",
                    "AutoDock Vina",
                ),
            ],
            [
                "Interaction Engine",
                "ProLIF",
            ],
            [
                "Interaction Source",
                "Vina docked poses",
            ],
            [
                "Total Docked Ligands",
                len(
                    self.results
                ),
            ],
            [
                "Interaction Analyses",
                len(
                    self.interactions
                ),
            ],
        ]

        for row in metadata:

            worksheet.append(
                row
            )

        self.style_sheet(
            worksheet
        )

    def generate(self):

        if not self.results:

            raise RuntimeError(
                "No docking results provided "
                "to ExcelReport."
            )

        if not self.interactions:

            raise RuntimeError(
                "No interaction results "
                "provided to ExcelReport."
            )

        docking_dataframe = (
            self.docking_dataframe()
        )

        interaction_dataframe = (
            self.interaction_dataframe()
        )

        ligand_efficiency_dataframe = (
            self
            .ligand_efficiency_dataframe()
        )

        with pd.ExcelWriter(
            self.output,
            engine="openpyxl",
        ) as writer:

            docking_dataframe.to_excel(
                writer,
                sheet_name="Docking Results",
                index=False,
            )

            interaction_dataframe.to_excel(
                writer,
                sheet_name="Interaction Analysis",
                index=False,
            )

            ligand_efficiency_dataframe.to_excel(
                writer,
                sheet_name="Ligand Efficiency",
                index=False,
            )

        workbook = load_workbook(
            self.output
        )

        self.style_sheet(
            workbook[
                "Docking Results"
            ]
        )

        self.style_sheet(
            workbook[
                "Interaction Analysis"
            ]
        )

        self.style_sheet(
            workbook[
                "Ligand Efficiency"
            ]
        )

        self.write_statistics(
            workbook
        )

        self.write_metadata(
            workbook
        )

        workbook.save(
            self.output
        )

        print()
        print("=" * 60)
        print(
            "Excel Scientific Report Generated"
        )
        print("=" * 60)
        print(
            self.output
        )
        print()

        return self.output