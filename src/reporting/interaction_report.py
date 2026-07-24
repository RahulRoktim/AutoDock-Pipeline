"""
interaction_report.py

Generates research-ready interaction outputs:
- Interaction CSV
- Publication SVG figures
- High-resolution PNG figures
- PDF interaction report
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    SimpleDocTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
    PageBreak,
    Image,
)


class InteractionReport:

    INTERACTION_FIELDS = [
        (
            "Hydrogen Bonds",
            "hydrogen_bonds",
        ),
        (
            "Hydrophobic Contacts",
            "hydrophobic_contacts",
        ),
        (
            "Pi-Pi Stacking",
            "pi_pi_stacking",
        ),
        (
            "Pi-Cation",
            "pi_cation",
        ),
        (
            "Salt Bridges",
            "salt_bridges",
        ),
        (
            "Metal Complexes",
            "metal_complexes",
        ),
        (
            "Halogen Bonds",
            "halogen_bonds",
        ),
    ]

    def __init__(
        self,
        interactions,
        config,
    ):

        self.interactions = interactions
        self.config = config

        self.reports_dir = Path(
            config["paths"]["reports"]
        )

        self.figures_dir = (
            Path(
                config["paths"]["figures"]
            )
            / "interactions"
        )

        self.reports_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.figures_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.csv_output = (
            self.reports_dir
            / "interaction_results.csv"
        )

        self.pdf_output = (
            self.reports_dir
            / "Interaction_Report.pdf"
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

    @staticmethod
    def _is_measured(result):
        """True when interactions were actually computed for this pose.

        ANALYSIS_FAILED means the ProLIF/MDAnalysis worker crashed, so the
        interaction counts are UNKNOWN, not zero (diagnostic fix C).
        """
        return (
            result.get("interactions_measured", True)
            and result.get("status") != "ANALYSIS_FAILED"
        )

    @staticmethod
    def _cell(result, field, measured):
        """Interaction cell value, or 'NA' when the analysis did not run."""
        return result.get(field, "") if measured else "NA"

    def validate(self):

        if not self.interactions:

            raise RuntimeError(
                "No interaction results "
                "were provided to "
                "InteractionReport."
            )

        required_fields = [
            "hydrogen_bonds",
            "hydrophobic_contacts",
            "pi_pi_stacking",
            "pi_cation",
            "salt_bridges",
            "metal_complexes",
            "halogen_bonds",
            "binding_residues",
            "interaction_score",
        ]

        failures = []

        for result in self.interactions:

            ligand = self.ligand_name(
                result
            )

            missing = [
                field
                for field in required_fields
                if field not in result
            ]

            if missing:

                failures.append(
                    f"{ligand}: missing "
                    + ", ".join(missing)
                )

        if failures:

            raise RuntimeError(
                "Invalid interaction data:\n"
                + "\n".join(failures)
            )

    def generate_csv(self):

        fieldnames = [
            "rank",
            "ligand",
            "affinity_kcal_mol",
            "hydrogen_bonds",
            "hydrophobic_contacts",
            "pi_pi_stacking",
            "pi_cation",
            "salt_bridges",
            "metal_complexes",
            "halogen_bonds",
            "total_interactions",
            "binding_residues",
            "pose_analyzed",
            "status",
        ]

        with open(
            self.csv_output,
            "w",
            newline="",
            encoding="utf-8",
        ) as file:

            writer = csv.DictWriter(
                file,
                fieldnames=fieldnames,
            )

            writer.writeheader()

            for result in self.interactions:

                measured = self._is_measured(result)

                writer.writerow(
                    {
                        "rank":
                            result.get(
                                "rank",
                                "",
                            ),
                        "ligand":
                            self.ligand_name(
                                result
                            ),
                        "affinity_kcal_mol":
                            result.get(
                                "affinity",
                                "",
                            ),
                        "hydrogen_bonds":
                            self._cell(
                                result,
                                "hydrogen_bonds",
                                measured,
                            ),
                        "hydrophobic_contacts":
                            self._cell(
                                result,
                                "hydrophobic_contacts",
                                measured,
                            ),
                        "pi_pi_stacking":
                            self._cell(
                                result,
                                "pi_pi_stacking",
                                measured,
                            ),
                        "pi_cation":
                            self._cell(
                                result,
                                "pi_cation",
                                measured,
                            ),
                        "salt_bridges":
                            self._cell(
                                result,
                                "salt_bridges",
                                measured,
                            ),
                        "metal_complexes":
                            self._cell(
                                result,
                                "metal_complexes",
                                measured,
                            ),
                        "halogen_bonds":
                            self._cell(
                                result,
                                "halogen_bonds",
                                measured,
                            ),
                        "total_interactions":
                            (
                                result.get(
                                    "interaction_score",
                                    "",
                                )
                                if measured
                                else "NA"
                            ),
                        "binding_residues":
                            "; ".join(
                                result.get(
                                    "binding_residues",
                                    [],
                                )
                            ),
                        "pose_analyzed":
                            result.get(
                                "pose_analyzed",
                                "",
                            ),
                        "status":
                            result.get(
                                "status",
                                "",
                            ),
                    }
                )

        return self.csv_output

    def generate_figure(
        self,
        result,
    ):

        ligand = self.ligand_name(
            result
        )

        labels = []

        values = []

        for label, field in (
            self.INTERACTION_FIELDS
        ):

            labels.append(
                label
            )

            value = result.get(field, 0)
            # Interaction fields are stored as lists of interaction records;
            # the chart needs the per-type count, so use the list length.
            if isinstance(value, list):
                value = len(value)
            values.append(int(value))

        svg_path = (
            self.figures_dir
            / f"{ligand}_interactions.svg"
        )

        png_path = (
            self.figures_dir
            / f"{ligand}_interactions.png"
        )

        figure = plt.figure(
            figsize=(10, 6)
        )

        axis = figure.add_subplot(
            111
        )

        bars = axis.bar(
            labels,
            values,
        )

        axis.set_title(
            f"Protein-Ligand Interaction "
            f"Profile: {ligand}"
        )

        axis.set_xlabel(
            "Interaction Type"
        )

        axis.set_ylabel(
            "Interaction Count"
        )

        axis.tick_params(
            axis="x",
            rotation=35,
        )

        maximum = max(
            values
        )

        axis.set_ylim(
            0,
            max(
                maximum + 1,
                1,
            )
        )

        for bar, value in zip(
            bars,
            values,
        ):

            axis.text(
                bar.get_x()
                + bar.get_width() / 2,
                bar.get_height(),
                str(value),
                ha="center",
                va="bottom",
            )

        affinity = result.get(
            "affinity"
        )

        residues = ", ".join(
            result[
                "binding_residues"
            ]
        )

        annotation = (
            f"Affinity: {affinity} kcal/mol\n"
            f"Total interactions: "
            f"{result['interaction_score']}\n"
            f"Binding residues: "
            f"{residues or 'None detected'}"
        )

        figure.text(
            0.02,
            0.02,
            annotation,
            fontsize=9,
        )

        figure.tight_layout(
            rect=[
                0,
                0.12,
                1,
                1,
            ]
        )

        figure.savefig(
            svg_path,
            format="svg",
            bbox_inches="tight",
        )

        figure.savefig(
            png_path,
            format="png",
            dpi=600,
            bbox_inches="tight",
        )

        plt.close(
            figure
        )

        return {
            "svg": svg_path,
            "png": png_path,
        }

    def generate_figures(self):

        figures = {}

        for result in self.interactions:

            ligand = self.ligand_name(
                result
            )

            figures[ligand] = (
                self.generate_figure(
                    result
                )
            )

        return figures

    def generate_pdf(
        self,
        figures,
    ):

        document = SimpleDocTemplate(
            str(
                self.pdf_output
            ),
            pagesize=A4,
            rightMargin=18 * mm,
            leftMargin=18 * mm,
            topMargin=18 * mm,
            bottomMargin=18 * mm,
        )

        styles = getSampleStyleSheet()

        story = []

        story.append(
            Paragraph(
                "Protein-Ligand "
                "Interaction Analysis Report",
                styles["Title"],
            )
        )

        story.append(
            Spacer(
                1,
                8 * mm,
            )
        )

        project_name = (
            self.config
            .get(
                "project",
                {},
            )
            .get(
                "name",
                "AutoDock Pipeline",
            )
        )

        story.append(
            Paragraph(
                f"<b>Project:</b> "
                f"{project_name}",
                styles["BodyText"],
            )
        )

        story.append(
            Paragraph(
                "Interaction analysis was "
                "calculated automatically "
                "from AutoDock Vina docked "
                "poses using ProLIF.",
                styles["BodyText"],
            )
        )

        story.append(
            Spacer(
                1,
                8 * mm,
            )
        )

        summary_data = [
            [
                "Rank",
                "Ligand",
                "Affinity",
                "Interactions",
            ]
        ]

        for result in self.interactions:

            summary_data.append(
                [
                    str(
                        result.get(
                            "rank",
                            "",
                        )
                    ),
                    self.ligand_name(
                        result
                    ),
                    str(
                        result.get(
                            "affinity",
                            "",
                        )
                    ),
                    (
                        str(result["interaction_score"])
                        if self._is_measured(result)
                        else "NA"
                    ),
                ]
            )

        summary_table = Table(
            summary_data,
            repeatRows=1,
            colWidths=[
                25 * mm,
                50 * mm,
                45 * mm,
                45 * mm,
            ],
        )

        summary_table.setStyle(
            TableStyle(
                [
                    (
                        "BACKGROUND",
                        (0, 0),
                        (-1, 0),
                        colors.HexColor(
                            "#17365D"
                        ),
                    ),
                    (
                        "TEXTCOLOR",
                        (0, 0),
                        (-1, 0),
                        colors.white,
                    ),
                    (
                        "FONTNAME",
                        (0, 0),
                        (-1, 0),
                        "Helvetica-Bold",
                    ),
                    (
                        "ALIGN",
                        (0, 0),
                        (-1, -1),
                        "CENTER",
                    ),
                    (
                        "GRID",
                        (0, 0),
                        (-1, -1),
                        0.5,
                        colors.grey,
                    ),
                    (
                        "VALIGN",
                        (0, 0),
                        (-1, -1),
                        "MIDDLE",
                    ),
                ]
            )
        )

        story.append(
            summary_table
        )

        for index, result in enumerate(
            self.interactions
        ):

            story.append(
                PageBreak()
            )

            ligand = self.ligand_name(
                result
            )

            story.append(
                Paragraph(
                    f"Ligand {ligand}",
                    styles["Heading1"],
                )
            )

            story.append(
                Spacer(
                    1,
                    4 * mm,
                )
            )

            detail_data = [
                [
                    "Property",
                    "Value",
                ],
                [
                    "Rank",
                    result.get(
                        "rank",
                        "",
                    ),
                ],
                [
                    "Affinity",
                    (
                        f"{result.get('affinity', '')} "
                        "kcal/mol"
                    ),
                ],
                [
                    "Hydrogen Bonds",
                    result[
                        "hydrogen_bonds"
                    ],
                ],
                [
                    "Hydrophobic Contacts",
                    result[
                        "hydrophobic_contacts"
                    ],
                ],
                [
                    "Pi-Pi Stacking",
                    result[
                        "pi_pi_stacking"
                    ],
                ],
                [
                    "Pi-Cation",
                    result[
                        "pi_cation"
                    ],
                ],
                [
                    "Salt Bridges",
                    result[
                        "salt_bridges"
                    ],
                ],
                [
                    "Metal Complexes",
                    result[
                        "metal_complexes"
                    ],
                ],
                [
                    "Halogen Bonds",
                    result[
                        "halogen_bonds"
                    ],
                ],
                [
                    "Total Interactions",
                    (
                        result["interaction_score"]
                        if self._is_measured(result)
                        else "NA"
                    ),
                ],
                [
                    "Binding Residues",
                    ", ".join(
                        result[
                            "binding_residues"
                        ]
                    )
                    or "None detected",
                ],
            ]

            detail_table = Table(
                detail_data,
                colWidths=[
                    65 * mm,
                    100 * mm,
                ],
            )

            detail_table.setStyle(
                TableStyle(
                    [
                        (
                            "BACKGROUND",
                            (0, 0),
                            (-1, 0),
                            colors.HexColor(
                                "#17365D"
                            ),
                        ),
                        (
                            "TEXTCOLOR",
                            (0, 0),
                            (-1, 0),
                            colors.white,
                        ),
                        (
                            "FONTNAME",
                            (0, 0),
                            (-1, 0),
                            "Helvetica-Bold",
                        ),
                        (
                            "GRID",
                            (0, 0),
                            (-1, -1),
                            0.5,
                            colors.grey,
                        ),
                        (
                            "VALIGN",
                            (0, 0),
                            (-1, -1),
                            "MIDDLE",
                        ),
                        (
                            "BACKGROUND",
                            (0, 1),
                            (0, -1),
                            colors.HexColor(
                                "#D9EAF7"
                            ),
                        ),
                    ]
                )
            )

            story.append(
                detail_table
            )

            story.append(
                Spacer(
                    1,
                    8 * mm,
                )
            )

            png_path = figures[
                ligand
            ]["png"]

            story.append(
                Image(
                    str(
                        png_path
                    ),
                    width=170 * mm,
                    height=102 * mm,
                )
            )

            story.append(
                Spacer(
                    1,
                    3 * mm,
                )
            )

            story.append(
                Paragraph(
                    "Figure: Automated "
                    "protein-ligand interaction "
                    "profile generated from the "
                    "validated docked pose.",
                    styles["BodyText"],
                )
            )

        document.build(
            story
        )

        return self.pdf_output

    def generate(self):

        print()
        print("=" * 60)
        print(
            "Generating Interaction Reports"
        )
        print("=" * 60)

        self.validate()

        csv_path = (
            self.generate_csv()
        )

        figures = (
            self.generate_figures()
        )

        pdf_path = (
            self.generate_pdf(
                figures
            )
        )

        print(
            "Interaction CSV: "
            f"{csv_path}"
        )

        print(
            "Interaction figures: "
            f"{self.figures_dir}"
        )

        print(
            "Interaction PDF: "
            f"{pdf_path}"
        )

        print()

        return {
            "csv": csv_path,
            "figures": figures,
            "pdf": pdf_path,
        }