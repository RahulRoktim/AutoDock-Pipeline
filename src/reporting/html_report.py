"""
Generates an interactive HTML research dashboard.
"""

from pathlib import Path
from html import escape

import pandas as pd


class HTMLReport:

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

        self.output = (
            Path(config["paths"]["reports"])
            / "Docking_Report.html"
        )

        self.output.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    @staticmethod
    def format_value(value):

        if isinstance(value, float):
            return f"{value:.3f}"

        return escape(str(value))

    @staticmethod
    def ligand_name(result):

        return Path(
            str(result.get("ligand", "Unknown"))
        ).stem

    def build_statistics(self):

        cards = ""

        for key, value in self.statistics.items():

            cards += f"""
            <div class="stat-card">
                <div class="stat-label">
                    {escape(str(key).replace("_", " ").title())}
                </div>

                <div class="stat-value">
                    {self.format_value(value)}
                </div>
            </div>
            """

        return cards

    def build_ranking_table(self):

        dataframe = pd.DataFrame(
            self.results
        )

        if dataframe.empty:

            return """
            <p class="empty">
                No docking results available.
            </p>
            """

        preferred_columns = [
            "rank",
            "ligand",
            "affinity",
            "score",
            "pose",
            "pose_file",
        ]

        columns = [
            column
            for column in preferred_columns
            if column in dataframe.columns
        ]

        if columns:

            dataframe = dataframe[
                columns
            ]

        return dataframe.to_html(
            index=False,
            border=0,
            justify="center",
            classes="research-table",
            escape=True,
        )

    def build_interaction_cards(self):

        cards = ""

        interaction_lookup = {}

        for interaction in self.interactions:

            ligand = str(
                interaction.get(
                    "ligand",
                    interaction.get(
                        "pose_analyzed",
                        "",
                    ),
                )
            )

            ligand_id = (
                Path(ligand)
                .stem
                .replace("_pose", "")
            )

            interaction_lookup[
                ligand_id
            ] = interaction

        for result in self.results:

            ligand_id = self.ligand_name(
                result
            )

            interaction = (
                interaction_lookup.get(
                    ligand_id,
                    {},
                )
            )

            affinity = result.get(
                "affinity",
                result.get(
                    "score",
                    "N/A",
                ),
            )

            residues = interaction.get(
                "binding_residues",
                [],
            )

            residue_html = ""

            if residues:

                for residue in residues:

                    residue_html += (
                        f'<span class="residue">'
                        f'{escape(str(residue))}'
                        f'</span>'
                    )

            else:

                residue_html = (
                    '<span class="muted">'
                    'No residues detected'
                    '</span>'
                )

            status = interaction.get(
                "status",
                "Unavailable",
            )

            cards += f"""
            <div class="ligand-card">

                <div class="ligand-header">

                    <div>
                        <h3>
                            Ligand {escape(ligand_id)}
                        </h3>

                        <span class="status">
                            {escape(str(status))}
                        </span>
                    </div>

                    <div class="affinity">
                        {self.format_value(affinity)}
                        <small>kcal/mol</small>
                    </div>

                </div>

                <div class="interaction-grid">

                    <div class="metric">
                        <span>Hydrogen Bonds</span>
                        <strong>
                            {interaction.get("hydrogen_bonds", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Hydrophobic</span>
                        <strong>
                            {interaction.get("hydrophobic_contacts", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Pi-Pi</span>
                        <strong>
                            {interaction.get("pi_pi_stacking", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Pi-Cation</span>
                        <strong>
                            {interaction.get("pi_cation", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Salt Bridges</span>
                        <strong>
                            {interaction.get("salt_bridges", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Metal</span>
                        <strong>
                            {interaction.get("metal_complexes", 0)}
                        </strong>
                    </div>

                    <div class="metric">
                        <span>Halogen Bonds</span>
                        <strong>
                            {interaction.get("halogen_bonds", 0)}
                        </strong>
                    </div>

                    <div class="metric highlight">
                        <span>Total Interactions</span>
                        <strong>
                            {interaction.get("interaction_score", 0)}
                        </strong>
                    </div>

                </div>

                <div class="residue-section">

                    <h4>
                        Binding Residues
                    </h4>

                    <div class="residues">
                        {residue_html}
                    </div>

                </div>

            </div>
            """

        return cards

    def generate(self):

        statistics_html = (
            self.build_statistics()
        )

        ranking_html = (
            self.build_ranking_table()
        )

        interaction_html = (
            self.build_interaction_cards()
        )

        html = f"""
<!DOCTYPE html>

<html lang="en">

<head>

<meta charset="utf-8">

<meta
    name="viewport"
    content="width=device-width, initial-scale=1"
>

<title>
    AutoDock Pipeline Research Dashboard
</title>

<style>

* {{
    box-sizing: border-box;
}}

body {{
    margin: 0;
    background: #f4f7fb;
    color: #1f2937;
    font-family:
        Arial,
        Helvetica,
        sans-serif;
}}

.container {{
    width: min(1400px, 94%);
    margin: auto;
    padding: 40px 0 70px 0;
}}

.hero {{
    background: #102a43;
    color: white;
    padding: 34px;
    border-radius: 16px;
    margin-bottom: 28px;
}}

.hero h1 {{
    margin: 0 0 8px 0;
    font-size: 34px;
}}

.hero p {{
    margin: 0;
    color: #d9e2ec;
}}

.section {{
    background: white;
    border-radius: 16px;
    padding: 28px;
    margin-bottom: 28px;
    box-shadow:
        0 4px 16px
        rgba(15, 23, 42, 0.06);
}}

.section h2 {{
    margin-top: 0;
    color: #102a43;
}}

.stat-grid {{
    display: grid;
    grid-template-columns:
        repeat(
            auto-fit,
            minmax(180px, 1fr)
        );
    gap: 16px;
}}

.stat-card {{
    background: #f8fafc;
    border: 1px solid #d9e2ec;
    border-radius: 12px;
    padding: 18px;
}}

.stat-label {{
    color: #627d98;
    font-size: 13px;
    text-transform: uppercase;
    letter-spacing: 0.6px;
}}

.stat-value {{
    color: #102a43;
    font-size: 26px;
    font-weight: bold;
    margin-top: 8px;
}}

.research-table {{
    width: 100%;
    border-collapse: collapse;
}}

.research-table th {{
    background: #102a43;
    color: white;
    padding: 12px;
}}

.research-table td {{
    padding: 11px;
    border-bottom: 1px solid #d9e2ec;
    text-align: center;
}}

.research-table tr:hover {{
    background: #f0f4f8;
}}

.ligand-card {{
    border: 1px solid #d9e2ec;
    border-radius: 14px;
    padding: 22px;
    margin-bottom: 20px;
}}

.ligand-header {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 20px;
    margin-bottom: 20px;
}}

.ligand-header h3 {{
    margin: 0 0 7px 0;
    color: #102a43;
}}

.status {{
    font-size: 12px;
    color: #486581;
}}

.affinity {{
    font-size: 30px;
    font-weight: bold;
    color: #102a43;
    text-align: right;
}}

.affinity small {{
    display: block;
    font-size: 12px;
    color: #829ab1;
}}

.interaction-grid {{
    display: grid;
    grid-template-columns:
        repeat(
            auto-fit,
            minmax(140px, 1fr)
        );
    gap: 12px;
}}

.metric {{
    background: #f8fafc;
    border-radius: 10px;
    padding: 15px;
}}

.metric span {{
    display: block;
    color: #627d98;
    font-size: 12px;
}}

.metric strong {{
    display: block;
    color: #102a43;
    font-size: 24px;
    margin-top: 6px;
}}

.metric.highlight {{
    background: #e6f6ff;
}}

.residue-section {{
    margin-top: 20px;
}}

.residue-section h4 {{
    margin-bottom: 10px;
}}

.residues {{
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
}}

.residue {{
    background: #d9e2ec;
    color: #243b53;
    border-radius: 20px;
    padding: 7px 11px;
    font-size: 12px;
}}

.muted {{
    color: #829ab1;
}}

.empty {{
    color: #829ab1;
}}

.footer {{
    text-align: center;
    color: #829ab1;
    font-size: 12px;
    margin-top: 30px;
}}

</style>

</head>

<body>

<div class="container">

    <div class="hero">

        <h1>
            AutoDock Pipeline v9
        </h1>

        <p>
            Automated docking, ranking and
            docked-pose protein-ligand
            interaction analysis
        </p>

    </div>

    <div class="section">

        <h2>
            Experiment Statistics
        </h2>

        <div class="stat-grid">
            {statistics_html}
        </div>

    </div>

    <div class="section">

        <h2>
            Docking Ranking
        </h2>

        {ranking_html}

    </div>

    <div class="section">

        <h2>
            Protein-Ligand Interactions
        </h2>

        {interaction_html}

    </div>

    <div class="footer">

        Generated automatically by
        AutoDock Pipeline v9

    </div>

</div>

</body>

</html>
"""

        with open(
            self.output,
            "w",
            encoding="utf-8",
        ) as file:

            file.write(
                html
            )

        print()
        print(
            "=" * 60
        )

        print(
            "HTML Research Dashboard Generated"
        )

        print(
            "=" * 60
        )

        print(
            self.output
        )

        print()

        return self.output