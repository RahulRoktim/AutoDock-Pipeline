"""
ligand_preparation.py

Converts ligands from SDF to PDBQT using Meeko.
"""

from pathlib import Path
import subprocess


class LigandPreparation:

    def __init__(self, config):

        self.config = config

        self.input_sdf = Path(
            config["paths"]["ligands"]
        )

        self.output_directory = (
            Path(config["paths"]["pdbqt"]) /
            "ligands"
        )

        self.output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    def run(self):

        if not self.input_sdf.exists():

            raise FileNotFoundError(
                f"Ligand file not found:\n{self.input_sdf}"
            )

        command = [

            self.config["tools"]["meeko"]["ligand_command"],

            "-i",
            str(self.input_sdf),

            "--multimol_outdir",
            str(self.output_directory),

        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
        )

        if result.returncode != 0:

            raise RuntimeError(
                "\n".join(
                    [
                        "Ligand preparation failed.",
                        "",
                        result.stdout,
                        result.stderr,
                    ]
                )
            )

        ligands = sorted(
            self.output_directory.glob("*.pdbqt")
        )

        if not ligands:

            raise RuntimeError(
                "No ligand PDBQT files were generated."
            )

        return ligands