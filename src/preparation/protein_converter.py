"""
protein_converter.py

Converts a receptor PDB file into PDBQT using Meeko.
"""

from pathlib import Path
import subprocess


class ProteinConverter:

    def __init__(self, config):

        self.config = config

        self.input_pdb = Path(
            config["paths"]["protein"]
        )

        self.output_directory = Path(
            config["paths"]["pdbqt"]
        )

        self.output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.output_basename = (
            self.output_directory /
            "receptor"
        )

    def run(self):

        command = [

            self.config["tools"]["meeko"]["receptor_command"],

            "--read_pdb",
            str(self.input_pdb),

            "--default_altloc",
            self.config["protein"]["default_altloc"],

            "-o",
            str(self.output_basename),

            "-p",

        ]

        if self.config["protein"]["allow_bad_residues"]:

            command.append("-a")

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
        )

        if result.returncode != 0:

            raise RuntimeError(
                "\n".join(
                    [
                        "Protein preparation failed.",
                        "",
                        result.stdout,
                        result.stderr,
                    ]
                )
            )

        receptor = Path(
            str(self.output_basename) + ".pdbqt"
        )

        if not receptor.exists():

            raise FileNotFoundError(
                receptor
            )

        return receptor