"""
vina_engine.py

Production AutoDock Vina engine.
"""

from pathlib import Path
import subprocess

from src.docking.base_engine import BaseDockingEngine


class VinaEngine(BaseDockingEngine):

    def __init__(self, config):

        self.config = config

        self.vina = config["tools"]["vina"]["executable"]

        docking = config["docking"]

        self.cpu = docking["cpu"]
        self.exhaustiveness = docking["exhaustiveness"]
        self.num_modes = docking["num_modes"]
        self.energy_range = docking["energy_range"]
        self.seed = docking["seed"]

    def dock(
        self,
        receptor,
        ligand,
        docking_box,
        output_directory,
    ):

        receptor = Path(receptor)
        ligand = Path(ligand)

        output_directory = Path(output_directory)
        output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        pose_file = (
            output_directory /
            f"{ligand.stem}_out.pdbqt"
        )

        log_file = (
            output_directory /
            f"{ligand.stem}.log"
        )

        command = [

            self.vina,

            "--receptor",
            str(receptor),

            "--ligand",
            str(ligand),

            "--center_x",
            str(docking_box["center_x"]),

            "--center_y",
            str(docking_box["center_y"]),

            "--center_z",
            str(docking_box["center_z"]),

            "--size_x",
            str(docking_box["size_x"]),

            "--size_y",
            str(docking_box["size_y"]),

            "--size_z",
            str(docking_box["size_z"]),

            "--cpu",
            str(self.cpu),

            "--seed",
            str(self.seed),

            "--exhaustiveness",
            str(self.exhaustiveness),

            "--num_modes",
            str(self.num_modes),

            "--energy_range",
            str(self.energy_range),

            "--out",
            str(pose_file),

        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
        )

        with open(
            log_file,
            "w",
            encoding="utf-8",
        ) as file:

            file.write(result.stdout)
            file.write(result.stderr)

        if result.returncode != 0:

            raise RuntimeError(
                f"Docking failed for {ligand.name}\n\n"
                f"{result.stderr}"
            )

        return {

            "ligand": ligand.stem,

            "pose": pose_file,

            "log": log_file,

        }