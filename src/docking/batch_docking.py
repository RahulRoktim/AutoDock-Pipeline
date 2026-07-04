from pathlib import Path
import subprocess


class BatchDocking:

    def __init__(
        self,
        config,
        receptor,
        ligands,
        docking_box,
    ):

        self.config = config

        self.receptor = Path(receptor)

        self.ligands = ligands

        self.box = docking_box

        self.output_dir = Path(
            "output/docking"
        )

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.vina = config["tools"]["vina"]["executable"]

    def dock_one(self, ligand):

        ligand = Path(ligand)

        output_pose = (
            self.output_dir /
            f"{ligand.stem}_pose.pdbqt"
        )

        command = [

            self.vina,

            "--receptor",
            str(self.receptor),

            "--ligand",
            str(ligand),

            "--center_x",
            str(self.box["center_x"]),

            "--center_y",
            str(self.box["center_y"]),

            "--center_z",
            str(self.box["center_z"]),

            "--size_x",
            str(self.box["size_x"]),

            "--size_y",
            str(self.box["size_y"]),

            "--size_z",
            str(self.box["size_z"]),

            "--out",
            str(output_pose),

        ]

        subprocess.run(
            command,
            check=True,
        )

        return {
            "ligand": ligand.name,
            "pose": output_pose,
        }

    def run(self):

        print()
        print("=" * 60)
        print("Running AutoDock Vina")
        print("=" * 60)

        results = []

        for ligand in self.ligands:

            print(
                f"Docking {Path(ligand).name}"
            )

            results.append(
                self.dock_one(
                    ligand
                )
            )

        print()

        print(
            f"Docked {len(results)} ligands."
        )

        return results