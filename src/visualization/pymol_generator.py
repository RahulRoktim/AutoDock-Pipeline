from pathlib import Path


class PyMOLGenerator:

    def __init__(self, receptor, docking_results):

        self.receptor = Path(receptor).resolve()
        self.results = docking_results

        self.output = Path("output/pymol").resolve()

        self.output.mkdir(
            parents=True,
            exist_ok=True,
        )

    def generate(self):

        script = self.output / "visualize.pml"

        with open(script, "w", encoding="utf-8") as file:

            file.write("reinitialize\n")

            file.write(
                f'load "{self.receptor.as_posix()}", receptor\n'
            )

            file.write("hide everything\n")
            file.write("show cartoon, receptor\n")
            file.write("color cyan, receptor\n")

            for i, ligand in enumerate(
                self.results,
                start=1,
            ):

                pose = Path(
                    ligand["pose"]
                ).resolve()

                file.write(
                    f'load "{pose.as_posix()}", ligand_{i}\n'
                )

                file.write(
                    f"show sticks, ligand_{i}\n"
                )

                file.write(
                    f"color yellow, ligand_{i}\n"
                )

            file.write(
                "\nselect pocket, byres "
                "(receptor within 5 of ligand_1)\n"
            )

            file.write(
                "show sticks, pocket\n"
            )

            file.write(
                "color green, pocket\n"
            )

            file.write(
                "orient ligand_1 or pocket\n"
            )

            file.write(
                "zoom ligand_1 or pocket, 8\n"
            )

            file.write(
                "bg_color white\n"
            )

            file.write(
                "set ray_opaque_background, off\n"
            )

        print()
        print("=" * 60)
        print("PyMOL Script Generated")
        print("=" * 60)
        print(script)
        print()

        return script