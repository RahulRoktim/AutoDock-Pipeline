from pathlib import Path
import shutil


class RunCleaner:

    def __init__(self):

        self.project_root = (
            Path.cwd().resolve()
        )

        self.targets = [
            (
                self.project_root
                / "output"
                / "docking"
            ),
            (
                self.project_root
                / "output"
                / "interactions"
            ),
            (
                self.project_root
                / "output"
                / "pdbqt"
                / "ligands"
            ),
            (
                self.project_root
                / "output"
                / "reports"
            ),
            (
                self.project_root
                / "output"
                / "figures"
            ),
            (
                self.project_root
                / "output"
                / "pymol"
            ),
            (
                self.project_root
                / "output"
                / "pockets"
            ),
            (
                self.project_root
                / "output"
                / "validation"
            ),
        ]

        self.generated_files = [
            (
                self.project_root
                / "data"
                / "ligands"
                / "ligands.sdf"
            ),
        ]

    def run(self):

        print()
        print("=" * 60)
        print(
            "Cleaning Previous Run"
        )
        print("=" * 60)

        for directory in self.targets:

            if directory.exists():

                shutil.rmtree(
                    directory
                )

                print(
                    "Removed: "
                    f"{directory.relative_to(self.project_root)}"
                )

            directory.mkdir(
                parents=True,
                exist_ok=True,
            )

        for file_path in self.generated_files:

            if file_path.exists():

                file_path.unlink()

                print(
                    "Removed: "
                    f"{file_path.relative_to(self.project_root)}"
                )

        print()
        print(
            "Previous run data cleared."
        )
        print()