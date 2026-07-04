from pathlib import Path
from datetime import datetime
import shutil
import json
import hashlib


class RunArchiver:

    def __init__(self):

        self.project_root = Path.cwd().resolve()

        self.output_dir = (
            self.project_root / "output"
        )

        self.experiments_dir = (
            self.project_root / "experiments"
        )

        self.protein = (
            self.project_root
            / "data"
            / "proteins"
            / "receptor.pdb"
        )

        self.compound_list = (
            self.project_root
            / "data"
            / "ligands"
            / "compound_list.txt"
        )

    def calculate_sha256(self, path):

        sha256 = hashlib.sha256()

        with open(path, "rb") as file:

            for block in iter(
                lambda: file.read(65536),
                b"",
            ):

                sha256.update(block)

        return sha256.hexdigest()

    def has_previous_run(self):

        reports = (
            self.output_dir / "reports"
        )

        docking = (
            self.output_dir / "docking"
        )

        return (
            reports.exists()
            and docking.exists()
            and any(reports.iterdir())
            and any(docking.iterdir())
        )

    def run(self):

        if not self.has_previous_run():

            print()
            print("No previous run to archive.")
            print()

            return None

        timestamp = datetime.now().strftime(
            "%Y-%m-%d_%H%M%S"
        )

        archive_dir = (
            self.experiments_dir / timestamp
        )

        archive_dir.mkdir(
            parents=True,
            exist_ok=False,
        )

        print()
        print("=" * 60)
        print("Archiving Previous Run")
        print("=" * 60)

        input_dir = (
            archive_dir / "input"
        )

        input_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        if self.protein.exists():

            shutil.copy2(
                self.protein,
                input_dir / "receptor.pdb",
            )

        if self.compound_list.exists():

            shutil.copy2(
                self.compound_list,
                input_dir / "compound_list.txt",
            )

        archive_targets = [
            "docking",
            "interactions",
            "reports",
            "pymol",
            "pockets",
        ]

        for target in archive_targets:

            source = (
                self.output_dir / target
            )

            destination = (
                archive_dir / target
            )

            if source.exists():

                shutil.copytree(
                    source,
                    destination,
                )

                print(
                    f"Archived: output/{target}"
                )

        manifest = {
            "archive_timestamp": timestamp,
            "protein_file": "receptor.pdb",
            "compound_list_file":
                "compound_list.txt",
            "protein_sha256": (
                self.calculate_sha256(
                    self.protein
                )
                if self.protein.exists()
                else None
            ),
            "compound_list_sha256": (
                self.calculate_sha256(
                    self.compound_list
                )
                if self.compound_list.exists()
                else None
            ),
            "pipeline_version": "v8",
        }

        manifest_path = (
            archive_dir / "manifest.json"
        )

        with open(
            manifest_path,
            "w",
            encoding="utf-8",
        ) as file:

            json.dump(
                manifest,
                file,
                indent=4,
            )

        print()
        print(
            f"Archived experiment: "
            f"{archive_dir.name}"
        )

        print()

        return archive_dir