from pathlib import Path
from datetime import datetime
import shutil
import json
import hashlib


class RunArchiver:

    PIPELINE_VERSION = "v10"

    def __init__(self):

        self.project_root = (
            Path.cwd().resolve()
        )

        self.output_dir = (
            self.project_root
            / "output"
        )

        self.experiments_dir = (
            self.project_root
            / "experiments"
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

        self.archive_targets = [
            "docking",
            "interactions",
            "reports",
            "figures",
            "pymol",
            "pockets",
            "validation",
        ]

    def calculate_sha256(
        self,
        path,
    ):

        sha256 = hashlib.sha256()

        with open(
            path,
            "rb",
        ) as file:

            for block in iter(
                lambda: file.read(
                    65536
                ),
                b"",
            ):

                sha256.update(
                    block
                )

        return sha256.hexdigest()

    def directory_has_files(
        self,
        directory,
    ):

        if not directory.exists():

            return False

        return any(
            path.is_file()
            for path in directory.rglob("*")
        )

    def has_previous_run(self):

        docking = (
            self.output_dir
            / "docking"
        )

        reports = (
            self.output_dir
            / "reports"
        )

        return (
            self.directory_has_files(
                docking
            )
            or self.directory_has_files(
                reports
            )
        )

    def copy_input_file(
        self,
        source,
        destination,
    ):

        if not source.exists():

            return False

        shutil.copy2(
            source,
            destination,
        )

        return True

    def archive_output_directory(
        self,
        target,
        archive_dir,
    ):

        source = (
            self.output_dir
            / target
        )

        if not source.exists():

            return False

        if not self.directory_has_files(
            source
        ):

            return False

        destination = (
            archive_dir
            / target
        )

        shutil.copytree(
            source,
            destination,
        )

        print(
            f"Archived: output/{target}"
        )

        return True

    def run(self):

        if not self.has_previous_run():

            print()
            print(
                "No previous run to archive."
            )
            print()

            return None

        timestamp = (
            datetime.now().strftime(
                "%Y-%m-%d_%H%M%S"
            )
        )

        self.experiments_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        archive_dir = (
            self.experiments_dir
            / timestamp
        )

        archive_dir.mkdir(
            parents=True,
            exist_ok=False,
        )

        print()
        print("=" * 60)
        print(
            "Archiving Previous Run"
        )
        print("=" * 60)

        input_dir = (
            archive_dir
            / "input"
        )

        input_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        protein_archived = (
            self.copy_input_file(
                self.protein,
                input_dir
                / "receptor.pdb",
            )
        )

        compound_list_archived = (
            self.copy_input_file(
                self.compound_list,
                input_dir
                / "compound_list.txt",
            )
        )

        archived_outputs = []

        for target in self.archive_targets:

            archived = (
                self.archive_output_directory(
                    target,
                    archive_dir,
                )
            )

            if archived:

                archived_outputs.append(
                    target
                )

        manifest = {
            "archive_timestamp":
                timestamp,
            "pipeline_version":
                self.PIPELINE_VERSION,
            "protein_file":
                (
                    "receptor.pdb"
                    if protein_archived
                    else None
                ),
            "compound_list_file":
                (
                    "compound_list.txt"
                    if compound_list_archived
                    else None
                ),
            "protein_sha256":
                (
                    self.calculate_sha256(
                        self.protein
                    )
                    if self.protein.exists()
                    else None
                ),
            "compound_list_sha256":
                (
                    self.calculate_sha256(
                        self.compound_list
                    )
                    if self.compound_list.exists()
                    else None
                ),
            "archived_outputs":
                archived_outputs,
        }

        manifest_path = (
            archive_dir
            / "manifest.json"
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
            "Archived experiment: "
            f"{archive_dir.name}"
        )

        print(
            "Manifest: "
            f"{manifest_path}"
        )

        print()

        return archive_dir