import json
import subprocess
from pathlib import Path


class InteractionAnalyzer:

    def __init__(
        self,
        results,
        config=None,
    ):

        self.results = results
        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.worker = (
            self.project_root
            / "src"
            / "analysis"
            / "prolif_worker.py"
        )

        self.receptor = (
            self.project_root
            / "data"
            / "proteins"
            / "receptor.pdb"
        )

        self.interaction_python = (
            Path.home()
            / "miniconda3"
            / "envs"
            / "interaction_analysis"
            / "python.exe"
        )

        self.output_dir = (
            self.project_root
            / "output"
            / "interactions"
        )

        self.output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

    def validate_paths(self):

        required_paths = {
            "ProLIF worker":
                self.worker,
            "Receptor PDB":
                self.receptor,
            "Interaction Python":
                self.interaction_python,
        }

        for name, path in required_paths.items():

            if not path.exists():

                raise FileNotFoundError(
                    f"{name} not found: "
                    f"{path}"
                )

    def analyze_pose(
        self,
        pose,
    ):

        pose = Path(
            pose
        )

        if not pose.is_absolute():

            pose = (
                self.project_root
                / pose
            )

        pose = pose.resolve()

        if not pose.exists():

            raise FileNotFoundError(
                "Docked pose not found: "
                f"{pose}"
            )

        output_file = (
            self.output_dir
            / (
                pose.stem
                + "_interactions.json"
            )
        )

        command = [
            str(
                self.interaction_python
            ),
            str(
                self.worker
            ),
            "--receptor",
            str(
                self.receptor
            ),
            "--ligand",
            str(
                pose
            ),
            "--output",
            str(
                output_file
            ),
        ]

        process = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(
                self.project_root
            ),
        )

        if process.stdout:

            print(
                process.stdout.strip()
            )

        if process.returncode != 0:

            error_message = (
                process.stderr.strip()
                if process.stderr
                else
                "Unknown ProLIF worker error"
            )

            raise RuntimeError(
                "\n"
                "Interaction analysis failed\n"
                f"Pose: {pose.name}\n"
                f"Worker exit code: "
                f"{process.returncode}\n"
                f"{error_message}"
            )

        if not output_file.exists():

            raise RuntimeError(
                "Interaction worker completed "
                "without creating output: "
                f"{output_file}"
            )

        with open(
            output_file,
            "r",
            encoding="utf-8",
        ) as file:

            interaction = json.load(
                file
            )

        required_keys = [
            "hydrogen_bonds",
            "hydrophobic_contacts",
            "pi_pi_stacking",
            "pi_cation",
            "salt_bridges",
            "metal_complexes",
            "halogen_bonds",
            "binding_residues",
            "interaction_score",
            "pose_analyzed",
            "fingerprint_file",
            "lignetwork_file",
            "status",
        ]

        missing_keys = [
            key
            for key in required_keys
            if key not in interaction
        ]

        if missing_keys:

            raise RuntimeError(
                "Incomplete interaction result "
                f"for {pose.name}. "
                "Missing fields: "
                + ", ".join(
                    missing_keys
                )
            )

        fingerprint_file = Path(
            interaction[
                "fingerprint_file"
            ]
        )

        lignetwork_file = Path(
            interaction[
                "lignetwork_file"
            ]
        )

        if not fingerprint_file.exists():

            raise RuntimeError(
                "Interaction fingerprint "
                "was not created: "
                f"{fingerprint_file}"
            )

        if not lignetwork_file.exists():

            raise RuntimeError(
                "LigNetwork file "
                "was not created: "
                f"{lignetwork_file}"
            )

        return interaction

    def run(self):

        print()
        print("=" * 60)
        print(
            "Protein-Ligand "
            "Interaction Analysis"
        )
        print("=" * 60)

        self.validate_paths()

        if not self.results:

            raise RuntimeError(
                "No docking results were "
                "provided for interaction "
                "analysis."
            )

        interaction_results = []

        failures = []

        for ligand in self.results:

            ligand_name = ligand.get(
                "ligand",
                "Unknown",
            )

            print(
                f"Analyzing {ligand_name}"
            )

            pose = ligand.get(
                "pose",
                ligand.get(
                    "pose_file"
                ),
            )

            if pose is None:

                failures.append(
                    f"{ligand_name}: "
                    "pose path missing"
                )

                continue

            try:

                interaction = (
                    self.analyze_pose(
                        pose
                    )
                )

                ligand.update(
                    interaction
                )

                interaction_results.append(
                    ligand.copy()
                )

            except Exception as error:

                failures.append(
                    f"{ligand_name}: "
                    f"{error}"
                )

        if failures:

            failure_report = "\n\n".join(
                failures
            )

            raise RuntimeError(
                "\n"
                "INTERACTION ANALYSIS "
                "STAGE FAILED\n"
                "One or more ligands could "
                "not be analyzed:\n\n"
                f"{failure_report}"
            )

        if (
            len(interaction_results)
            != len(self.results)
        ):

            raise RuntimeError(
                "Interaction result count "
                "does not match docking "
                "result count."
            )

        print()

        print(
            "Interaction analysis "
            "validation passed."
        )

        print(
            f"Analyzed "
            f"{len(interaction_results)} "
            "of "
            f"{len(self.results)} "
            "ligands successfully."
        )

        print()

        return interaction_results