import csv
import json
import subprocess
import sys
from pathlib import Path


class InteractionAnalyzer:

    # ProLIF/MDAnalysis can crash natively (non-zero OS exit, e.g. Windows
    # 0xC000... codes) on individual poses; those crashes are frequently
    # transient, so each pose is attempted up to this many times before it is
    # recorded as ANALYSIS_FAILED (diagnostic fix C).
    MAX_ANALYSIS_ATTEMPTS = 3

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

        # Use the SAME receptor that was docked: the chain-isolated, ligand-free
        # protein (receptor_protein_only.pdb). Otherwise interactions are scored
        # against the full raw structure and get attributed to chains that were
        # dropped before docking (e.g. a fusion tag), which is misleading. Falls
        # back to the raw receptor when the cleaned copy is absent.
        cleaned_receptor = (
            self.project_root
            / "output"
            / "pdbqt"
            / "receptor_protein_only.pdb"
        )
        raw_receptor = (
            self.project_root
            / "data"
            / "proteins"
            / "receptor.pdb"
        )
        self.receptor = (
            cleaned_receptor
            if cleaned_receptor.exists()
            else raw_receptor
        )

        self.interaction_python = (
            Path.home()
            / "miniconda3"
            / "envs"
            / "interaction_analysis"
            / "python.exe"
        )

        # Portability: if the dedicated ProLIF env is absent, fall back to the
        # current interpreter (prolif + MDAnalysis are now core dependencies).
        if not self.interaction_python.exists():
            self.interaction_python = Path(sys.executable)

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

        # Retry the worker on failure: native ProLIF/MDAnalysis crashes are
        # often transient, and a single retry recovers many of them without
        # discarding the pose as ANALYSIS_FAILED (diagnostic fix C).
        last_returncode = None
        last_stderr = "Unknown ProLIF worker error"

        for attempt in range(1, self.MAX_ANALYSIS_ATTEMPTS + 1):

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

            last_returncode = process.returncode

            last_stderr = (
                process.stderr.strip()
                if process.stderr
                else
                "Unknown ProLIF worker error"
            )

            if (
                process.returncode == 0
                and output_file.exists()
            ):

                break

            # Remove any stale/partial output before the next attempt.
            if output_file.exists():

                try:
                    output_file.unlink()
                except OSError:
                    pass

            if attempt < self.MAX_ANALYSIS_ATTEMPTS:

                print(
                    f"  interaction worker attempt {attempt}/"
                    f"{self.MAX_ANALYSIS_ATTEMPTS} failed "
                    f"(exit {process.returncode}) for {pose.name}; "
                    "retrying..."
                )

        else:

            raise RuntimeError(
                "\n"
                "Interaction analysis failed\n"
                f"Pose: {pose.name}\n"
                f"Worker exit code: "
                f"{last_returncode}\n"
                f"Attempts: {self.MAX_ANALYSIS_ATTEMPTS}\n"
                f"{last_stderr}"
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

        fingerprint_value = interaction[
            "fingerprint_file"
        ]

        if fingerprint_value is None:

            raise RuntimeError(
                "Interaction fingerprint path "
                f"is missing for {pose.name}."
            )

        fingerprint_file = Path(
            fingerprint_value
        )

        if not fingerprint_file.exists():

            raise RuntimeError(
                "Interaction fingerprint "
                "was not created: "
                f"{fingerprint_file}"
            )

        interaction_score = interaction[
            "interaction_score"
        ]

        if not isinstance(
            interaction_score,
            (int, float),
        ):

            raise RuntimeError(
                "Interaction score is not "
                "numeric for "
                f"{pose.name}: "
                f"{interaction_score}"
            )

        lignetwork_value = interaction[
            "lignetwork_file"
        ]

        status = interaction[
            "status"
        ]

        if interaction_score > 0:

            if lignetwork_value is None:

                raise RuntimeError(
                    "LigNetwork path is missing "
                    "despite detected interactions "
                    f"for {pose.name}."
                )

            lignetwork_file = Path(
                lignetwork_value
            )

            if not lignetwork_file.exists():

                raise RuntimeError(
                    "LigNetwork file "
                    "was not created: "
                    f"{lignetwork_file}"
                )

        elif interaction_score == 0:

            if lignetwork_value is not None:

                raise RuntimeError(
                    "LigNetwork path was reported "
                    "for a zero-interaction result "
                    f"for {pose.name}."
                )

            if (
                status
                != "No interactions detected"
            ):

                raise RuntimeError(
                    "Invalid zero-interaction status "
                    f"for {pose.name}: "
                    f"{status}"
                )

        else:

            raise RuntimeError(
                "Invalid negative interaction "
                f"score for {pose.name}: "
                f"{interaction_score}"
            )

        return interaction

    @staticmethod
    def _failed_interaction_stub(name):
        """Neutral interaction record for a ligand whose analysis failed.

        Keeps the downstream result count intact and clearly marks the ligand
        as not-analyzed so reports can show that, instead of the run aborting.
        """
        return {
            "hydrogen_bonds": [],
            "hydrophobic_contacts": [],
            "pi_pi_stacking": [],
            "pi_cation": [],
            "salt_bridges": [],
            "metal_complexes": [],
            "halogen_bonds": [],
            "binding_residues": [],
            "interaction_score": 0,
            "pose_analyzed": name,
            "fingerprint_file": None,
            "lignetwork_file": None,
            "status": "ANALYSIS_FAILED",
            # Discriminates a crashed/undetermined analysis from a genuine
            # measured zero. Reports render this as "NA", and any
            # interaction-weighted ranking must treat it as UNKNOWN, never 0
            # (diagnostic fix C: this conflation produced the false
            # "ghost interaction" reading of the AKT1 sub -9 kcal/mol hits).
            "interactions_measured": False,
        }

    def _write_failure_report(self, failures):
        report_file = self.output_dir / "interaction_failures.csv"
        with report_file.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["ligand", "reason"])
            writer.writerows(failures)
        return report_file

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
        zero_interaction_count = 0

        for ligand in self.results:

            ligand_name = ligand.get("ligand", "Unknown")

            print(f"Analyzing {ligand_name}")

            pose = ligand.get(
                "pose",
                ligand.get("pose_file"),
            )

            if pose is None:
                failures.append((ligand_name, "pose path missing"))
                ligand.update(self._failed_interaction_stub(ligand_name))
                interaction_results.append(ligand.copy())
                continue

            try:
                interaction = self.analyze_pose(pose)

                if interaction["interaction_score"] == 0:
                    zero_interaction_count += 1

                ligand.update(interaction)
                # A real analysis ran (the score is a measured value, which may
                # legitimately be zero). Distinguishes this from ANALYSIS_FAILED.
                ligand["interactions_measured"] = True
                interaction_results.append(ligand.copy())

            except Exception as error:
                # Fault-tolerant: a single ligand's interaction failure (for
                # example a native ProLIF worker crash) must not discard the
                # whole run's docking results. Record it, stub the interaction
                # fields so the result count stays intact, and carry on.
                reason = str(error).strip().replace("\n", " ")
                failures.append((ligand_name, reason))
                ligand.update(self._failed_interaction_stub(ligand_name))
                interaction_results.append(ligand.copy())

        succeeded = len(self.results) - len(failures)

        print()
        if failures:
            report_file = self._write_failure_report(failures)
            print(
                f"WARNING: interaction analysis failed for {len(failures)} of "
                f"{len(self.results)} ligand(s). Their interaction fields are "
                "marked ANALYSIS_FAILED; docking results are preserved."
            )
            print(f"Failure report: {report_file}")

        print(
            f"Analyzed {succeeded} of {len(self.results)} ligands successfully."
        )
        print(f"Detected interactions : {succeeded - zero_interaction_count}")
        print(f"Zero interactions     : {zero_interaction_count}")
        print()

        return interaction_results