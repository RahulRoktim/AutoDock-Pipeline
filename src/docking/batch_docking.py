from pathlib import Path
import csv
import json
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

        self.failure_csv = (
            self.output_dir
            / "failed_dockings.csv"
        )

        self.summary_json = (
            self.output_dir
            / "docking_summary.json"
        )

        self.vina = (
            config["tools"]["vina"]["executable"]
        )

    def _read_pdbqt_atom_types(
        self,
        ligand,
    ):

        ligand = Path(ligand)

        atom_types = set()

        with ligand.open(
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as handle:

            for line in handle:

                if not line.startswith(
                    ("ATOM  ", "HETATM")
                ):

                    continue

                parts = line.split()

                if not parts:

                    continue

                atom_type = parts[-1]

                atom_types.add(
                    atom_type
                )

        return sorted(
            atom_types
        )

    def _classify_vina_failure(
        self,
        stdout,
        stderr,
    ):

        combined = (
            f"{stdout}\n{stderr}"
        )

        combined_lower = (
            combined.lower()
        )

        if (
            "is not a valid autodock type"
            in combined_lower
        ):

            return (
                "UNSUPPORTED_AUTODOCK_ATOM_TYPE"
            )

        if (
            "pdbqt parsing error"
            in combined_lower
        ):

            return (
                "PDBQT_PARSING_ERROR"
            )

        if (
            "could not open"
            in combined_lower
        ):

            return (
                "FILE_ACCESS_ERROR"
            )

        if (
            "failed to initialize"
            in combined_lower
        ):

            return (
                "VINA_INITIALIZATION_ERROR"
            )

        return (
            "VINA_EXECUTION_ERROR"
        )

    def dock_one(
        self,
        ligand,
    ):

        ligand = Path(ligand)

        output_pose = (
            self.output_dir
            / f"{ligand.stem}_pose.pdbqt"
        )

        if output_pose.exists():

            output_pose.unlink()

        atom_types = (
            self._read_pdbqt_atom_types(
                ligand
            )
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

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            check=False,
        )

        if result.returncode != 0:

            failure_type = (
                self._classify_vina_failure(
                    result.stdout,
                    result.stderr,
                )
            )

            return {
                "status": "FAILED",
                "ligand": ligand.name,
                "ligand_path": str(ligand),
                "pose": None,
                "return_code":
                    result.returncode,
                "failure_type":
                    failure_type,
                "atom_types":
                    atom_types,
                "stdout":
                    result.stdout.strip(),
                "stderr":
                    result.stderr.strip(),
            }

        if not output_pose.exists():

            return {
                "status": "FAILED",
                "ligand": ligand.name,
                "ligand_path": str(ligand),
                "pose": None,
                "return_code":
                    result.returncode,
                "failure_type":
                    "OUTPUT_POSE_MISSING",
                "atom_types":
                    atom_types,
                "stdout":
                    result.stdout.strip(),
                "stderr":
                    result.stderr.strip(),
            }

        if output_pose.stat().st_size == 0:

            output_pose.unlink(
                missing_ok=True
            )

            return {
                "status": "FAILED",
                "ligand": ligand.name,
                "ligand_path": str(ligand),
                "pose": None,
                "return_code":
                    result.returncode,
                "failure_type":
                    "OUTPUT_POSE_EMPTY",
                "atom_types":
                    atom_types,
                "stdout":
                    result.stdout.strip(),
                "stderr":
                    result.stderr.strip(),
            }

        return {
            "status": "SUCCESS",
            "ligand": ligand.name,
            "ligand_path": str(ligand),
            "pose": output_pose,
            "return_code":
                result.returncode,
            "failure_type": None,
            "atom_types":
                atom_types,
            "stdout":
                result.stdout.strip(),
            "stderr":
                result.stderr.strip(),
        }

    def _write_failure_csv(
        self,
        failures,
    ):

        fieldnames = [
            "ligand",
            "ligand_path",
            "return_code",
            "failure_type",
            "atom_types",
            "stderr",
            "stdout",
        ]

        with self.failure_csv.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as handle:

            writer = csv.DictWriter(
                handle,
                fieldnames=fieldnames,
            )

            writer.writeheader()

            for failure in failures:

                writer.writerow(
                    {
                        "ligand":
                            failure["ligand"],

                        "ligand_path":
                            failure[
                                "ligand_path"
                            ],

                        "return_code":
                            failure[
                                "return_code"
                            ],

                        "failure_type":
                            failure[
                                "failure_type"
                            ],

                        "atom_types":
                            ",".join(
                                failure[
                                    "atom_types"
                                ]
                            ),

                        "stderr":
                            failure[
                                "stderr"
                            ],

                        "stdout":
                            failure[
                                "stdout"
                            ],
                    }
                )

    def _write_summary(
        self,
        attempted,
        successes,
        failures,
    ):

        failure_types = {}

        for failure in failures:

            failure_type = (
                failure[
                    "failure_type"
                ]
            )

            failure_types[
                failure_type
            ] = (
                failure_types.get(
                    failure_type,
                    0,
                )
                + 1
            )

        summary = {
            "attempted":
                attempted,

            "successful":
                len(successes),

            "failed":
                len(failures),

            "reconciled":
                (
                    attempted
                    == len(successes)
                    + len(failures)
                ),

            "success_rate_percent":
                round(
                    (
                        len(successes)
                        / attempted
                        * 100
                    )
                    if attempted
                    else 0.0,
                    2,
                ),

            "failure_types":
                failure_types,

            "failure_report":
                str(
                    self.failure_csv
                ),
        }

        with self.summary_json.open(
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                summary,
                handle,
                indent=4,
            )

        return summary

    def run(self):

        print()

        print("=" * 60)

        print(
            "Running AutoDock Vina"
        )

        print("=" * 60)

        successful_results = []

        failures = []

        attempted = len(
            self.ligands
        )

        for index, ligand in enumerate(
            self.ligands,
            start=1,
        ):

            ligand_name = (
                Path(ligand).name
            )

            print(
                f"[{index}/{attempted}] "
                f"Docking {ligand_name}"
            )

            try:

                result = self.dock_one(
                    ligand
                )

            except Exception as error:

                result = {
                    "status": "FAILED",
                    "ligand": ligand_name,
                    "ligand_path":
                        str(ligand),
                    "pose": None,
                    "return_code": None,
                    "failure_type":
                        "PIPELINE_DOCKING_EXCEPTION",
                    "atom_types": [],
                    "stdout": "",
                    "stderr":
                        f"{type(error).__name__}: "
                        f"{error}",
                }

            if (
                result["status"]
                == "SUCCESS"
            ):

                successful_results.append(
                    {
                        "ligand":
                            result["ligand"],

                        "pose":
                            result["pose"],
                    }
                )

                print(
                    "  SUCCESS"
                )

            else:

                failures.append(
                    result
                )

                print(
                    "  FAILED"
                    f" | "
                    f"{result['failure_type']}"
                )

                if result[
                    "atom_types"
                ]:

                    print(
                        "  Atom types: "
                        + ", ".join(
                            result[
                                "atom_types"
                            ]
                        )
                    )

                print(
                    "  Continuing batch..."
                )

        self._write_failure_csv(
            failures
        )

        summary = (
            self._write_summary(
                attempted,
                successful_results,
                failures,
            )
        )

        print()

        print("=" * 60)

        print(
            "Docking Batch Summary"
        )

        print("=" * 60)

        print(
            f"Attempted      : "
            f"{summary['attempted']}"
        )

        print(
            f"Successful     : "
            f"{summary['successful']}"
        )

        print(
            f"Failed         : "
            f"{summary['failed']}"
        )

        print(
            f"Success rate   : "
            f"{summary['success_rate_percent']}%"
        )

        print(
            f"Count reconciled: "
            f"{summary['reconciled']}"
        )

        if failures:

            print()

            print(
                "Failure types:"
            )

            for (
                failure_type,
                count,
            ) in sorted(
                summary[
                    "failure_types"
                ].items()
            ):

                print(
                    f"  {failure_type}: "
                    f"{count}"
                )

        print()

        print(
            "Failure report:"
        )

        print(
            self.failure_csv
        )

        print()

        print(
            "Docking summary:"
        )

        print(
            self.summary_json
        )

        print("=" * 60)

        if not successful_results:

            raise RuntimeError(
                "All docking attempts failed. "
                "No successful poses are "
                "available for downstream "
                "analysis."
            )

        return successful_results