from pathlib import Path
import csv
import json
import subprocess

from src.docking.vina_engine import VinaEngine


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

        # Single source of truth for the Vina command line. Using the shared
        # engine here is what restores --seed and the configured sampling
        # parameters to production docking (see vina_engine.py).
        self.engine = VinaEngine(config)

        parallel = config.get("parallel", {}) or {}
        self.workers = (
            int(parallel.get("workers", 1))
            if parallel.get("enabled", False)
            else 1
        )

        # Hard wall-clock limit per ligand so a single pathological input can
        # never hang the whole screen. On timeout the ligand is failed and the
        # batch continues.
        docking_cfg = config.get("docking", {}) or {}
        self.timeout = int(
            docking_cfg.get("timeout_seconds", 600)
        )

        # "Dock anything" recovery: highly flexible ligands (e.g. macrocycles
        # whose rings Meeko opens into many rotatable bonds) can exceed the
        # per-ligand timeout at full exhaustiveness. Instead of dropping them,
        # retry once at reduced exhaustiveness with an extended timeout, and
        # record that the fallback protocol was used (kept transparent for
        # reproducibility / publication).
        self.timeout_retry = bool(
            docking_cfg.get("timeout_retry", True)
        )
        self.timeout_retry_exhaustiveness = int(
            docking_cfg.get("timeout_retry_exhaustiveness", 8)
        )
        self.timeout_retry_multiplier = float(
            docking_cfg.get("timeout_retry_multiplier", 2.0)
        )

    def _build_command(self, ligand, output_pose):
        """Build the production Vina command via the shared engine.

        Extracted so it can be unit-tested without running a subprocess; this
        is the regression guard for the "production dropped the seed" bug.
        """
        return self.engine.build_command(
            receptor=self.receptor,
            ligand=ligand,
            docking_box=self.box,
            output_pose=output_pose,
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

    def _classify_completed_run(
        self,
        result,
        ligand,
        output_pose,
        atom_types,
        fallback_protocol=None,
    ):
        """Turn a completed (non-timed-out) Vina run into a result record."""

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
            "fallback_protocol":
                fallback_protocol,
        }

    def _timeout_failure(self, ligand, atom_types, message):
        return {
            "status": "FAILED",
            "ligand": ligand.name,
            "ligand_path": str(ligand),
            "pose": None,
            "return_code": None,
            "failure_type": "VINA_TIMEOUT",
            "atom_types": atom_types,
            "stdout": "",
            "stderr": message,
        }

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

        command = self._build_command(
            ligand=ligand,
            output_pose=output_pose,
        )

        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                check=False,
                timeout=self.timeout,
            )
        except subprocess.TimeoutExpired:

            if not self.timeout_retry:
                return self._timeout_failure(
                    ligand,
                    atom_types,
                    f"Vina exceeded the {self.timeout}s per-ligand timeout "
                    "and was terminated.",
                )

            # "Dock anything" recovery: retry once at reduced exhaustiveness
            # with an extended timeout so a slow, highly flexible ligand is
            # docked rather than dropped.
            retry_timeout = int(
                self.timeout * self.timeout_retry_multiplier
            )

            print(
                f"  {ligand.name}: timed out at exhaustiveness "
                f"{self.engine.exhaustiveness}; retrying at exhaustiveness "
                f"{self.timeout_retry_exhaustiveness} "
                f"(timeout {retry_timeout}s)..."
            )

            if output_pose.exists():
                output_pose.unlink(missing_ok=True)

            retry_command = self.engine.build_command(
                receptor=self.receptor,
                ligand=ligand,
                docking_box=self.box,
                output_pose=output_pose,
                exhaustiveness=self.timeout_retry_exhaustiveness,
            )

            try:
                retry_result = subprocess.run(
                    retry_command,
                    capture_output=True,
                    text=True,
                    check=False,
                    timeout=retry_timeout,
                )
            except subprocess.TimeoutExpired:
                return self._timeout_failure(
                    ligand,
                    atom_types,
                    f"Vina exceeded the {self.timeout}s timeout and the "
                    f"{retry_timeout}s reduced-exhaustiveness retry "
                    f"(exhaustiveness {self.timeout_retry_exhaustiveness}) "
                    "also timed out.",
                )

            return self._classify_completed_run(
                retry_result,
                ligand,
                output_pose,
                atom_types,
                fallback_protocol=(
                    "reduced_exhaustiveness="
                    f"{self.timeout_retry_exhaustiveness}"
                ),
            )

        return self._classify_completed_run(
            result,
            ligand,
            output_pose,
            atom_types,
        )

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

        recovered = [
            success["ligand"]
            for success in successes
            if success.get("fallback_protocol")
        ]

        summary = {
            "attempted":
                attempted,

            "successful":
                len(successes),

            "recovered_via_timeout_retry":
                recovered,

            "recovered_count":
                len(recovered),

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

    def _dock_one_safe(self, ligand):
        """Dock one ligand, converting any exception into a failure record.

        Safe to run concurrently (docking is an I/O-bound external subprocess).
        """
        ligand_name = Path(ligand).name
        try:
            result = self.dock_one(ligand)
        except Exception as error:
            result = {
                "status": "FAILED",
                "ligand": ligand_name,
                "ligand_path": str(ligand),
                "pose": None,
                "return_code": None,
                "failure_type": "PIPELINE_DOCKING_EXCEPTION",
                "atom_types": [],
                "stdout": "",
                "stderr": f"{type(error).__name__}: {error}",
            }
        label = (
            "SUCCESS"
            if result["status"] == "SUCCESS"
            else f"FAILED | {result['failure_type']}"
        )
        print(f"  {ligand_name}: {label}")
        return result

    def _execute(self, ligands):
        """Dock all ligands (parallel if workers > 1) -> (successes, failures).

        Threads, not processes: each docking is an external Vina subprocess, so
        the GIL is released and there is no pickling overhead. Determinism is
        preserved - every ligand still receives the configured --seed.
        """
        if self.workers and self.workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=self.workers) as executor:
                results = list(executor.map(self._dock_one_safe, ligands))
        else:
            results = [self._dock_one_safe(ligand) for ligand in ligands]

        successes, failures = [], []
        for result in results:
            if result["status"] == "SUCCESS":
                successes.append(
                    {
                        "ligand": result["ligand"],
                        "pose": result["pose"],
                        "fallback_protocol":
                            result.get("fallback_protocol"),
                    }
                )
            else:
                failures.append(result)
        return successes, failures

    def run(self):

        print()

        print("=" * 60)

        print(
            "Running AutoDock Vina"
        )

        print("=" * 60)

        attempted = len(
            self.ligands
        )

        successful_results, failures = self._execute(
            self.ligands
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

        if summary.get("recovered_count"):

            print(
                f"Recovered (retry): "
                f"{summary['recovered_count']} at reduced exhaustiveness "
                f"[{', '.join(summary['recovered_via_timeout_retry'])}]"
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