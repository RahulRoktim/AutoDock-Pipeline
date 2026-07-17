"""
Fault-tolerant ligand preparation module.

Converts ligands from SDF to PDBQT using Meeko.

The primary preparation route is batch processing for performance.

Ligands that fail during batch preparation are isolated and retried
individually in diagnostic mode. This allows Meeko preparation errors
to be attributed to the exact compound that caused them.

Successfully prepared ligands are preserved for downstream docking.

Failed ligands are recorded in a CSV audit report and excluded from
downstream analysis.
"""

from pathlib import Path
import csv
import shutil
import subprocess
import tempfile


class LigandPreparation:

    def __init__(self, config, input_sdf=None):

        self.config = config

        # Accept an explicit input SDF (e.g. the standardized/protonated file
        # produced by LigandStandardizer). Falls back to the configured path so
        # existing callers keep working unchanged.
        self.input_sdf = Path(
            input_sdf
            if input_sdf is not None
            else config["paths"]["ligands"]
        )

        self.output_directory = (
            Path(config["paths"]["pdbqt"])
            / "ligands"
        )

        self.output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.report_directory = Path(
            config["paths"]["reports"]
        )

        self.report_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.failure_report = (
            self.report_directory
            / "failed_ligands.csv"
        )

        self.meeko_command = self.config[
            "tools"
        ][
            "meeko"
        ][
            "ligand_command"
        ]

    def run(self):

        if not self.input_sdf.exists():

            raise FileNotFoundError(
                f"Ligand file not found:\n"
                f"{self.input_sdf}"
            )

        self._clear_previous_pdbqt_files()

        sdf_records = self._read_sdf_records()

        input_ligands = [
            record["name"]
            for record in sdf_records
        ]

        result = self._run_batch_preparation()

        ligands = self._get_prepared_ligands()

        prepared_names = {
            ligand.stem
            for ligand in ligands
        }

        failed_records = [
            record
            for record in sdf_records
            if record["name"] not in prepared_names
        ]

        failed_ligands = []

        if failed_records:

            print()
            print("=" * 60)
            print("Ligand Preparation Diagnostic Retry")
            print("=" * 60)

            print(
                f"Failed batch ligands : "
                f"{len(failed_records)}"
            )

            print(
                "Running isolated diagnostic preparation..."
            )

            print("=" * 60)
            print()

            failed_ligands = (
                self._diagnose_failed_ligands(
                    failed_records
                )
            )

        self._write_failure_report(
            failed_ligands
        )

        ligands = self._get_prepared_ligands()

        self._print_summary(
            requested=len(input_ligands),
            prepared=len(ligands),
            failed_ligands=failed_ligands,
            returncode=result.returncode,
        )

        if not ligands:

            raise RuntimeError(
                "\n".join(
                    [
                        (
                            "Ligand preparation failed "
                            "completely."
                        ),
                        "",
                        (
                            "No ligand PDBQT files were "
                            "generated."
                        ),
                        "",
                        "Meeko stdout:",
                        result.stdout,
                        "",
                        "Meeko stderr:",
                        result.stderr,
                    ]
                )
            )

        return ligands

    def _run_batch_preparation(self):

        command = [

            self.meeko_command,

            "-i",
            str(self.input_sdf),

            "--multimol_outdir",
            str(self.output_directory),

        ]

        return subprocess.run(
            command,
            capture_output=True,
            text=True,
        )

    def _get_prepared_ligands(self):

        return sorted(
            self.output_directory.glob(
                "*.pdbqt"
            )
        )

    def _clear_previous_pdbqt_files(self):

        for pdbqt_file in (
            self.output_directory.glob(
                "*.pdbqt"
            )
        ):

            pdbqt_file.unlink()

    def _read_sdf_records(self):

        text = self.input_sdf.read_text(
            encoding="utf-8",
            errors="replace",
        )

        raw_records = text.split(
            "$$$$"
        )

        records = []

        for raw_record in raw_records:

            if not raw_record.strip():

                continue

            normalized_record = (
                raw_record.strip("\r\n")
                + "\n$$$$\n"
            )

            first_line = (
                normalized_record
                .splitlines()[0]
                .strip()
            )

            if not first_line:

                continue

            records.append(
                {
                    "name": first_line,
                    "sdf": normalized_record,
                }
            )

        return records

    def _diagnose_failed_ligands(
        self,
        failed_records,
    ):

        failures = []

        total = len(
            failed_records
        )

        for index, record in enumerate(
            failed_records,
            start=1,
        ):

            molecule_name = record["name"]

            print(
                f"[{index}/{total}] "
                f"Diagnosing {molecule_name}"
            )

            diagnostic = (
                self._run_isolated_preparation(
                    record
                )
            )

            if diagnostic["prepared"]:

                print(
                    "  RECOVERED"
                )

                continue

            reason = self._classify_failure(
                diagnostic["stdout"],
                diagnostic["stderr"],
            )

            print(
                f"  FAILED | {reason}"
            )

            failures.append(
                {
                    "compound_id": molecule_name,
                    "stage": "ligand_preparation",
                    "status": "FAILED",
                    "reason": reason,
                }
            )

        return failures

    def _run_isolated_preparation(
        self,
        record,
    ):

        molecule_name = record["name"]

        with tempfile.TemporaryDirectory() as temp_dir:

            temp_directory = Path(
                temp_dir
            )

            input_file = (
                temp_directory
                / "diagnostic.sdf"
            )

            diagnostic_output = (
                temp_directory
                / "output"
            )

            diagnostic_output.mkdir(
                parents=True,
                exist_ok=True,
            )

            input_file.write_text(
                record["sdf"],
                encoding="utf-8",
            )

            command = [

                self.meeko_command,

                "-i",
                str(input_file),

                "--multimol_outdir",
                str(diagnostic_output),

            ]

            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
            )

            generated_files = list(
                diagnostic_output.glob(
                    "*.pdbqt"
                )
            )

            if generated_files:

                destination = (
                    self.output_directory
                    / f"{molecule_name}.pdbqt"
                )

                shutil.copy2(
                    generated_files[0],
                    destination,
                )

                return {
                    "prepared": True,
                    "stdout": result.stdout,
                    "stderr": result.stderr,
                    "returncode": result.returncode,
                }

            return {
                "prepared": False,
                "stdout": result.stdout,
                "stderr": result.stderr,
                "returncode": result.returncode,
            }

    def _classify_failure(
        self,
        stdout,
        stderr,
    ):

        output = "\n".join(
            [
                stdout or "",
                stderr or "",
            ]
        )

        normalized = output.lower()

        if "non finite charge" in normalized:

            return (
                "Non-finite partial charge "
                "generated during Meeko preparation"
            )

        if "none type" in normalized:

            return (
                "Unsupported or undefined "
                "AutoDock atom type"
            )

        if (
            "fragments" in normalized
            and "must have 1" in normalized
        ):

            return (
                "Multiple molecular fragments "
                "detected"
            )

        if "not labeled as 3d" in normalized:

            return (
                "Invalid or missing 3D molecular "
                "coordinates"
            )

        if "nan" in normalized:

            return (
                "Non-finite numerical value "
                "generated during preparation"
            )

        if "atom type" in normalized:

            return (
                "Unsupported AutoDock atom type"
            )

        if "charge" in normalized:

            return (
                "Partial charge assignment failure"
            )

        error_lines = []

        for line in output.splitlines():

            stripped = line.strip()

            lowered = stripped.lower()

            if not stripped:

                continue

            if (
                "error" in lowered
                or "failed" in lowered
                or "exception" in lowered
            ):

                error_lines.append(
                    stripped
                )

        if error_lines:

            return " | ".join(
                error_lines[:3]
            )

        return (
            "Meeko did not generate a PDBQT "
            "file during isolated preparation"
        )

    def _write_failure_report(
        self,
        failed_ligands,
    ):

        fieldnames = [
            "compound_id",
            "stage",
            "status",
            "reason",
        ]

        with self.failure_report.open(
            "w",
            newline="",
            encoding="utf-8",
        ) as csv_file:

            writer = csv.DictWriter(
                csv_file,
                fieldnames=fieldnames,
            )

            writer.writeheader()

            writer.writerows(
                failed_ligands
            )

    def _print_summary(
        self,
        requested,
        prepared,
        failed_ligands,
        returncode,
    ):

        failed = len(
            failed_ligands
        )

        if requested:

            success_rate = (
                prepared
                / requested
                * 100
            )

        else:

            success_rate = 0.0

        print()
        print("=" * 60)
        print("Ligand Preparation Summary")
        print("=" * 60)

        print(
            f"Requested    : {requested}"
        )

        print(
            f"Prepared     : {prepared}"
        )

        print(
            f"Failed       : {failed}"
        )

        print(
            f"Success Rate : "
            f"{success_rate:.2f}%"
        )

        print(
            f"Meeko Code   : "
            f"{returncode}"
        )

        if failed:

            print()
            print(
                "Failed ligands were excluded "
                "from downstream analysis."
            )

            print(
                "Failure report:"
            )

            print(
                self.failure_report
            )

        print("=" * 60)
        print()