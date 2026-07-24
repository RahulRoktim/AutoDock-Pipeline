"""
protein_converter.py

Automatic receptor PDB -> PDBQT conversion using Meeko.

Features:
- Detects alternate-location residues directly from the PDB.
- Selects one altloc per residue using occupancy.
- Uses atom coverage as the first tie-break.
- Uses alphabetical altloc ID as the final deterministic tie-break.
- Passes residue-specific selections to Meeko with --wanted_altloc.
- Does not hardcode protein IDs, chains, residue numbers, or altloc IDs.
- Preserves preparation provenance in JSON.
"""

import json
import os
import shutil
import subprocess

from collections import defaultdict
from pathlib import Path


class ProteinConverter:

    def __init__(self, config, input_pdb=None):

        self.config = config

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        # Accept an already-prepared (e.g. protonated) receptor PDB. Falls back
        # to the configured raw path so existing callers keep working.
        self.input_pdb = Path(
            input_pdb
            if input_pdb is not None
            else config["paths"]["protein"]
        )

        if not self.input_pdb.is_absolute():

            self.input_pdb = (
                self.project_root
                / self.input_pdb
            )

        self.input_pdb = (
            self.input_pdb.resolve()
        )

        self.output_directory = Path(
            config["paths"]["pdbqt"]
        )

        if not self.output_directory.is_absolute():

            self.output_directory = (
                self.project_root
                / self.output_directory
            )

        self.output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.output_basename = (
            self.output_directory
            / "receptor"
        )

        self.output_pdbqt = Path(
            str(self.output_basename)
            + ".pdbqt"
        )

        self.provenance_file = (
            self.output_directory
            / "receptor_preparation.json"
        )

        # The receptor actually handed to Meeko. Defaults to the raw input, but
        # run() replaces it with a hetero-stripped copy (see
        # _write_receptor_without_ligands) so the co-crystal ligand cannot end
        # up inside the docking receptor.
        self.meeko_input = self.input_pdb
        self._stripped_hetero = {}
        self._dropped_chains = {}

    def _inspect_altlocs(self):

        altlocs = defaultdict(
            lambda: defaultdict(
                lambda: {
                    "atoms": set(),
                    "occupancies": [],
                }
            )
        )

        with self.input_pdb.open(
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as handle:

            for line in handle:

                if not line.startswith(
                    ("ATOM  ", "HETATM")
                ):

                    continue

                altloc = (
                    line[16]
                    .strip()
                )

                if not altloc:

                    continue

                chain = (
                    line[21]
                    .strip()
                )

                residue_number = (
                    line[22:26]
                    .strip()
                )

                insertion_code = (
                    line[26]
                    .strip()
                )

                atom_name = (
                    line[12:16]
                    .strip()
                )

                residue_id = (
                    f"{chain}:"
                    f"{residue_number}"
                    f"{insertion_code}"
                )

                try:

                    occupancy = float(
                        line[54:60]
                        .strip()
                    )

                except ValueError:

                    occupancy = 0.0

                altlocs[
                    residue_id
                ][
                    altloc
                ][
                    "atoms"
                ].add(
                    atom_name
                )

                altlocs[
                    residue_id
                ][
                    altloc
                ][
                    "occupancies"
                ].append(
                    occupancy
                )

        return altlocs

    def _select_altlocs(self):

        altlocs = (
            self._inspect_altlocs()
        )

        selections = {}

        diagnostics = {}

        for residue_id in sorted(
            altlocs
        ):

            variants = (
                altlocs[
                    residue_id
                ]
            )

            ranked = []

            variant_report = {}

            for altloc, data in (
                variants.items()
            ):

                atom_count = len(
                    data["atoms"]
                )

                total_occupancy = sum(
                    data["occupancies"]
                )

                mean_occupancy = (
                    total_occupancy
                    / len(
                        data["occupancies"]
                    )
                    if data[
                        "occupancies"
                    ]
                    else 0.0
                )

                variant_report[
                    altloc
                ] = {
                    "atom_count":
                        atom_count,
                    "total_occupancy":
                        round(
                            total_occupancy,
                            6,
                        ),
                    "mean_occupancy":
                        round(
                            mean_occupancy,
                            6,
                        ),
                }

                ranked.append(
                    (
                        total_occupancy,
                        atom_count,
                        altloc,
                    )
                )

            ranked.sort(
                key=lambda item: (
                    -item[0],
                    -item[1],
                    item[2],
                )
            )

            selected_altloc = (
                ranked[0][2]
            )

            selections[
                residue_id
            ] = selected_altloc

            diagnostics[
                residue_id
            ] = {
                "variants":
                    variant_report,
                "selected_altloc":
                    selected_altloc,
                "selection_policy":
                    (
                        "highest_total_occupancy"
                        "_then_atom_coverage"
                        "_then_alphabetical"
                    ),
            }

        return (
            selections,
            diagnostics,
        )

    def _wanted_altloc_argument(
        self,
        selections,
    ):

        if not selections:

            return None

        assignments = []

        for residue_id in sorted(
            selections
        ):

            altloc = (
                selections[
                    residue_id
                ]
            )

            assignments.append(
                f"{residue_id}={altloc}"
            )

        return ",".join(
            assignments
        )

    def _write_receptor_without_ligands(self):
        """Strip co-crystal ligands / heteroatoms before PDBQT conversion.

        Root-cause fix (diagnostic fix E). If the receptor handed to Meeko still
        contains its co-crystallised ligand, Meeko writes that ligand into the
        receptor PDBQT (as ATOM records), physically occupying the binding site.
        Every subsequent docking - including the redocking control - is then
        forced into leftover surface space, which is what made redocking fail at
        ~8 A and produced weak, scattered screening poses across all targets.

        Policy: keep every protein ATOM record; drop HETATM records (co-crystal
        ligand, waters, buffer) EXCEPT resnames listed in protein.keep_hetero
        (for genuine catalytic cofactors / structural metals such as ZN, MG,
        MN, FE, CA, HEM). Header/TER/END lines are preserved unchanged.
        Keeping ATOM records avoids any dependence on residue naming (e.g. the
        HID/HIE/CYX variants produced by pKa-aware protonation).

        Chain isolation: if protein.keep_chains is set, only those chains are
        retained. This is essential for fusion constructs / crystallisation tags
        (e.g. an MBP-fused target, where the tag has its own binding pocket) and
        multi-chain complexes, so docking targets the intended protein rather
        than a chaperone or an irrelevant chain.
        """
        protein_cfg = self.config.get("protein", {}) or {}
        strip_hetero = protein_cfg.get("strip_hetero", True)

        keep_chains = {
            str(c).strip().upper()
            for c in (protein_cfg.get("keep_chains") or [])
            if str(c).strip()
        }

        # Nothing requested -> hand back the input untouched.
        if not strip_hetero and not keep_chains:
            return self.input_pdb

        keep_hetero = {
            str(code).strip().upper()
            for code in (protein_cfg.get("keep_hetero") or [])
            if str(code).strip()
        }

        text = self.input_pdb.read_text(
            encoding="utf-8", errors="ignore"
        )

        # Safety net: if keep_chains is set but NONE of the requested chains
        # exist in THIS structure, disable chain filtering (keep all) so a
        # target-specific keep_chains left over from a different receptor can
        # never empty the docking receptor.
        if keep_chains:
            present = {
                line[21:22].strip().upper()
                for line in text.splitlines()
                if line.startswith("ATOM  ") and line[21:22].strip()
            }
            if not (keep_chains & present):
                print(
                    f"[chains] keep_chains {sorted(keep_chains)} not present in "
                    f"this structure (chains: {sorted(present)}); keeping ALL "
                    "chains to avoid an empty receptor."
                )
                keep_chains = set()

        kept_lines = []
        stripped = {}
        dropped_chains = {}

        for line in text.splitlines():

            is_coordinate = line.startswith(("ATOM  ", "HETATM"))

            # Chain isolation (drop fusion tags / irrelevant chains).
            if keep_chains and is_coordinate:
                chain = line[21:22].strip().upper()
                if chain not in keep_chains:
                    label = chain or "?"
                    dropped_chains[label] = dropped_chains.get(label, 0) + 1
                    continue

            # Heteroatom stripping.
            if strip_hetero and line.startswith("HETATM"):
                resname = line[17:20].strip().upper()
                if resname in keep_hetero:
                    kept_lines.append(line)
                else:
                    stripped[resname] = stripped.get(resname, 0) + 1
                continue

            kept_lines.append(line)

        cleaned = (
            self.output_directory
            / "receptor_protein_only.pdb"
        )
        cleaned.write_text(
            "\n".join(kept_lines) + "\n",
            encoding="utf-8",
        )

        self._stripped_hetero = stripped
        self._dropped_chains = dropped_chains
        return cleaned

    def _build_command(
        self,
        wanted_altloc,
    ):

        command = [
            self.config[
                "tools"
            ][
                "meeko"
            ][
                "receptor_command"
            ],

            "--read_pdb",
            str(
                self.meeko_input
            ),

            "-o",
            str(
                self.output_basename
            ),

            "-p",
        ]

        allow_bad_residues = (
            self.config[
                "protein"
            ].get(
                "allow_bad_residues",
                False,
            )
        )

        if allow_bad_residues:

            command.append(
                "-a"
            )

        if wanted_altloc:

            command.extend(
                [
                    "--wanted_altloc",
                    wanted_altloc,
                ]
            )

        return command

    def _write_provenance(
        self,
        selections,
        diagnostics,
        wanted_altloc,
        command,
        status,
        method="meeko",
        notes=None,
    ):

        report = {
            "status":
                status,
            "preparation_method":
                method,
            "notes":
                notes,
            "input_receptor":
                str(
                    self.input_pdb
                ),
            "meeko_input_receptor":
                str(
                    self.meeko_input
                ),
            "stripped_heteroatoms":
                self._stripped_hetero,
            "keep_chains":
                (self.config.get("protein", {}) or {}).get(
                    "keep_chains", []
                ),
            "dropped_chains":
                self._dropped_chains,
            "prepared_receptor":
                str(
                    self.output_pdbqt
                ),
            "altloc_policy":
                (
                    "PER_RESIDUE_OCCUPANCY_AWARE"
                ),
            "altloc_residue_count":
                len(
                    selections
                ),
            "selected_altlocs":
                selections,
            "altloc_diagnostics":
                diagnostics,
            "meeko_wanted_altloc":
                wanted_altloc,
            "allow_bad_residues":
                self.config[
                    "protein"
                ].get(
                    "allow_bad_residues",
                    False,
                ),
            "meeko_command":
                command,
        }

        with self.provenance_file.open(
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                report,
                handle,
                indent=4,
            )

    # ---- template-free fallback receptor preparation --------------------

    @staticmethod
    def _summarise_meeko_error(log):
        """Extract a one-line human reason from Meeko's crash output."""
        lower = log.lower()
        for line in log.splitlines():
            low = line.lower()
            if "expected" in low and "padding" in low:
                return line.strip()
        if "excess inter-residue bond" in lower:
            return (
                "excess inter-residue bonds - Meeko polymer templating "
                "(disulfide / modified residue / unusual connectivity)"
            )
        if "runtimeerror" in lower:
            for line in reversed(log.splitlines()):
                if "runtimeerror" in line.lower() and line.strip():
                    return line.strip()
        return "Meeko returned a non-zero exit code"

    @staticmethod
    def _pdb_has_hydrogens(pdb_path):
        try:
            with open(pdb_path, encoding="utf-8", errors="ignore") as handle:
                for line in handle:
                    if line.startswith(("ATOM  ", "HETATM")):
                        element = line[76:78].strip()
                        name = line[12:16].strip()
                        if element == "H" or name.startswith("H"):
                            return True
        except OSError:
            pass
        return False

    @staticmethod
    def _valid_pdbqt(path):
        """A usable receptor PDBQT exists and contains atom records."""
        if not path.exists() or path.stat().st_size == 0:
            return False
        try:
            with open(path, encoding="utf-8", errors="ignore") as handle:
                for line in handle:
                    if line.startswith(("ATOM", "HETATM")):
                        return True
        except OSError:
            return False
        return False

    def _run_tool(self, command, timeout=300):
        try:
            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
                cwd=str(self.project_root),
                timeout=timeout,
            )
            return result.returncode, f"{result.stdout}\n{result.stderr}".strip()
        except FileNotFoundError:
            return 127, "executable not found"
        except subprocess.TimeoutExpired:
            return 124, "timed out"
        except Exception as error:  # never let the fallback itself crash run()
            return 1, f"{type(error).__name__}: {error}"

    def _fallback_receptor_prep(self):
        """Prepare the receptor PDBQT without Meeko's polymer templating.

        Tries, in order: ADFR/MGLTools ``prepare_receptor`` (best typing, if
        present) then OpenBabel ``-xr`` rigid export (portable). Returns
        ``(success, method, attempts)`` where attempts is a list of
        ``(tool, returncode, log_tail)`` for provenance.
        """
        receptor_pdb = self.meeko_input
        out = self.output_pdbqt
        tools_cfg = self.config.get("tools", {}) or {}
        attempts = []

        # 1) ADFRsuite / MGLTools prepare_receptor (template-free, good typing).
        configured = (tools_cfg.get("prepare_receptor", {}) or {}).get(
            "executable"
        )
        candidates = [
            configured,
            shutil.which("prepare_receptor"),
            shutil.which("prepare_receptor4.py"),
        ]
        for exe in candidates:
            if not exe:
                continue
            if out.exists():
                out.unlink()
            code, log = self._run_tool([
                str(exe),
                "-r", str(receptor_pdb),
                "-o", str(out),
                "-A", "checkhydrogens",
            ])
            attempts.append(("prepare_receptor", code, log[-400:]))
            if code == 0 and self._valid_pdbqt(out):
                return True, "prepare_receptor (ADFR/MGLTools)", attempts
            break  # an executable existed but failed; move to OpenBabel

        # 2) OpenBabel rigid-receptor export (portable). Supports OpenBabel
        #    living in a SEPARATE conda env - common when the pipeline env's
        #    Python is too new for the openbabel package (e.g. a Python 3.13
        #    base, for which conda-forge has no openbabel build). Set
        #    tools.obabel.conda_env and it is invoked via `conda run -n <env>`,
        #    which activates that env so OpenBabel finds its data files. The
        #    obabel binary is a standalone CLI, so its env's Python version is
        #    irrelevant to the (possibly newer) pipeline interpreter.
        obabel_cfg = tools_cfg.get("obabel", {}) or {}
        obabel_env = obabel_cfg.get("conda_env")
        obabel_exe = obabel_cfg.get("executable") or shutil.which("obabel")
        if obabel_env or obabel_exe:
            if out.exists():
                out.unlink()
            # Resolve the real conda launcher. A bare "conda" often fails to
            # resolve from a Python subprocess on Windows (conda is a .bat /
            # lives in Scripts); CONDA_EXE is always exported inside an
            # activated conda environment and points at the full conda.exe.
            conda_exe = (
                os.environ.get("CONDA_EXE")
                or shutil.which("conda")
                or "conda"
            )
            prefix = (
                [conda_exe, "run", "-n", str(obabel_env), "obabel"]
                if obabel_env
                else [str(obabel_exe)]
            )
            command = prefix + [str(receptor_pdb)]
            if not self._pdb_has_hydrogens(receptor_pdb):
                command.append("-h")  # add hydrogens only if the PDB lacks them
            command += ["-O", str(out), "-xr"]
            code, log = self._run_tool(command)
            attempts.append(("obabel", code, log[-400:]))
            if code == 0 and self._valid_pdbqt(out):
                label = (
                    f"OpenBabel (-xr, conda env '{obabel_env}')"
                    if obabel_env else "OpenBabel (-xr)"
                )
                return True, label, attempts

        return False, None, attempts

    def run(self):

        print()
        print("=" * 60)

        print(
            "Receptor PDBQT Preparation"
        )

        print("=" * 60)

        if not self.input_pdb.exists():

            raise FileNotFoundError(
                f"Input receptor not found: "
                f"{self.input_pdb}"
            )

        print(
            "Input receptor : "
            f"{self.input_pdb}"
        )

        # Remove the co-crystal ligand / heteroatoms so the docking pocket is
        # not blocked (diagnostic fix E). Meeko is then run on this clean copy.
        self.meeko_input = (
            self._write_receptor_without_ligands()
        )

        if self._stripped_hetero:
            print(
                "Heteroatoms removed: "
                + ", ".join(
                    f"{name} x{count}"
                    for name, count in sorted(
                        self._stripped_hetero.items()
                    )
                )
            )
            print(
                "Docking receptor  : "
                f"{self.meeko_input.name} (protein only)"
            )
        else:
            print(
                "Heteroatoms removed: none "
                "(receptor already ligand-free)"
            )

        if self._dropped_chains:
            keep_chains = (
                self.config.get("protein", {}) or {}
            ).get("keep_chains", [])
            print(
                "Chains dropped     : "
                + ", ".join(
                    f"{name} ({count} atoms)"
                    for name, count in sorted(
                        self._dropped_chains.items()
                    )
                )
                + "  (kept: "
                + ", ".join(str(c) for c in keep_chains)
                + ")"
            )

        (
            selections,
            diagnostics,
        ) = self._select_altlocs()

        wanted_altloc = (
            self._wanted_altloc_argument(
                selections
            )
        )

        print(
            "Altloc policy  : "
            "PER-RESIDUE OCCUPANCY-AWARE"
        )

        print(
            "Altloc residues: "
            f"{len(selections)}"
        )

        if selections:

            print()

            print(
                "Selected alternate locations:"
            )

            for residue_id in sorted(
                selections
            ):

                print(
                    f"  {residue_id}"
                    f" -> "
                    f"{selections[residue_id]}"
                )

        command = (
            self._build_command(
                wanted_altloc
            )
        )

        allow_bad_residues = (
            self.config[
                "protein"
            ].get(
                "allow_bad_residues",
                False,
            )
        )

        print()

        print(
            "Bad residues   : "
            f"{'ALLOW REMOVAL' if allow_bad_residues else 'STRICT'}"
        )

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            cwd=str(
                self.project_root
            ),
        )

        meeko_ok = (
            result.returncode == 0
            and self.output_pdbqt.exists()
            and self.output_pdbqt.stat().st_size > 0
        )

        if meeko_ok:

            self._write_provenance(
                selections,
                diagnostics,
                wanted_altloc,
                command,
                "PREPARED",
                method="meeko",
            )

            print()
            print(
                "Prepared receptor: "
                f"{self.output_pdbqt}"
            )
            print(
                "Preparation      : SUCCESS"
            )

        else:

            # Meeko's modern polymer builder crashes on some structures
            # (e.g. "Expected N paddings ... but got M" from disulfides,
            # modified residues, or unusual connectivity). Rather than losing
            # the whole run, fall back to a template-free converter
            # (ADFR prepare_receptor / OpenBabel) that does not do polymer
            # templating and therefore accepts these structures. Same
            # graceful-degradation contract used elsewhere in the pipeline.
            meeko_log = f"{result.stdout}\n{result.stderr}".strip()
            reason = self._summarise_meeko_error(meeko_log)

            print()
            print(
                "WARNING: Meeko receptor preparation failed "
                f"({reason})."
            )
            print(
                "Attempting template-free fallback "
                "(prepare_receptor / OpenBabel)..."
            )

            fallback_ok, fallback_method, attempts = (
                self._fallback_receptor_prep()
            )

            notes = {
                "meeko_error": reason,
                "meeko_log_tail": meeko_log[-800:],
                "fallback_attempts": [
                    {"tool": tool, "returncode": code, "log_tail": log}
                    for (tool, code, log) in attempts
                ],
            }

            if fallback_ok:

                self._write_provenance(
                    selections,
                    diagnostics,
                    wanted_altloc,
                    command,
                    "PREPARED_FALLBACK",
                    method=fallback_method,
                    notes=notes,
                )

                print()
                print(
                    "Prepared receptor: "
                    f"{self.output_pdbqt}"
                )
                print(
                    "Preparation      : SUCCESS via "
                    f"{fallback_method} (Meeko fell back)"
                )
                print(
                    "NOTE: template-free prep skips Meeko's polymer chemistry; "
                    "atom typing/protonation is coarser but poses remain valid "
                    "for Vina. Confirm protonation if H-bond detail is critical."
                )

            else:

                self._write_provenance(
                    selections,
                    diagnostics,
                    wanted_altloc,
                    command,
                    "FAILED",
                    method="none",
                    notes=notes,
                )

                raise RuntimeError(
                    "\n".join(
                        [
                            "",
                            "Protein preparation failed "
                            "(Meeko AND template-free fallback).",
                            "",
                            f"Meeko error: {reason}",
                            "",
                            "Meeko output:",
                            "",
                            meeko_log,
                            "",
                            "Fallback attempts:",
                        ]
                        + [
                            f"  {tool}: exit {code}"
                            for (tool, code, _log) in attempts
                        ]
                        + [
                            "",
                            "Fix: install ADFRsuite (prepare_receptor) or "
                            "OpenBabel (obabel), or set "
                            "tools.obabel.executable in config.yaml.",
                        ]
                    )
                )

        print()

        print(
            "Preparation provenance:"
        )

        print(
            self.provenance_file
        )

        print("=" * 60)

        return self.output_pdbqt