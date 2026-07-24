"""
pocket_detector.py

Binding-pocket detection using P2Rank.

Supports both absolute and project-relative P2Rank executable paths.

Project-relative tool paths are resolved to absolute paths before
subprocess execution. This allows portable GitHub configuration while
maintaining reliable execution on Windows.
"""

from pathlib import Path
import subprocess

import pandas as pd


class PocketDetector:

    def __init__(self, config):

        self.config = config

        self.project_root = Path.cwd().resolve()

        raw_receptor = Path(
            config["paths"]["protein"]
        )

        if not raw_receptor.is_absolute():

            raw_receptor = (
                self.project_root
                / raw_receptor
            )

        raw_receptor = raw_receptor.resolve()

        # Prefer the cleaned, chain-isolated, ligand-free protein written by
        # ProteinConverter (which runs first). This is what makes
        # protein.keep_chains actually control the pocket/box for ligand-free
        # targets - otherwise p2rank runs on the full structure and can still
        # place the box on a fusion tag or additive. Falls back to the raw
        # receptor when the cleaned copy is absent.
        cleaned_receptor = (
            self.project_root
            / "output"
            / "pdbqt"
            / "receptor_protein_only.pdb"
        ).resolve()

        self.receptor = (
            cleaned_receptor
            if cleaned_receptor.exists()
            else raw_receptor
        )

        self.output = (
            self.project_root
            / "output"
            / "pockets"
        ).resolve()

        self.output.mkdir(
            parents=True,
            exist_ok=True,
        )

        configured_p2rank = Path(
            config[
                "tools"
            ][
                "p2rank"
            ][
                "executable"
            ]
        )

        if configured_p2rank.is_absolute():

            self.p2rank = (
                configured_p2rank.resolve()
            )

        else:

            self.p2rank = (
                self.project_root
                / configured_p2rank
            ).resolve()

    def validate_p2rank(self):

        if not self.p2rank.exists():

            raise FileNotFoundError(
                "\n".join(
                    [
                        "P2Rank executable not found.",
                        "",
                        (
                            f"Configured executable:"
                        ),
                        str(self.p2rank),
                        "",
                        (
                            "Check config/tools.yaml "
                            "and verify the local "
                            "P2Rank installation."
                        ),
                    ]
                )
            )

        if not self.p2rank.is_file():

            raise RuntimeError(
                "\n".join(
                    [
                        (
                            "Configured P2Rank path "
                            "is not a file."
                        ),
                        "",
                        str(self.p2rank),
                    ]
                )
            )

    def run_p2rank(self):

        self.validate_p2rank()

        command = [

            str(self.p2rank),

            "predict",

            "-f",

            str(self.receptor),

            "-o",

            str(self.output),

        ]

        print()
        print("=" * 60)
        print("P2Rank Pocket Detection")
        print("=" * 60)

        print(
            f"Executable : {self.p2rank}"
        )

        print(
            f"Receptor   : {self.receptor}"
        )

        print(
            f"Output      : {self.output}"
        )

        print("=" * 60)
        print()

        result = subprocess.run(

            command,

            cwd=str(self.p2rank.parent),

            capture_output=True,

            text=True,

        )

        if result.stdout:

            print(result.stdout)

        if result.returncode != 0:

            raise RuntimeError(
                "\n".join(
                    [
                        "P2Rank execution failed.",
                        "",
                        (
                            f"Return code: "
                            f"{result.returncode}"
                        ),
                        "",
                        "Executable:",
                        str(self.p2rank),
                        "",
                        "P2Rank stdout:",
                        result.stdout or "",
                        "",
                        "P2Rank stderr:",
                        result.stderr or "",
                    ]
                )
            )

    def load_predictions(self):

        csv_file = (
            self.output
            / (
                f"{self.receptor.name}"
                "_predictions.csv"
            )
        )

        if not csv_file.exists():

            csv_files = sorted(
                self.output.glob(
                    "*_predictions.csv"
                )
            )

            if not csv_files:

                raise FileNotFoundError(
                    "\n".join(
                        [
                            (
                                "No P2Rank prediction "
                                "CSV found."
                            ),
                            "",
                            "Search directory:",
                            str(self.output),
                        ]
                    )
                )

            csv_file = csv_files[0]

        dataframe = pd.read_csv(
            csv_file
        )

        dataframe.columns = (
            dataframe.columns.str.strip()
        )

        if dataframe.empty:

            raise RuntimeError(
                "P2Rank prediction table is empty."
            )

        required_columns = {

            "center_x",
            "center_y",
            "center_z",

        }

        missing_columns = (
            required_columns
            - set(dataframe.columns)
        )

        if missing_columns:

            raise RuntimeError(
                "\n".join(
                    [
                        (
                            "P2Rank prediction table "
                            "is missing required "
                            "columns."
                        ),
                        "",
                        (
                            "Missing columns: "
                            + ", ".join(
                                sorted(
                                    missing_columns
                                )
                            )
                        ),
                        "",
                        (
                            "Available columns: "
                            + ", ".join(
                                dataframe.columns
                            )
                        ),
                    ]
                )
            )

        return dataframe

    def best_pocket(
        self,
        dataframe,
    ):

        return dataframe.iloc[0]

    # -- adaptive search-box derivation (audit finding C2) ------------------

    @staticmethod
    def _clamp(value, low, high):
        return max(low, min(value, high))

    @staticmethod
    def box_from_coordinates(coordinates, padding, min_size, max_size):
        """Axis-aligned box enclosing the given atom coordinates.

        Pure and unit-testable. The center is the midpoint of the coordinate
        extent; each edge is the span plus 2 * padding, clamped to
        [min_size, max_size] so the box is neither degenerate nor unbounded.
        """
        def axis(values):
            low, high = min(values), max(values)
            center = (low + high) / 2.0
            size = PocketDetector._clamp(
                (high - low) + 2.0 * padding, min_size, max_size
            )
            return round(center, 3), round(size, 3)

        center_x, size_x = axis([c[0] for c in coordinates])
        center_y, size_y = axis([c[1] for c in coordinates])
        center_z, size_z = axis([c[2] for c in coordinates])

        return {
            "center_x": center_x, "center_y": center_y, "center_z": center_z,
            "size_x": size_x, "size_y": size_y, "size_z": size_z,
        }

    @staticmethod
    def parse_residue_ids(raw):
        """Parse a P2Rank ``residue_ids`` field ('A_123 A_124') to {(chain, num)}."""
        residues = set()
        if raw is None:
            return residues
        for token in str(raw).split():
            if "_" not in token:
                continue
            chain, _, resnum = token.partition("_")
            digits = "".join(ch for ch in resnum if ch.isdigit() or ch == "-")
            if digits:
                residues.add((chain.strip(), int(digits)))
        return residues

    def pocket_residue_coordinates(self, residue_ids):
        """Atom coordinates of the given residues, read from the receptor PDB."""
        coordinates = []
        with self.receptor.open("r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.startswith(("ATOM  ", "HETATM")):
                    continue
                chain = line[21].strip()
                try:
                    resnum = int(line[22:26])
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                if (chain, resnum) in residue_ids:
                    coordinates.append((x, y, z))
        return coordinates

    # -- co-crystal reference-ligand box (diagnostic fix A) -----------------
    # Redocking validation already builds its search box from the
    # crystallographic ligand coordinates (RedockingValidator._calculate_box).
    # Production screening, however, used the blind P2Rank rank-1 pocket, so the
    # box that was *validated* by redocking was NOT the box used to *screen*.
    # For co-crystallised targets, box_mode="reference_ligand" centres the
    # production box on the same reference-ligand envelope, so redocking
    # validates the box that screening actually uses.

    def _atom_coordinates_from_pdb(self, pdb_path):
        """Heavy-atom coordinates parsed from a ligand PDB (ATOM/HETATM)."""
        coordinates = []
        with open(pdb_path, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line.startswith(("ATOM  ", "HETATM")):
                    continue
                element = line[76:78].strip().upper()
                if element in ("H", "D"):
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                coordinates.append((x, y, z))
        return coordinates

    def _cocrystal_reference_pdb(self):
        """Path to the extracted co-crystal reference ligand PDB.

        Reuses the already-extracted reference_ligand.pdb when present (e.g.
        produced by the pre-screening validation gate); otherwise runs the
        same target-agnostic detector/extractor used by validation. Returns
        None for APO structures / when no credible co-crystal ligand exists.
        """
        cached = (
            self.project_root
            / "output"
            / "validation"
            / "redocking"
            / "reference_ligand.pdb"
        )
        if cached.is_file() and cached.stat().st_size > 0:
            return cached

        try:
            from src.validation.cocrystal_detector import CocrystalDetector
            from src.validation.cocrystal_extractor import CocrystalExtractor
        except Exception:
            return None

        try:
            detection = CocrystalDetector(self.receptor, self.config).run()
            extraction = CocrystalExtractor(
                self.receptor, detection, self.config
            ).run()
        except Exception as error:
            print(f"[box] co-crystal extraction unavailable: {error}")
            return None

        reference = extraction.get("reference_ligand_file")
        if reference and Path(reference).is_file():
            return Path(reference)
        return None

    def _reference_ligand_box(self, docking_cfg):
        """Docking box centred on the co-crystal reference-ligand envelope."""
        reference_pdb = self._cocrystal_reference_pdb()
        if reference_pdb is None:
            return None

        coordinates = self._atom_coordinates_from_pdb(reference_pdb)
        if len(coordinates) < 3:
            return None

        box = self.box_from_coordinates(
            coordinates,
            padding=float(docking_cfg.get("box_padding", 5.0)),
            min_size=float(docking_cfg.get("box_min", 16.0)),
            max_size=float(docking_cfg.get("box_max", 30.0)),
        )
        box["box_source"] = "cocrystal_reference_ligand"
        return box

    def _resolve_box(self, pocket):
        """Return the docking box: reference-ligand, adaptive, or fixed cube."""
        docking_cfg = self.config.get("docking", {}) or {}
        mode = str(docking_cfg.get("box_mode", "adaptive")).lower()

        if mode in ("reference_ligand", "cocrystal"):
            reference_box = self._reference_ligand_box(docking_cfg)
            if reference_box is not None:
                return reference_box
            print(
                "[box] box_mode=reference_ligand requested, but no credible "
                "co-crystal ligand was found; falling back to the P2Rank "
                "pocket box."
            )
            mode = "adaptive"

        fixed_size = float(docking_cfg.get("box_size", 25.0))

        fallback = {
            "center_x": float(pocket["center_x"]),
            "center_y": float(pocket["center_y"]),
            "center_z": float(pocket["center_z"]),
            "size_x": fixed_size, "size_y": fixed_size, "size_z": fixed_size,
            "box_source": "fixed_cube",
        }

        if mode != "adaptive" or "residue_ids" not in pocket.index:
            return fallback

        residues = self.parse_residue_ids(pocket.get("residue_ids"))
        coordinates = (
            self.pocket_residue_coordinates(residues) if residues else []
        )
        if len(coordinates) < 3:
            return fallback

        box = self.box_from_coordinates(
            coordinates,
            padding=float(docking_cfg.get("box_padding", 5.0)),
            min_size=float(docking_cfg.get("box_min", 16.0)),
            max_size=float(docking_cfg.get("box_max", 30.0)),
        )
        box["box_source"] = "p2rank_pocket_residues"
        return box

    @staticmethod
    def _manual_box(center, docking_cfg):
        """Explicit user-defined box (highest priority; skips auto-detection).

        For any target where you know the site - or where auto-detection is
        fooled (fusion tags, crystallisation additives, multi-domain complexes)
        - set docking.box_center: [x, y, z]. Fully deterministic/reproducible.
        """
        if isinstance(center, dict):
            cx, cy, cz = center.get("x"), center.get("y"), center.get("z")
        else:
            cx, cy, cz = center[0], center[1], center[2]
        size = float(docking_cfg.get("box_size", 25.0))
        return {
            "center_x": round(float(cx), 3),
            "center_y": round(float(cy), 3),
            "center_z": round(float(cz), 3),
            "size_x": float(docking_cfg.get("box_size_x", size)),
            "size_y": float(docking_cfg.get("box_size_y", size)),
            "size_z": float(docking_cfg.get("box_size_z", size)),
            "box_source": "manual_box_center",
        }

    def run(self):

        docking_cfg = self.config.get("docking", {}) or {}
        manual_center = docking_cfg.get("box_center")
        if manual_center:
            docking_box = self._manual_box(manual_center, docking_cfg)
            print()
            print("=" * 60)
            print("Manual Docking Box (auto-detection skipped)")
            print("=" * 60)
            print(f"Center X : {docking_box['center_x']}")
            print(f"Center Y : {docking_box['center_y']}")
            print(f"Center Z : {docking_box['center_z']}")
            print(
                "Box Size : "
                f"{docking_box['size_x']} x {docking_box['size_y']} x "
                f"{docking_box['size_z']}"
            )
            print("Box Source: manual_box_center")
            print("=" * 60)
            return docking_box

        self.run_p2rank()

        dataframe = (
            self.load_predictions()
        )

        pocket = self.best_pocket(
            dataframe
        )

        docking_box = self._resolve_box(pocket)

        print()
        print("=" * 60)
        print("Selected P2Rank Pocket")
        print("=" * 60)

        print(
            "Center X : "
            f"{docking_box['center_x']}"
        )

        print(
            "Center Y : "
            f"{docking_box['center_y']}"
        )

        print(
            "Center Z : "
            f"{docking_box['center_z']}"
        )

        print(
            "Box Size : "
            f"{docking_box['size_x']} x "
            f"{docking_box['size_y']} x "
            f"{docking_box['size_z']}"
        )

        print(
            "Box Source: "
            f"{docking_box.get('box_source', 'n/a')}"
        )

        print("=" * 60)
        print()

        return docking_box