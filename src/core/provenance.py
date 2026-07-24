"""
provenance.py

Reproducibility manifest for a screening run.

A run is only reproducible if you can reconstruct exactly what produced it:
which code, which tool versions, which inputs, which random seed, on what
platform. Journals increasingly require this (FAIR data). This module captures
all of it into output/reports/provenance_manifest.json (+ a human-readable
.txt), so a run can be cited and repeated without guesswork.

It records:
    * timestamp, pipeline version, OS/platform, python, conda env, git commit
    * tool/library versions (Vina, RDKit, Meeko, ProLIF, MDAnalysis,
      PoseBusters, Open Babel, numpy, scipy, reportlab) - each probed safely
    * the docking determinism knobs actually in effect (seed, exhaustiveness,
      box_mode, cpu) and the reproducibility caveat when cpu > 1
    * SHA-256 hashes of config.yaml and every input file (receptor, ligand
      library, compound list) so silent input drift is detectable

Every collector is individually guarded: a missing tool yields "unavailable",
never an exception. The whole stage is also wrapped by the caller.
"""

import hashlib
import json
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def _safe(fn, default="unavailable"):
    try:
        value = fn()
        return value if value not in (None, "") else default
    except Exception:
        return default


def _pkg_version(name):
    try:
        from importlib.metadata import version, PackageNotFoundError
        try:
            return version(name)
        except PackageNotFoundError:
            return "not installed"
    except Exception:
        return "unavailable"


def _sha256(path, max_bytes=None):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
            if max_bytes and h.digest_size and handle.tell() >= max_bytes:
                break
    return h.hexdigest()


class ProvenanceManifest:

    def __init__(self, config):
        self.config = config or {}
        self.project_root = Path(__file__).resolve().parents[2]

        reports = self.config.get("paths", {}).get("reports", "output/reports")
        self.reports_dir = Path(reports)
        if not self.reports_dir.is_absolute():
            self.reports_dir = self.project_root / self.reports_dir
        self.reports_dir.mkdir(parents=True, exist_ok=True)

    # ---- collectors -----------------------------------------------------

    def _vina_version(self):
        exe = (
            self.config.get("tools", {}).get("vina", {}).get("executable")
        )
        if not exe:
            return "unavailable"
        result = subprocess.run(
            [str(exe), "--version"], capture_output=True, text=True, timeout=30
        )
        text = (result.stdout or result.stderr or "").strip().splitlines()
        return text[0] if text else "unavailable"

    def _obabel_version(self):
        result = subprocess.run(
            ["obabel", "-V"], capture_output=True, text=True, timeout=30
        )
        return (result.stdout or result.stderr or "").strip() or "unavailable"

    def _git_commit(self):
        result = subprocess.run(
            ["git", "-C", str(self.project_root), "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=30,
        )
        return result.stdout.strip() if result.returncode == 0 else "not a git repo"

    def _resolve_input(self, key, default):
        rel = self.config.get("paths", {}).get(key, default)
        path = Path(rel)
        if not path.is_absolute():
            path = self.project_root / path
        return path

    def _input_hashes(self):
        entries = {}
        for key, default in (
            ("protein", "data/proteins/receptor.pdb"),
            ("ligands", "data/ligands/ligands.sdf"),
            ("compound_list", "data/ligands/compound_list.txt"),
        ):
            path = self._resolve_input(key, default)
            if path.exists() and path.is_file():
                entries[key] = {
                    "path": str(path),
                    "sha256": _safe(lambda p=path: _sha256(p)),
                    "size_bytes": _safe(lambda p=path: p.stat().st_size),
                }
            else:
                entries[key] = {"path": str(path), "sha256": "missing"}
        return entries

    def _config_hash(self):
        cfg = self.project_root / "config" / "config.yaml"
        if cfg.exists():
            return _safe(lambda: _sha256(cfg))
        return "missing"

    # ---- build ----------------------------------------------------------

    def build(self):
        docking = self.config.get("docking", {}) or {}
        cpu = docking.get("cpu", 1)
        reproducibility_note = (
            "Bitwise-deterministic redocking requires cpu=1; with cpu>1 Vina's "
            "threaded search can vary run-to-run even at a fixed seed. This "
            "run used cpu=%s." % cpu
        )

        manifest = {
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "pipeline": {
                "name": self.config.get("project", {}).get("name"),
                "version": self.config.get("project", {}).get("version"),
                "git_commit": _safe(self._git_commit),
            },
            "environment": {
                "python": sys.version.split()[0],
                "platform": platform.platform(),
                "machine": platform.machine(),
                "conda_env": os.environ.get("CONDA_DEFAULT_ENV", "unavailable"),
            },
            "tool_versions": {
                "autodock_vina": _safe(self._vina_version),
                "open_babel": _safe(self._obabel_version),
                "rdkit": _pkg_version("rdkit"),
                "meeko": _pkg_version("meeko"),
                "prolif": _pkg_version("prolif"),
                "mdanalysis": _pkg_version("MDAnalysis"),
                "posebusters": _pkg_version("posebusters"),
                "admet_ai": _pkg_version("admet-ai"),
                "numpy": _pkg_version("numpy"),
                "scipy": _pkg_version("scipy"),
                "reportlab": _pkg_version("reportlab"),
            },
            "docking_determinism": {
                "seed": docking.get("seed"),
                "exhaustiveness": docking.get("exhaustiveness"),
                "num_modes": docking.get("num_modes"),
                "box_mode": docking.get("box_mode"),
                "cpu": cpu,
                "reproducibility_note": reproducibility_note,
            },
            "config_sha256": self._config_hash(),
            "inputs": self._input_hashes(),
        }
        return manifest

    def generate(self):
        manifest = self.build()

        json_path = self.reports_dir / "provenance_manifest.json"
        json_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

        txt_path = self.reports_dir / "provenance_manifest.txt"
        txt_path.write_text(self._render_text(manifest), encoding="utf-8")

        print()
        print("=" * 60)
        print("Provenance Manifest")
        print("=" * 60)
        print(f"Vina        : {manifest['tool_versions']['autodock_vina']}")
        print(f"RDKit       : {manifest['tool_versions']['rdkit']}")
        print(f"Seed        : {manifest['docking_determinism']['seed']}  "
              f"(cpu {manifest['docking_determinism']['cpu']})")
        print(f"Config hash : {manifest['config_sha256'][:16]}...")
        print(f"Manifest    : {json_path}")
        print("=" * 60)
        return str(json_path)

    def _render_text(self, m):
        lines = []
        lines.append("REPRODUCIBILITY MANIFEST")
        lines.append("=" * 60)
        lines.append(f"Generated (UTC) : {m['generated_utc']}")
        lines.append(f"Pipeline        : {m['pipeline']['name']} "
                     f"v{m['pipeline']['version']}")
        lines.append(f"Git commit      : {m['pipeline']['git_commit']}")
        lines.append("")
        lines.append("ENVIRONMENT")
        for k, v in m["environment"].items():
            lines.append(f"  {k:<14}: {v}")
        lines.append("")
        lines.append("TOOL / LIBRARY VERSIONS")
        for k, v in m["tool_versions"].items():
            lines.append(f"  {k:<16}: {v}")
        lines.append("")
        lines.append("DOCKING DETERMINISM")
        for k, v in m["docking_determinism"].items():
            lines.append(f"  {k:<20}: {v}")
        lines.append("")
        lines.append(f"CONFIG SHA-256  : {m['config_sha256']}")
        lines.append("")
        lines.append("INPUT FILE HASHES")
        for key, info in m["inputs"].items():
            lines.append(f"  {key}")
            lines.append(f"    path   : {info.get('path')}")
            lines.append(f"    sha256 : {info.get('sha256')}")
        return "\n".join(lines) + "\n"
