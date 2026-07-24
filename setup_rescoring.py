#!/usr/bin/env python3
"""
setup_rescoring.py

One-shot installer for the OPTIONAL rescoring / validity tools used by the
consensus layer. Run it inside your (activated) conda environment:

    conda activate base
    python setup_rescoring.py            # install
    python setup_rescoring.py --dry-run  # just show what it would do

Nothing here is required for the pipeline to run: the consensus layer
auto-detects whatever is present (on PATH) and silently skips the rest, so a
partial install never breaks anything. No config edits are needed afterwards.

What it installs, per platform
------------------------------
  PoseBusters  (physical-validity gate)  : pip  - Windows, Linux, macOS
  smina        (Vinardo/AD4 rescoring)   : conda - Linux, macOS, WSL
  gnina        (CNN rescoring)           : conda - Linux / WSL only

gnina has no native Windows or macOS build. On Windows you still get
Vina + Vinardo consensus (via your existing vina.exe) plus PoseBusters; run this
same script inside WSL2 or on a Linux/GPU box to add smina and gnina.
"""

import argparse
import os
import platform
import shutil
import subprocess
import sys


DRY_RUN = False


def run(cmd):
    """Run a command (or just print it in --dry-run). Returns True on success."""
    print("    $ " + " ".join(cmd))
    if DRY_RUN:
        return True
    try:
        return subprocess.run(cmd).returncode == 0
    except Exception as error:
        print(f"    ! failed: {error}")
        return False


def importable(module):
    try:
        __import__(module)
        return True
    except Exception:
        return False


def conda_executable():
    return (
        os.environ.get("CONDA_EXE")
        or shutil.which("mamba")
        or shutil.which("conda")
    )


def conda_install(packages, channels):
    conda = conda_executable()
    if not conda:
        print("    ! conda/mamba not found on PATH; cannot install:",
              ", ".join(packages))
        return False
    command = [conda, "install", "-y"]
    for channel in channels:
        command += ["-c", channel]
    command += packages
    return run(command)


def pip_install(package):
    return run([sys.executable, "-m", "pip", "install", "-q", package])


def main():
    global DRY_RUN
    parser = argparse.ArgumentParser(description="Install optional rescoring tools.")
    parser.add_argument("--dry-run", action="store_true",
                        help="print the commands without running them")
    # parse_known_args so stray pasted tokens (e.g. a trailing shell comment on
    # Windows cmd, which does not strip '#') don't crash the installer.
    args, _ignored = parser.parse_known_args()
    DRY_RUN = args.dry_run

    system = platform.system()  # 'Windows' | 'Linux' | 'Darwin'
    in_conda = bool(os.environ.get("CONDA_PREFIX"))

    print("=" * 66)
    print("  Consensus rescoring tools installer" + ("  (dry-run)" if DRY_RUN else ""))
    print("=" * 66)
    print(f"  Platform : {system}")
    print(f"  Python   : {sys.version.split()[0]}  ({sys.executable})")
    print(f"  Conda env: {os.environ.get('CONDA_PREFIX', '(none detected)')}")
    if not in_conda:
        print("\n  NOTE: no active conda env detected. Activate one first:")
        print("        conda activate base")
    print()

    results = {}

    # 1) PoseBusters - every platform
    print("[1/4] PoseBusters (physical-validity gate)")
    if importable("posebusters"):
        print("    already installed.")
        results["posebusters"] = True
    else:
        results["posebusters"] = pip_install("posebusters")
    print()

    # 2) smina - Linux / macOS / WSL
    print("[2/4] smina (alternate scoring function)")
    if shutil.which("smina"):
        print("    already on PATH:", shutil.which("smina"))
        results["smina"] = True
    elif system in ("Linux", "Darwin"):
        results["smina"] = conda_install(["smina"], ["conda-forge", "bioconda"])
    else:
        print("    not available on native Windows - use WSL2/Linux.")
        print("    (Vina + Vinardo consensus already works via your vina.exe.)")
        results["smina"] = False
    print()

    # 3) gnina - Linux / WSL only
    print("[3/4] gnina (CNN rescoring)")
    if shutil.which("gnina"):
        print("    already on PATH:", shutil.which("gnina"))
        results["gnina"] = True
    elif system == "Linux":
        results["gnina"] = conda_install(["gnina"], ["conda-forge", "bioconda"])
    else:
        print("    Linux/WSL only (no Windows or macOS build).")
        results["gnina"] = False
    print()

    # 4) ADMET-AI - ML ADMET endpoint panel (all platforms; pulls PyTorch)
    print("[4/4] ADMET-AI (ML ADMET endpoints: hERG, AMES, CYP, BBB, ...)")
    if importable("admet_ai"):
        print("    already installed.")
        results["admet_ai"] = True
    else:
        print("    (installs PyTorch + chemprop; a few hundred MB)")
        results["admet_ai"] = pip_install("admet-ai")
    print()

    # summary
    print("=" * 66)
    print("  Result")
    print("=" * 66)

    def show(name, ready):
        print(f"    {name:12}: {'READY' if ready else 'not installed'}")

    show("posebusters", results.get("posebusters") or importable("posebusters"))
    show("smina", results.get("smina") or bool(shutil.which("smina")))
    show("gnina", results.get("gnina") or bool(shutil.which("gnina")))
    show("admet-ai", results.get("admet_ai") or importable("admet_ai"))

    print()
    print("  The pipeline auto-detects these next run - no config changes needed.")
    if system == "Windows":
        print("  Windows now has: Vina + Vinardo consensus + PoseBusters.")
        print("  For gnina/smina, run this same script inside WSL2 or a Linux/GPU box.")
    print()
    print("  Next:  python run_pipeline.py")


if __name__ == "__main__":
    main()
