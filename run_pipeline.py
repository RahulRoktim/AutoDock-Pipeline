"""
run_pipeline.py

Entry point for AutoDock Pipeline v5.

Inputs come from config/config.yaml, or can be overridden on the command line:

    python run_pipeline.py                                        # config defaults
    python run_pipeline.py --protein my.pdb --ligands my.sdf      # your own SDF (no fetch)
    python run_pipeline.py --protein my.pdb --compounds cids.txt  # fetch PubChem CIDs
"""

import argparse
import sys
import traceback

from src.core.pipeline_manager import PipelineManager


def _parse_args():
    parser = argparse.ArgumentParser(
        description="AutoDock structure-based virtual screening pipeline.",
    )
    parser.add_argument(
        "--protein", type=str, default=None,
        help="Receptor PDB to dock against (overrides paths.protein)",
    )
    parser.add_argument(
        "--ligands", type=str, default=None,
        help="Your own ligand SDF to dock directly (sets source=sdf; no fetch)",
    )
    parser.add_argument(
        "--compounds", type=str, default=None,
        help="Text file of PubChem CIDs to fetch (sets source=pubchem)",
    )
    parser.add_argument(
        "--config", type=str, default="config",
        help="Config directory (default: config)",
    )
    return parser.parse_args()


def main():

    args = _parse_args()

    overrides = {
        "protein": args.protein,
        "ligands": args.ligands,
        "compounds": args.compounds,
    }

    try:

        pipeline = PipelineManager(config_dir=args.config, overrides=overrides)

        pipeline.run()

    except KeyboardInterrupt:

        print("\nPipeline interrupted by user.")

        sys.exit(1)

    except Exception as error:

        print("\n" + "=" * 70)
        print("PIPELINE FAILED")
        print("=" * 70)

        print(type(error).__name__)
        print(error)

        print("\nFull traceback:\n")

        traceback.print_exc()

        sys.exit(1)

    print("\n" + "=" * 70)
    print("PIPELINE COMPLETED SUCCESSFULLY")
    print("=" * 70)


if __name__ == "__main__":

    main()