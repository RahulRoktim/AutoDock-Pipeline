"""
run_pipeline.py

Entry point for AutoDock Pipeline v5.
"""

import sys
import traceback

from src.core.pipeline_manager import PipelineManager


def main():

    try:

        pipeline = PipelineManager()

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