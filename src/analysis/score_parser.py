from pathlib import Path
import re


class ScoreParser:

    def __init__(self, docking_results):

        self.docking_results = docking_results

    def parse_pose(self, pose_file):

        pose_file = Path(pose_file)

        affinity = None

        if not pose_file.exists():

            return None

        with open(
            pose_file,
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as file:

            for line in file:

                if line.startswith("REMARK VINA RESULT:"):

                    # The line is "REMARK VINA RESULT: <affinity> <rmsd_lb>
                    # <rmsd_ub>". Read the first field after the colon rather
                    # than the first decimal-looking token anywhere on it: a
                    # whole-number affinity such as "-9" has no decimal point,
                    # so the old pattern skipped it and returned the 0.000 in
                    # the RMSD column instead - a score of 0.0 kcal/mol, which
                    # reads as "does not bind" and silently drops the compound.
                    fields = line.split(":", 1)[1].split()

                    for token in fields:
                        try:
                            affinity = float(token)
                        except ValueError:
                            continue
                        break

                    if affinity is None:
                        numbers = re.findall(
                            r"-?\d+(?:\.\d+)?",
                            line,
                        )

                        if numbers:
                            affinity = float(numbers[0])

                    if affinity is not None:
                        break

        return affinity

    def run(self):

        parsed = []

        for result in self.docking_results:

            affinity = self.parse_pose(
                result["pose"]
            )

            parsed.append(

                {

                    "ligand": result["ligand"],

                    "pose": result["pose"],

                    "affinity": affinity,

                }

            )

        return parsed