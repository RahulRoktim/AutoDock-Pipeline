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

                    numbers = re.findall(
                        r"-?\d+\.\d+",
                        line,
                    )

                    if numbers:

                        affinity = float(
                            numbers[0]
                        )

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