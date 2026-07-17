from pathlib import Path
import shutil

from src.databases.pubchem import PubChemClient


class LigandFetcher:

    def __init__(self, config):

        self.config = config

        self.compound_list = Path(
            "data/ligands/compound_list.txt"
        )

        self.download_directory = Path(
            "output/cache/pubchem"
        )

        self.output_sdf = Path(
            "data/ligands/ligands.sdf"
        )

        self.client = PubChemClient()

    def read_compounds(self):

        compounds = []

        with open(
            self.compound_list,
            "r",
            encoding="utf-8",
        ) as file:

            for line in file:

                line = line.strip()

                if not line:

                    continue

                if line.startswith("#"):

                    continue

                compounds.append(line)

        return compounds

    def merge_sdf(self, sdf_files):

        with open(
            self.output_sdf,
            "wb",
        ) as outfile:

            for sdf in sdf_files:

                with open(
                    sdf,
                    "rb",
                ) as infile:

                    shutil.copyfileobj(
                        infile,
                        outfile,
                    )

    def run(self):

        compounds = self.read_compounds()

        downloaded = []

        failed = []

        for compound in compounds:

            try:

                result = self.client.fetch(

                    compound,

                    self.download_directory,

                )

                downloaded.append(

                    result["file"]

                )

            except Exception:

                failed.append(compound)

        if not downloaded:

            raise RuntimeError(
                "No ligands were downloaded."
            )

        self.merge_sdf(downloaded)

        print()

        print("=" * 60)
        print("Ligand Download Summary")
        print("=" * 60)
        print(f"Requested : {len(compounds)}")
        print(f"Downloaded: {len(downloaded)}")
        print(f"Failed    : {len(failed)}")
        print("=" * 60)

        if failed:

            print("\nFailed Compounds:")

            for compound in failed:

                print(compound)

        return self.output_sdf