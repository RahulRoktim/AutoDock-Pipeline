from pathlib import Path
import shutil

from src.databases.pubchem import PubChemClient


class LigandFetcher:

    def __init__(self, config):

        self.config = config or {}

        paths = (
            self.config.get("paths", {})
            if isinstance(self.config, dict)
            else {}
        )

        # Config-driven so --compounds / --ligands / config paths can redirect
        # these; falls back to the historical defaults when unset.
        self.compound_list = Path(
            paths.get("compound_list", "data/ligands/compound_list.txt")
        )

        self.output_sdf = Path(
            paths.get("ligands", "data/ligands/ligands.sdf")
        )

        self.download_directory = (
            Path(paths.get("cache", "output/cache")) / "pubchem"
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