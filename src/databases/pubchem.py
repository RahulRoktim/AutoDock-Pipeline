from pathlib import Path
import time
import requests


class PubChemClient:

    BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

    def __init__(self, delay=0.2, timeout=30):

        self.delay = delay
        self.timeout = timeout

    def _request(self, url):

        response = requests.get(
            url,
            timeout=self.timeout,
        )

        response.raise_for_status()

        time.sleep(self.delay)

        return response

    def get_cid(self, compound):

        if compound.isdigit():

            return compound

        url = (
            f"{self.BASE_URL}/compound/name/"
            f"{compound}/cids/TXT"
        )

        return self._request(url).text.strip().splitlines()[0]

    def download_sdf(self, cid, output_file):

        output_file = Path(output_file)

        url = (
            f"{self.BASE_URL}/compound/cid/"
            f"{cid}/SDF"
        )

        response = self._request(url)

        output_file.write_bytes(
            response.content
        )

        return output_file

    def fetch(self, compound, output_directory):

        output_directory = Path(output_directory)

        output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        cid = self.get_cid(compound)

        sdf = output_directory / f"{cid}.sdf"

        self.download_sdf(
            cid,
            sdf,
        )

        return {

            "name": compound,

            "cid": cid,

            "file": sdf,

        }