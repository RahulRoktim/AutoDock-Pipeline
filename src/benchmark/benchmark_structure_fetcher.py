"""
benchmark_structure_fetcher.py

Automatic benchmark structure retrieval and local caching.

Structures are retrieved from the RCSB Protein Data Bank archive using
their PDB identifiers.

Existing local structures are reused unless overwrite is explicitly
enabled.

The fetcher performs lightweight integrity checks before accepting a
structure for benchmark validation.
"""

from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


class BenchmarkStructureFetcher:

    RCSB_DOWNLOAD_TEMPLATE = (
        "https://files.rcsb.org/download/{pdb_id}.pdb"
    )

    def __init__(
        self,
        cache_directory="data/benchmark",
        overwrite=False,
        timeout=60,
    ):

        self.project_root = (
            Path(__file__)
            .resolve()
            .parents[2]
        )

        self.cache_directory = Path(
            cache_directory
        )

        if not self.cache_directory.is_absolute():

            self.cache_directory = (
                self.project_root
                / self.cache_directory
            )

        self.cache_directory = (
            self.cache_directory.resolve()
        )

        self.cache_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.overwrite = bool(
            overwrite
        )

        self.timeout = int(
            timeout
        )

    def _normalize_pdb_id(
        self,
        pdb_id,
    ):

        if not isinstance(
            pdb_id,
            str,
        ):

            raise RuntimeError(
                "PDB identifier must be a string."
            )

        pdb_id = (
            pdb_id
            .strip()
            .upper()
        )

        if len(pdb_id) != 4:

            raise RuntimeError(
                "Legacy PDB identifier must contain "
                "exactly four characters: "
                f"{pdb_id}"
            )

        if not pdb_id.isalnum():

            raise RuntimeError(
                "PDB identifier contains invalid "
                f"characters: {pdb_id}"
            )

        return pdb_id

    def _target_file(
        self,
        pdb_id,
    ):

        return (
            self.cache_directory
            / f"{pdb_id}.pdb"
        )

    def _validate_structure(
        self,
        structure_file,
        expected_pdb_id,
    ):

        try:

            text = structure_file.read_text(
                encoding="utf-8",
                errors="replace",
            )

        except OSError as error:

            raise RuntimeError(
                "Unable to read benchmark structure: "
                f"{structure_file}"
            ) from error

        if not text.strip():

            raise RuntimeError(
                "Downloaded benchmark structure "
                "is empty: "
                f"{structure_file}"
            )

        coordinate_count = 0

        has_header = False

        for line in text.splitlines():

            if line.startswith("HEADER"):

                has_header = True

            if line.startswith(
                (
                    "ATOM  ",
                    "HETATM",
                )
            ):

                coordinate_count += 1

        if coordinate_count == 0:

            raise RuntimeError(
                "Benchmark structure contains no "
                "ATOM or HETATM coordinate records: "
                f"{structure_file}"
            )

        if not has_header:

            raise RuntimeError(
                "Benchmark structure contains no "
                "HEADER record: "
                f"{structure_file}"
            )

        header_lines = [
            line
            for line in text.splitlines()
            if line.startswith("HEADER")
        ]

        header_text = " ".join(
            header_lines
        ).upper()

        if (
            expected_pdb_id
            not in header_text
        ):

            raise RuntimeError(
                "Benchmark structure HEADER does not "
                "match the requested PDB identifier. "
                f"Expected: {expected_pdb_id}. "
                f"File: {structure_file}"
            )

        return {
            "structure_file":
                str(structure_file),
            "coordinate_record_count":
                coordinate_count,
            "header_verified":
                True,
            "pdb_id_verified":
                True,
        }

    def _download(
        self,
        pdb_id,
        target_file,
    ):

        download_url = (
            self.RCSB_DOWNLOAD_TEMPLATE.format(
                pdb_id=pdb_id
            )
        )

        request = Request(
            download_url,
            headers={
                "User-Agent":
                    (
                        "AutoDock-Pipeline/"
                        "BenchmarkStructureFetcher"
                    )
            },
        )

        temporary_file = (
            target_file.with_suffix(
                ".pdb.download"
            )
        )

        try:

            with urlopen(
                request,
                timeout=self.timeout,
            ) as response:

                content = response.read()

        except HTTPError as error:

            raise RuntimeError(
                "RCSB structure download failed "
                f"for {pdb_id}. "
                f"HTTP status: {error.code}"
            ) from error

        except URLError as error:

            raise RuntimeError(
                "RCSB structure download failed "
                f"for {pdb_id}. "
                f"Network error: {error.reason}"
            ) from error

        except TimeoutError as error:

            raise RuntimeError(
                "RCSB structure download timed out "
                f"for {pdb_id}."
            ) from error

        try:

            temporary_file.write_bytes(
                content
            )

            validation_result = (
                self._validate_structure(
                    temporary_file,
                    pdb_id,
                )
            )

            temporary_file.replace(
                target_file
            )

        except Exception:

            if temporary_file.exists():

                temporary_file.unlink()

            raise

        validation_result[
            "structure_file"
        ] = str(target_file)

        return validation_result

    def fetch(
        self,
        pdb_id,
    ):

        pdb_id = (
            self._normalize_pdb_id(
                pdb_id
            )
        )

        target_file = (
            self._target_file(
                pdb_id
            )
        )

        print(
            f"[{pdb_id}] ",
            end="",
        )

        if (
            target_file.exists()
            and not self.overwrite
        ):

            validation_result = (
                self._validate_structure(
                    target_file,
                    pdb_id,
                )
            )

            print(
                "CACHE VERIFIED"
            )

            return {
                "pdb_id":
                    pdb_id,
                "status":
                    "CACHE_VERIFIED",
                "source":
                    "LOCAL_CACHE",
                **validation_result,
            }

        validation_result = (
            self._download(
                pdb_id,
                target_file,
            )
        )

        print(
            "DOWNLOADED"
        )

        return {
            "pdb_id":
                pdb_id,
            "status":
                "DOWNLOADED",
            "source":
                "RCSB_PDB",
            **validation_result,
        }

    def fetch_manifest(
        self,
        manifest,
    ):

        complexes = manifest.get(
            "complexes",
            []
        )

        print()
        print("=" * 70)
        print(
            "Benchmark Structure Retrieval"
        )
        print("=" * 70)

        results = []

        for benchmark_entry in complexes:

            pdb_id = (
                benchmark_entry[
                    "pdb_id"
                ]
            )

            fetch_result = (
                self.fetch(
                    pdb_id
                )
            )

            results.append(
                fetch_result
            )

        print()

        downloaded_count = sum(
            result["status"]
            == "DOWNLOADED"
            for result in results
        )

        cached_count = sum(
            result["status"]
            == "CACHE_VERIFIED"
            for result in results
        )

        print(
            "Structures : "
            f"{len(results)}"
        )

        print(
            "Downloaded : "
            f"{downloaded_count}"
        )

        print(
            "Cached     : "
            f"{cached_count}"
        )

        print()
        print(
            "Benchmark structure retrieval PASSED."
        )
        print("=" * 70)
        print()

        return results