from collections import defaultdict
from pathlib import Path


pdb_file = Path(
    r"C:\DRUG DESIGN PROJECTS\AutoDock_Pipeline"
    r"\data\proteins\receptor.pdb"
)

altlocs = defaultdict(
    lambda: defaultdict(
        lambda: {
            "atoms": set(),
            "occupancies": [],
        }
    )
)


with pdb_file.open(
    "r",
    encoding="utf-8",
    errors="ignore",
) as handle:

    for line in handle:

        if not line.startswith(
            ("ATOM  ", "HETATM")
        ):
            continue

        altloc = line[16].strip()

        if not altloc:
            continue

        chain = (
            line[21].strip()
            or "_"
        )

        residue_number = (
            line[22:26].strip()
        )

        insertion_code = (
            line[26].strip()
        )

        atom_name = (
            line[12:16].strip()
        )

        residue_key = (
            f"{chain}:"
            f"{residue_number}"
            f"{insertion_code}"
        )

        try:
            occupancy = float(
                line[54:60].strip()
            )

        except ValueError:
            occupancy = 0.0

        altlocs[
            residue_key
        ][
            altloc
        ][
            "atoms"
        ].add(
            atom_name
        )

        altlocs[
            residue_key
        ][
            altloc
        ][
            "occupancies"
        ].append(
            occupancy
        )


print("=" * 70)
print("RECEPTOR ALTLOC INSPECTION")
print("=" * 70)

print(
    f"PDB file          : {pdb_file}"
)

print(
    f"Altloc residues   : {len(altlocs)}"
)

print()


for residue_key in sorted(
    altlocs
):

    print(
        residue_key
    )

    variants = altlocs[
        residue_key
    ]

    for altloc in sorted(
        variants
    ):

        data = variants[
            altloc
        ]

        atom_count = len(
            data["atoms"]
        )

        occupancies = (
            data["occupancies"]
        )

        total_occupancy = sum(
            occupancies
        )

        mean_occupancy = (
            total_occupancy
            / len(occupancies)
            if occupancies
            else 0.0
        )

        print(
            f"  {altloc}"
            f" | atoms={atom_count}"
            f" | total occupancy="
            f"{total_occupancy:.3f}"
            f" | mean occupancy="
            f"{mean_occupancy:.3f}"
        )

    print()


print("=" * 70)
print("SUGGESTED AUTOMATIC SELECTION")
print("=" * 70)


for residue_key in sorted(
    altlocs
):

    variants = altlocs[
        residue_key
    ]

    ranked = []

    for altloc, data in (
        variants.items()
    ):

        total_occupancy = sum(
            data["occupancies"]
        )

        atom_count = len(
            data["atoms"]
        )

        ranked.append(
            (
                total_occupancy,
                atom_count,
                altloc,
            )
        )

    ranked.sort(
        key=lambda item: (
            -item[0],
            -item[1],
            item[2],
        )
    )

    selected = ranked[0][2]

    print(
        f"{residue_key} -> {selected}"
    )


print("=" * 70)