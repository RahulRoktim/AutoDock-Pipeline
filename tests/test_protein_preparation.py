"""
Tests for real receptor preparation (findings 3.1 receptor-side, 3.3).

Covers the pure, deterministic parts (command construction, QC log parsing,
config wiring) plus the graceful-fallback behavior. The live PDB2PQR run is
exercised separately as an integration smoke test, not here, so the unit suite
stays fast and hermetic.
"""

from src.preparation.protein_preparation import ProteinPreparation

TINY_PDB = """ATOM      1  N   ALA A   1      11.104  13.207  10.000  1.00  0.00           N
ATOM      2  CA  ALA A   1      12.560  13.207  10.000  1.00  0.00           C
ATOM      3  C   ALA A   1      13.000  14.650  10.000  1.00  0.00           C
ATOM      4  O   ALA A   1      12.200  15.560  10.000  1.00  0.00           O
ATOM      5  CB  ALA A   1      13.100  12.400  11.200  1.00  0.00           C
TER
END
"""


def _cfg(tmp_path, enabled=True, remove_water=True):
    return {
        "paths": {
            "protein": str(tmp_path / "rec.pdb"),
            "prepared": str(tmp_path / "prepared"),
        },
        "protein": {
            "remove_water": remove_water,
            "protonation": {"enabled": enabled, "ph": 7.4, "forcefield": "AMBER"},
        },
    }


def test_command_includes_propka_ph_and_forcefield(tmp_path):
    cmd = ProteinPreparation(_cfg(tmp_path)).build_pdb2pqr_command(
        "in.pdb", "out.pdb", "out.pqr"
    )
    assert "propka" in cmd
    assert cmd[cmd.index("--with-ph") + 1] == "7.4"
    assert "--ff=AMBER" in cmd
    assert "--drop-water" in cmd          # remove_water True
    assert "--pdb-output" in cmd
    assert "--keep-chain" in cmd


def test_command_respects_remove_water_false(tmp_path):
    cmd = ProteinPreparation(_cfg(tmp_path, remove_water=False)).build_pdb2pqr_command(
        "in.pdb", "out.pdb", "out.pqr"
    )
    assert "--drop-water" not in cmd


def test_qc_parser_extracts_gaps_unknowns_and_missing():
    log = (
        "WARNING:Gap in backbone detected between SER A 544 and PHE A 548!\n"
        "WARNING:Gap in backbone detected between GLY A 596 and GLY A 615!\n"
        "WARNING:Unable to find amino or nucleic acid definition for 032.  Parsing as new residue.\n"
        "WARNING:Ignoring 33 missing lines in output.\n"
    )
    qc = ProteinPreparation.parse_qc(log)
    assert len(qc["backbone_gaps"]) == 2
    assert qc["unknown_residues"] == ["032"]
    assert qc["missing_atom_lines"] == 33


def test_disabled_protonation_passes_through_raw(tmp_path):
    (tmp_path / "rec.pdb").write_text(TINY_PDB)
    prepared, report = ProteinPreparation(_cfg(tmp_path, enabled=False)).run()

    assert prepared == tmp_path / "rec.pdb"          # raw returned unchanged
    assert report["protonation"]["status"] == "DISABLED"
    assert report["raw_summary"]["atoms"] == 5       # QC summary still produced
