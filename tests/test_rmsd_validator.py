"""Tests for crystallographic redocking RMSD validation.

RMSD against the crystal pose is the evidence that a docking protocol
reproduces known binding modes. Every claim downstream of it - "the protocol is
validated", "this pose is trustworthy" - rests on this number being computed the
right way, and a wrong RMSD does not look wrong. It looks like a number.

The methods under test do not touch ``self``, so they are exercised on an
instance created with ``__new__``: the real constructor creates directories
under the project root as a side effect, which a unit test should not do.
"""

import math

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from src.validation.rmsd_validator import RMSDValidator


@pytest.fixture
def validator():
    """A validator with no constructor side effects."""
    return RMSDValidator.__new__(RMSDValidator)


def embed(smiles, seed=0xF00D):
    """A molecule with one deterministic 3D conformer."""
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol)
    return Chem.RemoveHs(mol)


def translated(mol, dx=0.0, dy=0.0, dz=0.0):
    """A copy of ``mol`` rigidly displaced - same shape, different position."""
    clone = Chem.Mol(mol)
    conformer = clone.GetConformer()
    for index in range(clone.GetNumAtoms()):
        position = conformer.GetAtomPosition(index)
        conformer.SetAtomPosition(
            index, (position.x + dx, position.y + dy, position.z + dz)
        )
    return clone


class TestRmsdIsMeasuredInPlace:
    """The single most dangerous silent failure in this module.

    Redocking RMSD must be computed *in place*. If the pose were superimposed
    onto the reference first - RDKit's GetBestRMS rather than CalcRMS - a ligand
    docked into entirely the wrong pocket would report a near-zero RMSD, and
    the validation would certify a protocol that never reproduces anything.
    """

    def test_identical_pose_is_zero(self, validator):
        mol = embed("c1ccccc1O")

        rmsd = validator._calculate_pose_rmsd(Chem.Mol(mol), mol, 0)

        assert rmsd == pytest.approx(0.0, abs=1e-6)

    def test_a_rigidly_displaced_pose_reports_the_displacement(self, validator):
        mol = embed("c1ccccc1O")
        moved = translated(mol, dx=5.0)

        rmsd = validator._calculate_pose_rmsd(moved, mol, 0)

        # Every atom moved 5 A in the same direction, so RMSD is exactly 5 A -
        # unless the implementation silently superimposes, which would give 0.
        assert rmsd == pytest.approx(5.0, abs=1e-6)

    def test_displacement_in_three_axes_uses_euclidean_distance(self, validator):
        mol = embed("CCO")
        moved = translated(mol, dx=3.0, dy=4.0)

        assert validator._calculate_pose_rmsd(moved, mol, 0) == pytest.approx(5.0, abs=1e-6)

    def test_a_wrong_pocket_is_never_mistaken_for_a_good_pose(self, validator):
        mol = embed("c1ccccc1O")
        far_away = translated(mol, dx=12.0, dy=-8.0, dz=6.0)

        rmsd = validator._calculate_pose_rmsd(far_away, mol, 0)

        assert rmsd > RMSDValidator.DEFAULT_PASS_THRESHOLD
        assert rmsd == pytest.approx(math.sqrt(12**2 + 8**2 + 6**2), abs=1e-6)


class TestSymmetryHandling:
    def test_symmetry_equivalent_atoms_do_not_inflate_rmsd(self, validator):
        """Benzene's six carbons are interchangeable.

        Without symmetry-aware matching, a ring numbered the other way round
        reports a large RMSD for what is physically the same pose.
        """
        mol = embed("c1ccccc1")
        renumbered = Chem.RenumberAtoms(mol, [3, 4, 5, 0, 1, 2])

        assert validator._calculate_pose_rmsd(renumbered, mol, 0) == pytest.approx(0.0, abs=1e-6)

    def test_symmetry_matching_survives_a_displacement(self, validator):
        mol = embed("c1ccccc1")
        renumbered = Chem.RenumberAtoms(mol, [3, 4, 5, 0, 1, 2])
        moved = translated(renumbered, dz=2.0)

        assert validator._calculate_pose_rmsd(moved, mol, 0) == pytest.approx(2.0, abs=1e-6)


class TestChemicalCompatibility:
    def test_identical_molecules_are_accepted(self, validator):
        mol = embed("CCO")

        validator._validate_chemical_compatibility(Chem.Mol(mol), mol)

    def test_atom_count_mismatch_is_rejected_with_both_counts(self, validator):
        docked = embed("CCO")
        reference = embed("CCCO")

        with pytest.raises(RuntimeError, match="count mismatch"):
            validator._validate_chemical_compatibility(docked, reference)

    def test_the_error_names_the_two_counts_so_the_cause_is_visible(self, validator):
        docked = embed("CCO")
        reference = embed("CCCO")

        with pytest.raises(RuntimeError) as excinfo:
            validator._validate_chemical_compatibility(docked, reference)

        assert "3" in str(excinfo.value)
        assert "4" in str(excinfo.value)

    def test_same_atom_count_but_different_chemistry_is_rejected(self, validator):
        """Comparing a pose against the wrong ligand must not produce a number.

        Ethanol and acetaldehyde-hydrate-like isomers can share a heavy-atom
        count; only a connectivity check catches the mix-up.
        """
        docked = embed("CCO")        # C-C-O
        reference = embed("C=C=O")   # same three heavy atoms, different bonds

        with pytest.raises(RuntimeError, match="not chemically|count mismatch"):
            validator._validate_chemical_compatibility(docked, reference)


class TestStatusDetermination:
    def test_top_ranked_success_is_reported_as_such(self, validator):
        assert validator._determine_status(True, True) == "PASS_TOP_RANKED"

    def test_top_pose_passing_wins_regardless_of_sampling(self, validator):
        assert validator._determine_status(True, False) == "PASS_TOP_RANKED"

    def test_sampled_but_not_top_ranked_is_distinguished_from_success(self, validator):
        """A protocol that samples the right pose but ranks it below a wrong one
        is a scoring problem, not a sampling problem. Collapsing the two into a
        single PASS would hide which half needs fixing."""
        assert validator._determine_status(False, True) == "PASS_SAMPLED_NOT_TOP_RANKED"

    def test_neither_is_a_failure(self, validator):
        assert validator._determine_status(False, False) == "FAIL"


class TestThreshold:
    def test_default_is_the_two_angstrom_field_convention(self):
        assert RMSDValidator.DEFAULT_PASS_THRESHOLD == 2.0

    @pytest.mark.parametrize("bad", [0, -1.0, -0.001])
    def test_a_non_positive_threshold_is_rejected(self, bad):
        # The guard fires before the constructor touches the filesystem, so
        # this cannot leave stray directories behind.
        with pytest.raises(ValueError, match="greater than zero"):
            RMSDValidator({}, {}, pass_threshold=bad)
