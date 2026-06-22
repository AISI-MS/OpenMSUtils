from OpenMSUtils.MolecularUtils.FragmentTables import (
    ION_SERIES,
    generate_all_internal_matrices,
    generate_terminal_lists,
    oligo_neutral_mass,
)
from OpenMSUtils.MolecularUtils.NucleicAcidUtils import Oligonucleotide


SEQ = "AGTGAAAGTGAAAGTCAT"


def test_list_count_and_openms_match():
    lists = generate_terminal_lists(SEQ, positive_mode=True, five_prime_oh=True)
    assert set(lists) == set(ION_SERIES)
    oligo = Oligonucleotide(SEQ, deoxidation=True)
    ref = [float(x) for x in oligo._generate_fragments("a")]
    assert abs(lists["a"][0].neutral_mass - (ref[0] - 79.966330867)) < 0.02


def test_matrix_count_and_triangle():
    mats = generate_all_internal_matrices(SEQ, five_prime_oh=True)
    assert len(mats) == 81
    n = len(SEQ)
    want = n * (n + 1) // 2
    assert len(next(iter(mats.values()))) == want


def test_oligo_mass_positive():
    assert oligo_neutral_mass(SEQ, five_prime_oh=True) > 0
