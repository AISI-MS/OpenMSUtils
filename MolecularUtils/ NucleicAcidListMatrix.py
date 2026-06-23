"""DNA terminal lists + 9×9 internal matrices (OpenMSUtils extension)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

from OpenMSUtils.MolecularUtils.NucleicAcidUtils import Nucleotide, Oligonucleotide
from OpenMSUtils.MolecularUtils.accurate_molmass import EnhancedFormula

PROTON = 1.00727646688
HPO3_MASS = 79.966330867
DNA_BASES = frozenset("ACGTU")
ION_SERIES = ("a", "b", "c", "d", "w", "x", "y", "z", "a-B")
_FIVE = frozenset({"a", "a-B", "b", "c", "d"})
_ION_MOD = {
    "a": -EnhancedFormula("HPO3").isotope.mass,
    "a-B": -EnhancedFormula("HPO3").isotope.mass,
    "b": -EnhancedFormula("HPO2").isotope.mass,
    "c": 0.0,
    "d": EnhancedFormula("O").isotope.mass,
    "w": EnhancedFormula("HPO3").isotope.mass,
    "x": EnhancedFormula("HPO2").isotope.mass,
    "y": 0.0,
    "z": -EnhancedFormula("O").isotope.mass,
}


@dataclass(frozen=True)
class TerminalListEntry:
    series: str
    ordinal: int
    start_pos: int
    end_pos: int
    fragment_sequence: str
    neutral_mass: float
    mzs: Tuple[Tuple[int, float], ...]


@dataclass(frozen=True)
class MatrixCell:
    left_series: str
    right_series: str
    start_pos: int
    end_pos: int
    fragment_sequence: str
    neutral_mass: float
    region: str


def validate_sequence(seq: str) -> str:
    s = seq.strip().upper().replace("U", "T")
    bad = sorted({c for c in s if c not in DNA_BASES})
    if bad:
        raise ValueError(f"unsupported bases: {bad}")
    return s


def neutral_to_mz(mass: float, charge: int) -> float:
    z = abs(int(charge))
    return (mass + z * PROTON) / z if charge > 0 else (mass - z * PROTON) / z


def oligo_neutral_mass(seq: str, *, five_prime_oh: bool = False) -> float:
    seq = validate_sequence(seq)
    oligo = Oligonucleotide(seq, deoxidation=True)
    oligo._charge, oligo._adduct_mass, oligo._fragments_type = -1, -PROTON, ["b"]
    m = float(oligo.mass)
    return m - HPO3_MASS if five_prime_oh else m


def _nt_mass(b: str) -> float:
    return float(Nucleotide(b, deoxidation=True).mass)


def _base_loss(b: str) -> float:
    return float(Nucleotide(b, deoxidation=True).nucleobase.mass)


def _norm_series(series: Sequence[str]) -> List[str]:
    out = []
    for s in series:
        s = "a-B" if s.strip() == "a_B" else s.strip()
        if s not in _ION_MOD:
            raise ValueError(s)
        out.append(s)
    return list(dict.fromkeys(out))


def _norm_charges(charges: Sequence[int], positive: bool) -> List[int]:
    zs = [abs(int(z)) if positive else -abs(int(z)) for z in charges if int(z)]
    return zs or ([1] if positive else [-1])


def _terminal_neutrals(seq: str, ion: str, oligo: Oligonucleotide) -> List[float]:
    if ion == "a-B":
        return [float(m) - _base_loss(seq[min(len(seq) - 1, i)]) for i, m in enumerate(oligo._generate_fragments("a"), 1)]
    return [float(x) for x in oligo._generate_fragments(ion)]


def _terminal_span(seq: str, ion: str, k: int) -> Tuple[int, int, str]:
    n = len(seq)
    if ion in _FIVE:
        e = min(n, k + 1)
        return 1, e, seq[:e]
    s = max(1, n - k)
    return s, n, seq[s - 1 :]


def generate_terminal_lists(
    seq: str,
    *,
    series: Sequence[str] = ION_SERIES,
    charges: Sequence[int] = (1, 2, 3, 4, 5),
    positive_mode: bool = True,
    five_prime_oh: bool = False,
) -> Dict[str, List[TerminalListEntry]]:
    seq = validate_sequence(seq)
    zs = _norm_charges(charges, positive_mode)
    oligo = Oligonucleotide(seq, deoxidation=True)
    out: Dict[str, List[TerminalListEntry]] = {}
    for ion in _norm_series(series):
        rows: List[TerminalListEntry] = []
        corr = HPO3_MASS if five_prime_oh and ion in _FIVE else 0.0
        for k, raw in enumerate(_terminal_neutrals(seq, ion, oligo), 1):
            mass = raw - corr
            if mass <= 0:
                continue
            st, en, frag = _terminal_span(seq, ion, k)
            mzs = tuple((z, neutral_to_mz(mass, z)) for z in zs)
            rows.append(TerminalListEntry(ion, k, st, en, frag, mass, mzs))
        out[ion] = rows
    return out


def _region(st: int, en: int, n: int) -> str:
    if st == 1 and en == n:
        return "full"
    if st == 1:
        return "5prime"
    if en == n:
        return "3prime"
    return "internal" if st >= 2 and en <= n - 1 else "other"


def double_cleave_mass(
    seq: str, st: int, en: int, left: str, right: str, *, five_prime_oh: bool = False
) -> float:
    seq = validate_sequence(seq)
    left, right = ("a-B" if x == "a_B" else x for x in (left, right))
    mass = sum(_nt_mass(b) for b in seq[st - 1 : en]) + _ION_MOD[left] + _ION_MOD[right]
    if left == "a-B":
        mass -= _base_loss(seq[st - 1])
    if right == "a-B":
        mass -= _base_loss(seq[en - 1])
    if five_prime_oh and st == 1 and left in _FIVE:
        mass -= HPO3_MASS
    if mass <= 0:
        raise ValueError("non-positive mass")
    return mass


def generate_internal_matrix(
    seq: str, left: str, right: str, *, five_prime_oh: bool = False
) -> List[MatrixCell]:
    seq = validate_sequence(seq)
    left, right = ("a-B" if x == "a_B" else x for x in (left, right))
    n = len(seq)
    cells: List[MatrixCell] = []
    for i in range(1, n + 1):
        for j in range(i, n + 1):
            try:
                m = double_cleave_mass(seq, i, j, left, right, five_prime_oh=five_prime_oh)
            except ValueError:
                continue
            cells.append(MatrixCell(left, right, i, j, seq[i - 1 : j], m, _region(i, j, n)))
    return cells


def generate_all_internal_matrices(
    seq: str, *, series: Sequence[str] = ION_SERIES, five_prime_oh: bool = False
) -> Dict[Tuple[str, str], List[MatrixCell]]:
    ions = _norm_series(series)
    return {(a, b): generate_internal_matrix(seq, a, b, five_prime_oh=five_prime_oh) for a in ions for b in ions}


@dataclass(frozen=True)
class FragmentIon:
    label: str
    series: str
    neutral_mass: float
    theo_mz: float
    charge: int
    fragment_sequence: str
    category: str
    start_pos: int = 0
    end_pos: int = 0


def list_matrix_to_ions(
    seq: str,
    *,
    series: Sequence[str] = ION_SERIES,
    charges: Sequence[int] = (1, 2, 3, 4, 5),
    positive_mode: bool = True,
    five_prime_oh: bool = False,
) -> List[FragmentIon]:
    """Flatten 9 lists + 81 matrices for peak matching."""
    seq = validate_sequence(seq)
    zs = _norm_charges(charges, positive_mode)
    ions: List[FragmentIon] = []
    for ion, rows in generate_terminal_lists(
        seq, series=series, charges=zs, positive_mode=positive_mode, five_prime_oh=five_prime_oh
    ).items():
        for r in rows:
            for z, mz in r.mzs:
                ions.append(
                    FragmentIon(f"{ion}{r.ordinal}", ion, r.neutral_mass, mz, z, r.fragment_sequence, "terminal", r.start_pos, r.end_pos)
                )
    skip = {"full", "other"}
    for (a, b), cells in generate_all_internal_matrices(seq, series=series, five_prime_oh=five_prime_oh).items():
        for c in cells:
            if c.region in skip:
                continue
            for z in zs:
                ions.append(
                    FragmentIon(
                        f"M[{a},{b}]{c.start_pos}-{c.end_pos}",
                        f"{a}/{b}",
                        c.neutral_mass,
                        neutral_to_mz(c.neutral_mass, z),
                        z,
                        c.fragment_sequence,
                        "internal_matrix",
                        c.start_pos,
                        c.end_pos,
                    )
                )
    return ions
