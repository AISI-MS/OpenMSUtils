"""Export 9 terminal lists + 81 internal matrices to Excel."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment

from OpenMSUtils.MolecularUtils.FragmentTables import (
    ION_SERIES,
    MatrixCell,
    TerminalListEntry,
    generate_all_internal_matrices,
    generate_terminal_lists,
    neutral_to_mz,
    oligo_neutral_mass,
    validate_sequence,
)


def _sheet(prefix: str, *parts: str) -> str:
    return f"{prefix}_{'_'.join(p.replace('-', 'B') for p in parts)}"[:31]


def _list_df(rows: list[TerminalListEntry]) -> pd.DataFrame:
    out = []
    for e in rows:
        r = {"n": e.ordinal, "seq": e.fragment_sequence, "M": round(e.neutral_mass, 4)}
        for z, mz in e.mzs:
            r[f"z{z:+d}"] = round(mz, 4)
        out.append(r)
    return pd.DataFrame(out)


def _matrix_df(seq: str, cells: list[MatrixCell], z: int = 2) -> pd.DataFrame:
    n = len(seq)
    cols = [f"{j}:{seq[j-1]}" for j in range(1, n + 1)]
    data = {c: [""] * n for c in cols}
    mp = {(c.start_pos, c.end_pos): c for c in cells}
    for i in range(1, n + 1):
        for j in range(i, n + 1):
            c = mp.get((i, j))
            if c:
                data[cols[j - 1]][i - 1] = f"{c.fragment_sequence}\nM={c.neutral_mass:.4f}\nz{z:+d}={neutral_to_mz(c.neutral_mass, z):.4f}"
    df = pd.DataFrame(data, index=[f"{i}:{seq[i-1]}" for i in range(1, n + 1)])
    df.index.name = "start"
    return df


def export_excel(path: Path, seq: str, *, five_prime_oh: bool = True, z: int = 2) -> Path:
    seq = validate_sequence(seq)
    lists = generate_terminal_lists(seq, positive_mode=True, five_prime_oh=five_prime_oh)
    mats = generate_all_internal_matrices(seq, five_prime_oh=five_prime_oh)
    path.parent.mkdir(parents=True, exist_ok=True)
    sheets: list[str] = []
    with pd.ExcelWriter(path, engine="openpyxl") as w:
        pd.DataFrame(
            [{"seq": seq, "N": len(seq), "M": round(oligo_neutral_mass(seq, five_prime_oh=five_prime_oh), 4)}]
        ).to_excel(w, sheet_name="info", index=False)
        for ion in ION_SERIES:
            _list_df(lists[ion]).to_excel(w, sheet_name=_sheet("List", ion), index=False)
        for a in ION_SERIES:
            for b in ION_SERIES:
                s = _sheet("M", a, b)
                sheets.append(s)
                _matrix_df(seq, mats[(a, b)], z=z).to_excel(w, sheet_name=s)
    wb = load_workbook(path)
    for s in sheets:
        ws = wb[s]
        for row in ws.iter_rows(min_row=2, min_col=2):
            for cell in row:
                cell.alignment = Alignment(wrap_text=True, vertical="top")
    wb.save(path)
    return path


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--sequence", default="AGTGAAAGTGAAAGTCAT")
    p.add_argument("--out", default="theory_list_matrix.xlsx")
    p.add_argument("--matrix-z", type=int, default=2)
    args = p.parse_args()
    out = export_excel(Path(args.out), args.sequence, z=args.matrix_z)
    print(out)


if __name__ == "__main__":
    main()
