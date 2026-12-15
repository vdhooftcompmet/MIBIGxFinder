# mibigxfinder/chem.py
"""Fingerprints and Tanimoto similarity for structure search.

The same as MIBiG-Spectra-Lib's links use, so both give the same similarity: unfolded
Morgan count fingerprints of the structure rebuilt from the standard InChI without
stereochemistry, so tautomers and stereoisomers count as the same structure.
"""

from __future__ import annotations

from functools import lru_cache
from typing import Iterable

import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from scipy import sparse

DEFAULT_RADIUS = 2


def tanimoto_column(radius: int = DEFAULT_RADIUS) -> str:
    """Name of the Tanimoto column, e.g. tanimoto_morgan2_count."""
    return f"tanimoto_morgan{radius}_count"


def smiles_to_mol(smiles) -> Chem.Mol | None:
    """RDKit molecule of a SMILES; None if it is missing or unreadable."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None   # MolFromSmiles raises on non-strings and returns an empty molecule for ""
    return Chem.MolFromSmiles(smiles)


def inchikey(mol: Chem.Mol) -> str | None:
    """InChIKey through the standard InChI; None if there is none."""
    inchi = Chem.MolToInchi(mol)
    return Chem.InchiToInchiKey(inchi) if inchi else None


def inchikeys(smiles: Iterable[str]) -> dict[str, str]:
    """{smiles: inchikey} for each different SMILES that has one."""
    out = {}
    with rdBase.BlockLogs():
        for s in dict.fromkeys(smiles):
            mol = smiles_to_mol(s)
            key = inchikey(mol) if mol is not None else None
            if key:
                out[s] = key
    return out


def standard_structure(mol: Chem.Mol) -> Chem.Mol:
    """The structure rebuilt from the standard InChI without stereochemistry (for comparing, not showing)."""
    mol = Chem.Mol(mol)
    Chem.RemoveStereochemistry(mol)
    inchi = Chem.MolToInchi(mol)
    rebuilt = Chem.MolFromInchi(inchi) if inchi else None
    return rebuilt if rebuilt is not None else mol


@lru_cache
def _morgan(radius: int):
    return rdFingerprintGenerator.GetMorganGenerator(radius=radius)


def fingerprints(smiles: Iterable[str], radius: int = DEFAULT_RADIUS) -> dict[str, dict[int, int]]:
    """{smiles: {feature: count}} for each different SMILES RDKit can read."""
    out = {}
    with rdBase.BlockLogs():   # RDKit logs every SMILES it can't read, InChI every warning
        for s in dict.fromkeys(smiles):
            mol = smiles_to_mol(s)
            if mol is not None:
                out[s] = _morgan(radius).GetSparseCountFingerprint(standard_structure(mol)).GetNonzeroElements()
    return out


def count_tanimoto(a: dict[int, int], b: dict[int, int]) -> float:
    """Tanimoto similarity of two fingerprints from ``fingerprints``."""
    shared = sum(min(count, b.get(feature, 0)) for feature, count in a.items())
    total = sum(a.values()) + sum(b.values()) - shared
    return shared / total if total else 0.0


def _unary(fps, columns: dict, add: bool) -> sparse.csr_matrix:
    """0/1 matrix with a column per (feature, k): row dot products are the sums of the smaller counts."""
    rows, cols = [], []
    for row, fp in enumerate(fps):
        for feature, count in fp.items():
            for k in range(1, count + 1):
                col = columns.get((feature, k))
                if col is None:
                    if not add:
                        break   # no reference has the feature k times, so none has it more often
                    col = columns[(feature, k)] = len(columns)
                rows.append(row)
                cols.append(col)
    return sparse.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(len(fps), len(columns)))


def tanimoto_pairs(query: dict, reference: dict, cutoff: float, chunk: int = 2000) -> pd.DataFrame:
    """Pairs with a Tanimoto of at least cutoff: DataFrame with query_smiles, reference_smiles, tanimoto."""
    if cutoff <= 0:
        raise ValueError("cutoff must be above 0: at 0 every pair is kept")
    query_smiles = np.array(list(query), dtype=object)
    reference_smiles = np.array(list(reference), dtype=object)
    columns = {}
    reference_matrix = _unary(list(reference.values()), columns, add=True).T.tocsr()
    reference_totals = np.array([sum(fp.values()) for fp in reference.values()], dtype=np.int64)

    rows, cols, values = [], [], []
    for start in range(0, len(query_smiles), chunk):
        fps = [query[s] for s in query_smiles[start:start + chunk]]
        shared = (_unary(fps, columns, add=False) @ reference_matrix).tocoo()   # sums of the smaller counts
        query_totals = np.array([sum(fp.values()) for fp in fps], dtype=np.int64)
        tanimoto = shared.data / (query_totals[shared.row] + reference_totals[shared.col] - shared.data)
        keep = tanimoto >= cutoff
        rows.append(shared.row[keep] + start)
        cols.append(shared.col[keep])
        values.append(tanimoto[keep])
    rows = np.concatenate(rows) if rows else np.array([], dtype=np.intp)
    cols = np.concatenate(cols) if cols else np.array([], dtype=np.intp)
    values = np.concatenate(values) if values else np.array([])
    return pd.DataFrame({
        "query_smiles": query_smiles[rows], "reference_smiles": reference_smiles[cols], "tanimoto": values,
    })
