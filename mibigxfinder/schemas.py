# mibigxfinder/schemas.py
"""What MIBIGxFinder expects of its data, and the checks for it.

There are two data formats, each with its own number in its manifest.json:

- a MIBiG-Spectra-Lib release (the spectral library: spectra, their links to MIBiG
  compounds and the MIBiG compound list, which gives each compound's BGC and name); its
  format is documented in the MIBiG-Spectra-Lib README;
- a MIBIGxFinder data release, built by scripts/make_release.py and read by
  ``mibigxfinder download``. Besides a copy of a library release it holds the MIBiG BGC
  reference and Pfam.

A format number only goes up for a breaking change: a file or column removed or renamed,
or a changed meaning (e.g. of ``spectrum_idx``). New fields and columns are not breaking:
they are allowed here and ignored. Only what MIBIGxFinder reads is checked.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from pydantic import BaseModel, ConfigDict, ValidationError

LIBRARY_FORMATS = {2}   # MIBiG-Spectra-Lib release formats this version reads
RELEASE_FORMATS = {2}   # MIBIGxFinder data release formats this version reads
RELEASE_FORMAT = 2      # the format scripts/make_release.py writes


class FormatError(ValueError):
    """Data in a format this version of MIBIGxFinder can't read."""


# ---------------------------------------------------------------------------
# Manifests (extra keys are allowed, so a release can carry more information)
# ---------------------------------------------------------------------------

class _Model(BaseModel):
    model_config = ConfigDict(extra="allow")


class FileEntry(_Model):
    name: str                  # file name in the release (Zenodo records are flat)
    sha256: str
    bytes: int
    gzip: bool = False         # stored gzipped; sha256 and bytes are of the unpacked file


class LibraryFiles(_Model):
    spectra: str               # matchms parquet, see SPECTRA_COLUMNS
    links: str                 # TSV/CSV, see LINK_COLUMNS
    kind: str | None = None    # golden or copper: `--library golden` takes the one golden library


class LibraryManifest(_Model):
    """manifest.json of a MIBiG-Spectra-Lib release; ``files`` are keyed by file name."""
    format: int
    name: str
    release: str
    mibig_version: str
    mibig_compounds: str       # the MIBiG compound list the links refer to, see COMPOUND_COLUMNS
    libraries: dict[str, LibraryFiles]
    files: dict[str, FileEntry]


class LibraryInfo(_Model):
    """The library release a MIBIGxFinder release contains; paths are in the data folder."""
    name: str
    release: str
    mibig_version: str
    mibig_compounds: str
    libraries: dict[str, LibraryFiles]


class ReleaseManifest(_Model):
    """manifest.json of a MIBIGxFinder data release; ``files`` are keyed by their path in the data folder."""
    format: int
    release: str
    mibig_version: str         # of the BGC reference
    pfam_release: str
    bgc_reference: str
    pfam: str
    library: LibraryInfo
    files: dict[str, FileEntry]


def library_manifest(data: dict, source: str = "library manifest") -> LibraryManifest:
    """Check a MIBiG-Spectra-Lib release manifest; raises FormatError if this version can't read it."""
    return _validate(LibraryManifest, data, LIBRARY_FORMATS, source, "MIBiG-Spectra-Lib release")


def release_manifest(data: dict, source: str = "data release manifest") -> ReleaseManifest:
    """Check a MIBIGxFinder data release manifest; raises FormatError if this version can't read it."""
    return _validate(ReleaseManifest, data, RELEASE_FORMATS, source, "MIBIGxFinder data release")


def _validate(model: type[_Model], data: dict, formats: set[int], source: str, what: str) -> _Model:
    fmt = data.get("format") if isinstance(data, dict) else None
    if fmt is None:
        raise FormatError(f"{source} has no format number: not a {what} manifest, or made before formats were numbered")
    if fmt not in formats:
        newer = isinstance(fmt, int) and fmt > max(formats)
        raise FormatError(
            f"{source} is {what} format {fmt}; this version of mibigxfinder reads format "
            f"{', '.join(map(str, sorted(formats)))}" + (", so update mibigxfinder" if newer else "")
        )
    try:
        return model.model_validate(data)
    except ValidationError as e:
        problems = "; ".join(f"{'.'.join(map(str, err['loc']))}: {err['msg']}" for err in e.errors())
        raise FormatError(f"{source} doesn't match {what} format {fmt}: {problems}") from None


# ---------------------------------------------------------------------------
# Library tables (only the columns MIBIGxFinder reads; other columns are fine)
# ---------------------------------------------------------------------------

def _is_string(t: pa.DataType) -> bool:
    return pa.types.is_string(t) or pa.types.is_large_string(t)


def _is_float_list(t: pa.DataType) -> bool:
    return (pa.types.is_list(t) or pa.types.is_large_list(t)) and pa.types.is_floating(t.value_type)


# column -> (what it should be, check of its parquet type)
SPECTRA_COLUMNS: dict[str, tuple[str, Callable[[pa.DataType], bool]]] = {
    "spectrum_idx": ("integer", pa.types.is_integer),     # what links.spectrum_idx refers to
    "precursor_mz": ("float", pa.types.is_floating),
    "inchikey": ("string", _is_string),
    "mz": ("list of floats", _is_float_list),
    "intensities": ("list of floats", _is_float_list),
}
# and a Tanimoto column named after its fingerprint, e.g. tanimoto_morgan2_count
LINK_COLUMNS = ["spectrum_idx", "mibig_compound_id", "same_inchikey14"]


def check_spectra(path: str | Path) -> None:
    """A library's spectra: a matchms parquet file with the columns in SPECTRA_COLUMNS.

    Only the file's schema is read, not its data, so this is quick.
    """
    path = Path(path)
    try:
        schema = pq.read_schema(path)
    except (OSError, pa.ArrowException) as e:
        raise FormatError(f"{path} is not a readable parquet file: {e}") from None
    if b"matchms_format" not in (schema.metadata or {}):
        raise FormatError(f"{path} is not a matchms parquet file (no matchms_format in its metadata)")
    problems = []
    for column, (kind, ok) in SPECTRA_COLUMNS.items():
        if column not in schema.names:
            problems.append(f"no column {column}")
        elif not ok(schema.field(column).type):
            problems.append(f"{column} is {schema.field(column).type}, expected {kind}")
    if problems:
        raise FormatError(f"{path}: {'; '.join(problems)}")


def check_links(path: str | Path, full: bool = False) -> None:
    """A library's links: a TSV (or CSV) file with the columns in LINK_COLUMNS.

    Only the header is read, unless ``full``: then also that every ``spectrum_idx`` is
    an integer, every link has a ``mibig_compound_id`` and every ``same_inchikey14`` is
    True or False (reads the whole file).
    """
    path = Path(path)
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    header = pd.read_csv(path, sep=sep, nrows=0).columns
    missing = [c for c in LINK_COLUMNS if c not in header]
    if missing:
        raise FormatError(f"{path}: no column(s) {missing}")
    if full:
        df = pd.read_csv(path, sep=sep, usecols=LINK_COLUMNS)
        if not pd.api.types.is_integer_dtype(df["spectrum_idx"]):
            raise FormatError(f"{path}: spectrum_idx is not all integers")
        if df["mibig_compound_id"].isna().any():
            raise FormatError(f"{path}: {int(df['mibig_compound_id'].isna().sum())} links without a mibig_compound_id")
        if not pd.api.types.is_bool_dtype(df["same_inchikey14"]):
            raise FormatError(f"{path}: same_inchikey14 is not all True or False")


# ---------------------------------------------------------------------------
# MIBiG compounds of a library release (the BGC and name of each linked compound)
# ---------------------------------------------------------------------------

# One row per compound of a MIBiG entry (BGC), as in MIBiG: a compound made by several BGCs
# has a row for each, and one BGC can have compounds with the same structure under other names.
COMPOUND_COLUMNS = ["mibig_compound_id", "mibig_acc", "compound_name", "smiles", "inchikey"]
_COMPOUND_ID = r"BGC\d{7}_\d+"                 # accession and position in the entry's compound list
_BGC_ID = r"BGC\d{7}"                          # MIBiG accession, without version
_INCHIKEY = r"[A-Z]{14}-[A-Z]{10}-[A-Z]"       # full InChIKey; the first block is the skeleton


def check_compounds(path: str | Path, full: bool = False) -> None:
    """MIBiG compounds: a TSV (or CSV) file with the columns in COMPOUND_COLUMNS.

    Only the header is read, unless ``full``: then also that none of those values is
    empty, that every ``mibig_compound_id`` is unique and well-formed, every
    ``mibig_acc`` a MIBiG accession and every ``inchikey`` a full InChIKey, and that RDKit
    can read every SMILES (reads the whole file).
    """
    path = Path(path)
    sep = "\t" if path.suffix.lower() == ".tsv" else ","
    header = pd.read_csv(path, sep=sep, nrows=0).columns
    missing = [c for c in COMPOUND_COLUMNS if c not in header]
    if missing:
        raise FormatError(f"{path}: no column(s) {missing}")
    if not full:
        return
    df = pd.read_csv(path, sep=sep, usecols=COMPOUND_COLUMNS, dtype=str, keep_default_na=False)
    empty = {c: int((df[c].str.strip() == "").sum()) for c in COMPOUND_COLUMNS}
    problems = [f"{n} empty {c}" for c, n in empty.items() if n]

    def rows(bad: pd.Series) -> str:   # row numbers as in the file: line 1 is the header
        return ", ".join(str(i + 2) for i in bad[bad].index[:3]) + (", ..." if bad.sum() > 3 else "")

    for column, pattern, what in (("mibig_compound_id", _COMPOUND_ID, "MIBiG compound ID"),
                                  ("mibig_acc", _BGC_ID, "MIBiG accession"), ("inchikey", _INCHIKEY, "full InChIKey")):
        bad = (df[column] != "") & ~df[column].str.fullmatch(pattern)
        if bad.any():
            problems.append(f"{int(bad.sum())} {column} not a {what} (line {rows(bad)})")
    duplicated = df["mibig_compound_id"].duplicated() & (df["mibig_compound_id"] != "")
    if duplicated.any():
        problems.append(f"{int(duplicated.sum())} duplicate mibig_compound_id (line {rows(duplicated)})")

    from rdkit import Chem, rdBase      # only here: reading every SMILES is for the full check
    with rdBase.BlockLogs():
        bad = pd.Series([s != "" and Chem.MolFromSmiles(s) is None for s in df["smiles"]], index=df.index)
    if bad.any():
        problems.append(f"{int(bad.sum())} SMILES RDKit can't read (line {rows(bad)})")
    if problems:
        raise FormatError(f"{path}: {'; '.join(problems)}")
