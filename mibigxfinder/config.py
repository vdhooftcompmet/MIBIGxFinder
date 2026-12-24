# src/mibig_finder/config.py
"""Typed configs for each subcommand. CLI and future FastAPI both build these."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, field_validator, model_validator

from mibigxfinder.download import DATA_DIR, DEFAULT_LIBRARY, data_files

_SPECTRA_EXTS = {".mgf", ".parquet"}

# config field -> its file in the downloaded data (see download.data_files)
_DATA_FILES = {"database": "spectra", "bgc_links": "links", "compounds": "compounds", "reference": "reference", "pfam": "pfam"}


def _fill_from_data(data: Any, fields: tuple[str, ...]) -> Any:
    """Take the files in ``fields`` that aren't given from the downloaded data (``data_dir``, ``library``)."""
    if not isinstance(data, dict):
        return data
    missing = [f for f in fields if data.get(f) is None]
    if not missing:
        return data
    try:
        files = data_files(data.get("data_dir") or DATA_DIR, data.get("library") or DEFAULT_LIBRARY)
    except FileNotFoundError as e:
        raise ValueError(f"{e}, or give {', '.join(missing)}") from e
    return {**data, **{f: files[_DATA_FILES[f]] for f in missing}}


def _fill_compounds(data: Any) -> Any:
    """Take the MIBiG compound list from the downloaded data, unless it is given or the links
    name their BGCs themselves (a ``bgc_id`` column), so they need no compound list."""
    if not isinstance(data, dict) or data.get("compounds") is not None:
        return data
    links = data.get("bgc_links")
    if links is not None and Path(links).is_file():
        sep = "\t" if Path(links).suffix.lower() == ".tsv" else ","
        with open(links) as f:
            if "bgc_id" in f.readline().rstrip("\n").split(sep):
                return data
    return _fill_from_data(data, ("compounds",))

# From a folder, only take region files, like bigscape's --include-gbk/--exclude-gbk defaults:
# an antiSMASH output folder also holds the whole-genome .gbk, with all regions in one
# record, which BiG-SCAPE can't read as a query.
_INCLUDE_GBK = ("cluster", "region")
_EXCLUDE_GBK = ("final",)


def _region_files(folder: Path) -> list[Path]:
    """Region .gbk files in a folder, chosen by file name as bigscape does."""
    return sorted(
        f for f in folder.glob("*.gbk")
        if any(s in f.name for s in _INCLUDE_GBK) and not any(s in f.name for s in _EXCLUDE_GBK)
    )


class SpectraSearchConfig(BaseModel):
    query: Path
    database: Path | None = None                     # library spectra; None = the downloaded library
    bgc_links: Path | None = None                    # links of those spectra to MIBiG compounds; given with database
    compounds: Path | None = None                    # MIBiG compound list of the links' mibig_compound_id; None = the downloaded one
    data_dir: Path = DATA_DIR                        # from `mibigxfinder download`
    library: str = DEFAULT_LIBRARY                   # downloaded library to use, e.g. golden or copper
    tolerance: float = 0.02
    similarity: Literal["modified_cosine", "cosine_flash"] = "modified_cosine"
    top_n: int = 2
    sim_threshold: float = 0.7
    min_matched_peaks: int = 6
    clean: bool = False
    out_dir: Path = Path("./out")

    @model_validator(mode="before")
    @classmethod
    def _library_from_data(cls, data: Any) -> Any:
        # spectra and links must belong together: links of one library don't fit another's spectra
        if isinstance(data, dict) and (data.get("database") is None) != (data.get("bgc_links") is None):
            raise ValueError("give both the library spectra (database) and their bgc_links, or neither to use the downloaded library")
        return _fill_compounds(_fill_from_data(data, ("database", "bgc_links")))

    @field_validator("query", "database")
    @classmethod
    def _spectra_file_ok(cls, v: Path) -> Path:
        if not v.exists():
            raise ValueError(f"file not found: {v}")
        if v.suffix.lower() not in _SPECTRA_EXTS:
            raise ValueError(f"expected .mgf or .parquet, got {v.suffix}")
        return v

    @field_validator("tolerance")
    @classmethod
    def _tolerance_range(cls, v: float) -> float:
        if not (0 < v <= 1.0):
            raise ValueError("tolerance must be in (0, 1.0]")
        return v

    @field_validator("sim_threshold")
    @classmethod
    def _threshold_range(cls, v: float) -> float:
        if not (0 <= v <= 1):
            raise ValueError("sim_threshold must be in [0, 1]")
        return v

    @field_validator("min_matched_peaks")
    @classmethod
    def _min_peaks_nonneg(cls, v: int) -> int:
        if v < 0:
            raise ValueError("min_matched_peaks can't be negative")
        return v

    @field_validator("bgc_links", "compounds")
    @classmethod
    def _file_ok(cls, v: Path | None) -> Path | None:
        if v is None:                                # links with their own bgc_id need no compound list
            return v
        if not v.exists():
            raise ValueError(f"file not found: {v}")
        if v.suffix.lower() not in {".csv", ".tsv"}:
            raise ValueError(f"expected .csv or .tsv, got {v.suffix}")
        return v


class BgcSearchConfig(BaseModel):
    query: list[Path]                                # region .gbk files and/or folders of them (e.g. antiSMASH output)
    reference: Path | None = None                    # BGC reference table; None = the downloaded one
    bgc_links: Path | None = None                    # None = the links of the downloaded library
    compounds: Path | None = None                    # MIBiG compound list of the links' mibig_compound_id; None = the downloaded one
    pfam: Path | None = None                         # Pfam-A.hmm the reference was built with; None = the downloaded one
    data_dir: Path = DATA_DIR                        # from `mibigxfinder download`
    library: str = DEFAULT_LIBRARY                   # downloaded library whose links to use
    top_n: int | None = None                         # only the n closest MIBiG BGCs with spectra, per query; None = all below max_distance
    max_distance: float = 0.3                        # BiG-SCAPE's default --gcf-cutoffs; 1.0 = keep all with shared domains
    cores: int = 1
    out_dir: Path = Path("./out")

    @model_validator(mode="before")
    @classmethod
    def _files_from_data(cls, data: Any) -> Any:
        return _fill_compounds(_fill_from_data(data, ("reference", "bgc_links", "pfam")))

    @field_validator("query")
    @classmethod
    def _gbk_files(cls, v: list[Path]) -> list[Path]:
        files = []
        for p in v:
            if p.is_dir():
                found = _region_files(p)
                if not found:
                    raise ValueError(
                        f"no region .gbk files in {p}: files in a folder need 'region' or 'cluster' "
                        "in their name (and not 'final'); pass other files one by one"
                    )
                files += found
            elif p.is_file() and p.suffix.lower() == ".gbk":
                files.append(p)
            else:
                raise ValueError(f"not a .gbk file or folder: {p}")
        if not files:
            raise ValueError("no .gbk files found")
        stems = [f.stem for f in files]
        dupes = sorted({s for s in stems if stems.count(s) > 1})
        if dupes:
            raise ValueError(f"query file names must be unique: {dupes}")
        return files

    @field_validator("reference", "bgc_links", "compounds", "pfam")
    @classmethod
    def _exists(cls, v: Path | None) -> Path | None:
        if v is not None and not v.exists():
            raise ValueError(f"file not found: {v}")
        return v

    @field_validator("top_n")
    @classmethod
    def _positive_top_n(cls, v: int | None) -> int | None:
        if v is not None and v < 1:
            raise ValueError("top_n must be at least 1 (leave it out to keep all)")
        return v

    @field_validator("max_distance")
    @classmethod
    def _distance_range(cls, v: float) -> float:
        if not (0 < v <= 1):
            raise ValueError("max_distance must be in (0, 1]")
        return v


class StructureSearchConfig(BaseModel):
    query: Path                                      # query structures, see services.read_queries
    compounds: Path | None = None                    # MIBiG compound list to compare with; None = the downloaded one
    data_dir: Path = DATA_DIR                        # from `mibigxfinder download`
    radius: int = 2                                  # of the Morgan fingerprints; 2 as in the library's links
    similarity_threshold: float = 0.7                # smallest Tanimoto of a match; the same compound is always kept
    top_n: int | None = None                         # only the n most similar MIBiG structures per query; None = all
    out_dir: Path | None = Path("./out")

    @model_validator(mode="before")
    @classmethod
    def _compounds_from_data(cls, data: Any) -> Any:
        return _fill_from_data(data, ("compounds",))

    @field_validator("query")
    @classmethod
    def _query_ok(cls, v: Path) -> Path:
        if not v.exists():
            raise ValueError(f"file not found: {v}")
        if v.suffix.lower() not in {".tsv", ".csv", ".smi", ".txt"}:
            raise ValueError(f"expected .tsv/.csv/.smi/.txt, got {v.suffix}")
        return v

    @field_validator("compounds")
    @classmethod
    def _compounds_ok(cls, v: Path) -> Path:
        if not v.exists():
            raise ValueError(f"file not found: {v}")
        if v.suffix.lower() not in {".csv", ".tsv"}:
            raise ValueError(f"expected .csv or .tsv, got {v.suffix}")
        return v

    @field_validator("radius")
    @classmethod
    def _radius_ok(cls, v: int) -> int:
        if v < 0:
            raise ValueError("radius can't be negative")
        return v

    @field_validator("similarity_threshold")
    @classmethod
    def _threshold_range(cls, v: float) -> float:
        if not (0 < v <= 1):
            raise ValueError("similarity_threshold must be in (0, 1]")
        return v

    @field_validator("top_n")
    @classmethod
    def _positive_top_n(cls, v: int | None) -> int | None:
        if v is not None and v < 1:
            raise ValueError("top_n must be at least 1 (leave it out to keep all)")
        return v
