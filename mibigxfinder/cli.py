# │   ├── cli.py                 # Typer: spectra | structure | bgc | db
"""mibigxfinder/cli.py"""
import warnings
import typer
from pathlib import Path
from typing import Optional

from mibigxfinder.download import DATA_DIR, DEFAULT_LIBRARY

app = typer.Typer(help="MIBiG-Finder: match spectra and structures against a MIBiG-linked library.")


def _show_warning(message, category, filename, lineno, file=None, line=None):
    """Print a warning as one line, without the file, line number and source line Python adds."""
    typer.echo(f"warning: {message}", err=True)


@app.callback()
def _main() -> None:
    # for every command; code that calls the searches directly still gets Python warnings
    warnings.showwarning = _show_warning


def _config(config_cls, **kwargs):
    """Build a search config; if the arguments don't fit, print why (without a traceback) and exit."""
    from pydantic import ValidationError

    try:
        return config_cls(**kwargs)
    except ValidationError as e:
        for err in e.errors():
            where = ".".join(str(part) for part in err["loc"])
            msg = err["msg"].removeprefix("Value error, ")
            typer.echo(f"error: {where + ': ' if where else ''}{msg}", err=True)
        raise typer.Exit(1)


@app.command()
def spectra(
    query: Path = typer.Argument(..., help="Query MGF or Parquet file"),
    database: Optional[Path] = typer.Argument(None, help="Reference library MGF or Parquet file (default: the downloaded library, see --library)"),
    bgc_links: Optional[Path] = typer.Argument(None, help="Links CSV/TSV of that library (spectrum_idx and mibig_compound_id, or spectrum_idx,bgc_id,bgc_compound); give it with DATABASE"),
    compounds: Optional[Path] = typer.Option(None, help="MIBiG compound list the links' mibig_compound_id refers to (default: the downloaded one; not needed for links with a bgc_id column)"),
    library: str = typer.Option(DEFAULT_LIBRARY, help="Downloaded library to use without DATABASE and BGC_LINKS: golden or copper"),
    data_dir: Path = typer.Option(DATA_DIR, help="Folder `mibigxfinder download` saved the data to (default: the data folder inside the mibigxfinder package)"),
    similarity: str = typer.Option("modified_cosine", help="Similarity function: modified_cosine or cosine"),
    min_matched_peaks: int = typer.Option(6, "--min-matched-peaks", help="Drop matches with fewer than this many matched peaks"),
    tolerance: float = typer.Option(0.02, help="Fragment peak tolerance (Da)"),
    top_n: int = typer.Option(2, help="Top-N matches per query"),
    threshold: float = typer.Option(0.7, help="Minimum similarity score"),
    out_dir: Optional[Path] = typer.Option("./out", help="Output directory"),
):
    """Match query spectra against the reference library."""
    from mibigxfinder.config import SpectraSearchConfig
    from mibigxfinder.services import search_spectra

    cfg = _config(
        SpectraSearchConfig,
        query=query,
        database=database,
        bgc_links=bgc_links,
        compounds=compounds,
        library=library,
        data_dir=data_dir,
        similarity=similarity,
        tolerance=tolerance,
        top_n=top_n,
        sim_threshold=threshold,
        min_matched_peaks=min_matched_peaks,
        out_dir=out_dir,
    )
    df = search_spectra(cfg)
    typer.echo(df.to_string(index=False))


@app.command()
def structure(
    query: Path = typer.Argument(..., help="Query structures: one SMILES per line, or a CSV/TSV with an ID and a SMILES column"),
    compounds: Optional[Path] = typer.Option(None, help="MIBiG compound list to compare with (default: the downloaded one)"),
    data_dir: Path = typer.Option(DATA_DIR, help="Folder `mibigxfinder download` saved the data to (default: the data folder inside the mibigxfinder package)"),
    radius: int = typer.Option(2, help="Radius of the Morgan fingerprints (2, as the library's links)"),
    threshold: float = typer.Option(0.7, help="Smallest Tanimoto similarity of a match; the same compound (InChIKey14) is always kept"),
    top_n: Optional[int] = typer.Option(None, help="Only the N most similar MIBiG structures per query (default: all above --threshold)"),
    out_dir: Optional[Path] = typer.Option("./out", help="Output directory"),
):
    """Find MIBiG compounds with the same or a similar structure as the query structures."""
    from mibigxfinder.config import StructureSearchConfig
    from mibigxfinder.services import search_structures

    cfg = _config(
        StructureSearchConfig,
        query=query,
        compounds=compounds,
        data_dir=data_dir,
        radius=radius,
        similarity_threshold=threshold,
        top_n=top_n,
        out_dir=out_dir,
    )
    df = search_structures(cfg)
    if df.empty:
        typer.echo(f"no MIBiG compound has the same structure or a Tanimoto of at least {threshold} to a query")
    else:
        typer.echo(df.to_string(index=False, float_format="{:.3f}".format))


@app.command()
def bgc(
    query: list[Path] = typer.Argument(..., help="Query antiSMASH region .gbk files, or folders of them such as an antiSMASH output folder"),
    reference: Optional[Path] = typer.Option(None, help="BGC reference table (default: the downloaded one; see build-reference)"),
    bgc_links: Optional[Path] = typer.Option(None, "--links", help="Links CSV/TSV (spectrum_idx and mibig_compound_id or bgc_id) (default: the downloaded library's, see --library)"),
    compounds: Optional[Path] = typer.Option(None, help="MIBiG compound list the links' mibig_compound_id refers to (default: the downloaded one; not needed for links with a bgc_id column)"),
    pfam: Optional[Path] = typer.Option(None, help="Pfam-A.hmm the reference was built with (default: the downloaded one)"),
    library: str = typer.Option(DEFAULT_LIBRARY, help="Downloaded library whose links to use without --links: golden or copper"),
    data_dir: Path = typer.Option(DATA_DIR, help="Folder `mibigxfinder download` saved the data to (default: the data folder inside the mibigxfinder package)"),
    top_n: Optional[int] = typer.Option(None, help="Per query, only take the spectra of the N closest MIBiG BGCs with spectra (default: all below --max-distance)"),
    max_distance: float = typer.Option(0.3, help="Keep MIBiG BGCs with a BiG-SCAPE distance below this (default: BiG-SCAPE's default family cutoff; 1.0 = all with shared domains)"),
    cores: int = typer.Option(1, help="CPU cores for the domain search"),
    out_dir: Optional[Path] = typer.Option("./out", help="Output directory"),
):
    """Find MIBiG BGCs similar to query BGCs and return their linked spectra (needs BiG-SCAPE)."""
    from mibigxfinder.config import BgcSearchConfig
    from mibigxfinder.services import search_bgcs

    cfg = _config(
        BgcSearchConfig,
        query=query,
        reference=reference,
        bgc_links=bgc_links,
        compounds=compounds,
        pfam=pfam,
        library=library,
        data_dir=data_dir,
        top_n=top_n,
        max_distance=max_distance,
        cores=cores,
        out_dir=out_dir,
    )
    result = search_bgcs(cfg)
    summary = result.summary
    shown = summary.assign(mibig_rank=summary["mibig_rank"].astype("string").fillna("-"))   # na_rep skips Int64
    typer.echo(shown.to_string(index=False, float_format="{:.3f}".format, na_rep="-"))
    n_hit = int((summary["n_bgcs"] > 0).sum())
    typer.echo(
        f"\n{n_hit} of {len(summary)} query BGCs have linked spectra; "
        f"{len(result.similarities):,} query-MIBiG similarities, {len(result.matches):,} linked spectrum rows"
    )
    if out_dir is not None:
        typer.echo(f"written to {out_dir}/: bgc_summary (this table), bgc_similarities and bgc_matches, as .csv and .parquet")


@app.command("build-reference")
def build_reference(
    pfam: Path = typer.Option(Path("data/pfam/Pfam-A.hmm"), help="Pfam-A.hmm file"),
    mibig_version: str = typer.Option("5.0", help="MIBiG version"),
    gbk_dir: Optional[Path] = typer.Option(None, help="Folder of antiSMASH-processed MIBiG .gbk files (default: download)"),
    out_dir: Path = typer.Option(Path("data/bgc_reference"), help="Output directory"),
    cores: int = typer.Option(1, help="CPU cores for the domain search"),
):
    """Build the MIBiG domain table used by BGC search (needs BiG-SCAPE)."""
    from mibigxfinder.bgc import build_reference as build

    out = build(out_dir, pfam, mibig_version=mibig_version, gbk_dir=gbk_dir, cores=cores)
    typer.echo(f"wrote {out} and {out.with_suffix('.json').name}")


@app.command()
def download(
    data_dir: Path = typer.Option(DATA_DIR, help="Where to save the data (default: the data folder inside the mibigxfinder package)"),
    url: Optional[str] = typer.Option(None, help="Data release URL (default: the release this version of mibigxfinder uses)"),
    token: Optional[str] = typer.Option(None, help="Zenodo personal access token, to download an unpublished draft (only sent to zenodo.org)"),
):
    """Download the spectral library, the MIBiG BGC reference and Pfam."""
    from mibigxfinder.download import DATA_URL, download_data

    try:
        m = download_data(data_dir, url or DATA_URL, token=token)
    except ValueError as e:      # no release URL, cut-off download, wrong checksum
        typer.echo(f"error: {e}", err=True)
        raise typer.Exit(1)
    lib = m["library"]
    source = f", doi:{lib['doi']}" if lib.get("doi") else ""
    typer.echo(
        f"\ndata release {m['release']} is in {data_dir}/:\n"
        f"  spectral library: {lib['name']} release {lib['release']} (MIBiG {lib['mibig_version']}{source}), "
        f"libraries: {', '.join(lib['libraries'])}\n"
        f"  BGC reference: MIBiG {m['mibig_version']}\n"
        f"  Pfam {m['pfam_release']}"
    )


if __name__ == "__main__":
    app()