# mibigxfinder/download.py
"""Download the MIBIGxFinder data release into a local data folder.

The release (one Zenodo record) holds everything MIBIGxFinder needs: a copy of a
MIBiG-Spectra-Lib release (the spectral library, with the MIBiG compound list its links
refer to), the MIBiG BGC reference table and the Pfam it was built with. ``files`` in its
``manifest.json`` map each file's path in the data folder to its name in the record,
sha256 and size; Pfam is gzipped and unpacked while downloading. Every file is checked
against its sha256 before it is saved. Pfam is then pressed for hmmsearch, as BiG-SCAPE
would do it on the first BGC search.

An unpublished Zenodo draft can be downloaded too, by its owner: give its API URL
(https://zenodo.org/api/records/<id>/draft/files) and a Zenodo personal access token.
The token is only sent to zenodo.org.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote, urlparse
from urllib.request import Request, urlopen

from mibigxfinder.schemas import check_compounds, check_links, check_spectra, release_manifest

DATA_URL = ""   # TODO: the published release, e.g. https://zenodo.org/records/<id>/files
DATA_DIR = Path(__file__).resolve().parent / "data"   # in the installed package (with `pip install -e .`: the clone's mibigxfinder/data)
DEFAULT_LIBRARY = "golden"   # a library's name or kind (golden or copper)
_CHUNK = 1 << 20
_PRESSED = (".h3f", ".h3i", ".h3m", ".h3p")   # what hmmpress writes; BiG-SCAPE checks for all four


def data_files(data_dir: str | Path = DATA_DIR, library: str = DEFAULT_LIBRARY) -> dict[str, Path]:
    """Paths of the downloaded data: ``spectra`` and ``links`` of ``library``, ``compounds`` (the
    MIBiG compound list those links refer to), ``reference`` and ``pfam``.

    ``library`` is a library's name (e.g. casmi_golden) or its kind (golden or copper), if
    only one library is of that kind. Read from the ``manifest.json`` that ``download_data``
    saves in ``data_dir``. Checks that this version can read that release, and the format
    of the library's spectra and links and of the compounds (headers only, so this is
    quick); raises FormatError if not.
    """
    data_dir = Path(data_dir)
    manifest = data_dir / "manifest.json"
    if not manifest.exists():
        raise FileNotFoundError(f"no downloaded data in {data_dir}/ (no manifest.json): run `mibigxfinder download` first")
    m = release_manifest(json.loads(manifest.read_text()), source=str(manifest))
    libraries = m.library.libraries
    chosen = libraries[_library_name(libraries, library, data_dir)]
    files = {
        "spectra": data_dir / chosen.spectra,
        "links": data_dir / chosen.links,
        "compounds": data_dir / m.library.mibig_compounds,
        "reference": data_dir / m.bgc_reference,
        "pfam": data_dir / m.pfam,
    }
    missing = [str(p) for p in files.values() if not p.exists()]
    if missing:
        raise FileNotFoundError(f"missing in the downloaded data: {', '.join(missing)}; run `mibigxfinder download` again")
    check_spectra(files["spectra"])
    check_links(files["links"])
    check_compounds(files["compounds"])
    return files


def _library_name(libraries: dict, library: str, data_dir: Path) -> str:
    """The library called ``library``, or else the only one of that kind (golden finds casmi_golden)."""
    if library in libraries:
        return library
    of_kind = [name for name, lib in libraries.items() if lib.kind == library]
    if len(of_kind) == 1:
        return of_kind[0]
    if of_kind:
        raise ValueError(f"{len(of_kind)} libraries in {data_dir}/ are {library}: choose one of {', '.join(of_kind)}")
    kinds = [k for k in dict.fromkeys(lib.kind for lib in libraries.values() if lib.kind)
             if sum(lib.kind == k for lib in libraries.values()) == 1]
    raise ValueError(f"no library {library!r} in {data_dir}/; choose from: {', '.join([*kinds, *libraries])}")


def download_data(data_dir: str | Path = DATA_DIR, url: str = DATA_URL, token: str | None = None) -> dict:
    """Fetch the data release into ``data_dir`` and press Pfam; returns the manifest.

    Files that are already there with the right checksum are skipped, and so is pressing
    if Pfam is unchanged and already pressed. ``token`` is a Zenodo personal access
    token, needed for an unpublished draft; it is only sent to zenodo.org.
    """
    if not url:
        raise ValueError("no data release URL set yet; pass one with --url")
    data_dir, url = Path(data_dir), url.rstrip("/")
    manifest_url = _file_url(url, "manifest.json")
    try:
        with urlopen(_request(manifest_url, token), timeout=60) as r:
            manifest = json.load(r)
    except HTTPError as e:
        hint = ""
        if e.code in (401, 403, 404) and _is_zenodo(url) and not token:
            hint = "; for an unpublished draft, pass your Zenodo access token with --token"
        raise ValueError(f"could not download {manifest_url}: {e}{hint}") from None
    except OSError as e:
        raise ValueError(f"could not download {manifest_url}: {e}") from None
    release_manifest(manifest, source=manifest_url)   # a format this version reads, before downloading anything

    pfam = data_dir / manifest["pfam"]
    for path, entry in manifest["files"].items():
        fetched = _fetch(_file_url(url, entry["name"]), data_dir / path, entry, token)
        if fetched and data_dir / path == pfam:
            _remove_pressed(pfam)                 # pressed from another Pfam release
    if all(p.exists() for p in _pressed_files(pfam)):
        print(f"already pressed: {pfam}")
    else:
        press_pfam(pfam)
    (data_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def press_pfam(hmm: str | Path) -> None:
    """Press an .hmm file for hmmsearch (writes .h3f/.h3i/.h3m/.h3p next to it), as BiG-SCAPE does.

    If pressing fails or is interrupted, the partly written files are removed again, so
    BiG-SCAPE never takes them for a pressed Pfam.
    """
    from pyhmmer.hmmer import hmmpress    # comes with BiG-SCAPE
    from pyhmmer.plan7 import HMMFile

    hmm = Path(hmm)
    print(f"pressing {hmm} for BGC search (takes a few minutes) ...", flush=True)
    _remove_pressed(hmm)
    try:
        with HMMFile(hmm) as profiles:
            hmmpress(profiles, hmm)
    except BaseException:
        _remove_pressed(hmm)
        raise


def _pressed_files(hmm: Path) -> list[Path]:
    return [hmm.with_name(hmm.name + ext) for ext in _PRESSED]


def _remove_pressed(hmm: Path) -> None:
    for path in _pressed_files(hmm):
        path.unlink(missing_ok=True)


def sha256(path: str | Path) -> str:
    """Checksum of a file, e.g. to check that queries use the reference's Pfam release."""
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _fetch(url: str, dest: Path, entry: dict, token: str | None = None) -> bool:
    """Download ``url`` to ``dest`` unless it is already there; returns whether it downloaded."""
    if dest.exists() and dest.stat().st_size == entry["bytes"] and sha256(dest) == entry["sha256"]:
        print(f"up to date: {dest}")
        return False
    size = entry.get("download_bytes", entry["bytes"])
    print(f"downloading {entry['name']} ({size / 1e6:,.0f} MB) to {dest}", flush=True)
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    digest, n = hashlib.sha256(), 0
    try:
        with urlopen(_request(url, token), timeout=60) as r, open(part, "wb") as f:
            src = gzip.GzipFile(fileobj=r) if entry.get("gzip") else r
            while chunk := src.read(_CHUNK):
                digest.update(chunk)
                n += len(chunk)
                f.write(chunk)
    except EOFError:            # gzip data ended early
        n = None
    except OSError as e:        # network errors, e.g. no connection or a timeout
        part.unlink(missing_ok=True)
        raise ValueError(f"could not download {url}: {e}") from None
    try:
        if n is None or n < entry["bytes"]:   # the server closed the connection early
            got = "part" if n is None else f"{n / 1e6:,.0f} of {entry['bytes'] / 1e6:,.0f} MB"
            raise ValueError(f"download of {url} was cut off ({got}); not saved, run it again")
        if digest.hexdigest() != entry["sha256"]:
            raise ValueError(f"checksum mismatch for {url}; not saved")
        part.replace(dest)
    finally:
        part.unlink(missing_ok=True)
    return True


def _file_url(base: str, name: str) -> str:
    """URL of a file in the release; Zenodo's API serves a file's bytes at .../<name>/content."""
    url = f"{base}/{quote(name)}"
    return url + "/content" if "/api/records/" in base else url


def _is_zenodo(url: str) -> bool:
    parts = urlparse(url)
    host = parts.hostname or ""
    return parts.scheme == "https" and (host == "zenodo.org" or host.endswith(".zenodo.org"))


def _request(url: str, token: str | None = None) -> Request:
    req = Request(url, headers={"User-Agent": "mibigxfinder-download"})
    if token and _is_zenodo(url):
        # not passed on if Zenodo redirects elsewhere, e.g. to its file storage
        req.add_unredirected_header("Authorization", f"Bearer {token}")
    return req
