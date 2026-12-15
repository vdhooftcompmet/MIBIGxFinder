#!/usr/bin/env python
"""Build a MIBIGxFinder data release, to upload to Zenodo.

The release is everything MIBIGxFinder needs in one place, so ``mibigxfinder download``
fetches it from a single record:

- a copy of a MIBiG-Spectra-Lib release (the spectral library: spectra, their links to
  MIBiG compounds and the MIBiG compound list, which gives each compound's BGC and name),
  read from a local folder as that repo's scripts/make_release.py writes it (or as
  downloaded from its Zenodo record) and checked against its own manifest;
- the MIBiG BGC reference table (see ``mibigxfinder build-reference``);
- the Pfam the BGC reference was built with, gzipped, checked against the reference.

The manifest records which library release was copied (and its DOI, if given), so the
copy can be traced back to the library's own record. Upload every file in the output
folder to one Zenodo record.

    python scripts/make_release.py 1 --library ../MIBiG-Spectra-Lib/release/1 --library-doi 10.5281/zenodo.<id>
    python scripts/make_release.py 1 --library ../MIBiG-Spectra-Lib/release/1 --check-only

The files that go into a release are set below; edit them for a new release (e.g. MIBiG 5.0).
Each file keeps its path in --data-dir in the user's data folder after download.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import sys
from datetime import date
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import pandas as pd

from mibigxfinder.schemas import (
    RELEASE_FORMAT, FormatError, check_compounds, check_links, check_spectra, library_manifest, release_manifest,
)

MIBIG_VERSION = "4.0"
BGC_REFERENCE = "bgc_reference/mibig_4.0.parquet"   # in --data-dir; its .json goes along
PFAM_RELEASE = "39.0"                               # the Pfam the BGC reference was built with
PFAM = "pfam/Pfam-A.hmm"                            # in --data-dir; released gzipped
LIBRARY_DIR = "library"                             # folder of the library files after download


class ReleaseError(Exception):
    """The data don't fit together; nothing was written."""


def make_release(
    release: str,
    data_dir: str | Path,
    library_dir: str | Path,
    out_dir: str | Path,
    *,
    library_doi: str | None = None,
    check_only: bool = False,
    bgc_reference: str = BGC_REFERENCE,
    pfam: str = PFAM,
    mibig_version: str = MIBIG_VERSION,
    pfam_release: str = PFAM_RELEASE,
) -> dict:
    """Check the data, then write the release files and manifest to ``out_dir``; returns the manifest.

    In the manifest, ``files`` maps each file's path in the user's data folder after
    ``mibigxfinder download`` to its name in the release, sha256 and size. Pfam is
    released gzipped, so its entry has the sha256 and size of the unpacked file, plus
    ``download_*`` of the .gz.
    """
    data_dir, library_dir, out_dir = Path(data_dir), Path(library_dir), Path(out_dir)
    if not check_only and out_dir.exists() and any(out_dir.iterdir()):
        raise ReleaseError(f"{out_dir} is not empty; remove it or choose another --out")

    # --- checks, before anything is written
    reference = data_dir / bgc_reference
    reference_json = reference.with_suffix(".json")
    lib_manifest = library_dir / "manifest.json"
    missing = [str(p) for p in (reference, reference_json, data_dir / pfam, lib_manifest) if not p.exists()]
    if missing:
        raise ReleaseError(f"missing: {', '.join(missing)}")

    ref_info = json.loads(reference_json.read_text())
    if ref_info["mibig_version"] != mibig_version:
        raise ReleaseError(f"{reference_json.name} is MIBiG {ref_info['mibig_version']}, not {mibig_version}")
    reference_bgcs = set(pd.read_parquet(reference, columns=["bgc_id"])["bgc_id"])

    lib = json.loads(lib_manifest.read_text())
    try:   # a library format this version of mibigxfinder reads
        library_manifest(lib, source=str(lib_manifest))
    except FormatError as e:
        raise ReleaseError(str(e)) from None
    problems = []
    for entry in lib["files"].values():
        path = library_dir / entry["name"]
        if not path.exists():
            problems.append(f"library: {entry['name']} is in its manifest but not in {library_dir}")
        elif _sha256(path) != (entry["sha256"], entry["bytes"]):
            problems.append(f"library: {entry['name']} differs from its manifest (changed after the release?)")

    compounds = library_dir / lib["mibig_compounds"]   # gives each linked compound's BGC and name
    bgc_of = pd.Series(dtype=str)
    if compounds.exists():   # else reported above
        try:
            check_compounds(compounds, full=True)
            bgc_of = pd.read_csv(compounds, sep="\t" if compounds.suffix.lower() == ".tsv" else ",", dtype=str,
                                 keep_default_na=False).set_index("mibig_compound_id")["mibig_acc"]
        except FormatError as e:
            problems.append(f"library compounds: {e}")

    libraries, summary = {}, []
    for name, info in lib["libraries"].items():
        spectra, links = library_dir / info["spectra"], library_dir / info["links"]
        if not (spectra.exists() and links.exists()):
            continue   # reported above
        try:   # the columns the searches read (see mibigxfinder/schemas.py)
            check_spectra(spectra)
            check_links(links, full=True)
        except FormatError as e:
            problems.append(f"library {name}: {e}")
            continue
        df = pd.read_csv(links, sep="\t" if links.suffix.lower() == ".tsv" else ",", usecols=["mibig_compound_id"])
        unknown = sorted(set(df["mibig_compound_id"]) - set(bgc_of.index))
        if unknown:
            problems.append(f"library {name}: {len(unknown):,} mibig_compound_id of its links are not in "
                            f"{compounds.name}, e.g. {unknown[:3]}")
            continue
        bgcs = set(bgc_of[df["mibig_compound_id"].unique()])
        libraries[name] = {
            **info,
            "spectra": f"{LIBRARY_DIR}/{info['spectra']}",
            "links": f"{LIBRARY_DIR}/{info['links']}",
            # linked BGCs BGC search can't find, e.g. when the library uses a newer MIBiG
            "n_bgcs_not_in_reference": len(bgcs - reference_bgcs),
        }
        summary.append(f"  {name}: {len(df):,} links to {len(bgcs):,} MIBiG BGCs, "
                       f"{len(bgcs - reference_bgcs):,} of them not in the BGC reference")

    print(f"checksum of {data_dir / pfam} ...", flush=True)
    pfam_sha, pfam_bytes = _sha256(data_dir / pfam)
    if pfam_sha != ref_info["pfam_sha256"]:
        problems.append(f"{data_dir / pfam} is not the Pfam {reference.name} was built with (pfam_sha256 in its .json)")
    if problems:
        raise ReleaseError("\n".join(problems))

    print(f"BGC reference: MIBiG {mibig_version}, {len(reference_bgcs):,} BGCs; Pfam {pfam_release} matches")
    print(f"library: {lib.get('name')} release {lib['release']} (MIBiG {lib.get('mibig_version')})")
    print("\n".join(summary))
    if lib.get("uncommitted_changes"):
        print("note: that library release was built with uncommitted changes in its repo; its manifest says so")
    if check_only:
        return {}

    # --- write: (path after download, source)
    copies = [(f"bgc_reference/{reference.name}", reference), (f"bgc_reference/{reference_json.name}", reference_json)]
    copies += [(f"{LIBRARY_DIR}/{e['name']}", library_dir / e["name"]) for e in lib["files"].values()]
    pfam_name = Path(pfam).name + ".gz"
    names = [Path(path).name for path, _ in copies] + [pfam_name, "manifest.json"]
    if len(set(names)) < len(names):
        raise ReleaseError(f"release file names must be unique (Zenodo records are flat): {names}")

    out_dir.mkdir(parents=True, exist_ok=True)
    files = {}
    for path, src in copies:
        dest = out_dir / Path(path).name
        shutil.copyfile(src, dest)
        sha, size = _sha256(dest)
        files[path] = {"name": dest.name, "sha256": sha, "bytes": size}

    print(f"gzipping {data_dir / pfam} (takes a few minutes) ...", flush=True)
    gz = out_dir / pfam_name
    with open(data_dir / pfam, "rb") as f, open(gz, "wb") as raw, \
            gzip.GzipFile(Path(pfam).name, "wb", compresslevel=6, fileobj=raw, mtime=0) as z:
        shutil.copyfileobj(f, z, 1 << 20)
    gz_sha, gz_bytes = _sha256(gz)
    files[f"pfam/{Path(pfam).name}"] = {
        "name": gz.name, "gzip": True, "sha256": pfam_sha, "bytes": pfam_bytes,
        "download_sha256": gz_sha, "download_bytes": gz_bytes,
    }

    manifest = {
        "name": "MIBIGxFinder",
        "format": RELEASE_FORMAT,   # see mibigxfinder/schemas.py
        "release": release,
        "created": date.today().isoformat(),
        "made_with": f"mibigxfinder {_mibigxfinder_version()}",
        "mibig_version": mibig_version,
        "pfam_release": pfam_release,
        "bigscape_version": ref_info.get("bigscape_version"),
        "bgc_reference": f"bgc_reference/{reference.name}",
        "pfam": f"pfam/{Path(pfam).name}",
        "library": {   # where the copied library comes from
            "name": lib.get("name"),
            "release": lib["release"],
            "doi": library_doi,
            "created": lib.get("created"),
            "commit": lib.get("commit"),
            "uncommitted_changes": lib.get("uncommitted_changes"),
            "mibig_version": lib.get("mibig_version"),
            "mibig_compounds": f"{LIBRARY_DIR}/{lib['mibig_compounds']}",
            "links": lib.get("links"),   # how the links were made: fingerprint, Tanimoto column, cutoff
            "libraries": libraries,
        },
        "files": files,
    }
    release_manifest(manifest, source="the new manifest")   # what `mibigxfinder download` will read
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def _sha256(path: Path) -> tuple[str, int]:
    """Checksum and size of a file."""
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest(), path.stat().st_size


def _mibigxfinder_version() -> str:
    try:
        return version("mibigxfinder")
    except PackageNotFoundError:
        return "unknown"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("release", help="Release version, e.g. 1")
    parser.add_argument("--library", type=Path, required=True,
                        help="Local folder with the MIBiG-Spectra-Lib release to include (its manifest.json and files)")
    parser.add_argument("--library-doi", help="DOI of that library release on Zenodo, recorded in the manifest")
    parser.add_argument("--data-dir", type=Path, default=Path("data"),
                        help="Local data folder with the BGC reference and Pfam (default: data)")
    parser.add_argument("--out", type=Path, help="Output folder (default: release/<release>)")
    parser.add_argument("--check-only", action="store_true", help="Only check the data; write nothing")
    args = parser.parse_args(argv)

    out = args.out or Path("release") / args.release
    try:
        manifest = make_release(
            args.release, args.data_dir, args.library, out,
            library_doi=args.library_doi, check_only=args.check_only,
        )
    except ReleaseError as e:
        sys.exit(f"not released:\n{e}")
    if manifest:
        total = sum(f.get("download_bytes", f["bytes"]) for f in manifest["files"].values())
        print(f"wrote release {args.release} to {out}/ ({len(manifest['files']) + 1} files, {total / 1e6:,.0f} MB); "
              "upload all of them to one Zenodo record")


if __name__ == "__main__":
    main()
