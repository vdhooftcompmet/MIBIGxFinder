"""scripts/make_release.py on a tiny fake data folder and library release."""

import gzip
import hashlib
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

_spec = importlib.util.spec_from_file_location(
    "make_release", Path(__file__).parents[1] / "scripts" / "make_release.py"
)
make_release = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(make_release)

PFAM_TEXT = "HMMER3/f fake profile\n" * 1000
LIBRARY_DOI = "10.5281/zenodo.123"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


LIBRARY_FILES = ("casmi_golden.parquet", "casmi_golden_links.tsv", "mibig_5.0_compounds.tsv")


@pytest.fixture
def data(tmp_path):
    """A data folder with a BGC reference and the Pfam it was built with."""
    data = tmp_path / "data"
    (data / "bgc_reference").mkdir(parents=True)
    (data / "pfam").mkdir()
    pd.DataFrame({"bgc_id": ["BGC0000001", "BGC0000002", "BGC0000003"], "domain": "PF00001"}).to_parquet(
        data / "bgc_reference/mibig_4.0.parquet"
    )
    pfam = data / "pfam/Pfam-A.hmm"
    pfam.write_text(PFAM_TEXT)
    (data / "bgc_reference/mibig_4.0.json").write_text(json.dumps(
        {"mibig_version": "4.0", "pfam_sha256": _sha(pfam), "bigscape_version": "2.0.3"}
    ))
    return data


def _write_library_manifest(lib: Path, **changes) -> None:
    """The library release's manifest.json, with the files' current checksums."""
    files = {
        name: {"name": name, "sha256": _sha(lib / name), "bytes": (lib / name).stat().st_size}
        for name in LIBRARY_FILES
    }
    (lib / "manifest.json").write_text(json.dumps({
        "name": "MIBiG-Spectra-Lib", "format": 2, "release": "1", "created": "2026-12-15",
        "commit": "abc123", "uncommitted_changes": False, "mibig_version": "5.0",
        "mibig_compounds": "mibig_5.0_compounds.tsv",
        "links": {"fingerprint": "Morgan count", "tanimoto_column": "tanimoto_morgan2_count", "copper_cutoff": 0.5},
        "libraries": {"casmi_golden": {
            "spectral_library": "casmi", "kind": "golden",
            "spectra": "casmi_golden.parquet", "links": "casmi_golden_links.tsv",
            "n_spectra": 2, "n_links": 3, "n_mibig_compounds": 3, "n_bgcs": 3,
        }},
        "files": files,
        **changes,
    }))


def _write_compounds(lib: Path, smiles=("CCO", "OCC", "c1ccccc1", "CC(=O)O")) -> None:
    pd.DataFrame({   # BGC0000009 is not in the BGC reference
        "mibig_acc": ["BGC0000001", "BGC0000001", "BGC0000002", "BGC0000009"],
        "mibig_compound_id": ["BGC0000001_1", "BGC0000001_2", "BGC0000002_1", "BGC0000009_1"],
        "compound_name": ["a", "a2", "b", "c"],
        "smiles": list(smiles),
        "inchikey": ["LFQSCWFLJHTTHZ-UHFFFAOYSA-N", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
                     "UHOVQNZJYSORNB-UHFFFAOYSA-N", "QTBSBXVTEAMEQO-UHFFFAOYSA-N"],
    }).to_csv(lib / "mibig_5.0_compounds.tsv", sep="\t", index=False)


@pytest.fixture
def library(tmp_path, write_spectra):
    """A library release as MIBiG-Spectra-Lib's make_release.py writes it; BGC0000009 is not in the reference."""
    lib = tmp_path / "library_release"
    lib.mkdir()
    write_spectra(lib / "casmi_golden.parquet", ids=(1, 2))
    pd.DataFrame({
        "spectrum_idx": [1, 2, 2], "mibig_compound_id": ["BGC0000001_1", "BGC0000002_1", "BGC0000009_1"],
        "same_inchikey14": True, "tanimoto_morgan2_count": 1.0,
    }).to_csv(lib / "casmi_golden_links.tsv", sep="\t", index=False)
    _write_compounds(lib)
    _write_library_manifest(lib)
    return lib


@pytest.fixture
def make(data, library):
    def _make(out: Path, **kwargs) -> dict:
        return make_release.make_release("test", data, library, out, **kwargs)
    return _make


def test_release_bundles_library_reference_and_pfam(make, data, library, tmp_path):
    out = tmp_path / "release"
    manifest = make(out, library_doi=LIBRARY_DOI)

    assert json.loads((out / "manifest.json").read_text()) == manifest
    assert sorted(p.name for p in out.iterdir()) == sorted([
        "Pfam-A.hmm.gz", *LIBRARY_FILES, "manifest.json", "mibig_4.0.json", "mibig_4.0.parquet",
    ])
    sources = {
        "bgc_reference/mibig_4.0.parquet": data / "bgc_reference/mibig_4.0.parquet",
        "bgc_reference/mibig_4.0.json": data / "bgc_reference/mibig_4.0.json",
        **{f"library/{name}": library / name for name in LIBRARY_FILES},
    }
    assert sorted(manifest["files"]) == sorted([*sources, "pfam/Pfam-A.hmm"])
    for path, src in sources.items():
        entry = manifest["files"][path]
        assert _sha(out / entry["name"]) == entry["sha256"] == _sha(src)
        assert (out / entry["name"]).stat().st_size == entry["bytes"]

    pfam = manifest["files"]["pfam/Pfam-A.hmm"]
    unpacked = gzip.decompress((out / pfam["name"]).read_bytes())
    assert unpacked == PFAM_TEXT.encode()
    assert (pfam["gzip"], pfam["sha256"], pfam["bytes"]) == (True, _sha(data / "pfam/Pfam-A.hmm"), len(unpacked))
    assert (pfam["download_sha256"], pfam["download_bytes"]) == (_sha(out / pfam["name"]), (out / pfam["name"]).stat().st_size)

    assert manifest["format"] == 2
    assert "compounds" not in manifest                     # the compound list is the library's
    assert (manifest["bgc_reference"], manifest["pfam"]) == ("bgc_reference/mibig_4.0.parquet", "pfam/Pfam-A.hmm")
    assert (manifest["mibig_version"], manifest["pfam_release"], manifest["bigscape_version"]) == ("4.0", "39.0", "2.0.3")

    lib = manifest["library"]
    assert (lib["name"], lib["release"], lib["doi"], lib["commit"], lib["mibig_version"]) == (
        "MIBiG-Spectra-Lib", "1", LIBRARY_DOI, "abc123", "5.0"
    )
    assert lib["mibig_compounds"] == "library/mibig_5.0_compounds.tsv"
    assert lib["links"]["tanimoto_column"] == "tanimoto_morgan2_count"
    golden = lib["libraries"]["casmi_golden"]
    assert (golden["spectra"], golden["links"], golden["kind"]) == (
        "library/casmi_golden.parquet", "library/casmi_golden_links.tsv", "golden"
    )
    assert golden["n_bgcs_not_in_reference"] == 1          # BGC0000009: reported, not an error


def test_check_only_writes_nothing(make, tmp_path):
    out = tmp_path / "release"
    assert make(out, check_only=True) == {}
    assert not out.exists()


def test_library_changed_after_its_release_stops_the_release(make, library, tmp_path):
    (library / "casmi_golden_links.tsv").write_text("spectrum_idx\tmibig_compound_id\tsame_inchikey14\n1\tBGC0000001_1\tTrue\n")
    out = tmp_path / "release"
    with pytest.raises(make_release.ReleaseError, match="casmi_golden_links.tsv differs from its manifest"):
        make(out)
    assert not out.exists()


def test_library_in_a_newer_format_stops_the_release(make, library, tmp_path):
    _write_library_manifest(library, format=3)
    with pytest.raises(make_release.ReleaseError, match="MIBiG-Spectra-Lib release format 3; .* reads format 2"):
        make(tmp_path / "release")


def test_library_files_not_in_its_format_stop_the_release(make, library, tmp_path):
    pd.DataFrame({"spectrum_idx": [1, 2]}).to_parquet(library / "casmi_golden.parquet")   # not saved by matchms
    _write_library_manifest(library)                                                      # checksums still match
    out = tmp_path / "release"
    with pytest.raises(make_release.ReleaseError, match="library casmi_golden: .*not a matchms parquet file"):
        make(out)
    assert not out.exists()


def test_compounds_not_in_their_format_stop_the_release(make, library, tmp_path):
    _write_compounds(library, smiles=("CCO", "OCC", "C1CC", "CC(=O)O"))   # line 4: RDKit can't read it
    _write_library_manifest(library)                                          # checksums still match
    out = tmp_path / "release"
    with pytest.raises(make_release.ReleaseError, match=r"library compounds: .*1 SMILES RDKit can't read \(line 4\)"):
        make(out)
    assert not out.exists()


def test_links_to_compounds_not_in_the_list_stop_the_release(make, library, tmp_path):
    links = pd.read_csv(library / "casmi_golden_links.tsv", sep="\t")
    links.loc[0, "mibig_compound_id"] = "BGC0000005_1"
    links.to_csv(library / "casmi_golden_links.tsv", sep="\t", index=False)
    _write_library_manifest(library)
    with pytest.raises(make_release.ReleaseError,
                       match=r"library casmi_golden: 1 mibig_compound_id of its links are not in mibig_5.0_compounds.tsv"):
        make(tmp_path / "release")


def test_other_pfam_stops_the_release(make, data, tmp_path):
    (data / "pfam/Pfam-A.hmm").write_text("another Pfam release\n")
    out = tmp_path / "release"
    with pytest.raises(make_release.ReleaseError, match="is not the Pfam"):
        make(out)
    assert not out.exists()


def test_existing_release_is_not_overwritten(make, tmp_path):
    out = tmp_path / "release"
    out.mkdir()
    (out / "old.txt").touch()
    with pytest.raises(make_release.ReleaseError, match="not empty"):
        make(out)
