"""mibigxfinder download, from a fake release in a temp folder (file:// URL, no network)."""

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from mibigxfinder.cli import app
from mibigxfinder.download import _file_url, _request, download_data, press_pfam

pytest.importorskip("pyhmmer")   # for pressing Pfam; comes with BiG-SCAPE

PFAM_TEXT = (Path(__file__).parent / "fixtures" / "pfam_small.hmm").read_text()   # real profiles, so they can be pressed
PRESSED = ["pfam/Pfam-A.hmm.h3f", "pfam/Pfam-A.hmm.h3i", "pfam/Pfam-A.hmm.h3m", "pfam/Pfam-A.hmm.h3p"]
DOWNLOADED = sorted([
    "bgc_reference/mibig_4.0.json", "bgc_reference/mibig_4.0.parquet",
    "library/casmi_golden.parquet", "library/casmi_golden_links.tsv", "library/mibig_5.0_compounds.tsv",
    "manifest.json", "pfam/Pfam-A.hmm", *PRESSED,
])


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _files(folder: Path) -> list[str]:
    return sorted(p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file())


@pytest.fixture
def release(tmp_path):
    """A data release as a local folder: its files (flat, as in a Zenodo record) and manifest.json."""
    out = tmp_path / "release"
    out.mkdir()
    pd.DataFrame({"spectrum_idx": ["s1"], "precursor_mz": [100.0]}).to_parquet(out / "casmi_golden.parquet")
    pd.DataFrame({"spectrum_idx": [1], "mibig_compound_id": ["BGC0000001_1"], "same_inchikey14": [True],
                  "tanimoto_morgan2_count": [1.0]}).to_csv(out / "casmi_golden_links.tsv", sep="\t", index=False)
    pfam = PFAM_TEXT.encode()
    pd.DataFrame({"bgc_id": ["BGC1"]}).to_parquet(out / "mibig_4.0.parquet")
    (out / "mibig_4.0.json").write_text(json.dumps({"mibig_version": "4.0", "pfam_sha256": hashlib.sha256(pfam).hexdigest()}))
    (out / "Pfam-A.hmm.gz").write_bytes(gzip.compress(pfam))
    (out / "mibig_5.0_compounds.tsv").write_text(
        "mibig_acc\tmibig_compound_id\tcompound_name\tsmiles\tinchikey\n"
        "BGC0000001\tBGC0000001_1\ta\tCCO\tLFQSCWFLJHTTHZ-UHFFFAOYSA-N\n"
    )

    def entry(name):
        return {"name": name, "sha256": _sha(out / name), "bytes": (out / name).stat().st_size}

    files = {
        "bgc_reference/mibig_4.0.parquet": entry("mibig_4.0.parquet"),
        "bgc_reference/mibig_4.0.json": entry("mibig_4.0.json"),
        "library/casmi_golden.parquet": entry("casmi_golden.parquet"),
        "library/casmi_golden_links.tsv": entry("casmi_golden_links.tsv"),
        "library/mibig_5.0_compounds.tsv": entry("mibig_5.0_compounds.tsv"),
        "pfam/Pfam-A.hmm": {   # gzipped in the release: sha256 and size of the unpacked file
            "name": "Pfam-A.hmm.gz", "gzip": True,
            "sha256": hashlib.sha256(pfam).hexdigest(), "bytes": len(pfam),
            "download_sha256": _sha(out / "Pfam-A.hmm.gz"), "download_bytes": (out / "Pfam-A.hmm.gz").stat().st_size,
        },
    }
    (out / "manifest.json").write_text(json.dumps({
        "name": "MIBIGxFinder", "format": 2, "release": "1", "mibig_version": "4.0", "pfam_release": "39.0",
        "bgc_reference": "bgc_reference/mibig_4.0.parquet", "pfam": "pfam/Pfam-A.hmm",
        "library": {
            "name": "MIBiG-Spectra-Lib", "release": "1", "doi": "10.5281/zenodo.123", "mibig_version": "5.0",
            "mibig_compounds": "library/mibig_5.0_compounds.tsv",
            "libraries": {"casmi_golden": {"kind": "golden", "spectra": "library/casmi_golden.parquet",
                                           "links": "library/casmi_golden_links.tsv"}},
        },
        "files": files,
    }))
    return out


def test_download_fetches_reference_pfam_and_library(release, tmp_path):
    data = tmp_path / "data"
    manifest = download_data(data, release.as_uri())

    assert _files(data) == DOWNLOADED
    assert (data / "pfam/Pfam-A.hmm").read_text() == PFAM_TEXT                 # unpacked
    assert _sha(data / "library/casmi_golden_links.tsv") == _sha(release / "casmi_golden_links.tsv")
    assert _sha(data / "bgc_reference/mibig_4.0.parquet") == _sha(release / "mibig_4.0.parquet")
    assert json.loads((data / "manifest.json").read_text()) == manifest
    _assert_pressed(data / "pfam/Pfam-A.hmm")


def _assert_pressed(hmm: Path) -> None:
    """Pressed as BiG-SCAPE reads it: all profiles there as optimized profiles."""
    from pyhmmer.plan7 import HMMFile

    with HMMFile(hmm) as f:
        assert f.is_pressed()
        assert len(list(f.optimized_profiles())) == PFAM_TEXT.count("\nNAME ")


def test_second_run_only_replaces_changed_files(release, tmp_path, capsys):
    data = tmp_path / "data"
    download_data(data, release.as_uri())
    (data / "library/casmi_golden_links.tsv").write_text("edited\n")
    pressed_at = [(data / p).stat().st_mtime_ns for p in PRESSED]
    capsys.readouterr()

    download_data(data, release.as_uri())
    out = capsys.readouterr().out
    assert "downloading casmi_golden_links.tsv" in out
    assert f"up to date: {data / 'pfam/Pfam-A.hmm'}" in out
    assert _sha(data / "library/casmi_golden_links.tsv") == _sha(release / "casmi_golden_links.tsv")
    assert "already pressed" in out                        # same Pfam, so not pressed again
    assert [(data / p).stat().st_mtime_ns for p in PRESSED] == pressed_at


def test_new_pfam_is_pressed_again(release, tmp_path, capsys):
    data = tmp_path / "data"
    download_data(data, release.as_uri())
    (data / "pfam/Pfam-A.hmm").write_text("another Pfam release\n")
    (data / "pfam/Pfam-A.hmm.h3f").write_text("pressed from the other release\n")
    capsys.readouterr()

    download_data(data, release.as_uri())
    assert "pressing" in capsys.readouterr().out
    assert (data / "pfam/Pfam-A.hmm").read_text() == PFAM_TEXT
    _assert_pressed(data / "pfam/Pfam-A.hmm")


def test_failed_pressing_leaves_no_pressed_files(tmp_path):
    hmm = tmp_path / "Pfam-A.hmm"
    hmm.write_text(PFAM_TEXT[: len(PFAM_TEXT) // 2])         # cut off in the middle of a profile
    with pytest.raises(Exception):
        press_pfam(hmm)
    assert _files(tmp_path) == ["Pfam-A.hmm"]


def test_file_with_wrong_checksum_is_not_saved(release, tmp_path):
    released = release / "mibig_4.0.parquet"
    changed = bytearray(released.read_bytes())
    changed[-1] ^= 0xFF                                     # same size, other content
    released.write_bytes(bytes(changed))
    data = tmp_path / "data"
    with pytest.raises(ValueError, match="checksum mismatch"):
        download_data(data, release.as_uri())
    assert not (data / "bgc_reference/mibig_4.0.parquet").exists()
    assert not list(data.rglob("*.part"))


def test_cut_off_download_is_not_saved(release, tmp_path):
    pfam_gz = release / "Pfam-A.hmm.gz"
    pfam_gz.write_bytes(pfam_gz.read_bytes()[: pfam_gz.stat().st_size // 2])   # connection dropped halfway
    data = tmp_path / "data"
    with pytest.raises(ValueError, match="was cut off .*run it again"):
        download_data(data, release.as_uri())
    assert not (data / "pfam/Pfam-A.hmm").exists()
    assert not list(data.rglob("*.part"))


def test_download_from_zenodo_api_layout(release, tmp_path):
    """Zenodo's API (also for drafts) serves each file at <base>/<name>/content."""
    api = tmp_path / "api/records/1/draft/files"
    for f in release.iterdir():
        (api / f.name).mkdir(parents=True)
        (api / f.name / "content").write_bytes(f.read_bytes())
    data = tmp_path / "data"
    download_data(data, api.as_uri())
    assert _files(data) == DOWNLOADED


def test_file_urls():
    assert _file_url("https://zenodo.org/api/records/1/draft/files", "a b.tsv") == (
        "https://zenodo.org/api/records/1/draft/files/a%20b.tsv/content"
    )
    assert _file_url("https://zenodo.org/records/1/files", "x.tsv") == "https://zenodo.org/records/1/files/x.tsv"
    assert _file_url("file:///tmp/release", "x.tsv") == "file:///tmp/release/x.tsv"


def test_token_is_only_sent_to_zenodo():
    for url in ("https://zenodo.org/api/records/1/draft/files/x/content",
                "https://sandbox.zenodo.org/api/records/1/draft/files/x/content"):
        assert _request(url, "secret").get_header("Authorization") == "Bearer secret"
    for url in ("https://example.org/x", "https://evilzenodo.org/x", "http://zenodo.org/x", "file:///tmp/x"):
        assert _request(url, "secret").get_header("Authorization") is None
    assert _request("https://zenodo.org/x").get_header("Authorization") is None   # no token given


def test_release_in_a_newer_format_is_not_downloaded(release, tmp_path):
    manifest = json.loads((release / "manifest.json").read_text())
    (release / "manifest.json").write_text(json.dumps({**manifest, "format": 3}))
    data = tmp_path / "data"
    with pytest.raises(ValueError, match="data release format 3; .* reads format 2, so update mibigxfinder"):
        download_data(data, release.as_uri())
    assert not data.exists()                                # stopped before downloading anything


def test_no_release_url_yet():
    with pytest.raises(ValueError, match="--url"):
        download_data("data", url="")


def test_download_command(release, tmp_path):
    data = tmp_path / "data"
    result = CliRunner().invoke(
        app, ["download", "--data-dir", str(data), "--url", release.as_uri(), "--token", "secret"]
    )   # the token is accepted, and not sent to a file:// URL
    assert result.exit_code == 0, result.output
    assert "MIBiG-Spectra-Lib release 1 (MIBiG 5.0, doi:10.5281/zenodo.123), libraries: casmi_golden" in result.output
    assert "Pfam 39.0" in result.output
    assert _files(data) == DOWNLOADED
