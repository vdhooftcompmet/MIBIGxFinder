"""Which files the searches take from their arguments and the downloaded data (no BiG-SCAPE needed)."""

import json
from pathlib import Path

import pytest
from pydantic import ValidationError

import mibigxfinder
from mibigxfinder.config import BgcSearchConfig, SpectraSearchConfig
from mibigxfinder.download import DATA_DIR


def _config(tmp_path, query, **kwargs):
    for name in ("reference.parquet", "links.tsv", "Pfam-A.hmm"):   # only checked to exist
        (tmp_path / name).touch()
    return BgcSearchConfig(
        query=query, reference=tmp_path / "reference.parquet",
        bgc_links=tmp_path / "links.tsv", pfam=tmp_path / "Pfam-A.hmm", **kwargs,
    )


def test_antismash_folder_gives_only_region_files(tmp_path):
    run = tmp_path / "antismash_run"
    run.mkdir()
    for name in [
        "NC_1.region001.gbk", "NC_1.region002.gbk",   # antiSMASH 5+ regions
        "NC_1.cluster001.gbk",                        # antiSMASH 4 cluster
        "NC_1.gbk", "NC_1.final.gbk",                 # whole genome (antiSMASH 5+ / 4)
        "NC_1.region003.json",
    ]:
        (run / name).touch()

    cfg = _config(tmp_path, [run])
    assert [f.name for f in cfg.query] == ["NC_1.cluster001.gbk", "NC_1.region001.gbk", "NC_1.region002.gbk"]


def test_files_given_one_by_one_are_always_used(tmp_path):
    gbk = tmp_path / "my_bgc.gbk"
    gbk.touch()
    assert _config(tmp_path, [gbk]).query == [gbk]


def test_folder_without_region_files_is_an_error(tmp_path):
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    (genomes / "NC_1.gbk").touch()
    with pytest.raises(ValidationError, match="no region .gbk files"):
        _config(tmp_path, [genomes])


def test_top_n_is_off_by_default_and_must_be_positive(tmp_path):
    gbk = tmp_path / "my_bgc.gbk"
    gbk.touch()
    assert _config(tmp_path, [gbk]).top_n is None
    with pytest.raises(ValidationError, match="top_n must be at least 1"):
        _config(tmp_path, [gbk], top_n=0)
    with pytest.raises(ValidationError, match="top_n must be at least 1"):
        _config(tmp_path, [gbk], top_n=-1)


@pytest.fixture
def downloaded(tmp_path, write_spectra):
    """A data folder as `mibigxfinder download` leaves it (library files in format 1; the rest only touched)."""
    data = tmp_path / "data"
    for f in ("bgc_reference/mibig_4.0.parquet", "pfam/Pfam-A.hmm"):
        (data / f).parent.mkdir(parents=True, exist_ok=True)
        (data / f).touch()
    (data / "library").mkdir()
    for lib in ("golden", "copper"):
        write_spectra(data / f"library/casmi_{lib}.parquet")
        (data / f"library/casmi_{lib}_links.tsv").write_text("spectrum_idx\tbgc_id\tbgc_compound\n1\tBGC1\ta\n")
    (data / "manifest.json").write_text(json.dumps({
        "format": 1, "release": "1", "mibig_version": "4.0", "pfam_release": "39.0",
        "bgc_reference": "bgc_reference/mibig_4.0.parquet",
        "pfam": "pfam/Pfam-A.hmm",
        "library": {"name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0rc1", "libraries": {
            lib: {"spectra": f"library/casmi_{lib}.parquet", "links": f"library/casmi_{lib}_links.tsv"}
            for lib in ("golden", "copper")
        }},
        "files": {},
    }))
    return data


@pytest.fixture
def gbk(tmp_path):
    path = tmp_path / "my_bgc.gbk"
    path.touch()
    return path


def test_bgc_search_files_default_to_the_downloaded_data(downloaded, gbk):
    cfg = BgcSearchConfig(query=[gbk], data_dir=downloaded)
    assert cfg.reference == downloaded / "bgc_reference/mibig_4.0.parquet"
    assert cfg.pfam == downloaded / "pfam/Pfam-A.hmm"
    assert cfg.bgc_links == downloaded / "library/casmi_golden_links.tsv"
    assert BgcSearchConfig(query=[gbk], data_dir=downloaded, library="copper").bgc_links == (
        downloaded / "library/casmi_copper_links.tsv"
    )


def test_given_files_win_over_the_downloaded_data(downloaded, gbk, tmp_path):
    links = tmp_path / "my_links.csv"
    links.touch()
    cfg = BgcSearchConfig(query=[gbk], data_dir=downloaded, bgc_links=links)
    assert cfg.bgc_links == links
    assert cfg.reference == downloaded / "bgc_reference/mibig_4.0.parquet"


def test_spectra_search_takes_spectra_and_links_of_one_library(downloaded, tmp_path):
    query = tmp_path / "query.mgf"
    query.touch()
    cfg = SpectraSearchConfig(query=query, data_dir=downloaded, library="copper")
    assert cfg.database == downloaded / "library/casmi_copper.parquet"
    assert cfg.bgc_links == downloaded / "library/casmi_copper_links.tsv"

    own = tmp_path / "own_library.mgf"
    own.touch()
    with pytest.raises(ValidationError, match="give both the library spectra"):
        SpectraSearchConfig(query=query, database=own, data_dir=downloaded)


def test_without_downloaded_data_the_error_says_what_to_do(gbk, tmp_path):
    with pytest.raises(ValidationError, match=r"run `mibigxfinder download` first, or give reference, bgc_links, pfam"):
        BgcSearchConfig(query=[gbk], data_dir=tmp_path / "empty")


def test_unknown_library_lists_the_downloaded_ones(downloaded, gbk):
    with pytest.raises(ValidationError, match="no library 'silver'.*choose from: golden, copper"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded, library="silver")


def test_downloaded_data_in_a_newer_format_asks_for_an_update(downloaded, gbk):
    manifest = json.loads((downloaded / "manifest.json").read_text())
    (downloaded / "manifest.json").write_text(json.dumps({**manifest, "format": 2}))
    with pytest.raises(ValidationError, match="data release format 2; .* reads format 1, so update mibigxfinder"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)


def test_downloaded_library_in_a_wrong_format_is_caught_before_searching(downloaded, gbk):
    (downloaded / "library/casmi_golden_links.tsv").write_text("spectrum_idx\tbgc\n1\tBGC1\n")
    with pytest.raises(ValidationError, match=r"casmi_golden_links.tsv: no column\(s\) \['bgc_id', 'bgc_compound'\]"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)


def test_data_is_kept_in_the_package_by_default():
    assert DATA_DIR == Path(mibigxfinder.__file__).resolve().parent / "data"
    for config in (BgcSearchConfig, SpectraSearchConfig):
        assert config.model_fields["data_dir"].default == DATA_DIR
