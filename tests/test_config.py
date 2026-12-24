"""Which files the searches take from their arguments and the downloaded data (no BiG-SCAPE needed)."""

import json
from pathlib import Path

import pytest
from pydantic import ValidationError

import mibigxfinder
from mibigxfinder.config import BgcSearchConfig, SpectraSearchConfig, StructureSearchConfig
from mibigxfinder.download import DATA_DIR, data_files


def _config(tmp_path, query, **kwargs):
    for name in ("reference.parquet", "Pfam-A.hmm"):   # only checked to exist
        (tmp_path / name).touch()
    (tmp_path / "links.tsv").write_text("spectrum_idx\tbgc_id\n")   # own links with BGCs: no compound list needed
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


COMPOUNDS = "library/mibig_5.0_compounds.tsv"


def _write_manifest(data, libraries=("casmi_golden", "casmi_copper"), **changes):
    (data / "manifest.json").write_text(json.dumps({
        "format": 2, "release": "1", "mibig_version": "4.0", "pfam_release": "39.0",
        "bgc_reference": "bgc_reference/mibig_4.0.parquet",
        "pfam": "pfam/Pfam-A.hmm",
        "library": {"name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0", "mibig_compounds": COMPOUNDS,
                    "libraries": {
                        lib: {"kind": lib.split("_")[1], "spectra": f"library/{lib}.parquet", "links": f"library/{lib}_links.tsv"}
                        for lib in libraries
                    }},
        "files": {},
        **changes,
    }))


@pytest.fixture
def downloaded(tmp_path, write_spectra):
    """A data folder as `mibigxfinder download` leaves it (library files and compounds header in format 2; the rest only touched)."""
    data = tmp_path / "data"
    for f in ("bgc_reference/mibig_4.0.parquet", "pfam/Pfam-A.hmm"):
        (data / f).parent.mkdir(parents=True, exist_ok=True)
        (data / f).touch()
    (data / "library").mkdir()
    for lib in ("casmi_golden", "casmi_copper"):
        write_spectra(data / f"library/{lib}.parquet")
        (data / f"library/{lib}_links.tsv").write_text(
            "spectrum_idx\tmibig_compound_id\tsame_inchikey14\ttanimoto_morgan2_count\n1\tBGC0000001_1\tTrue\t1.0\n"
        )
    (data / COMPOUNDS).write_text("mibig_compound_id\tmibig_acc\tcompound_name\tsmiles\tinchikey\n")
    _write_manifest(data)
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
    assert cfg.compounds == downloaded / COMPOUNDS
    for library in ("copper", "casmi_copper"):   # by kind or by name
        assert BgcSearchConfig(query=[gbk], data_dir=downloaded, library=library).bgc_links == (
            downloaded / "library/casmi_copper_links.tsv"
        )


def test_given_files_win_over_the_downloaded_data(downloaded, gbk, tmp_path):
    links = tmp_path / "my_links.csv"
    links.touch()
    cfg = BgcSearchConfig(query=[gbk], data_dir=downloaded, bgc_links=links)
    assert cfg.bgc_links == links
    assert cfg.reference == downloaded / "bgc_reference/mibig_4.0.parquet"
    assert cfg.compounds == downloaded / COMPOUNDS        # links without bgc_id need the compound list


def test_own_links_need_a_compound_list_only_without_bgc_id(gbk, tmp_path):
    files = {}
    for name in ("reference.parquet", "Pfam-A.hmm", "compounds.tsv"):
        files[name] = tmp_path / name
        files[name].touch()
    links = tmp_path / "links.tsv"
    given = dict(query=[gbk], reference=files["reference.parquet"], bgc_links=links, pfam=files["Pfam-A.hmm"],
                 data_dir=tmp_path / "no_download")

    links.write_text("spectrum_idx\tbgc_id\n")
    assert BgcSearchConfig(**given).compounds is None
    links.write_text("spectrum_idx\tmibig_compound_id\n")
    with pytest.raises(ValidationError, match="run `mibigxfinder download` first, or give compounds"):
        BgcSearchConfig(**given)
    assert BgcSearchConfig(**given, compounds=files["compounds.tsv"]).compounds == files["compounds.tsv"]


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


def test_min_matched_peaks_cannot_be_negative(downloaded, tmp_path):
    query = tmp_path / "query.mgf"
    query.touch()
    with pytest.raises(ValidationError, match="min_matched_peaks can't be negative"):
        SpectraSearchConfig(query=query, data_dir=downloaded, min_matched_peaks=-1)


def test_without_downloaded_data_the_error_says_what_to_do(gbk, tmp_path):
    with pytest.raises(ValidationError, match=r"run `mibigxfinder download` first, or give reference, bgc_links, pfam"):
        BgcSearchConfig(query=[gbk], data_dir=tmp_path / "empty")


def test_unknown_library_lists_the_downloaded_ones(downloaded, gbk):
    with pytest.raises(ValidationError, match="no library 'silver'.*choose from: golden, copper, casmi_golden, casmi_copper"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded, library="silver")


def test_a_kind_of_several_libraries_asks_for_a_name(downloaded, gbk, write_spectra):
    write_spectra(downloaded / "library/atlas_golden.parquet")
    (downloaded / "library/atlas_golden_links.tsv").write_text(
        (downloaded / "library/casmi_golden_links.tsv").read_text()
    )
    _write_manifest(downloaded, libraries=("casmi_golden", "casmi_copper", "atlas_golden"))
    with pytest.raises(ValidationError, match="2 libraries in .* are golden: choose one of casmi_golden, atlas_golden"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)
    cfg = BgcSearchConfig(query=[gbk], data_dir=downloaded, library="atlas_golden")
    assert cfg.bgc_links == downloaded / "library/atlas_golden_links.tsv"
    assert BgcSearchConfig(query=[gbk], data_dir=downloaded, library="copper").bgc_links == (
        downloaded / "library/casmi_copper_links.tsv"                        # still the only copper one
    )


def test_downloaded_data_in_a_newer_format_asks_for_an_update(downloaded, gbk):
    manifest = json.loads((downloaded / "manifest.json").read_text())
    (downloaded / "manifest.json").write_text(json.dumps({**manifest, "format": 3}))
    with pytest.raises(ValidationError, match="data release format 3; .* reads format 2, so update mibigxfinder"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)


def test_downloaded_library_in_a_wrong_format_is_caught_before_searching(downloaded, gbk):
    (downloaded / "library/casmi_golden_links.tsv").write_text("spectrum_idx\tbgc\n1\tBGC1\n")
    with pytest.raises(ValidationError,
                       match=r"casmi_golden_links.tsv: no column\(s\) \['mibig_compound_id', 'same_inchikey14'\]"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)


def test_downloaded_compounds_in_a_wrong_format_are_caught_before_searching(downloaded, gbk):
    assert data_files(downloaded)["compounds"] == downloaded / COMPOUNDS
    (downloaded / COMPOUNDS).write_text("mibig_compound_id\tsmiles\n")
    with pytest.raises(ValidationError,
                       match=r"mibig_5.0_compounds.tsv: no column\(s\) \['mibig_acc', 'compound_name', 'inchikey'\]"):
        BgcSearchConfig(query=[gbk], data_dir=downloaded)


def test_structure_search_compares_with_the_downloaded_compounds(downloaded, tmp_path):
    query = tmp_path / "queries.smi"
    query.write_text("CCO\n")
    assert StructureSearchConfig(query=query, data_dir=downloaded).compounds == downloaded / COMPOUNDS
    own = tmp_path / "my_compounds.tsv"
    own.touch()
    assert StructureSearchConfig(query=query, compounds=own, data_dir=tmp_path / "no_download").compounds == own


def test_data_is_kept_in_the_package_by_default():
    assert DATA_DIR == Path(mibigxfinder.__file__).resolve().parent / "data"
    for config in (BgcSearchConfig, SpectraSearchConfig, StructureSearchConfig):
        assert config.model_fields["data_dir"].default == DATA_DIR
