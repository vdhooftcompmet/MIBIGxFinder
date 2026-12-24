"""search_spectra: the min_matched_peaks filter and its empty-result warning."""

import numpy as np
import pytest

from mibigxfinder.config import SpectraSearchConfig
from mibigxfinder.services import search_spectra


def _spectrum(mz, intensities, metadata):
    from matchms import Spectrum

    return Spectrum(
        mz=np.array(mz, dtype=float),
        intensities=np.array(intensities, dtype=float),
        metadata=metadata,
        metadata_harmonization=False,
    )


@pytest.fixture
def library_with_a_rich_and_a_sparse_match(tmp_path):
    """One query and two references that both score high, but one shares 8 peaks and the other 2.

    Returns (query_path, database_path, links_path). The library spectra are written with
    spectrum_id values the links file refers to.
    """
    from matchms.exporting import save_as_mgf

    mz = [100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0]
    intensities = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3]

    # real queries carry a scan number (and a feature_id); q_id is taken from "scans" first
    query = _spectrum(mz, intensities,
                      {"scans": "2177", "feature_id": 21, "precursor_mz": 500.0, "charge": 1})
    rich = _spectrum(mz, intensities,  # identical: 8 matched peaks
                     {"spectrum_id": "LIB_MANY", "inchikey": "AAAAAAAAAAAAAA-AAAAAAAAAA-A",
                      "precursor_mz": 500.0, "charge": 1})
    sparse = _spectrum(mz[:2], intensities[:2],  # only the two dominant peaks: 2 matched, still high cosine
                       {"spectrum_id": "LIB_FEW", "inchikey": "BBBBBBBBBBBBBB-BBBBBBBBBB-B",
                        "precursor_mz": 500.0, "charge": 1})

    query_path = tmp_path / "query.mgf"
    database_path = tmp_path / "library.mgf"
    links_path = tmp_path / "links.csv"
    save_as_mgf([query], str(query_path))
    save_as_mgf([rich, sparse], str(database_path))
    links_path.write_text(
        "spectrum_idx,bgc_id,bgc_compound\n"
        "LIB_MANY,BGC0000001,compound_many\n"
        "LIB_FEW,BGC0000002,compound_few\n"
    )
    return query_path, database_path, links_path


def _config(query, database, links, tmp_path, **overrides):
    return SpectraSearchConfig(
        query=query, database=database, bgc_links=links,
        tolerance=0.02, similarity="modified_cosine",
        top_n=10, sim_threshold=0.5,
        out_dir=tmp_path / "out", **overrides,
    )


def test_min_matched_peaks_keeps_only_matches_with_enough_peaks(
    library_with_a_rich_and_a_sparse_match, tmp_path
):
    query, database, links = library_with_a_rich_and_a_sparse_match
    df = search_spectra(_config(query, database, links, tmp_path, min_matched_peaks=6))

    assert set(df["library_id"]) == {"LIB_MANY"}       # the 2-peak match is dropped
    assert (df["matched_peaks"] >= 6).all()
    assert set(df["feature_id"].astype(str)) == {"2177"}   # q_id comes from the query's scan number


def test_the_same_data_without_the_filter_keeps_both_matches(
    library_with_a_rich_and_a_sparse_match, tmp_path
):
    query, database, links = library_with_a_rich_and_a_sparse_match
    df = search_spectra(_config(query, database, links, tmp_path, min_matched_peaks=0))

    assert set(df["library_id"]) == {"LIB_MANY", "LIB_FEW"}


def test_warns_and_returns_empty_when_no_match_meets_min_peaks(
    library_with_a_rich_and_a_sparse_match, tmp_path
):
    query, database, links = library_with_a_rich_and_a_sparse_match
    with pytest.warns(UserWarning, match="matched peaks"):
        df = search_spectra(_config(query, database, links, tmp_path, min_matched_peaks=50))

    assert df.empty
