"""Links of library spectra to MIBiG BGCs (services.read_links) and spectra search with them (no BiG-SCAPE needed)."""

from pathlib import Path

import pandas as pd
import pytest

from mibigxfinder.services import read_links

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def release_links(tmp_path):
    """bgc_links.csv as a MIBiG-Spectra-Lib release has it (format 2): links to MIBiG compounds, and their list."""
    old = pd.read_csv(FIXTURES / "bgc_links.csv")
    links, compounds = tmp_path / "casmi_golden_links.tsv", tmp_path / "mibig_5.0_compounds.tsv"
    pd.DataFrame({
        "spectrum_idx": old["spectrum_idx"], "mibig_compound_id": old["bgc_id"] + "_1",
        "same_inchikey14": old["tanimoto"] == 1.0, "tanimoto_morgan2_count": old["tanimoto"],
    }).to_csv(links, sep="\t", index=False)
    pd.DataFrame({
        "mibig_acc": old["bgc_id"], "mibig_compound_id": old["bgc_id"] + "_1",
        "compound_name": "compound of " + old["bgc_id"], "smiles": "C", "inchikey": "VNWKTOKETHGBQD-UHFFFAOYSA-N",
    }).drop_duplicates("mibig_compound_id").to_csv(compounds, sep="\t", index=False)
    return links, compounds


def test_links_of_a_release_get_their_bgc_and_name_from_the_compound_list(release_links):
    links, compounds = release_links
    df = read_links(links, compounds)
    assert df.columns.tolist() == [
        "spectrum_idx", "bgc_id", "bgc_compound", "mibig_compound_id", "same_inchikey14", "tanimoto_morgan2_count",
    ]
    first = df.iloc[0]
    assert (first["bgc_id"], first["bgc_compound"], first["same_inchikey14"]) == (
        "BGC0000001", "compound of BGC0000001", True
    )
    assert len(df) == len(pd.read_csv(FIXTURES / "bgc_links.csv"))


def test_links_with_their_own_bgc_id_need_no_compound_list():
    df = read_links(FIXTURES / "bgc_links.csv")
    assert df.columns.tolist() == ["spectrum_idx", "bgc_id", "tanimoto"]


def test_links_of_a_release_need_their_compound_list(release_links, tmp_path):
    links, compounds = release_links
    with pytest.raises(ValueError, match="has no bgc_id: give the MIBiG compound list"):
        read_links(links)

    other = tmp_path / "other_compounds.tsv"
    pd.read_csv(compounds, sep="\t").iloc[1:].to_csv(other, sep="\t", index=False)   # without BGC0000001_1
    with pytest.raises(ValueError, match="1 links in casmi_golden_links.tsv refer to compounds not in other_compounds.tsv"):
        read_links(links, other)


def test_spectra_search_with_the_links_of_a_release(release_links, tmp_path):
    from mibigxfinder.config import SpectraSearchConfig
    from mibigxfinder.services import search_spectra

    links, compounds = release_links
    cfg = SpectraSearchConfig(
        query=FIXTURES / "query_fake.mgf", database=FIXTURES / "library_fake.mgf",
        bgc_links=links, compounds=compounds, out_dir=tmp_path / "out",
    )
    df = search_spectra(cfg)
    assert df.columns.tolist() == [
        "feature_id", "rank", "library_id", "inchikey", "spectral_similarity", "matched_peaks",
        "bgc_id", "bgc_compound", "mibig_compound_id", "same_inchikey14", "tanimoto_morgan2_count",
    ]
    # rank is that of the library spectrum: all its BGC rows share it, the same compound first, then the most similar
    for _, query in df.groupby("feature_id"):
        assert query["rank"].is_monotonic_increasing
        assert (query.groupby("rank")["library_id"].nunique() == 1).all()
        assert (query.groupby("rank")["spectral_similarity"].nunique() == 1).all()
    multi = df[df["library_id"] == "CCMSLIB00000079359"]                 # linked to BGC0000010 (0.7) and BGC0003163 (0.5)
    assert multi["rank"].nunique() == 1
    assert multi["tanimoto_morgan2_count"].tolist() == sorted(multi["tanimoto_morgan2_count"], reverse=True)
    hit = df[df["library_id"] == "CCMSLIB00000079359"].iloc[0]   # a copper link: a similar compound
    assert (hit["bgc_id"], hit["bgc_compound"], hit["same_inchikey14"], hit["tanimoto_morgan2_count"]) == (
        "BGC0000010", "compound of BGC0000010", False, 0.7
    )
