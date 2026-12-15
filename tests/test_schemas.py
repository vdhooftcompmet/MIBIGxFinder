"""The data formats MIBIGxFinder reads (mibigxfinder/schemas.py)."""

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mibigxfinder.schemas import (
    FormatError, check_compounds, check_links, check_spectra, library_manifest, release_manifest,
)

LIBRARY = {
    "format": 2, "name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0",
    "mibig_compounds": "mibig_5.0_compounds.tsv",
    "links": {"tanimoto_column": "tanimoto_morgan2_count", "copper_cutoff": 0.5},
    "libraries": {"casmi_golden": {
        "spectral_library": "casmi", "kind": "golden",
        "spectra": "casmi_golden.parquet", "links": "casmi_golden_links.tsv", "n_bgcs": 686,
    }},
    "files": {"casmi_golden.parquet": {"name": "casmi_golden.parquet", "sha256": "ab", "bytes": 1}},
}
RELEASE = {
    "format": 2, "release": "1", "mibig_version": "4.0", "pfam_release": "39.0",
    "bgc_reference": "bgc_reference/mibig_4.0.parquet", "pfam": "pfam/Pfam-A.hmm",
    "library": {"name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0",
                "mibig_compounds": "library/mibig_5.0_compounds.tsv",
                "libraries": {"casmi_golden": {"spectra": "library/a.parquet", "links": "library/a.tsv", "kind": "golden"}}},
    "files": {"pfam/Pfam-A.hmm": {"name": "Pfam-A.hmm.gz", "sha256": "ab", "bytes": 1, "gzip": True}},
}


def test_manifests_of_known_formats_are_read():
    lib = library_manifest(LIBRARY)
    assert lib.libraries["casmi_golden"].links == "casmi_golden_links.tsv"
    assert lib.libraries["casmi_golden"].kind == "golden"
    assert lib.libraries["casmi_golden"].n_bgcs == 686            # extra fields are kept
    assert lib.mibig_compounds == "mibig_5.0_compounds.tsv"
    release = release_manifest(RELEASE)
    assert release.files["pfam/Pfam-A.hmm"].gzip
    assert release.library.mibig_compounds == "library/mibig_5.0_compounds.tsv"


def test_newer_format_asks_for_an_update():
    with pytest.raises(FormatError, match="is MIBiG-Spectra-Lib release format 3; .* reads format 2, so update mibigxfinder"):
        library_manifest({**LIBRARY, "format": 3})
    with pytest.raises(FormatError, match="data release format 3"):
        release_manifest({**RELEASE, "format": 3})


def test_older_format_is_refused():
    with pytest.raises(FormatError, match="is MIBiG-Spectra-Lib release format 1; .* reads format 2$"):
        library_manifest({**LIBRARY, "format": 1})


def test_manifest_without_format_number():
    with pytest.raises(FormatError, match="has no format number"):
        library_manifest({k: v for k, v in LIBRARY.items() if k != "format"})


def test_manifest_not_matching_its_format():
    broken = {**LIBRARY, "libraries": {"casmi_golden": {"spectra": "casmi_golden.parquet"}}}   # no links
    with pytest.raises(FormatError, match="doesn't match .* format 2: libraries.casmi_golden.links"):
        library_manifest(broken)
    without_compounds = {k: v for k, v in LIBRARY.items() if k != "mibig_compounds"}
    with pytest.raises(FormatError, match="format 2: mibig_compounds: Field required"):
        library_manifest(without_compounds)
    library = {k: v for k, v in RELEASE["library"].items() if k != "mibig_compounds"}
    with pytest.raises(FormatError, match="MIBIGxFinder data release format 2: library.mibig_compounds: Field required"):
        release_manifest({**RELEASE, "library": library})


def test_library_spectra(tmp_path, write_spectra):
    check_spectra(write_spectra(tmp_path / "spectra.parquet"))

    plain = tmp_path / "plain.parquet"                          # not saved by matchms
    pd.DataFrame({"spectrum_idx": [1], "precursor_mz": [1.0]}).to_parquet(plain)
    with pytest.raises(FormatError, match="not a matchms parquet file"):
        check_spectra(plain)

    text = tmp_path / "text.parquet"
    text.write_text("not parquet")
    with pytest.raises(FormatError, match="not a readable parquet file"):
        check_spectra(text)


def test_library_spectra_with_wrong_columns(tmp_path, write_spectra):
    matchms_metadata = pq.read_schema(write_spectra(tmp_path / "good.parquet")).metadata
    table = pa.table({"spectrum_idx": ["s1"], "precursor_mz": [300.0], "mz": [[100.0]], "intensities": [[1.0]]})
    path = tmp_path / "wrong.parquet"
    pq.write_table(table.replace_schema_metadata(matchms_metadata), path)   # looks matchms-made, but isn't the format
    with pytest.raises(FormatError, match="spectrum_idx is string, expected integer; no column inchikey"):
        check_spectra(path)


LINKS_HEADER = "spectrum_idx\tmibig_compound_id\tsame_inchikey14\ttanimoto_morgan2_count\n"


def test_library_links(tmp_path):
    links = tmp_path / "links.tsv"
    links.write_text(LINKS_HEADER + "1\tBGC0000001_1\tTrue\t1.0\n2\tBGC0000002_3\tFalse\t0.6\n")
    check_links(links, full=True)

    links.write_text("spectrum_idx\tbgc_id\tbgc_compound\n1\tBGC0000001\ta\n")        # format 1
    with pytest.raises(FormatError, match=r"no column\(s\) \['mibig_compound_id', 'same_inchikey14'\]"):
        check_links(links)


def test_library_links_with_wrong_values(tmp_path):
    links = tmp_path / "links.tsv"
    links.write_text(LINKS_HEADER + "s1\tBGC0000001_1\tTrue\t1.0\n")
    check_links(links)                                        # only the header is read
    with pytest.raises(FormatError, match="spectrum_idx is not all integers"):
        check_links(links, full=True)

    links.write_text(LINKS_HEADER + "1\tBGC0000001_1\tyes\t1.0\n")
    with pytest.raises(FormatError, match="same_inchikey14 is not all True or False"):
        check_links(links, full=True)

    links.write_text(LINKS_HEADER + "1\t\tTrue\t1.0\n")
    with pytest.raises(FormatError, match="1 links without a mibig_compound_id"):
        check_links(links, full=True)


COMPOUNDS_HEADER = "mibig_acc\tmibig_compound_id\tcompound_name\tsmiles\tinchikey\tnp_class\n"   # other columns are fine


def test_compounds(tmp_path):
    compounds = tmp_path / "compounds.tsv"
    compounds.write_text(
        COMPOUNDS_HEADER
        + "BGC0000001\tBGC0000001_1\tethanol\tCCO\tLFQSCWFLJHTTHZ-UHFFFAOYSA-N\t\n"
        + "BGC0000001\tBGC0000001_2\tNA\tc1ccccc1\tUHOVQNZJYSORNB-UHFFFAOYSA-N\tx\n"   # "NA" is a name, not a missing value
    )
    check_compounds(compounds, full=True)

    compounds.write_text("bgc_id\tname\tsmiles\tinchikey\n")                       # the former compounds file
    with pytest.raises(FormatError, match=r"no column\(s\) \['mibig_compound_id', 'mibig_acc', 'compound_name'\]"):
        check_compounds(compounds)


def test_compounds_with_wrong_values(tmp_path):
    compounds = tmp_path / "compounds.tsv"
    compounds.write_text(
        COMPOUNDS_HEADER
        + "BGC0000001\tBGC0000001_1\tethanol\tCCO\tLFQSCWFLJHTTHZ-UHFFFAOYSA-N\t\n"
        + "BGC1\tBGC1_2\tbenzene\tc1ccccc1\tUHOVQNZJYSORNB\t\n"         # line 3: short accession, InChIKey first block only
        + "BGC0000002\tBGC0000001_1\t\tC1CC\tQTBSBXVTEAMEQO-UHFFFAOYSA-N\t\n"   # line 4: ID again, no name, unclosed ring
    )
    check_compounds(compounds)                                # only the header is read
    with pytest.raises(FormatError) as e:
        check_compounds(compounds, full=True)
    assert str(e.value) == (
        f"{compounds}: 1 empty compound_name; 1 mibig_compound_id not a MIBiG compound ID (line 3); "
        "1 mibig_acc not a MIBiG accession (line 3); 1 inchikey not a full InChIKey (line 3); "
        "1 duplicate mibig_compound_id (line 4); 1 SMILES RDKit can't read (line 4)"
    )
