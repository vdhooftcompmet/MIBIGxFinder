"""The data formats MIBIGxFinder reads (mibigxfinder/schemas.py)."""

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from mibigxfinder.schemas import (
    FormatError, check_links, check_spectra, library_manifest, release_manifest,
)

LIBRARY = {
    "format": 1, "name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0rc1",
    "libraries": {"golden": {"spectra": "casmi_golden.parquet", "links": "casmi_golden_links.tsv", "tanimoto": 1.0}},
    "files": {"casmi_golden.parquet": {"name": "casmi_golden.parquet", "sha256": "ab", "bytes": 1}},
}
RELEASE = {
    "format": 1, "release": "1", "mibig_version": "4.0", "pfam_release": "39.0",
    "bgc_reference": "bgc_reference/mibig_4.0.parquet", "pfam": "pfam/Pfam-A.hmm",
    "library": {"name": "MIBiG-Spectra-Lib", "release": "1", "mibig_version": "5.0rc1",
                "libraries": {"golden": {"spectra": "library/a.parquet", "links": "library/a.tsv"}}},
    "files": {"pfam/Pfam-A.hmm": {"name": "Pfam-A.hmm.gz", "sha256": "ab", "bytes": 1, "gzip": True}},
}


def test_manifests_of_known_formats_are_read():
    lib = library_manifest(LIBRARY)
    assert lib.libraries["golden"].links == "casmi_golden_links.tsv"
    assert lib.libraries["golden"].tanimoto == 1.0              # extra fields are kept
    assert release_manifest(RELEASE).files["pfam/Pfam-A.hmm"].gzip


def test_newer_format_asks_for_an_update():
    with pytest.raises(FormatError, match="is MIBiG-Spectra-Lib release format 2; .* reads format 1, so update mibigxfinder"):
        library_manifest({**LIBRARY, "format": 2})
    with pytest.raises(FormatError, match="data release format 2"):
        release_manifest({**RELEASE, "format": 2})


def test_manifest_without_format_number():
    with pytest.raises(FormatError, match="has no format number"):
        library_manifest({k: v for k, v in LIBRARY.items() if k != "format"})


def test_manifest_not_matching_its_format():
    broken = {**LIBRARY, "libraries": {"golden": {"spectra": "casmi_golden.parquet"}}}   # no links
    with pytest.raises(FormatError, match="doesn't match .* format 1: libraries.golden.links"):
        library_manifest(broken)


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
    pq.write_table(table.replace_schema_metadata(matchms_metadata), path)   # looks matchms-made, but isn't format 1
    with pytest.raises(FormatError, match="spectrum_idx is string, expected integer; no column inchikey"):
        check_spectra(path)


def test_library_links(tmp_path):
    links = tmp_path / "links.tsv"
    links.write_text("spectrum_idx\tbgc_id\tbgc_compound\ttanimoto\n1\tBGC1\ta\t1.0\n")
    check_links(links, full=True)

    links.write_text("spectrum_idx\tbgc_id\n1\tBGC1\n")
    with pytest.raises(FormatError, match=r"no column\(s\) \['bgc_compound'\]"):
        check_links(links)

    links.write_text("spectrum_idx\tbgc_id\tbgc_compound\ns1\tBGC1\ta\n")
    check_links(links)                                        # only the header is read
    with pytest.raises(FormatError, match="spectrum_idx is not all integers"):
        check_links(links, full=True)
