"""Structure search: fingerprints and Tanimoto (mibigxfinder/chem.py), query files and the search itself."""

from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

from mibigxfinder import chem
from mibigxfinder.cli import app
from mibigxfinder.config import StructureSearchConfig
from mibigxfinder.services import read_queries, search_structures

FIXTURES = Path(__file__).parent / "fixtures"


def test_tanimoto_is_that_of_the_library_links():
    """The same values as MIBiG-Spectra-Lib's links (mibig2spectra.similarity) give for these pairs."""
    fps = chem.fingerprints(["CC(=O)O", "CC(=O)[O-]", "OC(=N)CC", "CCC(N)=O", "CCCC", "c1ccccc1"])
    assert chem.count_tanimoto(fps["CC(=O)[O-]"], fps["CC(=O)O"]) == pytest.approx(0.45454545454545453)   # charge
    assert chem.count_tanimoto(fps["OC(=N)CC"], fps["CCC(N)=O"]) == 1.0          # imidic acid and amide: tautomers
    assert chem.count_tanimoto(fps["OC(=N)CC"], fps["CCCC"]) == pytest.approx(0.17647058823529413)
    assert chem.count_tanimoto(fps["c1ccccc1"], fps["CCCC"]) == 0.0
    assert chem.tanimoto_column() == "tanimoto_morgan2_count"


def test_stereochemistry_is_ignored_and_unreadable_smiles_left_out():
    fps = chem.fingerprints(["C[C@H](N)C(=O)O", "CC(N)C(=O)O", "not a smiles", "", None])
    assert list(fps) == ["C[C@H](N)C(=O)O", "CC(N)C(=O)O"]
    assert chem.count_tanimoto(*fps.values()) == 1.0


def test_tanimoto_pairs_has_every_pair_above_the_cutoff():
    smiles = pd.read_csv(FIXTURES / "structures_fake.tsv", sep="\t")["smiles"].tolist() + [
        "CC(=O)O", "OC(=N)CC", "CCC(N)=O", "CCCC", "c1ccccc1", "Oc1ccccc1",
    ]
    fps = chem.fingerprints(smiles)
    pairs = chem.tanimoto_pairs(fps, fps, cutoff=0.1)
    expected = {(q, r): chem.count_tanimoto(fps[q], fps[r]) for q in fps for r in fps}
    expected = {pair: t for pair, t in expected.items() if t >= 0.1}
    found = {(q, r): t for q, r, t in pairs.itertuples(index=False)}
    assert found.keys() == expected.keys()
    assert all(found[pair] == pytest.approx(t) for pair, t in expected.items())
    with pytest.raises(ValueError, match="cutoff must be above 0"):
        chem.tanimoto_pairs(fps, fps, cutoff=0)


def test_query_files():
    with_ids = read_queries(FIXTURES / "structures_fake.tsv")          # header id, smiles
    assert with_ids["query_id"].tolist()[:2] == ["shared1_scan1865", "shared2_scan2030"]
    header_only = read_queries(FIXTURES / "structures_fake_only.tsv")  # header smiles
    plain = read_queries(FIXTURES / "smiles.csv")                      # one SMILES per line, with a byte order mark
    assert header_only["query_id"].tolist()[:2] == plain["query_id"].tolist()[:2] == ["1", "2"]
    assert plain["smiles"].iloc[0] == with_ids["smiles"].iloc[0] == header_only["smiles"].iloc[0]
    assert not plain["smiles"].str.startswith("﻿").any()


def test_query_file_without_header(tmp_path):
    path = tmp_path / "queries.csv"
    path.write_text("# my queries\nq1,CCO\n\nq2,CCN\n")
    assert read_queries(path).values.tolist() == [["q1", "CCO"], ["q2", "CCN"]]


@pytest.fixture
def compounds(tmp_path):
    """A MIBiG compound list: acetic acid, propanamide in two BGCs, butane and benzene."""
    smiles = {"BGC0000001_1": "CC(=O)O", "BGC0000002_1": "CCC(N)=O", "BGC0000003_1": "CCC(N)=O",
              "BGC0000004_1": "CCCC", "BGC0000005_1": "c1ccccc1"}
    keys = chem.inchikeys(smiles.values())
    path = tmp_path / "mibig_5.0_compounds.tsv"
    pd.DataFrame({
        "mibig_acc": [i.split("_")[0] for i in smiles], "mibig_compound_id": list(smiles),
        "compound_name": ["acetic acid", "propanamide", "propanamide", "butane", "benzene"],
        "smiles": list(smiles.values()), "inchikey": [keys[s] for s in smiles.values()],
    }).to_csv(path, sep="\t", index=False)
    return path


@pytest.fixture
def queries(tmp_path):
    path = tmp_path / "queries.tsv"
    path.write_text("id\tsmiles\nacetate\tCC(=O)[O-]\nimidic\tOC(=N)CC\nbroken\tC1CC\nbutanol\tCCCCO\n")
    return path


def test_structure_search(compounds, queries, tmp_path):
    cfg = StructureSearchConfig(query=queries, compounds=compounds, out_dir=tmp_path / "out")
    with pytest.warns(UserWarning, match=r"1 queries have a SMILES RDKit can't read and are skipped: \['broken'\]"):
        df = search_structures(cfg)
    assert df.columns.tolist() == [
        "query_id", "rank", "bgc_id", "bgc_compound", "mibig_compound_id", "same_inchikey14", "tanimoto_morgan2_count",
    ]
    rows = df[["query_id", "rank", "mibig_compound_id", "same_inchikey14"]].values.tolist()
    assert rows == [
        ["acetate", 1, "BGC0000001_1", True],      # the same compound, though its Tanimoto (0.45) is below 0.7
        ["imidic", 1, "BGC0000002_1", True],       # a tautomer of propanamide, in two BGCs: the same rank
        ["imidic", 1, "BGC0000003_1", True],
    ]                                               # butanol: no MIBiG compound with a Tanimoto of 0.7
    assert (tmp_path / "out/structure_matches.csv").exists()


def test_threshold_and_top_n(compounds, queries, tmp_path):
    cfg = StructureSearchConfig(query=queries, compounds=compounds, similarity_threshold=0.1, out_dir=None)
    with pytest.warns(UserWarning):
        df = search_structures(cfg)
    butanol = df[df["query_id"] == "butanol"]
    assert butanol["bgc_compound"].tolist()[0] == "butane"
    assert butanol["tanimoto_morgan2_count"].is_monotonic_decreasing
    assert not butanol["same_inchikey14"].any()

    cfg = StructureSearchConfig(query=queries, compounds=compounds, similarity_threshold=0.1, top_n=1, out_dir=None)
    with pytest.warns(UserWarning):
        top = search_structures(cfg)
    assert (top["rank"] == 1).all()
    assert top[top["query_id"] == "imidic"]["mibig_compound_id"].tolist() == ["BGC0000002_1", "BGC0000003_1"]


def test_structure_command(compounds, queries, tmp_path):
    result = CliRunner().invoke(app, ["structure", str(queries), "--compounds", str(compounds), "--out-dir", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert result.stderr.startswith("warning: 1 queries have a SMILES RDKit can't read")
    assert "propanamide" in result.stdout and "BGC0000003_1" in result.stdout


def test_structure_settings_are_checked(compounds, queries):
    for bad, message in [({"similarity_threshold": 0}, "must be in \\(0, 1\\]"), ({"top_n": 0}, "at least 1"),
                         ({"radius": -1}, "can't be negative")]:
        with pytest.raises(ValueError, match=message):
            StructureSearchConfig(query=queries, compounds=compounds, **bad)
