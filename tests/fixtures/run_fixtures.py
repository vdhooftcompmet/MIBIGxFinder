"""Runs MIBIGxFinder on MIBiG-Finder/tests/fixtures, to see how the Finder works.

Usage (from anywhere):
    python run_fixtures.py [out_dir]     # default out_dir: ./finder_out next to this file
"""
import sys, warnings, logging
warnings.filterwarnings("ignore")
logging.getLogger("matchms").setLevel(logging.ERROR)
from pathlib import Path
import pandas as pd

from mibigxfinder.config import SpectraSearchConfig, StructureSearchConfig
from mibigxfinder.services import search_spectra, search_structures

HERE = Path(__file__).resolve().parent
fx = HERE
out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "finder_out"
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 20)
pd.set_option("display.max_colwidth", 40)

# The spectra search needs a 'bgc_compound' column, which bgc_links.csv does not have yet.
# Work on a copy with that column left empty; the fixture itself stays untouched.
links = pd.read_csv(fx / "bgc_links.csv")
if "bgc_compound" not in links.columns:
    links["bgc_compound"] = ""
out.mkdir(parents=True, exist_ok=True)
LINKS = out / "bgc_links_with_compound.csv"
links.to_csv(LINKS, index=False)

print("=== SPECTRA SEARCH: query_fake.mgf vs library_fake.mgf ===")
df = search_spectra(SpectraSearchConfig(query=fx/"query_fake.mgf", database=fx/"library_fake.mgf",
                                        bgc_links=LINKS, out_dir=out/"spectra"))
print(df.to_string(index=False))

print("\n=== STRUCTURE SEARCH: structures_fake.tsv vs library_fake.mgf (morgan, threshold 0.7) ===")
df2 = search_structures(StructureSearchConfig(query=fx/"structures_fake.tsv", database=fx/"library_fake.mgf", out_dir=out/"structure"))
print(df2.to_string(index=False))

print("\n=== STRUCTURE SEARCH: smiles.csv ===")
df3 = search_structures(StructureSearchConfig(query=fx/"smiles.csv", database=fx/"library_fake.mgf", out_dir=out/"structure_csv"))
print(df3.to_string(index=False) if len(df3) else "(no rows)")

print(f"\nOutputs written to {out}")
