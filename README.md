## Install

```bash
git clone https://github.com/vdhooftcompmet/MIBIGxFinder.git
cd MIBIGxFinder
conda env create -f environment.yml
conda activate mibigxfinder
```

### Download the data

Download everything MIBIGxFinder needs: the spectral library (a copy of a [MIBiG-Spectra-Lib](https://github.com/vdhooftcompmet/MIBiG-Spectra-Lib) release, with the MIBiG compound list its links refer to), the MIBiG BGC reference and the Pfam release it was built with:

```bash
mibigxfinder download
```

That's about 0.9 GB to download and about 8 GB on disk: the download unpacks Pfam and presses it for BGC search (`Pfam-A.hmm.h3*` files), which takes a few minutes.

The data goes into a `data` folder inside the installed `mibigxfinder` package. To keep it somewhere else pass `--data-dir` to `download` and to the searches.

Options:
| flag | default | description |
|---|---|---|
| `--data-dir` | the package's `data` folder | Where to save the data |
| `--url` | the release this version uses | Data release URL (no release is published yet, so this is required for now) |
| `--token` | | Zenodo personal access token, to download an unpublished draft (see below) |


Currently, the data is in a unpublished Zenodo draft can only be downloaded with a Zenodo personal access token and the draft's API address:

```bash
mibigxfinder download --url https://zenodo.org/api/records/24937741/draft/files --token <token>
```

The token is only sent to zenodo.org.

## Usage

### Spectra search

Match query MS/MS spectra against the reference library and annotate hits with BGC IDs. With the downloaded data (see Install), only the query is needed:

```bash
mibigxfinder spectra my_spectra.mgf                     # golden library
mibigxfinder spectra my_spectra.mgf --library copper
```

Or give your own library and its links, e.g. the test files:

```bash
mibigxfinder spectra \
    tests/fixtures/query_fake.mgf \
    tests/fixtures/library_fake.mgf \
    tests/fixtures/bgc_links.csv \
    --out-dir out/
```

Positional arguments:
| arg | description |
|---|---|
| `query` | Query spectra — `.mgf` or `.parquet` |
| `database` | Reference library spectra — `.mgf` or `.parquet` (default: the downloaded library, see `--library`) |
| `bgc_links` | Links of the library spectra to MIBiG compounds or BGCs, CSV/TSV (see [Links file format](#links-file-format)). Give it together with `database` |

Options:
| flag | default | description |
|---|---|---|
| `--library` | `golden` | Downloaded library to use without `database` and `bgc_links`: `golden` (spectra of MIBiG compounds: the same InChIKey14) or `copper` (also similar compounds: Tanimoto ≥ 0.5), or a library's name such as `casmi_golden` |
| `--compounds` | the downloaded one | MIBiG compound list the links' `mibig_compound_id` refers to; not needed for links with a `bgc_id` column |
| `--data-dir` | the package's `data` folder | Folder `mibigxfinder download` saved the data to |
| `--similarity` | `modified_cosine` | `modified_cosine` or `cosine` |
| `--tolerance` | `0.02` | Fragment peak tolerance (Da) |
| `--top-n` | `2` | Top-N matches kept per query, before expansion |
| `--threshold` | `0.7` | Minimum similarity to keep |
| `--out-dir` | `./out` | Where to write `spectra_matches.csv` / `.parquet` |

Output columns, one row per query spectrum, matching library spectrum and MIBiG compound it is linked to: `feature_id, rank` (the query, and the rank of the library spectrum among its matches), `library_id, inchikey, spectral_similarity, matched_peaks` (the library spectrum and how well it matches), `bgc_id, bgc_compound`, then `mibig_compound_id, same_inchikey14` and the Tanimoto column (e.g. `tanimoto_morgan2_count`) if the links have them (where the library spectrum leads in MIBiG: `same_inchikey14` says whether it is of the MIBiG compound itself or of a similar one). A library spectrum linked to several MIBiG compounds gets a row for each with the same rank, the same compound first, then the most similar.

### Structure search

Find MIBiG compounds with the same or a similar structure as your query structures. With the downloaded data, only the query is needed:

```bash
mibigxfinder structure my_structures.tsv
mibigxfinder structure my_structures.tsv --threshold 0.5 --top-n 5
```

The query file has one SMILES per line, or is a CSV/TSV with an ID column and a `smiles` column.

Options (all: `mibigxfinder structure --help`):
| flag | default | description |
|---|---|---|
| `--threshold` | `0.7` | Smallest Tanimoto similarity of a match |
| `--top-n` | all | Only the N best matches per query |
| `--compounds` | the downloaded one | Your own MIBiG compound list |

Output (`structure_matches.csv`), one row per query and MIBiG compound: `query_id, rank, bgc_id, bgc_compound, mibig_compound_id, same_inchikey14, tanimoto_morgan2_count`. `same_inchikey14` is True for the compound itself, which is always reported. Tautomers and stereoisomers count as the same structure.

### BGC search

Compare query BGCs against MIBiG with BiG-SCAPE's distance and return the spectra linked to the closest MIBiG BGCs. With the downloaded data (see Install), only the query is needed:

```bash
mibigxfinder bgc antismash_output/ --cores 4
```

Or give the files, e.g. the test files:

```bash
mibigxfinder bgc \
    tests/fixtures/NC_003888.3.region002.gbk \
    --reference tests/fixtures/bgc_reference_small.parquet \
    --links tests/fixtures/bgc_links.csv \
    --pfam tests/fixtures/pfam_small.hmm \
    --out-dir out/
```

The test reference was built with `tests/fixtures/pfam_small.hmm`, which holds only the 21 Pfam families found in the test region, so the example runs in seconds.

Positional arguments:
| arg | description |
|---|---|
| `query` | One or more antiSMASH region `.gbk` files, or folders of them such as an antiSMASH output folder; file names must be unique |

From a folder, only `.gbk` files with `region` or `cluster` in the name (and not `final`) are used so the whole-genome `.gbk` in an antiSMASH output folder is skipped. Files given one by one are always used.

Options:
| flag | default | description |
|---|---|---|
| `--reference` | the downloaded one | BGC reference table (see `build-reference`) |
| `--links` | the downloaded library's | Links CSV/TSV (see [Links file format](#links-file-format)) |
| `--compounds` | the downloaded one | MIBiG compound list the links' `mibig_compound_id` refers to; not needed for links with a `bgc_id` column |
| `--pfam` | the downloaded one | Pfam file the reference was built with; checked against the reference's `.json` manifest |
| `--library` | `golden` | Downloaded library whose links to use without `--links`: `golden` or `copper`, or a library's name such as `casmi_golden` |
| `--data-dir` | the package's `data` folder | Folder `mibigxfinder download` saved the data to |
| `--max-distance` | `0.3` | Keep MIBiG BGCs with a BiG-SCAPE distance below this, in all output files. The default is BiG-SCAPE's default family cutoff (`--gcf-cutoffs`); `1.0` keeps every MIBiG BGC with a shared domain |
| `--top-n` | all | Per query, only take the spectra of the N closest MIBiG BGCs with spectra into `bgc_matches`. Without it, every MIBiG BGC below `--max-distance` with spectra is used |
| `--cores` | `1` | CPU cores for the domain search |
| `--out-dir` | `./out` | Where to write the output files (below) |

Output files, each as `.csv` and `.parquet`:

| file | one row per | columns |
|---|---|---|
| `bgc_similarities` | query and MIBiG BGC below `--max-distance`, closest first | `query_id, bgc_id, distance, jaccard, adjacency, dss, mibig_rank` |
| `bgc_matches` | query, MIBiG BGC and linked spectrum, for the MIBiG BGCs below `--max-distance` with spectra (only the `--top-n` closest if given) | `query_id, bgc_id, distance, mibig_rank, spectrum_idx`, then `mibig_compound_id, same_inchikey14` and the Tanimoto column if the links have them |
| `bgc_summary` | query (also printed in the terminal) | `query_id, closest_bgc, distance, mibig_rank, compound, n_bgcs, n_spectra` |

`mibig_rank` is the rank among all MIBiG BGCs, so in `bgc_matches` rank 3 means two closer MIBiG BGCs have no spectra (they are still in `bgc_similarities`). In `bgc_summary`, `closest_bgc` is the closest MIBiG BGC with spectra, `compound` its compound (if known: from the compound list, or the links' `bgc_compound`; "(+n)" for more), and `n_bgcs` / `n_spectra` count what went into `bgc_matches`.

### Pfam database

Only needed to build your own BGC reference (below). `mibigxfinder download` already includes the Pfam release the downloaded reference was built with (Pfam 39.0), and queries must be annotated with that same release. For your own reference any `Pfam-A.hmm` works, e.g. the current release:

```bash
mkdir -p data/pfam
wget -P data/pfam https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
gunzip data/pfam/Pfam-A.hmm.gz
```

The first BGC annotation presses the hmm profiles (`Pfam-A.hmm.h3*` files are written), so the folder must be writable.

### Build the BGC reference

Not needed with the downloaded data, which includes the BGC reference. Annotate all MIBiG BGCs with Pfam once; BGC search compares query BGCs against this table (needs the Pfam database, see above).

```bash
mibigxfinder build-reference --mibig-version 5.0 --cores 4
```

Without `--gbk-dir`, the antiSMASH-processed MIBiG release is downloaded from https://dl.secondarymetabolites.org/mibig/ into `data/bgc_reference/MIBiG/` (MIBiG 5.0 is not available there yet; until then use `--mibig-version 4.0` or pass your own files with `--gbk-dir`). Writes `data/bgc_reference/mibig_5.0.parquet` (one row per gene and Pfam domain) and `mibig_5.0.json` (MIBiG version, Pfam checksum, BiG-SCAPE version and settings). Expect roughly an hour on one core for MIBiG 4.0's ~2,600 BGCs.

### Links file format

The links of the downloaded library are those of its MIBiG-Spectra-Lib release: one row per library spectrum and MIBiG compound, tab-separated, with the compound's ID, whether it is the same compound (the same first InChIKey block) and their Tanimoto similarity:
```tsv
spectrum_idx	mibig_compound_id	same_inchikey14	tanimoto_morgan2_count
7	BGC0001082_1	True	1.0
7	BGC0003163_2	False	0.5
```
Each compound's BGC (`mibig_acc`) and name (`compound_name`) come from the release's MIBiG compound list (`--compounds`). Your own links can instead name the BGCs directly; then no compound list is needed:
```csv
spectrum_idx,bgc_id,bgc_compound,tanimoto
7,BGC0001082,compound A,1.0
11,BGC0002033,compound B,0.7
```
`spectrum_idx` must match the library spectra's `SPECTRUM_IDX` (or `SPECTRUM_ID`) metadata. Other columns are ignored, except those starting with `tanimoto`, which go into the output.