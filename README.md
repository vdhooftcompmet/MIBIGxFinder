## Install

```bash
git clone https://github.com/rtlortega/MIBIGxFinder.git
cd MIBIGxFinder
conda env create -f environment.yml
conda activate mibigxfinder
```

### Download the data

Download everything MIBIGxFinder needs: the spectral library (a copy of a [MIBiG-Spectra-Lib](https://github.com/vdhooftcompmet/MIBiG-Spectra-Lib) release), the MIBiG BGC reference and the Pfam release it was built with:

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
| `bgc_links` | CSV/TSV mapping `spectrum_idx,bgc_id,bgc_compound` (one row per library-spectrum / BGC pair; same spectrum may appear multiple times). Give it together with `database` |

Options:
| flag | default | description |
|---|---|---|
| `--library` | `golden` | Downloaded library to use without `database` and `bgc_links`: `golden` (spectra of MIBiG compounds) or `copper` (also similar compounds, Tanimoto ≥ 0.5) |
| `--data-dir` | the package's `data` folder | Folder `mibigxfinder download` saved the data to |
| `--similarity` | `modified_cosine` | `modified_cosine` or `cosine` |
| `--tolerance` | `0.02` | Fragment peak tolerance (Da) |
| `--top-n` | `2` | Top-N matches kept per query, before expansion |
| `--threshold` | `0.7` | Minimum similarity to keep |
| `--out-dir` | `./out` | Where to write `spectra_matches.csv` / `.parquet` |

Output columns: `feature_id, library_id, bgc_id, inchikey, similarity, matched_peaks, rank`. Rank is re-numbered after the BGC join, so a library hit with N BGCs produces N rows ranked 1..N for that query.

### Structure search

```bash
mibigxfinder structure query_smiles.csv tests/fixtures/library_fake.mgf --out-dir out/
```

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
| `--links` | the downloaded library's | BGC-links CSV/TSV (see below) |
| `--pfam` | the downloaded one | Pfam file the reference was built with; checked against the reference's `.json` manifest |
| `--library` | `golden` | Downloaded library whose links to use without `--links`: `golden` or `copper` |
| `--data-dir` | the package's `data` folder | Folder `mibigxfinder download` saved the data to |
| `--max-distance` | `0.3` | Keep MIBiG BGCs with a BiG-SCAPE distance below this, in all output files. The default is BiG-SCAPE's default family cutoff (`--gcf-cutoffs`); `1.0` keeps every MIBiG BGC with a shared domain |
| `--top-n` | all | Per query, only take the spectra of the N closest MIBiG BGCs with spectra into `bgc_matches`. Without it, every MIBiG BGC below `--max-distance` with spectra is used |
| `--cores` | `1` | CPU cores for the domain search |
| `--out-dir` | `./out` | Where to write the output files (below) |

Output files, each as `.csv` and `.parquet`:

| file | one row per | columns |
|---|---|---|
| `bgc_similarities` | query and MIBiG BGC below `--max-distance`, closest first | `query_id, bgc_id, distance, jaccard, adjacency, dss, mibig_rank` |
| `bgc_matches` | query, MIBiG BGC and linked spectrum, for the MIBiG BGCs below `--max-distance` with spectra (only the `--top-n` closest if given) | `query_id, bgc_id, distance, mibig_rank, spectrum_idx`, and `tanimoto` if the links file has it |
| `bgc_summary` | query (also printed in the terminal) | `query_id, closest_bgc, distance, mibig_rank, compound, n_bgcs, n_spectra` |

`mibig_rank` is the rank among all MIBiG BGCs, so in `bgc_matches` rank 3 means two closer MIBiG BGCs have no spectra (they are still in `bgc_similarities`). In `bgc_summary`, `closest_bgc` is the closest MIBiG BGC with spectra, `compound` its compound (only if the links file has `bgc_compound`; "(+n)" for more), and `n_bgcs` / `n_spectra` count what went into `bgc_matches`.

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

### BGC-links file format

Plain CSV, at least these two columns (other columns are ignored):
```csv
spectrum_idx,bgc_id,tanimoto
7,BGC0001082,1.0
7,BGC0003163,0.5
11,BGC0002033,0.7
```
`spectrum_idx` must match the library spectra's `SPECTRUM_IDX` (or `SPECTRUM_ID`) metadata.