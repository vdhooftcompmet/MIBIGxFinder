# src/mibig_finder/services.py
"""Pure functions. CLI and future FastAPI both call these."""

from __future__ import annotations

import json
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from mibigxfinder import chem, spectra
from mibigxfinder.config import BgcSearchConfig, SpectraSearchConfig, StructureSearchConfig


# ---------------------------------------------------------------------------
# Spectra search
# ---------------------------------------------------------------------------

def search_spectra(cfg: SpectraSearchConfig) -> pd.DataFrame:
    """Load query + reference MGFs, score, return top-N matches above threshold."""
    if cfg.clean:
        cleaned_path = cfg.out_dir / "cleaned_queries.mgf"
        cfg.out_dir.mkdir(parents=True, exist_ok=True)
        queries = spectra.cleaning_spectra(cfg.query, str(cleaned_path))
    else:
        queries = spectra.load_spectra(cfg.query)
    references = spectra.load_spectra(cfg.database) 

    scores = spectra.score(
        queries=queries,
        references=references,
        similarity=cfg.similarity,
        tolerance=cfg.tolerance,
    )

    score_arr = scores.to_array("score")      # (n_references, n_queries)
    match_arr = scores.to_array("matches")

    rows = []
    for i, q in enumerate(queries):
        q_id = q.metadata.get("scans") or q.metadata.get("feature_id") or i

        col = score_arr[:, i]
        order = np.argsort(col)[::-1]

        kept = 0
        for ref_idx in order:
            score_val = float(col[ref_idx])
            if score_val < cfg.sim_threshold:
                break                                   # sorted by score → nothing better remains

            n_peaks = int(match_arr[ref_idx, i])
            if n_peaks < cfg.min_matched_peaks:
                continue                                # too few shared peaks: skip, but keep scanning

            kept += 1
            ref = references[ref_idx]
            rows.append({
                "feature_id": q_id,
                "library_id": ref.metadata.get("spectrum_id") or ref.metadata.get("spectrum_idx"),
                "inchikey": ref.metadata.get("inchikey"),
                "spectral_similarity": score_val,
                "matched_peaks": n_peaks,
                "rank": kept,
            })
            if kept >= cfg.top_n:
                break

    df = pd.DataFrame(rows)

    links = read_links(cfg.bgc_links, cfg.compounds)
    links["spectrum_idx"] = links["spectrum_idx"].astype(str)
    link_columns = [c for c in links.columns if c != "spectrum_idx"]
    out_columns = ["feature_id", "rank", "library_id", "inchikey",
                "spectral_similarity", "matched_peaks", *link_columns]

    # no query matched above the threshold
    if df.empty:
        warnings.warn(
            f"no matches above sim_threshold={cfg.sim_threshold} with at least "
            f"{cfg.min_matched_peaks} matched peaks for any of "
            f"{len(queries)} query spectra (clean={cfg.clean})"
        )
        df = pd.DataFrame(columns=out_columns)
        _maybe_write(df, cfg.out_dir, name="spectra_matches")
        return df

    df["library_id"] = df["library_id"].astype(str)
    df = df.merge(links, left_on="library_id", right_on="spectrum_idx", how="left").drop(columns=["spectrum_idx"])
    then_by = [c for c in link_columns if c == "same_inchikey14" or c.startswith("tanimoto")]
    df = df.sort_values(["feature_id", "rank", *then_by], ascending=[True, True] + [False] * len(then_by), kind="stable")
    df = df[out_columns]
    _maybe_write(df, cfg.out_dir, name="spectra_matches")
    return df


# ---------------------------------------------------------------------------
# Structure search
# ---------------------------------------------------------------------------

def search_structures(cfg: StructureSearchConfig) -> pd.DataFrame:
    """MIBiG compounds with the same structure (InChIKey14) or a Tanimoto of at least the threshold, per query.

    Per query the same compound comes first, then the most similar; rows with the same
    score share a rank. Writes ``structure_matches`` to ``out_dir``.
    """
    tanimoto = chem.tanimoto_column(cfg.radius)
    queries = read_queries(cfg.query)
    sep = "\t" if cfg.compounds.suffix.lower() == ".tsv" else ","
    compounds = pd.read_csv(cfg.compounds, sep=sep, dtype=str, keep_default_na=False,
                            usecols=["mibig_compound_id", "mibig_acc", "compound_name", "smiles", "inchikey"])

    query_fps = chem.fingerprints(queries["smiles"], cfg.radius)
    unreadable = queries.loc[~queries["smiles"].isin(list(query_fps)), "query_id"].tolist()
    if unreadable:
        warnings.warn(f"{len(unreadable)} queries have a SMILES RDKit can't read and are skipped: {unreadable[:5]}")
    compound_fps = chem.fingerprints(compounds["smiles"], cfg.radius)

    # the same compound: the same first InChIKey block, whatever the Tanimoto
    query_keys = chem.inchikeys(query_fps)
    same = (pd.DataFrame({"query_smiles": list(query_keys), "inchikey14": [k[:14] for k in query_keys.values()]})
            .merge(compounds.loc[compounds["smiles"].isin(list(compound_fps)) & (compounds["inchikey"] != ""),
                                 ["smiles", "inchikey"]]
                   .assign(inchikey14=lambda df: df["inchikey"].str[:14])
                   .rename(columns={"smiles": "reference_smiles"})[["reference_smiles", "inchikey14"]],
                   on="inchikey14")
            .drop_duplicates(["query_smiles", "reference_smiles"]))
    same["tanimoto"] = [chem.count_tanimoto(query_fps[q], compound_fps[r])
                        for q, r in zip(same["query_smiles"], same["reference_smiles"])]
    similar = chem.tanimoto_pairs(query_fps, compound_fps, cfg.similarity_threshold)
    pairs = (pd.concat([same[["query_smiles", "reference_smiles", "tanimoto"]].assign(same_inchikey14=True),
                        similar.assign(same_inchikey14=False)])
             .drop_duplicates(["query_smiles", "reference_smiles"]))   # keeps a pair of both as the same compound

    df = (queries.assign(_query=range(len(queries)))
          .merge(pairs, left_on="smiles", right_on="query_smiles")
          .merge(compounds.assign(_compound=range(len(compounds))), left_on="reference_smiles", right_on="smiles"))
    df = df.sort_values(["_query", "same_inchikey14", "tanimoto", "_compound"], ascending=[True, False, False, True],
                        kind="stable")
    # rank: the different scores per query, so rows of equal score share it
    new_score = ((df["_query"] != df["_query"].shift()) | (df["same_inchikey14"] != df["same_inchikey14"].shift())
                 | (df["tanimoto"] != df["tanimoto"].shift()))
    df["rank"] = new_score.astype(int).groupby(df["_query"]).cumsum()
    if cfg.top_n is not None:
        df = df[df["rank"] <= cfg.top_n]
    df = df.rename(columns={"mibig_acc": "bgc_id", "compound_name": "bgc_compound", "tanimoto": tanimoto})
    df = df[["query_id", "rank", "bgc_id", "bgc_compound", "mibig_compound_id", "same_inchikey14", tanimoto]]
    df = df.reset_index(drop=True)
    _maybe_write(df, cfg.out_dir, name="structure_matches")
    return df


# ---------------------------------------------------------------------------
# BGC search
# ---------------------------------------------------------------------------

# columns of bgc_matches, then those of the links file that say how the spectrum is linked
# (see read_links: mibig_compound_id, same_inchikey14 and the Tanimoto, if the links have them)
MATCH_COLUMNS = ["query_id", "bgc_id", "distance", "mibig_rank", "spectrum_idx"]


@dataclass
class BgcSearchResult:
    similarities: pd.DataFrame   # query x MIBiG BGC below max_distance: BiG-SCAPE scores, closest first
    matches: pd.DataFrame        # query x MIBiG BGC x spectrum, for MIBiG BGCs with spectra (top_n closest if set)
    summary: pd.DataFrame        # one row per query


def search_bgcs(cfg: BgcSearchConfig) -> BgcSearchResult:
    """Rank MIBiG BGCs by BiG-SCAPE distance to each query region and collect the spectra of the closest.

    ``similarities`` has every MIBiG BGC below ``max_distance``; ``matches`` one row per
    (query, MIBiG BGC, linked spectrum) for those that have spectra, or only the ``top_n``
    closest of them if ``top_n`` is set.
    ``mibig_rank`` is the rank among all MIBiG BGCs, so in ``matches`` a gap to 1 means closer
    BGCs without spectra exist. Writes ``bgc_similarities``, ``bgc_matches`` and ``bgc_summary``
    (.csv and .parquet) to ``out_dir``.
    """
    from mibigxfinder import bgc            # needs BiG-SCAPE, so only imported here

    manifest = cfg.reference.with_suffix(".json")
    if manifest.exists() and bgc.sha256(cfg.pfam) != json.loads(manifest.read_text())["pfam_sha256"]:
        raise ValueError(
            f"{cfg.pfam} is not the Pfam file {cfg.reference.name} was built with (see {manifest.name}); "
            "queries and reference must use the same Pfam release"
        )
    references = pd.read_parquet(cfg.reference)
    links = read_links(cfg.bgc_links, cfg.compounds)
    missing = sorted(set(links["bgc_id"]) - set(references["bgc_id"]))
    if missing:
        warnings.warn(f"{len(missing)} linked BGCs are not in {cfg.reference.name} and can't be found, e.g. {missing[:3]}")

    hits = bgc.score(bgc.annotate(cfg.query, cfg.pfam, cores=cfg.cores), references)
    hits = hits.rename(columns={"reference_id": "bgc_id"})
    hits["mibig_rank"] = hits.groupby("query_id").cumcount() + 1   # hits are sorted by distance
    similarities = hits[hits["distance"] < cfg.max_distance].reset_index(drop=True)

    linked = similarities[similarities["bgc_id"].isin(links["bgc_id"])]
    if cfg.top_n is not None:
        linked = linked.groupby("query_id").head(cfg.top_n)
    full = linked[["query_id", "bgc_id", "distance", "mibig_rank"]].merge(links, on="bgc_id")
    result = BgcSearchResult(
        similarities=similarities,
        matches=full[MATCH_COLUMNS + [c for c in links.columns if c not in (*MATCH_COLUMNS, "bgc_compound")]],
        summary=summarize_bgc_matches(full, [f.stem for f in cfg.query]),   # full table has the compound names
    )
    _maybe_write(result.similarities, cfg.out_dir, name="bgc_similarities")
    _maybe_write(result.matches, cfg.out_dir, name="bgc_matches")
    _maybe_write(result.summary, cfg.out_dir, name="bgc_summary")
    return result


def summarize_bgc_matches(matches: pd.DataFrame, query_ids: list[str]) -> pd.DataFrame:
    """One row per query: its closest MIBiG BGC with spectra and how many BGCs/spectra it got.

    Queries without matches get a row too, with ``n_bgcs`` 0.
    """
    rows = []
    for query_id in query_ids:
        m = matches[matches["query_id"] == query_id].sort_values(["distance", "mibig_rank"], kind="stable")
        row = {"query_id": query_id, "closest_bgc": None, "distance": float("nan"),
               "mibig_rank": pd.NA, "compound": None, "n_bgcs": 0, "n_spectra": 0}
        if len(m):
            best = m.iloc[0]
            row.update(closest_bgc=best["bgc_id"], distance=best["distance"], mibig_rank=best["mibig_rank"],
                       n_bgcs=m["bgc_id"].nunique(),
                       n_spectra=m["spectrum_idx"].nunique() if "spectrum_idx" in m else len(m))
            if "bgc_compound" in m:
                names = list(dict.fromkeys(m.loc[m["bgc_id"] == best["bgc_id"], "bgc_compound"].dropna()))
                if names:
                    row["compound"] = names[0] + (f" (+{len(names) - 1})" if len(names) > 1 else "")
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary["mibig_rank"] = summary["mibig_rank"].astype("Int64")
    if summary["compound"].isna().all():
        summary = summary.drop(columns="compound")      # links file without compound names
    return summary


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def read_links(links: Path, compounds: Path | None = None) -> pd.DataFrame:
    """The links of library spectra to MIBiG BGCs: ``spectrum_idx``, ``bgc_id`` and ``bgc_compound``
    (the compound's name, if known), then ``mibig_compound_id``, ``same_inchikey14`` and the
    Tanimoto column (e.g. ``tanimoto_morgan2_count``), if the links have them.

    Links of a MIBiG-Spectra-Lib release name only the MIBiG compound (``mibig_compound_id``);
    its BGC and name come from ``compounds``, the release's MIBiG compound list. Links that
    have a ``bgc_id`` column themselves need no compound list.
    """
    df = pd.read_csv(links, sep="\t" if links.suffix.lower() == ".tsv" else ",")
    if "bgc_id" not in df.columns:
        if compounds is None:
            raise ValueError(f"{links.name} has no bgc_id: give the MIBiG compound list its mibig_compound_id refers to")
        names = pd.read_csv(compounds, sep="\t" if compounds.suffix.lower() == ".tsv" else ",", dtype=str,
                            keep_default_na=False, usecols=["mibig_compound_id", "mibig_acc", "compound_name"])
        df = df.merge(names.rename(columns={"mibig_acc": "bgc_id", "compound_name": "bgc_compound"}),
                      on="mibig_compound_id", how="left")
        unknown = df["bgc_id"].isna()
        if unknown.any():
            raise ValueError(f"{int(unknown.sum())} links in {links.name} refer to compounds not in {compounds.name}, "
                             f"e.g. {df.loc[unknown, 'mibig_compound_id'].iloc[0]}: is it the compound list of their release?")
    info = [c for c in ("mibig_compound_id", "same_inchikey14") if c in df.columns]
    tanimoto = [c for c in df.columns if c.startswith("tanimoto")]
    return df[[c for c in ("spectrum_idx", "bgc_id", "bgc_compound") if c in df.columns] + info + tanimoto]
# src/mibig_finder/services.py

def read_queries(path: Path) -> pd.DataFrame:
    """``query_id`` and ``smiles`` from one SMILES per line, or a CSV/TSV with an ID and a ``smiles`` column.

    Without IDs, queries are numbered 1, 2, ...
    """
    lines = [line.strip() for line in path.read_text(encoding="utf-8-sig").splitlines()]
    lines = [line for line in lines if line and not line.startswith("#")]
    if not lines:
        return pd.DataFrame({"query_id": pd.Series(dtype=str), "smiles": pd.Series(dtype=str)})
    sep = "\t" if "\t" in lines[0] else "," if "," in lines[0] else None
    rows = [[cell.strip() for cell in line.split(sep)] if sep else [line] for line in lines]
    header = [cell.lower() for cell in rows[0]]
    if "smiles" in header:
        rows = rows[1:]
        smiles_col = header.index("smiles")
        id_col = next((i for i in range(len(header)) if i != smiles_col), None)
    else:
        smiles_col, id_col = (1, 0) if len(rows[0]) >= 2 else (0, None)
    return pd.DataFrame({
        "query_id": [r[id_col] for r in rows] if id_col is not None else [str(n) for n in range(1, len(rows) + 1)],
        "smiles": [r[smiles_col] if len(r) > smiles_col else "" for r in rows],
    })


def _maybe_write(df: pd.DataFrame, out_dir: Path | None, name: str) -> None:
    if out_dir is None:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / f"{name}.csv", index=False)
    df.to_parquet(out_dir / f"{name}.parquet", index=False)