"""BiG-SCAPE distance between expected and predicted BGCs, for PoDP queries without a correct hit.

Run after plot_podp_scores.py, in an environment with BiG-SCAPE 2:
    /path/to/envs/bigscape/bin/python bigscape_misses.py

Uses the Finder's BiG-SCAPE scoring (mibigxfinder/bgc.py: glocal, mix weights).
Per query: distance from the expected BGC to the CLOSEST predicted BGC.
Baseline: the same minimum over equally many random library BGCs (1000 draws).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parents[1]))          # the repo, for mibigxfinder.bgc
from mibigxfinder import bgc

GBK_DIR = ROOT / "libraries" / "mibig_antismash_4.0" / "mibig_antismash_4.0_gbk_as8b1"   # antiSMASH-processed, as BiG-SCAPE needs
PFAM = Path.home() / "miniconda3" / "envs" / "bigscape" / "nplinker_lib" / "Pfam-A.hmm"
LINKS_TSV = ROOT / "libraries" / "Data" / "mibig_casmi_tanimoto0.5.tsv"
OUT = HERE / "podp_out"
DOMAINS = OUT / "mibig_domains.pkl"           # cache of the Pfam annotation
CORES, SEED, DRAWS = 8, 42, 1000


def main():
    miss = pd.read_csv(OUT / "podp_nearest_predictions.tsv", sep="\t")
    library = sorted(set(pd.read_csv(LINKS_TSV, sep="\t")["bgc_id"]))
    needed = sorted(set(library) | set(miss["expected_bgc"]))
    have = [b for b in needed if (GBK_DIR / f"{b}.gbk").exists()]
    print(f"{len(needed)} BGCs needed, {len(needed) - len(have)} without a .gbk: {sorted(set(needed) - set(have))[:10]}")

    if DOMAINS.exists():
        table = pd.read_pickle(DOMAINS)
    else:
        parts = []
        for i in range(0, len(have), 100):
            files = [GBK_DIR / f"{b}.gbk" for b in have[i:i + 100]]
            parts.append(bgc.annotate(files, PFAM, mibig=True, cores=CORES))
            print(f"annotated {min(i + 100, len(have))}/{len(have)}", flush=True)
        table = pd.concat(parts, ignore_index=True)
        table.to_pickle(DOMAINS)

    expected = sorted(set(miss["expected_bgc"]) & set(have))
    print(f"scoring {len(expected)} expected BGCs against {len(have)} BGCs ...", flush=True)
    scores = bgc.score(table[table["bgc_id"].isin(expected)], table)
    dist = {q: d.set_index("reference_id")["distance"] for q, d in scores.groupby("query_id")}

    rng = np.random.default_rng(SEED)
    rows, pairs = [], []
    for r in miss.itertuples():
        predicted = [b for b in r.predicted_bgcs.split(",") if b in have]
        group = ("expected among nearest (below threshold)" if r.expected_among_closest
                 else "wrong hit (>=0.7)" if r.closest_tanimoto >= 0.7 else "no hit, nearest neighbour")
        row = {"query_id": r.query_id, "expected_bgc": r.expected_bgc, "group": group,
               "closest_tanimoto": r.closest_tanimoto, "n_predicted": len(predicted)}
        if r.expected_bgc in dist and predicted:
            d = dist[r.expected_bgc]
            pool = d[[b for b in library if b in d.index and b != r.expected_bgc]].to_numpy()
            random_min = np.array([rng.choice(pool, len(predicted), replace=False).min() for _ in range(DRAWS)])
            best = d[predicted].min()
            row.update(closest_predicted=d[predicted].idxmin(), distance=best,
                       random_median=np.median(random_min),
                       p_random_as_close=(random_min <= best).mean())
            pairs += [{"query_id": r.query_id, "expected_bgc": r.expected_bgc, "predicted_bgc": b,
                       "distance": d[b]} for b in predicted]
        rows.append(row)

    result = pd.DataFrame(rows)
    result.to_csv(OUT / "podp_bigscape_per_query.tsv", sep="\t", index=False)
    pd.DataFrame(pairs).to_csv(OUT / "podp_bigscape_pairs.tsv", sep="\t", index=False)
    print(result.groupby("group")[["distance", "random_median"]].describe().T.to_string())
    for name, g in result.dropna(subset=["distance"]).groupby("group"):
        print(f"{name}: n={len(g)} | <0.3: {(g.distance < 0.3).sum()} | 0.3-0.7: {g.distance.between(0.3, 0.7, inclusive='left').sum()}"
              f" | >=0.7: {(g.distance >= 0.7).sum()} | closer than random (p<0.05): {(g.p_random_as_close < 0.05).sum()}")


if __name__ == "__main__":
    main()
