"""Histogram of SMILES similarity for queries with and without a correct prediction.

Reads the outputs of run_podp.py (run that first).
    python plot_podp_scores.py [out_dir]     # default out_dir: ./podp_out

One score per query, all 108 queries:
  correct     : best Tanimoto among the hits that returned the PoDP BGC
  not correct : Tanimoto of the closest library compound, WITHOUT the 0.7 threshold
For the 'not correct' queries the BGCs of that closest compound are written to
podp_nearest_predictions.tsv (the input for the BiG-SCAPE comparison).
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from mibigxfinder import chem

HERE = Path(__file__).resolve().parent
LINKS_TSV = HERE.parents[2] / "libraries" / "Data" / "mibig_casmi_tanimoto0.5.tsv"   # as in run_podp.py
out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "podp_out"

truth = pd.read_csv(out / "podp_comparison.tsv", sep="\t")
hits = pd.read_csv(out / "structure_csv" / "structure_matches.csv")
hits = hits.merge(truth[["query_id", "MIBiG"]], on="query_id")
correct = hits[hits["bgc_match"] == hits["MIBiG"]].groupby("query_id")["best_tanimoto"].max()

# closest library compound for every query without a correct prediction
links = pd.read_csv(LINKS_TSV, sep="\t")
bgcs_of = links.groupby("spectrum_smiles")["bgc_id"].agg(set).to_dict()
lib_fps = {s: chem.compute_fp(s, "morgan") for s in bgcs_of}
lib_fps = {s: fp for s, fp in lib_fps.items() if fp is not None}

rows = []
for r in truth[~truth["query_id"].isin(correct.index)].itertuples():
    q = chem.compute_fp(chem.canonical_smiles(r.SMILES), "morgan")
    sims = {s: chem.tanimoto(q, fp) for s, fp in lib_fps.items()}
    best = max(sims.values())
    predicted = set().union(*(bgcs_of[s] for s, v in sims.items() if v >= best - 1e-9))
    rows.append({"query_id": r.query_id, "expected_bgc": r.MIBiG,
                 "expected_in_library": r.MIBiG in set(links["bgc_id"]),
                 "closest_tanimoto": best, "expected_among_closest": r.MIBiG in predicted,
                 "predicted_bgcs": ",".join(sorted(predicted))})
wrong = pd.DataFrame(rows)
wrong.to_csv(out / "podp_nearest_predictions.tsv", sep="\t", index=False)

# bins of 0.1; exactly 1.0 gets its own bar
labels = ["<0.2", "0.2-0.3", "0.3-0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", "0.7-0.8", "0.8-0.9", "0.9-<1.0", "1.0"]
edges = [0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1 - 1e-9, 1.01]
n_correct = np.histogram(correct, bins=edges)[0]
n_wrong = np.histogram(wrong["closest_tanimoto"], bins=edges)[0]

x = np.arange(len(labels))
fig, ax = plt.subplots(figsize=(10, 4.5))
for offset, counts, name, color in [(-0.2, n_correct, f"correct ({len(correct)})", "#2a6fdb"),
                                    (0.2, n_wrong, f"not correct ({len(wrong)})", "#e07b24")]:
    bars = ax.bar(x + offset, counts, width=0.4, label=name, color=color)
    ax.bar_label(bars, labels=[str(c) if c else "" for c in counts])
ax.axvline(5.5, color="grey", linestyle="--", linewidth=1)
ax.text(5.55, ax.get_ylim()[1] * 0.9, "search threshold 0.7", color="grey")
ax.set_xticks(x, labels)
ax.set_xlabel("Tanimoto similarity (PoDP SMILES vs library SMILES)")
ax.set_ylabel("Number of queries")
ax.set_title("Best similarity score per query")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(out / "podp_score_histogram.png", dpi=200)

print(pd.DataFrame({"score": labels, "correct": n_correct, "not_correct": n_wrong}).to_string(index=False))
print("\nnot correct:", len(wrong), "| expected BGC in library:", int(wrong.expected_in_library.sum()),
      "| expected among the closest compound's BGCs:", int(wrong.expected_among_closest.sum()))
pairs = {(r.expected_bgc, p) for r in wrong.itertuples() for p in r.predicted_bgcs.split(",") if p != r.expected_bgc}
print("distinct expected-predicted pairs:", len(pairs), "| distinct BGCs:", len({b for p in pairs for b in p}))
print("predicted BGCs per query: median", wrong.predicted_bgcs.str.split(",").str.len().median())
