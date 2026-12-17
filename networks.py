import contextlib
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["OMP_NUM_THREADS"] = "4"

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

from panda_upstream import compute_panda_cpu, normalize_network

out = Path("results")
data = pd.read_csv(out / "network_input.csv").set_index("gene")
samples = pd.read_csv(out / "matched_samples.csv")
motif_edges = pd.read_csv("motif.txt", sep="\t", names=["tf", "gene", "weight"])
ppi_edges = pd.read_csv("ppi.txt", sep="\t", names=["tf1", "tf2", "weight"])
motif_edges = motif_edges[motif_edges.gene.isin(data.index)]
motif = motif_edges.pivot_table(index="tf", columns="gene", values="weight", aggfunc="max",
                                fill_value=0).reindex(columns=data.index, fill_value=0)
tfs = motif.index
tf_index = {tf: idx for idx, tf in enumerate(tfs)}
ppi = np.eye(len(tfs))
for tf1, tf2, weight in ppi_edges.itertuples(index=False, name=None):
    if tf1 in tf_index and tf2 in tf_index and tf1 != tf2:
        a, b = tf_index[tf1], tf_index[tf2]
        ppi[a, b] = ppi[b, a] = max(ppi[a, b], weight)
w0 = normalize_network(motif.to_numpy(dtype=np.float32))
p0 = normalize_network(ppi.astype(np.float32))
expr = data[samples.sample_id].to_numpy(dtype=np.float32)
lum = np.flatnonzero(samples.PAM50 == "LumA")
bas = np.flatnonzero(samples.PAM50 == "Basal")


def fit(indices, log, label):
    print(f"Starting {label}", flush=True)
    r = np.corrcoef(expr[:, indices], dtype=np.float32)
    if not np.isfinite(r).all():
        raise ValueError(f"Nonfinite coexpression matrix in {label}")
    log.write(f"\n{label}\n")
    log.flush()
    with contextlib.redirect_stdout(log):
        model = compute_panda_cpu(normalize_network(r), p0, w0)
    log.flush()
    if not np.isfinite(model).all():
        raise ValueError(f"PANDA failed in {label}")
    print(f"Finished {label}", flush=True)
    return model


with (out / "panda_convergence.log").open("w") as log:
    lum_w = fit(lum, log, "Luminal A full")
    bas_w = fit(bas, log, "Basal-like full")
    np.savez_compressed(out / "panda_networks.npz", LumA=lum_w, Basal=bas_w, motif=motif.to_numpy(),
                        tfs=tfs.to_numpy(dtype=str), genes=data.index.to_numpy(dtype=str))
    delta = bas_w - lum_w
    full_score = np.abs(delta).mean(axis=1)
    full_rank = rankdata(-full_score)
    rng = np.random.default_rng(280)
    sample_size = int(0.8 * min(len(lum), len(bas)))
    rank_runs = []
    correlations = []
    for repeat in range(12):
        a = rng.choice(lum, sample_size, replace=False)
        b = rng.choice(bas, sample_size, replace=False)
        balanced = fit(b, log, f"Basal-like balanced {repeat + 1}") - fit(
            a, log, f"Luminal A balanced {repeat + 1}")
        ranks = rankdata(-np.abs(balanced).mean(axis=1))
        rank_runs.append(ranks)
        correlations.append(spearmanr(full_rank, ranks).statistic)
        pd.DataFrame(np.array(rank_runs).T, index=tfs).to_csv(out / "panda_balanced_ranks.csv")
        pd.DataFrame({"rho": correlations, "n_per_subtype": sample_size}).to_csv(
            out / "panda_balanced_agreement.csv", index=False)

ranks = np.asarray(rank_runs)
top_n = max(1, len(tfs) // 10)
summary = pd.DataFrame({
    "tf": tfs, "mean_abs_delta": full_score, "full_rank": full_rank,
    "median_rank": np.median(ranks, axis=0),
    "rank_q1": np.quantile(ranks, 0.25, axis=0), "rank_q3": np.quantile(ranks, 0.75, axis=0),
    "rank_min": ranks.min(axis=0), "rank_max": ranks.max(axis=0),
    "top_decile_fraction": (ranks <= top_n).mean(axis=0),
}).sort_values("full_rank")
summary.to_csv(out / "panda_tf_ranks.csv", index=False)
pd.DataFrame(delta, index=tfs, columns=data.symbol).to_csv(out / "panda_signed_deltas.csv")
