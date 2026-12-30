"""Usage: python paper/degraded_query.py  ->  paper/results/degraded_query.json

Literature entry 19 check (Wang 2003, Shazam), 15 Dec 2026. Shazam still finds the right song when
most of the sample is lost (only 1-2% of fingerprints survive) or buried in noise. Here: does the
engine still find the SAME best Earth places when the target ('the query') is degraded?
  cells_50 / cells_10   keep a random 50% / 10% of the target's cells (at least 3), 5 repeats
  noise_0.1 / noise_0.3 add random error of 0.1 / 0.3 Earth standard deviations to every target
                        value (before whitening), 5 repeats
  drop_<variable>       leave one variable out (whitening rebuilt for its group, Earth correlation,
                        eigenvalue floor 0.10 as the engine)
Score = mean distance to all target cells, as the engine. Measured on 300,000 random Earth cells:
overlap (Jaccard) of the best 1% with the undegraded ranking. 'rebuild_check' = the rebuilt
whitening with no variable dropped (must be ~1.0)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing, mean_dist

def whiten_blocks(ZE, groups, keep):
    """block-diagonal whitening of the kept columns, per group, floor 0.10 (as the engine)."""
    W = np.zeros((len(keep), len(keep))); pos = {k: i for i, k in enumerate(keep)}
    for a, b in groups:
        cols = [j for j in range(a, b) if j in pos]
        if not cols: continue
        idx = [pos[j] for j in cols]
        C = np.atleast_2d(np.corrcoef(ZE[:, cols].T)); lam, V = np.linalg.eigh(C)
        W[np.ix_(idx, idx)] = (V / np.sqrt(np.maximum(lam, 0.10))) @ V.T
    return W

def top(x):
    return x <= np.quantile(x, 0.01)

def jac(a, b):
    return round(float((a & b).sum() / (a | b).sum()), 3)

rng = np.random.default_rng(20261215); res = {}
for body in ("mars", "moon"):
    P = Pairing(body)
    samp = np.sort(rng.choice(P.n, 300_000, replace=False))
    for t, tgt in P.targets.items():
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]; c = P.cal(parent)
        groups = [(v["a"], v["b"]) for v in c["groups"].values()]; D = len(c["dims"])
        ZE = (P.E[c["rows"]][:, samp].T.astype(np.float64) - c["mean"]) / c["sd"]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        X = P.Bd[c["rows"]][:, pix].T.astype(np.float64); X = X[np.isfinite(X).all(1)]
        ZT = np.unique(np.round((X - c["mean"]) / c["sd"], 9), axis=0)
        def score(zt, keep=None, W=None):
            keep = list(range(D)) if keep is None else keep
            W = c["W"] if W is None else W
            return mean_dist((ZE[:, keep] @ W).astype(np.float32), (zt[:, keep] @ W).astype(np.float32))
        base = top(score(ZT)); r = {}
        r["rebuild_check"] = jac(base, top(score(ZT, W=whiten_blocks(ZE, groups, list(range(D))))))
        for share in (0.5, 0.1):
            k = max(3, int(round(share * len(ZT))))
            r[f"cells_{int(share*100)}"] = float(np.mean([jac(base, top(score(ZT[rng.choice(len(ZT), k, replace=False)]))) for _ in range(5)]))
        for s in (0.1, 0.3):
            r[f"noise_{s}"] = float(np.mean([jac(base, top(score(ZT + rng.normal(0, s, ZT.shape)))) for _ in range(5)]))
        for j, d in enumerate(c["dims"]):
            keep = [i for i in range(D) if i != j]
            r[f"drop_{d}"] = jac(base, top(score(ZT, keep, whiten_blocks(ZE, groups, keep))))
        r = {k: round(v, 3) for k, v in r.items()}; r["cells"] = len(ZT)
        res[f"{body}:{t}"] = r
        drops = {k[5:]: v for k, v in r.items() if k.startswith("drop_")}
        print(f"{body} {t:28s} n={len(ZT):4d} rebuild {r['rebuild_check']} | cells50 {r['cells_50']} cells10 {r['cells_10']} | noise.1 {r['noise_0.1']} noise.3 {r['noise_0.3']} | drops min {min(drops.values())} ({min(drops, key=drops.get)}) median {np.median(list(drops.values())):.3f}", flush=True)
        print("    ", drops, flush=True)
    del P
json.dump(res, open(os.path.join(HERE, "results", "degraded_query.json"), "w"), indent=1); print("saved")
