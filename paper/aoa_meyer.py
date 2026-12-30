"""Usage: python paper/aoa_meyer.py  ->  paper/results/aoa_meyer.json

Literature entry 17 check (Meyer & Pebesma 2021), 15 Dec 2026. Their 'area of applicability'
(AOA), applied with the TARGET'S CELLS as the 'training data' and Earth cells as 'new locations',
in the engine's own whitened space (no importance weights: B35 removed weights):
  DI_meyer(Earth cell) = distance to the NEAREST target cell / mean pairwise distance between target cells
  threshold            = outlier-removed maximum DI of the target cells, each measured to the nearest
                         target cell in ANOTHER fold (upper whisker: Q3 + 1.5 IQR); folds = leave-one-out,
                         and 5 spatial blocks (contiguous NESTED pixel ranges), as they advise for clustered data
  inside the AOA       = Earth cells with DI_meyer <= threshold
Also: how far the engine's ranking (MEAN distance to all target cells / Earth d_bar) agrees with a
ranking by Meyer's NEAREST distance (Spearman on 200,000 Earth cells, top-1% overlap)."""
import os, sys, json, numpy as np
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing, mean_dist, mean_pairwise, rank_of
from analyses import EarthGeo

def whisker_max(x):
    q1, q3 = np.percentile(x, [25, 75]); w = q3 + 1.5 * (q3 - q1)
    return float(x[x <= w].max())

def fold_nn(V, folds):
    out = np.empty(len(V))
    for f in np.unique(folds):
        a, b = folds == f, folds != f
        out[a] = cKDTree(V[b]).query(V[a])[0]
    return out

def aoa(VT, VE, folds_spatial):
    dbar = mean_pairwise(VT)
    thr_loo = whisker_max(cKDTree(VT).query(VT, k=2)[0][:, 1] / dbar)
    thr_sp = whisker_max(fold_nn(VT, folds_spatial) / dbar) if folds_spatial is not None else None
    tree = cKDTree(VT); nn = np.empty(len(VE))
    for i in range(0, len(VE), 1_000_000):
        nn[i:i + 1_000_000] = tree.query(VE[i:i + 1_000_000])[0]
    di = nn / dbar
    r = dict(target_cells=len(VT), thr_loo=round(thr_loo, 3), thr_spatial=None if thr_sp is None else round(thr_sp, 3),
             best_di=round(float(di.min()), 3), median_earth_di=round(float(np.median(di)), 2),
             inside_loo=int((di <= thr_loo).sum()), inside_spatial=None if thr_sp is None else int((di <= thr_sp).sum()))
    return r, di

def spearman(a, b):
    return float(np.corrcoef(np.argsort(np.argsort(a)), np.argsort(np.argsort(b)))[0, 1])

rng = np.random.default_rng(20261215); res = {}
for body in ("mars", "moon"):
    P = Pairing(body); G = EarthGeo(P)
    samp = np.sort(rng.choice(P.n, 200_000, replace=False))
    for t, tgt in P.targets.items():
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); VE = P.earth_vectors(parent)
        pix = np.sort(np.asarray(tgt["healpix_pixels"], dtype=np.int64))
        X = P.Bd[c["rows"]][:, pix].T; ok = np.isfinite(X).all(1); pix = pix[ok]
        Vp = P.whiten(c, X[ok]).astype(np.float64)
        Vr = np.round(Vp, 6); VT, first = np.unique(Vr, axis=0, return_index=True)
        folds = (np.arange(len(pix)) * 5 // len(pix))[first] if len(VT) >= 10 else None
        r, di = aoa(VT, VE, folds)
        j = int(np.argmin(di)); r.update(best_lat=round(float(G.lat[j]), 2), best_lon=round(float(G.lon[j]), 2))
        ours = mean_dist(VE[samp], VT.astype(np.float32))
        r["spearman_engine_vs_nearest"] = round(spearman(ours, di[samp]), 3)
        A, B = ours <= np.quantile(ours, 0.01), di[samp] <= np.quantile(di[samp], 0.01)
        r["top1pct_jaccard"] = round(float((A & B).sum() / (A | B).sum()), 3)
        res[f"{body}:{t}"] = r
        print(f"{body:4s} {t:28s} cells {r['target_cells']:4d} | thr LOO {r['thr_loo']} spatial {r['thr_spatial']} | best Earth DI {r['best_di']} at {r['best_lat']},{r['best_lon']} | median {r['median_earth_di']} | inside LOO {r['inside_loo']} spatial {r['inside_spatial']} | rho {r['spearman_engine_vs_nearest']} J {r['top1pct_jaccard']}", flush=True)
    if body == "mars":
        def km(la, lo, a, b):
            p1, l1, p2, l2 = map(np.radians, (la, lo, a, b))
            return 6371 * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(l1 - l2), -1, 1))
        dk = km(G.lat, G.lon, -24.08, -70.0)
        for rad in (25, 8.5):
            inn = np.where(dk <= rad)[0]
            VT = np.unique(np.round(VE[inn].astype(np.float64), 6), axis=0)
            folds = (np.arange(len(VT)) * 5 // len(VT)) if len(VT) >= 10 else None
            r, di = aoa(VT, VE[dk > 60], folds)
            res[f"control:Yungay {rad} km"] = r
            print(f"CONTROL Yungay {rad} km: cells {r['target_cells']} thr LOO {r['thr_loo']} spatial {r['thr_spatial']} | best elsewhere {r['best_di']} | inside LOO {r['inside_loo']} spatial {r['inside_spatial']}", flush=True)
    del P
json.dump(res, open(os.path.join(HERE, "results", "aoa_meyer.json"), "w"), indent=1); print("saved")
