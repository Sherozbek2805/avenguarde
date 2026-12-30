"""Usage: python paper/sigma_mahony.py  ->  paper/results/sigma_mahony.json

Literature entry 16 check (Mahony et al. 2017), 15 Dec 2026. Mahony's exact recipe for sigma
dissimilarity, with the TARGET'S OWN CELLS in the role of interannual variability (ICV):
  1. express every variable as a z-score of the target's cells (mean, sd of the target)
  2. PCA of the target's z-scores; DROP components with variance < 0.01 (Mahony's truncation)
  3. Mahalanobis distance = standardised Euclidean distance in the kept components
  4. sigma = the chi percentile of that distance with M (kept) degrees of freedom, as a z-score
Variables with zero spread inside the target cannot be scaled (Mahony's ICV is never zero);
they are left out and counted. Compare paper/sigma_dissimilarity.py (entry 15): full covariance
+ small ridge, which could not run on 8 of 9 Moon regions."""
import os, sys, json, numpy as np
from scipy.stats import chi
from scipy.special import ndtri_exp
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing
from analyses import EarthGeo

def sigma(md, M):
    return -ndtri_exp(chi.logsf(md, M) - np.log(2.0))

def mahony(T, E, Eown=None):
    m, s = T.mean(0), T.std(0, ddof=1)
    use = s > 1e-9
    Z = (T[:, use] - m[use]) / s[use]
    lam, V = np.linalg.eigh(np.cov(Z.T))
    keep = lam >= 0.01
    V, lam = V[:, keep], lam[keep]; M = int(keep.sum())
    out = dict(cells=len(T), variables_used=int(use.sum()), variables_constant=int((~use).sum()), components_kept=M)
    best, n2, n4, arg = np.inf, 0, 0, -1
    for i in range(0, E.shape[0], 500_000):
        X = ((E[i:i + 500_000][:, use] - m[use]) / s[use]) @ V / np.sqrt(lam)
        sg = sigma(np.sqrt((X * X).sum(1)), M)
        j = int(np.argmin(sg))
        if sg[j] < best: best, arg = float(sg[j]), i + j
        n2 += int((sg <= 2).sum()); n4 += int((sg <= 4).sum())
    own = sigma(np.sqrt(((Z @ V / np.sqrt(lam)) ** 2).sum(1)), M)
    out.update(best_sigma=round(best, 2) if np.isfinite(best) else "inf", earth_cells_le2=n2, earth_cells_le4=n4,
               own_cells_median_sigma=round(float(np.median(own)), 2), arg=arg)
    return out

res = {}
for body in ("mars", "moon"):
    P = Pairing(body); G = EarthGeo(P)
    for t, tgt in P.targets.items():
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        rows = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        X = P.Bd[rows][:, pix].T.astype(np.float64); X = X[np.isfinite(X).all(1)]
        T = np.unique(np.round(X, 9), axis=0)
        E = P.E[rows].T
        r = mahony(T, E); r["best_lat"], r["best_lon"] = round(float(G.lat[r["arg"]]), 2), round(float(G.lon[r["arg"]]), 2); del r["arg"]
        res[f"{body}:{t}"] = r
        print(f"{body:4s} {t:30s} cells {r['cells']:4d} vars {r['variables_used']:2d} (+{r['variables_constant']} constant) PCs {r['components_kept']:2d} | own median {r['own_cells_median_sigma']}s | best Earth {r['best_sigma']}s at {r['best_lat']},{r['best_lon']} | <=2s {r['earth_cells_le2']} <=4s {r['earth_cells_le4']}", flush=True)
    if body == "mars":
        rows = [P.names.index(d) for d in P.parents[P.ranking(list(P.targets)[0], P.targets[list(P.targets)[0]]["primary_construction"], "all_variables")[1]]["dimensions"]]
        E = P.E[rows].T
        def km(la, lo, a, b):
            p1, l1, p2, l2 = map(np.radians, (la, lo, a, b))
            return 6371 * np.arccos(np.clip(np.sin(p1) * np.sin(p2) + np.cos(p1) * np.cos(p2) * np.cos(l1 - l2), -1, 1))
        for name, (a, b), rad in (("Yungay 25 km", (-24.08, -70.0), 25), ("Yungay 8.5 km (Moon-region size)", (-24.08, -70.0), 8.5)):
            dk = km(G.lat, G.lon, a, b)
            r = mahony(E[dk <= rad].astype(np.float64), E[dk > 60]); r.pop("arg")
            res[f"control:{name}"] = r
            print(f"CONTROL {name}: cells {r['cells']} PCs {r['components_kept']} best elsewhere {r['best_sigma']}s  <=2s {r['earth_cells_le2']} <=4s {r['earth_cells_le4']}", flush=True)
    del P
json.dump(res, open(os.path.join(HERE, "results", "sigma_mahony.json"), "w"), indent=1); print("saved")
