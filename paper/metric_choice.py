"""Usage: python paper/metric_choice.py  ->  paper/results/metric_choice.json

Literature entry 18 check (Grenier et al. 2013), 15 Dec 2026. Grenier compared six dissimilarity
metrics. Here, four ways of measuring how far ONE Earth cell is from a target's cells, all in the
engine's whitened space, ranked over every Earth cell:
  mean      the engine: mean distance to all target cells. For one candidate cell this gives the
            same ORDER as the energy distance (Szekely), the 'all interpoint distances' family
            that Grenier's best metric (Zech-Aslan) belongs to
  centroid  distance to the target's average cell (Grenier's D_SED: means only)
  zae       mean of ln(distance) to all target cells (Zech-Aslan's weight function R = -ln d;
            their statistic falls as this mean falls)
  nearest   distance to the nearest target cell (the nearest-neighbour family; Meyer's DI)
Reported, like Grenier: best-1% overlap (Jaccard) between metrics, each metric's
'representativeness' (mean overlap with the other three), and 'balance': in each metric's best 1%,
the average WORST group percentile (terrain / thermal / composition, each ranked alone);
lower = the best places are good in every group, not one group compensating for another.
For scale, as Grenier compared metric choice with simulation choice: best-1% overlap between
the engine's two ranking systems (all_variables vs earth_reachable_only)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing, mean_dist, rank_of

def metrics(VE, VT, chunk=20_000):
    VT = VT.astype(np.float64); c = VT.mean(0); T = (VT - c).astype(np.float32); t2 = (T * T).sum(1)
    n = len(VE); zae = np.empty(n); near = np.empty(n); cen = np.empty(n)
    for i in range(0, n, chunk):
        A = VE[i:i + chunk].astype(np.float64) - c
        cen[i:i + chunk] = np.sqrt((A * A).sum(1))
        A = A.astype(np.float32)
        d2 = np.maximum((A * A).sum(1)[:, None] + t2[None, :] - 2 * A @ T.T, 1e-12)
        d = np.sqrt(d2, dtype=np.float32)
        zae[i:i + chunk] = np.log(d).mean(1); near[i:i + chunk] = d.min(1)
    return dict(mean=mean_dist(VE, VT.astype(np.float32)), centroid=cen, zae=zae, nearest=near)

def top(x, q=0.01):
    return x <= np.quantile(x, q)

def jac(a, b):
    return float((a & b).sum() / (a | b).sum())

res = {}
for body in ("mars", "moon"):
    P = Pairing(body)
    for t, tgt in P.targets.items():
        cons = tgt["primary_construction"]
        parent = P.ranking(t, cons, "all_variables")[1]; c = P.cal(parent); VE = P.earth_vectors(parent)
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        VT, _ = P.body_vectors(c, pix)
        M = metrics(VE, VT); T = {k: top(v) for k, v in M.items()}
        names = list(M); J = {f"{a}~{b}": round(jac(T[a], T[b]), 3) for i, a in enumerate(names) for b in names[i + 1:]}
        rep = {a: round(float(np.mean([jac(T[a], T[b]) for b in names if b != a])), 3) for a in names}
        gp = np.stack([rank_of(mean_dist(np.ascontiguousarray(VE[:, v["a"]:v["b"]]), np.ascontiguousarray(VT[:, v["a"]:v["b"]]))) * 100
                       for v in c["groups"].values()])
        worst = gp.max(0)
        bal = {a: round(float(worst[T[a]].mean()), 1) for a in names}
        p2 = P.ranking(t, cons, "earth_reachable_only")[0]["ranking_set"]
        if p2 != parent:
            c2 = P.cal(p2); VT2, _ = P.body_vectors(c2, pix)
            sysj = round(jac(T["mean"], top(mean_dist(P.earth_vectors(p2), VT2))), 3)
            P._VE.pop(p2, None)
        else:
            sysj = None
        res[f"{body}:{t}"] = dict(jaccard=J, representativeness=rep, worst_group_pct_in_best1=bal, systems_jaccard=sysj)
        print(f"{body} {t:28s} J {J} | rep {rep} | worst-group pct {bal} | all_vs_reachable {sysj}", flush=True)
    del P
json.dump(res, open(os.path.join(HERE, "results", "metric_choice.json"), "w"), indent=1); print("saved")
