"""Usage: python paper/b44_compare.py  ->  paper/results/b44_compare.json

VARIABLES.md B44 (15 Dec 2026): the Moon's temp_level changed from the (max+min)/2 midpoint to the
true time-average. Old vs new ranking of every Earth cell, for the 9 Moon targets, both systems.
OLD = the phase-4 arrays saved in cube/_work/before_B44/phase4 (min-max positions and Earth centre);
NEW = cube/phase4. Whitening matrices are identical (checked), so only positions and centre differ.
Reported: Spearman of the full ranking, Jaccard of the best 1% of Earth cells, and the change in
the thermal group's share of the squared distance (as in paper/group_share_check.py)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing, mean_dist
from scipy.stats import spearmanr
OLD = os.path.join(ROOT, "cube", "_work", "before_B44", "phase4")
def top(x, q=0.01): return set(np.where(x <= np.quantile(x, q))[0].tolist())
def jac(a, b): return len(a & b) / len(a | b)
Pn = Pairing("moon"); Po = Pairing("moon")
Po.E = np.load(os.path.join(OLD, "minmax_earth_moon.npy")); Po.Bd = np.load(os.path.join(OLD, "minmax_moon.npy"))
res = {}
for t, tgt in Pn.targets.items():
    res[t] = {}
    for system in ("all_variables", "earth_reachable_only"):
        info, _ = Pn.ranking(t, tgt["primary_construction"], system); sid = info["ranking_set"]
        out = {}
        for tag, P in (("new", Pn), ("old", Po)):
            c = P.cal(sid)
            if tag == "old":
                mu, sd = np.load(os.path.join(OLD, f"center_{sid}.npy")); c = dict(c, mean=mu, sd=sd); P._cal[sid] = c; P._VE.pop(sid, None)
            VE = P.earth_vectors(sid); VT, _ = P.body_vectors(c, np.asarray(tgt["healpix_pixels"], dtype=np.int64))
            d = mean_dist(VE, VT.astype(np.float32))
            m = VT.mean(0); D2 = (VE - m) ** 2; tot = D2.sum(1)
            th = c["groups"].get("thermal")
            out[tag] = dict(d=d, thermal_share=None if th is None else float(np.median(D2[:, th["a"]:th["b"]].sum(1) / tot)))
        r = dict(spearman=round(float(spearmanr(out["old"]["d"], out["new"]["d"]).correlation), 4),
                 jaccard_top1pct=round(jac(top(out["old"]["d"]), top(out["new"]["d"])), 3),
                 thermal_share_old=None if out["old"]["thermal_share"] is None else round(out["old"]["thermal_share"], 3),
                 thermal_share_new=None if out["new"]["thermal_share"] is None else round(out["new"]["thermal_share"], 3))
        res[t][system] = r; print(t, system, r, flush=True)
json.dump(res, open(os.path.join(HERE, "results", "b44_compare.json"), "w"), indent=1); print("saved")
