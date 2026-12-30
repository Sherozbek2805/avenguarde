"""Usage: python paper/group_share_check.py  ->  paper/results/group_share_check.json

Check inspired by Uktamov (2026, Tashkent heat-risk preprint), 15 Dec 2026. That index uses
"equal weights", yet one component carried 63% of the index's variance. Same question for our
engine: in each target's primary construction, all_variables system, how much of each Earth cell's squared whitened distance to the
target comes from each group (terrain / thermal / composition)? Distance to the target's mean
whitened vector is used (the engine's mean-distance ranking matches the centroid ranking at
Jaccard 0.91-1.00, entry 18). Reported for all Earth cells (median share) and for the best 1%
of Earth cells by that distance. Also the share each group would have if every dimension counted
the same (= its number of dimensions / total)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
res = {}
for system in ("all_variables", "earth_reachable_only"):
  res[system] = {}
  for body in ("moon", "mars"):
    P = Pairing(body); res[system][body] = {}
    for t, tgt in P.targets.items():
        info, parent = P.ranking(t, tgt["primary_construction"], system); parent = info["ranking_set"]
        c = P.cal(parent); VE = P.earth_vectors(parent)
        VT, _ = P.body_vectors(c, np.asarray(tgt["healpix_pixels"], dtype=np.int64)); m = VT.mean(0)
        D2 = (VE - m) ** 2; tot = D2.sum(1); best = tot <= np.quantile(tot, 0.01)
        out = {}
        for g, r in c["groups"].items():
            s = D2[:, r["a"]:r["b"]].sum(1) / tot
            out[g] = dict(dims=r["b"] - r["a"], equal_dim_share=round((r["b"] - r["a"]) / len(c["dims"]), 2),
                          median_share_all=round(float(np.median(s)), 2), median_share_best1pct=round(float(np.median(s[best])), 2))
        res[system][body][t] = dict(set=parent, groups=out); print(system, body, t, parent, {g: (v["equal_dim_share"], v["median_share_all"], v["median_share_best1pct"]) for g, v in out.items()}, flush=True)
json.dump(res, open(os.path.join(HERE, "results", "group_share_check.json"), "w"), indent=1); print("saved")
