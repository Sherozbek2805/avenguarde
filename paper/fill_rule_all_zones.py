"""Does the fill rule for composition matter? All 47 proposed Mars zones (30 Dec 2026).
    python paper/fill_rule_all_zones.py   -> paper/results/fill_rule_all_zones.json
Our model ranks a zone on all its cells; cells without composition take the median composition of the zone's cells that have it.
Here each zone is searched a second time on only the cells that have their own composition, and the two rank maps are compared.
The six preset zones were compared the same way before (paper/fill_rule_compare.py, real engine runs).
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import target_sample as TS, all_zones as AZ  # noqa: E402
from pipeline import cp, gpu_guard, ROOT  # noqa: E402

if __name__ == "__main__":
    S = TS.Sampler("mars"); rows = []; REST = float(os.environ.get("ZONE_REST", 2.0))
    for z in AZ.zones():
        pix = AZ.disc(float(z["lat_N"]), float(z["lon_E_0_360"])); own = pix[S.comp_ok[pix] & S.rest_ok[pix]]; gpu_guard.wait_cool()
        o1, r1, t1 = S.search(pix); row = dict(name=z["name"], cells=int(pix.size), own=int(own.size))
        res = S.search(own) if own.size >= 3 else None
        if res is not None:
            o2, r2, t2 = res; a = r1.astype(cp.float64); b = r2.astype(cp.float64)
            row.update(r=round(float(((a - a.mean()) * (b - b.mean())).mean() / (a.std() * b.std())), 5), same_best=bool(o1["best"] == o2["best"]), best1_overlap=round(float((t1 & t2).sum() / (t1 | t2).sum()), 3),
                       di_best=[round(float(o1["di"][0]), 3), round(float(o2["di"][0]), 3)])
            del r2, t2, a, b
        rows.append(row); print(row, flush=True); del r1, t1; time.sleep(REST)
    ok = [r for r in rows if "r" in r]
    J = dict(what="rank map with the fill rule (all cells of the zone) against the rank map from only the cells with their own composition", zones=len(rows), compared=len(ok),
             r_min=min(r["r"] for r in ok), r_median=float(np.median([r["r"] for r in ok])), same_best=sum(r["same_best"] for r in ok), best1_overlap_min=min(r["best1_overlap"] for r in ok),
             best1_overlap_median=float(np.median([r["best1_overlap"] for r in ok])), rows=rows)
    json.dump(J, open(os.path.join(ROOT, "paper", "results", "fill_rule_all_zones.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print({k: v for k, v in J.items() if k != "rows"}, "hottest", gpu_guard.stats.get("hottest"))
