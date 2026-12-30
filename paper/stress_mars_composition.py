"""Stress test: Mars ranked with composition (9 variables, main) against without it (7 variables). 23 Dec 2026.
    python paper/stress_mars_composition.py -> paper/results/stress_mars_composition.json
Reads the finished runs. Outputs per zone: rank correlation of the two maps, overlap of the best 1%, distance between the two best cells.
"""
import json, glob, math
import numpy as np
out = {}
for d7 in sorted(glob.glob("runs/mars_*_without_composition__all_variables")):   # folder names since 29 Dec 2026: the main run (9 variables) has no suffix
    d9 = d7.replace("_without_composition__", "__"); o9 = json.load(open(d9+"/output.json", encoding="utf-8")); o7 = json.load(open(d7+"/output.json", encoding="utf-8"))
    a = np.load(d9+"/rank_combined_nside1024.npy"); b = np.load(d7+"/rank_combined_nside1024.npy"); ok = np.isfinite(a) & np.isfinite(b); a, b = a[ok].astype(float), b[ok].astype(float)
    s9, s7 = o9["sites"][0], o7["sites"][0]
    la1, lo1, la2, lo2 = map(math.radians, (s9["lat"], s9["lon"], s7["lat"], s7["lon"]))
    km = 2*6371*math.asin(math.sqrt(math.sin((la2-la1)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo2-lo1)/2)**2))
    P = __import__("sys").modules.get("x")
    out[o9["run"]["target"]["name"]] = dict(rank_correlation=round(float(np.corrcoef(a, b)[0, 1]), 3),
        jaccard_best_1=round(float(((a < .01) & (b < .01)).sum()/((a < .01) | (b < .01)).sum()), 3), jaccard_best_10=round(float(((a < .1) & (b < .1)).sum()/((a < .1) | (b < .1)).sum()), 3),
        best_cell_distance_km=round(km), di_best_9=s9["di_combined"], di_best_7=s7["di_combined"], composition_di_at_best=s9["di_group"]["composition"])
    print(o9["run"]["target"]["name"], out[o9["run"]["target"]["name"]])
c = [v["rank_correlation"] for v in out.values()]; j = [v["jaccard_best_1"] for v in out.values()]
out["_summary"] = dict(rank_correlation_median=float(np.median(c)), rank_correlation_min=min(c), jaccard_best_1_median=float(np.median(j)), jaccard_best_1_min=min(j))
json.dump(out, open("paper/results/stress_mars_composition.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False); print(out["_summary"])
