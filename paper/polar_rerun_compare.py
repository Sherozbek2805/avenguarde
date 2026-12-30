"""Old against new search results after the polar terrain rebuild (27 Dec 2026).
    python paper/polar_rerun_compare.py [moon|mars ...]  ->  paper/results/polar_rerun_compare.json
Old runs: cube/_work/before_polar_terrain/runs. For each target of the main system: rank correlation over all ranked cells,
overlap (Jaccard) of the best 1% and best 5%, distance between the old and the new best cell, and the best DI."""
import glob, json, os, sys
import numpy as np
from scipy.stats import spearmanr
OLD = "cube/_work/before_polar_terrain/runs/"; J = {}
def gc(a, b):
    la1, lo1, la2, lo2 = map(np.radians, (a["lat"], a["lon"], b["lat"], b["lon"])); return float(6371*np.arccos(np.clip(np.sin(la1)*np.sin(la2)+np.cos(la1)*np.cos(la2)*np.cos(lo1-lo2), -1, 1)))
bodies = sys.argv[1:] or ["moon", "mars"]
for d in sorted(glob.glob("runs/*__all_variables")):
    k = os.path.basename(d); b = k.split("_")[0]
    if "_without_composition__" in k or "_all_dimensions__" in k: continue
    if b == "mars": k = k.replace("__", "_all_dimensions__")   # the Mars main run (9 variables) had this suffix until 29 Dec 2026; the old copies and the result keys keep it
    if b not in bodies or not os.path.exists(OLD+k+"/output.json") or not os.path.exists(d+"/output.json"): continue
    n = np.load(d+"/rank_combined_nside1024.npy"); o = np.load(OLD+k+"/rank_combined_nside1024.npy"); g = np.isfinite(n) & np.isfinite(o)
    sn = json.load(open(d+"/output.json", encoding="utf-8"))["sites"]; so = json.load(open(OLD+k+"/output.json", encoding="utf-8"))["sites"]
    jac = lambda c: float(((n[g] < c) & (o[g] < c)).sum()/((n[g] < c) | (o[g] < c)).sum())
    J[k] = dict(cells_new=int(np.isfinite(n).sum()), cells_old=int(np.isfinite(o).sum()), rank_correlation=round(float(spearmanr(n[g][::7], o[g][::7])[0]), 4), jaccard_best1=round(jac(0.01), 3), jaccard_best5=round(jac(0.05), 3),
                best_cell_moved_km=round(gc(sn[0], so[0]), 1), best_old=[round(so[0]["lat"], 3), round(so[0]["lon"], 3), round(so[0]["di_combined"], 2)], best_new=[round(sn[0]["lat"], 3), round(sn[0]["lon"], 3), round(sn[0]["di_combined"], 2)],
                top20_shared=len({s["healpix_pixel"] for s in sn} & {s["healpix_pixel"] for s in so}))
    print(k.split("__")[0].ljust(46), J[k]["rank_correlation"], J[k]["jaccard_best1"], J[k]["jaccard_best5"], J[k]["best_cell_moved_km"], J[k]["best_old"], J[k]["best_new"], J[k]["top20_shared"])
p = "paper/results/polar_rerun_compare.json"; prev = json.load(open(p)) if os.path.exists(p) else {}; prev.update(J); json.dump(prev, open(p, "w"), indent=1)
