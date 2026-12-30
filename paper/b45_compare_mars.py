"""Usage: python -I paper/b45_compare_mars.py -> paper/results/b45_compare_mars.json
VARIABLES.md §B45. The 13-variable Mars runs (cube/_work/before_B45/runs) saved no rank maps,
so b45_compare.py cannot correlate whole maps for Mars. Instead: take each old run's listed sites
and read their percentile in the NEW Earth ranking (0 = most alike). Also: does the best site move,
and how many new top sites lie within 100 km of an old top site."""
import io, json, os, math
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OLD = os.path.join(ROOT, "cube", "_work", "before_B45", "runs"); NEW = os.path.join(ROOT, "runs")
def km(a, b):
    p1, p2 = math.radians(a[0]), math.radians(b[0]); dl = math.radians(b[1] - a[1])
    return 6371 * math.acos(max(-1, min(1, math.sin(p1)*math.sin(p2) + math.cos(p1)*math.cos(p2)*math.cos(dl))))
res = {}
for name in sorted(os.listdir(OLD)):
    if not name.startswith("mars_") or not os.path.exists(os.path.join(OLD, name, "output.json")): continue
    oo = json.load(io.open(os.path.join(OLD, name, "output.json"), encoding="utf-8"))
    no = json.load(io.open(os.path.join(NEW, name, "output.json"), encoding="utf-8"))
    rk = np.load(os.path.join(NEW, name, "rank_combined_nside1024.npy"), mmap_mode="r")
    so, sn = oo["sites"], no["sites"]
    pct = [round(100 * float(rk[s["healpix_pixel"]]), 2) for s in so]
    near = sum(any(km((a["lat"], a["lon"]), (b["lat"], b["lon"])) <= 100 for a in so) for b in sn)
    r = dict(n_old_sites=len(so), old_sites_new_percentile_median=float(np.median(pct)), old_sites_new_percentile_max=max(pct),
             old_sites_in_new_best_1pct=sum(p <= 1 for p in pct), new_sites_within_100km_of_old=near, n_new_sites=len(sn),
             best_site_same_cell=so[0]["healpix_pixel"] == sn[0]["healpix_pixel"],
             best_site_old=[so[0]["lat"], so[0]["lon"]], best_site_new=[sn[0]["lat"], sn[0]["lon"]],
             dims_used_old=oo["run"].get("dims_used"), dims_used_new=no["run"].get("dims_used"))
    res[name] = r; print(name, r, flush=True)
with io.open(os.path.join(ROOT, "paper", "results", "b45_compare_mars.json"), "w", newline="\n") as f: json.dump(res, f, indent=1)
print("saved", len(res))
