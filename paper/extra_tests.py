"""Two extra sensitivity tests (28 Dec 2026, asked by Sherozbek): python paper/extra_tests.py moon|mars
  1. scale of roughness: 21 km and 10.5 km instead of 42 km (layers of cube/healpix; above 80 degrees these two are on the usual grid,
     because only the ranked layers were rebuilt on the polar grid)
  2. the list of known places: one place left out at a time
-> paper/results/extra_tests_<body>.json ; the roughness runs are also saved in pipeline_<body>.json as kind 'named'"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
import pipeline as PL, gpu_guard
cp = PL.cp
body = sys.argv[1]; gpu_guard.wait_memory(); pipe = PL.Pipe(body); cap = {}
orig = pipe.places
def spy(RS, ek):
    cap["RS"] = RS.copy(); return orig(RS, ek)
pipe.places = spy; m = pipe.set_main(); RS = cap["RS"]; pipe.places = orig
K = ("rank_correlation", "rank_correlation_min", "jaccard_best_1", "best_cell_moved_km", "same_best_cell", "known_places"); out = dict(body=body, main_known_places=m["known_places"])
# ---- 2. leave one place out (same rule as Pipe.places with the default evaluation)
recs = []
for i, s in enumerate(pipe.sites):
    cc = pipe.nb[PL.R_KM.get(s["extent"], 25.0)][i]
    if cc.size >= PL.MIN_CELLS: recs.append(dict(s, score=float(np.median(np.median(RS[:, cc], axis=1)))))
score = lambda rr: float(np.mean([np.mean([rr[i]["score"] for i in g]) for g in PL.clusters(rr)]))
full = score(recs); loo = [(r.get("name", r.get("site", "?")), round(r["score"], 1), round(score(recs[:i] + recs[i + 1:]), 2)) for i, r in enumerate(recs)]
v = np.array([x[2] for x in loo]); lo_i, hi_i = int(v.argmin()), int(v.argmax())
out["leave_one_out"] = dict(places=len(recs), groups=len(PL.clusters(recs)), all_places=round(full, 2), lowest=round(float(v.min()), 2), lowest_without=loo[lo_i][0], highest=round(float(v.max()), 2), highest_without=loo[hi_i][0],
                            below_50_in_every_case=bool((v < 50).all()), each=[dict(left_out=a, its_score=b, score_of_the_rest=c) for a, b, c in loo])
print(body, "leave one out:", {k: out["leave_one_out"][k] for k in ("places", "groups", "all_places", "lowest", "lowest_without", "highest", "highest_without")}, flush=True)
# ---- 1. roughness at another scale
j = pipe.dims.index("roughness_42km"); lo, hi = float(pipe.lo[j]), float(pipe.hi[j]); epix = cp.asnumpy(pipe.epix_g); keepE, keepB, keepT = pipe.gE["new"], pipe.Bd["new"], pipe.T["main"]
path = os.path.join(HERE, "results", f"pipeline_{body}.json"); doc = json.load(open(path, encoding="utf-8")); out["roughness_scale"] = {}
for sc in ("21km", "10.5km"):
    e = (np.load(os.path.join(PL.HPX, f"earth_roughness_{sc}_nside1024.npy"))[epix].astype(np.float64) - lo) / (hi - lo)
    b = (np.load(os.path.join(PL.HPX, f"{body}_roughness_{sc}_nside{PL.NSIDE[body]}.npy")).astype(np.float64) - lo) / (hi - lo)
    miss = int((~np.isfinite(e)).sum()); XE = keepE.copy(); ok = np.isfinite(e); XE[cp.asarray(ok), j] = cp.asarray(e[ok], dtype=cp.float32)
    BB = keepB.copy(); okb = np.isfinite(b) & np.isfinite(keepB[j]); BB[j, okb] = b[okb]
    pipe.gE["new"] = XE; pipe.Bd["new"] = BB; pipe.T["main"] = {t: pipe.target_raw("new", p) for t, p in pipe.tpix.items()}
    gpu_guard.wait_memory(); res = pipe.run(dict(pipe.main_cfg)); pipe.gE["new"], pipe.Bd["new"], pipe.T["main"] = keepE, keepB, keepT; del XE
    ee = np.load(os.path.join(PL.HPX, "earth_roughness_42km_nside1024.npy"))[epix]; g = np.isfinite(e) & np.isfinite(ee)
    out["roughness_scale"][sc] = dict({k: res[k] for k in K}, earth_cells_without_value=miss, correlation_with_42km_on_earth=round(float(np.corrcoef(e[g], ee[g])[0, 1]), 3))
    name = f"roughness_{sc}_instead_of_42km"; doc["runs"] = [r for r in doc["runs"] if not (r["kind"] == "named" and r.get("name") == name)] + [dict(kind="named", name=name, config=dict(pipe.main_cfg), **res)]
    print(body, name, out["roughness_scale"][sc], flush=True)
json.dump(doc, open(path, "w", encoding="utf-8"), indent=0, ensure_ascii=False)
json.dump(out, open(os.path.join(HERE, "results", f"extra_tests_{body}.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
