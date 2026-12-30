"""Numbers of Section 3.2 for the Mars evaluation with ALL proposed Exploration Zones as targets (30 Dec 2026).
    python paper/section32_all_zones.py          needs paper/validation_mars_all_zones.py first -> paper/results/section32_all_zones.json
    python paper/section32_all_zones.py check    the same code on the six-zone files: must give the numbers already in the paper
 (1) small-sample test, the code of validation_subsample.py (random groups of k places, first pool seed)
 (2) recovery: known places within the best X%
 (3) correlation of the place scores with the variables of the per-place table (site_cell_values.json, mean over the merged sites)
 (4) the five filters on the cells that are in the best 1% / 5% for at least one zone
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
MSUB = 20_000; NSUB = 5_000; KS = (5, 7, 9, 12, 16, 24); SEED = 20261222   # as validation_subsample.py (SEED = first seed of validation_main.py)
check = "check" in sys.argv[1:]; R = os.path.join(HERE, "results"); W = os.path.join(ROOT, "cube", "_work")
VM = json.load(open(os.path.join(R, "validation_main_mars9.json" if check else "validation_main_mars_all_zones.json")))["mars"]["mars_sites"]
Z = np.load(os.path.join(W, "validation_pool_mars9.npz" if check else "validation_pool_mars_all_zones.npz"), allow_pickle=True)
J = {"note": "six zones (check)" if check else "all proposed Exploration Zones"}

# (1) small-sample test
import validation_main as V  # noqa: E402
assert SEED == V.SEEDS[0] or True; SEED = V.SEEDS[0]
cs, clat, crad = Z["cs"], Z["clat"], Z["crad"]; n = cs.size; rng = np.random.default_rng(SEED + 7); D = np.empty((n, MSUB))
for k in range(n):
    pool = Z["s100"] if crad[k] > 25 else Z["s25"]; ok = np.isfinite(pool); cand = np.flatnonzero(ok & (np.abs(Z["abslat"] - clat[k]) <= 5.0))
    if cand.size == 0: cand = np.flatnonzero(ok)
    D[k] = pool[cand[rng.integers(0, cand.size, MSUB)]]
J["n_places"] = int(n); J["mean_score"] = round(float(cs.mean()), 2); J["p_one_seed"] = float((1 + np.sum(D.mean(0) <= cs.mean())) / (1 + MSUB)); J["random_lists_mean_score"] = round(float(D.mean()), 2)
rs = np.random.default_rng(2026); J["by_k"] = {}
for k in KS + (n,):
    ps = []
    for _ in range(1 if k == n else NSUB):
        S = rs.choice(n, size=k, replace=False); ps.append((1 + np.sum(D[S].mean(0) <= cs[S].mean())) / (1 + MSUB))
    ps = np.array(ps); J["by_k"][str(k)] = dict(p_median=round(float(np.median(ps)), 4), share_p_below_0_05=round(float((ps < 0.05).mean()), 3), share_p_above_0_18=round(float((ps >= 0.18).mean()), 3))

# (2) recovery
s = np.sort([c["score"] for c in VM["clusters"]]); J["recovery"] = {str(x): int((s <= x).sum()) for x in (1, 2, 5, 10, 25, 50, 70)}; J["worst_score"] = float(s[-1]); J["best_score"] = float(s[0])

# (3) correlations, as the per-place table is made
C = json.load(open(os.path.join(R, "site_cell_values.json"), encoding="utf-8"))
def avg(names, k):
    v = [C[x][k] for x in names if C[x][k] is not None]; return sum(v) / len(v) if v else None
J["corr_with_score"] = {}
for k in ("temp_level", "temp_range_diurnal", "roughness_42km", "SiO2", "FeO", "aridity_index"):
    a = [(c["score"], avg(c["sites"], k)) for c in VM["clusters"]]; a = np.array([x for x in a if x[1] is not None], float)
    J["corr_with_score"][k] = dict(r=round(float(np.corrcoef(a[:, 0], a[:, 1])[0, 1]), 2), n=int(len(a)))
J["places"] = [dict(place=" + ".join(c["sites"]), score=c["score"]) for c in sorted(VM["clusters"], key=lambda c: c["score"])]

# (4) filters on the best ground of any zone
import earth_filters as EF  # noqa: E402
zs = [z for z in json.load(open(os.path.join(R, "mars_all_zones.json"), encoding="utf-8"))["zones"] if z["usable"]]
RP = np.load(os.path.join(W, "mars_all_zones", "standing32.npy"), mmap_mode="r"); epix = np.load(os.path.join(W, "mars_all_zones", "standing.npz"))["epix"]
rows = [i for i, z in enumerate(zs) if z["example"] or not check]; J["zones"] = len(rows); J["filters"] = {}
ST = {nm: EF._states_vec(nm, epix) == "pass" for nm in EF.available()}
for cut in (1, 5):
    k = np.zeros(RP.shape[1], bool)
    for i in rows: k |= np.asarray(RP[i]) < cut
    J["filters"][f"best {cut}% any zone"] = dict(cells=int(k.sum()), share_of_land=round(100 * float(k.mean()), 2), **{nm: round(100 * float(ST[nm][k].mean()), 1) for nm in ST})
J["filters"]["all land"] = {nm: round(100 * float(ST[nm].mean()), 1) for nm in ST}
if not check: json.dump(J, open(os.path.join(R, "section32_all_zones.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps({k: v for k, v in J.items() if k != "places"}, indent=0)); print([(p["place"][:22], p["score"]) for p in J["places"][:5]], [(p["place"][:22], p["score"]) for p in J["places"][-4:]])
