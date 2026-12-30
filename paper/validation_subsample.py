"""How much does the number of places matter? (22 Dec 2026)
    python paper/validation_subsample.py
Takes the 32 Mars places of the main test, draws random subsets of k places, and repeats the main test on each
(same score, same latitude-matched random lists). One pool seed (the first of the main test). Changes nothing else.
Also writes the recovery curve: the share of known places inside the best X%.
-> paper/results/validation_subsample.json, cube/_work/validation_pool_mars.npz
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import validation_main as V
from validation_main import *  # noqa
SEED = V.SEEDS[0]; MSUB = 20_000; NSUB = 5_000; KS = (5, 7, 9, 12, 16, 24, 32)
NPZ = os.path.join(V.ROOT, "cube", "_work", "validation_pool_mars.npz")
def build():
    P = Pairing("mars"); G = EarthGeo(P); RP = []
    for t, tgt in P.targets.items():
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = P.usable_pixels(parent, tgt["healpix_pixels"])   # 26 Dec: composition fill rule, as in the engine
        RP.append(rank_pct(P, parent, np.arange(len(P.cal(parent)["dims"])), pix)[0].astype(np.float32)); print("ranked", t, flush=True)
    RP = np.vstack(RP)
    def score(cc): return float(np.median(np.median(RP[:, cc], axis=1))) if cc.size >= MIN_CELLS else np.nan
    rng = np.random.default_rng(SEED); pc = rng.choice(P.n, size=V.POOL, replace=False)
    s25 = np.array([score(G.cols_within(G.lat[i], G.lon[i], 25.0)) for i in pc]); print("pool 25 done", flush=True)
    s100 = np.array([score(G.cols_within(G.lat[i], G.lon[i], 100.0)) for i in pc]); print("pool 100 done", flush=True)
    sites = load_sites()["mars_sites"]
    recs = []
    for s in sites:
        r = R_KM.get(s["extent"], 25.0); sc = score(G.cols_within(s["lat"], s["lon"], r))
        if np.isfinite(sc): recs.append(dict(s, r_km=r, score=sc))
    cl = clusters(recs)
    cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in cl]); clat = np.array([np.mean([abs(recs[i]["lat"]) for i in g]) for g in cl])
    crad = np.array([100.0 if any(recs[i]["r_km"] > 25 for i in g) else 25.0 for g in cl])
    names = np.array([" + ".join(recs[i]["name"] for i in g) for g in cl])
    np.savez(NPZ, abslat=np.abs(G.lat[pc]), s25=s25, s100=s100, cs=cs, clat=clat, crad=crad, names=names)
def main():
    if not os.path.exists(NPZ): build()
    Z = np.load(NPZ, allow_pickle=True); cs, clat, crad = Z["cs"], Z["clat"], Z["crad"]; n = cs.size
    rng = np.random.default_rng(SEED + 7); D = np.empty((n, MSUB))
    for k in range(n):
        pool = Z["s100"] if crad[k] > 25 else Z["s25"]; ok = np.isfinite(pool)
        cand = np.flatnonzero(ok & (np.abs(Z["abslat"] - clat[k]) <= 5.0))
        if cand.size == 0: cand = np.flatnonzero(ok)
        D[k] = pool[cand[rng.integers(0, cand.size, MSUB)]]
    full_p = (1 + np.sum(D.mean(0) <= cs.mean())) / (1 + MSUB)
    res = dict(note="Mars places, main test, one pool seed", n_places=int(n), mean_score=round(float(cs.mean()), 2), p_all=float(full_p),
               null_mean_of_means=round(float(D.mean()), 2), m_draws=MSUB, n_subsets=NSUB, by_k={})
    rs = np.random.default_rng(2026)
    for k in KS:
        ps = []; ms = []
        for _ in range(1 if k == n else NSUB):
            S = rs.choice(n, size=k, replace=False); obs = cs[S].mean()
            ps.append((1 + np.sum(D[S].mean(0) <= obs)) / (1 + MSUB)); ms.append(obs)
        ps = np.array(ps); ms = np.array(ms)
        res["by_k"][k] = dict(p_median=round(float(np.median(ps)), 4), p_5th=round(float(np.percentile(ps, 5)), 4), p_95th=round(float(np.percentile(ps, 95)), 4),
                              share_p_below_0_05=round(float((ps < 0.05).mean()), 3), share_p_below_0_025=round(float((ps < 0.025).mean()), 3),
                              share_p_above_0_18=round(float((ps >= 0.18).mean()), 3), mean_score_5th_95th=[round(float(np.percentile(ms, 5)), 1), round(float(np.percentile(ms, 95)), 1)])
        print(k, res["by_k"][k], flush=True)
    v = json.load(open(os.path.join(HERE, "results", "validation_main.json")))
    res["recovery"] = {}
    for body, key in (("mars", "mars_sites"), ("moon", "moon_sites")):
        s = np.sort([c["score"] for c in v[body][key]["clusters"]])
        res["recovery"][body] = dict(n=len(s), share_within={str(x): round(float((s <= x).mean()), 3) for x in (1, 2, 5, 10, 20, 25, 30, 40, 50, 60, 70, 80, 90, 100)},
                                     depth_for_share={str(q): round(float(s[int(np.ceil(q*len(s)))-1]), 1) for q in (0.25, 0.5, 0.75, 0.9, 1.0)}, scores=[round(float(x), 1) for x in s])
    json.dump(res, open(os.path.join(HERE, "results", "validation_subsample.json"), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("n_places", "mean_score", "p_all", "null_mean_of_means", "recovery")}, indent=0)[:1800])
if __name__ == "__main__": main()
