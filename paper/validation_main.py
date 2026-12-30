"""Usage: python paper/validation_main.py  ->  paper/results/validation_main.json

THE DECLARED MAIN VALIDATION TEST (Methodology gaps audit, must-do 2; 16 Dec 2026).
Declared before running, here, in writing:
  * One PRIMARY test per body: full model, all_variables, primary construction, published site list
    (Moon: lunar_analog_sites.csv, 9 sites; Mars: known_analog_sites_v2.csv body == mars, 34 sites),
    LATITUDE-MATCHED null, one-sided (sites rank better than chance). The two primary p values are
    corrected together with Holm (family alpha 0.05).
  * Everything else (random-land null, the Mars climate subset, per-variant results) is SECONDARY and
    reported with Benjamini-Hochberg q values; the Mars climate subset is labelled post hoc (its
    keywords were written after results were seen).
Changes from paper/analyses.py, each answering a gap in Literature/reports/Methodology gaps audit.md:
  1. Sites within 100 km of each other are merged into one CLUSTER (single linkage); a cluster's score
     is the mean of its sites'; n = number of clusters. Null draws one random place per cluster.
  2. Null neighbourhoods use the SAME radius as the real site (25 km point/local, 100 km regional).
  3. 200,000 null draws; p = (b + 1) / (m + 1) (Phipson & Smyth 2010); the null POOL of random land
     centres is redrawn with 5 seeds and the p range across seeds is reported (pool-sampling noise).
  4. Effect size and uncertainty: bootstrap 95% interval of the mean percentile over clusters (10,000),
     sign test (clusters better than 50th percentile), leave-one-cluster-out range.
Site score definition is unchanged from analyses.py: median rank percentile of the scored Earth cells
within the radius, then the median over the body's targets."""
import io, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, os.path.join(ROOT, "build"))
from analyses import load_sites, EarthGeo, rank_pct, R_KM, MIN_CELLS  # noqa: E402
from analog_engine import Pairing  # noqa: E402
from scipy.stats import binomtest  # noqa: E402

SEEDS = (20261216, 1, 2, 3, 4); M = 200_000; POOL = 20_000; CLUSTER_KM = 100.0; NBOOT = 10_000

def gc_km(a, b):
    la1, lo1, la2, lo2 = map(math.radians, (a["lat"], a["lon"], b["lat"], b["lon"]))
    h = math.sin((la2 - la1) / 2) ** 2 + math.cos(la1) * math.cos(la2) * math.sin((lo2 - lo1) / 2) ** 2
    return 2 * 6371.0 * math.asin(math.sqrt(min(1.0, h)))

def clusters(sites):
    lab = list(range(len(sites)))
    def f(i):
        while lab[i] != i: i = lab[i]
        return i
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if gc_km(sites[i], sites[j]) <= CLUSTER_KM: lab[f(i)] = f(j)
    groups = {}
    for i in range(len(sites)): groups.setdefault(f(i), []).append(i)
    return list(groups.values())

def holm(ps):
    order = np.argsort(ps); out = np.empty(len(ps)); run = 0.0
    for k, i in enumerate(order): run = max(run, min(1.0, (len(ps) - k) * ps[i])); out[i] = run
    return out

def bh(ps):
    ps = np.asarray(ps, float); n = ps.size; order = np.argsort(ps); q = np.empty(n); run = 1.0
    for k in range(n - 1, -1, -1):
        i = order[k]; run = min(run, ps[i] * n / (k + 1)); q[i] = run
    return q

def body_run(body, sets, groups=None, RP_given=None, keep=None):
    """RP_given: (targets, ranked cells) rank percentiles made elsewhere (paper/mars_all_zones.py); then no target is ranked here"""
    P = Pairing(body); G = EarthGeo(P)
    RP = []
    for t, tgt in ([] if RP_given is not None else P.targets.items()):
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = P.usable_pixels(parent, tgt["healpix_pixels"])   # 26 Dec: composition fill rule, as in the engine
        c = P.cal(parent)
        cols = np.arange(len(c["dims"])) if groups is None else np.concatenate([np.arange(c["groups"][g]["a"], c["groups"][g]["b"]) for g in groups])
        RP.append(rank_pct(P, parent, cols, pix)[0].astype(np.float32)); print(f"  {body} {t} ranked", flush=True)
    RP = np.vstack(RP) if RP_given is None else RP_given
    def score(cc): return float(np.median(np.median(RP[:, cc], axis=1))) if cc.size >= MIN_CELLS else np.nan
    need100 = any(R_KM.get(s["extent"], 25.0) > 25.0 for ss in sets.values() for s in ss)
    pools = {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed); pc = rng.choice(P.n, size=POOL, replace=False)
        pools[seed] = dict(abslat=np.abs(G.lat[pc]),
                           s25=np.array([score(G.cols_within(G.lat[i], G.lon[i], 25.0)) for i in pc]),
                           s100=np.array([score(G.cols_within(G.lat[i], G.lon[i], 100.0)) for i in pc]) if need100 else None)
        print(f"  {body} pool seed {seed} done", flush=True)
    out = {}
    for name, sites in sets.items():
        recs = []
        for s in sites:
            r = R_KM.get(s["extent"], 25.0); cc = G.cols_within(s["lat"], s["lon"], r); sc = score(cc)
            if np.isfinite(sc): recs.append(dict(s, r_km=r, score=sc))
        cl = clusters(recs)
        cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in cl])
        clat = np.array([np.mean([abs(recs[i]["lat"]) for i in g]) for g in cl])
        crad = [100.0 if any(recs[i]["r_km"] > 25 for i in g) else 25.0 for g in cl]
        site_mean = float(np.mean([r["score"] for r in recs])); obs = float(cs.mean()); n = cs.size
        res = dict(n_sites=len(recs), n_clusters=n, mean_percentile_sites=round(site_mean, 2), mean_percentile_clusters=round(obs, 2),
                   clusters=[dict(sites=[recs[i]["name"] for i in g], score=round(float(x), 2)) for g, x in zip(cl, cs)])
        p_lat, p_rand = [], []
        for seed, pl in pools.items():
            rng = np.random.default_rng(seed + 7)
            dl = np.zeros(M); du = np.zeros(M)
            for k in range(n):
                pool = pl["s100"] if crad[k] > 25 else pl["s25"]; ok = np.isfinite(pool)
                cand = np.flatnonzero(ok & (np.abs(pl["abslat"] - clat[k]) <= 5.0))
                if cand.size == 0: cand = np.flatnonzero(ok)
                allc = np.flatnonzero(ok)
                dl += pool[cand[rng.integers(0, cand.size, M)]]; du += pool[allc[rng.integers(0, allc.size, M)]]
            dl /= n; du /= n
            p_lat.append((1 + np.sum(dl <= obs)) / (1 + M)); p_rand.append((1 + np.sum(du <= obs)) / (1 + M))
        rng = np.random.default_rng(99)
        boot = cs[rng.integers(0, n, size=(NBOOT, n))].mean(1)
        loo = [float(np.delete(cs, i).mean()) for i in range(n)] if n > 1 else [obs]
        better = int(np.sum(cs < 50))
        res.update(p_latitude_matched=dict(median=float(np.median(p_lat)), min=float(min(p_lat)), max=float(max(p_lat))),
                   p_random_land=dict(median=float(np.median(p_rand)), min=float(min(p_rand)), max=float(max(p_rand))),
                   bootstrap95=[round(float(np.percentile(boot, 2.5)), 1), round(float(np.percentile(boot, 97.5)), 1)],
                   leave_one_cluster_out=[round(min(loo), 2), round(max(loo), 2)],
                   sign_test=dict(better_than_50=better, of=n, p=float(binomtest(better, n, 0.5, alternative="greater").pvalue)))
        if keep is not None:   # what validation_subsample.py needs: the first seed's pool and the merged places
            pl = pools[SEEDS[0]]; keep[name] = dict(abslat=pl["abslat"], s25=pl["s25"], s100=pl["s100"], cs=cs, clat=clat, crad=np.array(crad), names=np.array([" + ".join(recs[i]["name"] for i in g) for g in cl]))
        out[name] = res; print(body, name, {k: v for k, v in res.items() if k != "clusters"}, flush=True)
    return out

def main():
    t0 = time.perf_counter(); S = load_sites()
    res = dict(declared="see module docstring", m_draws=M, pool=POOL, seeds=list(SEEDS), cluster_km=CLUSTER_KM,
               moon=body_run("moon", {"moon_sites": S["moon_sites"]}),
               mars=body_run("mars", {"mars_sites": S["mars_sites"], "mars_env_post_hoc": S["mars_env"]}))
    prim = [res["moon"]["moon_sites"]["p_latitude_matched"]["median"], res["mars"]["mars_sites"]["p_latitude_matched"]["median"]]
    pmax = [res["moon"]["moon_sites"]["p_latitude_matched"]["max"], res["mars"]["mars_sites"]["p_latitude_matched"]["max"]]
    res["primary_holm"] = dict(moon=dict(p=prim[0], p_holm=float(holm(prim)[0]), p_holm_worst_seed=float(holm(pmax)[0])),
                               mars=dict(p=prim[1], p_holm=float(holm(prim)[1]), p_holm_worst_seed=float(holm(pmax)[1])))
    sec = [("moon", "moon_sites", "p_random_land"), ("mars", "mars_sites", "p_random_land"),
           ("mars", "mars_env_post_hoc", "p_latitude_matched"), ("mars", "mars_env_post_hoc", "p_random_land")]
    q = bh([res[b][k][f]["median"] for b, k, f in sec])
    res["secondary_bh"] = {f"{b}/{k}/{f}": dict(p=res[b][k][f]["median"], q=float(x)) for (b, k, f), x in zip(sec, q)}
    res["seconds"] = round(time.perf_counter() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results", "validation_main.json"), "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("primary_holm", "secondary_bh")}, indent=1)); print("saved")

def main_terrain():
    """Secondary, declared 17 Dec 2026: the same test for the Moon on the TERRAIN group only (whitened
    terrain columns of the primary ranking set; temperature and composition left out). Asked because
    lunar analogue sites were chosen for their surface, and terrain alone validated best in analyses.py."""
    t0 = time.perf_counter(); S = load_sites()
    res = dict(declared="see main_terrain docstring", m_draws=M, pool=POOL, seeds=list(SEEDS), cluster_km=CLUSTER_KM,
               groups=["terrain"], moon=body_run("moon", {"moon_sites": S["moon_sites"]}, groups=["terrain"]))
    res["seconds"] = round(time.perf_counter() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results", "validation_main_terrain.json"), "w"), indent=1); print("saved")

if __name__ == "__main__":
    main_terrain() if sys.argv[1:] == ["terrain"] else main()
