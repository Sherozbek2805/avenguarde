"""Usage: python paper/weight_sensitivity.py  ->  paper/results/weight_sensitivity.json

Sherozbek, 14 Dec 2026: "Yes, run it". On the separate-spaces ("balanced") design of
merge_variants.py (groups_lean: terrain = slope, roughness_42km, tpi_7km; thermal; composition),
how much do the best places and the validation results move when the group weights change?

  merged score = rank of ( sum_g w_g * Earth-percentile_g ),   weights sum to 1, every w_g >= 0.1
  Moon: every (terrain, thermal, composition) on a 0.1 grid  -> 36 weight sets
  Mars: terrain 0.1 .. 0.9, thermal = 1 - terrain             ->  9 weight sets
Reported per weight set: best-1% overlap with equal weights, landmarks, validation (same lists,
nulls and seed as analyses.py). Across all sets: the STABLE CORE = cells in a target's best 1%
under EVERY weight set, and where it lies."""
import os, sys, json, time, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing, mean_dist, rank_of
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS, POOL, N_NULL, SEED
from merge_variants import LEAN_TERRAIN, LANDMARKS, whiten_matrix

def weight_sets(groups):
    g = list(groups)
    if len(g) == 2:
        return [dict(zip(g, (round(a, 1), round(1 - a, 1)))) for a in np.arange(0.1, 0.91, 0.1)] if g[0] == "terrain" else \
               [dict(zip(g, (round(1 - a, 1), round(a, 1)))) for a in np.arange(0.1, 0.91, 0.1)]
    out = []
    for a, b in itertools.product(range(1, 9), repeat=2):
        c = 10 - a - b
        if c >= 1:
            out.append(dict(zip(g, (a / 10, b / 10, c / 10))))
    return out

def key(w): return " ".join(f"{g[:4]}{v:.1f}" for g, v in w.items())

def run_body(body, sites_all, rng):
    P = Pairing(body); G = EarthGeo(P)
    sets = {k: v for k, v in sites_all.items() if k.startswith(body)}
    nb = {k: [dict(s, cols=c) for s in ss for c in [G.cols_within(s["lat"], s["lon"], R_KM.get(s["extent"], 25.0))] if c.size >= MIN_CELLS] for k, ss in sets.items()}
    pool_c = rng.choice(P.n, size=POOL, replace=False)
    pool_nb = [G.cols_within(G.lat[i], G.lon[i], 25.0) for i in pool_c]
    keep = np.array([c.size >= MIN_CELLS for c in pool_nb]); pool_nb = [c for c in pool_nb if c.size >= MIN_CELLS]
    pool_abslat = np.abs(G.lat[pool_c])[keep]
    lm = {n: c[0] for n, (la, lo) in LANDMARKS.items() for c in [G.cols_within(la, lo, 8.0)] if c.size}
    samp = np.sort(rng.choice(P.n, 200_000, replace=False))
    W = None; site_scores, pool_scores, per_target = {}, {}, {}
    core_any = None
    for t, tgt in P.targets.items():
        t0 = time.perf_counter()
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); dims = c["dims"]; grp = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[c["rows"]][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix); VE = P.earth_vectors(parent)
        gp = {g: rank_of(mean_dist(np.ascontiguousarray(VE[:, a:b]), np.ascontiguousarray(VT[:, a:b]))) * 100 for g, (a, b) in grp.items() if g != "terrain"}
        ti = [dims.index(d) for d in LEAN_TERRAIN]
        ZE = ((P.E[[c["rows"][i] for i in ti]].T.astype(np.float64) - c["mean"][ti]) / c["sd"][ti])
        Wt = whiten_matrix(ZE[samp])
        ZT = (P.Bd[[c["rows"][i] for i in ti]][:, pix].T - c["mean"][ti]) / c["sd"][ti]
        gp["terrain"] = rank_of(mean_dist((ZE @ Wt).astype(np.float32), np.unique(np.round(ZT @ Wt, 6), axis=0).astype(np.float32))) * 100
        del ZE
        order = ["terrain"] + [g for g in grp if g != "terrain"]
        W = W or weight_sets(order)
        eq = rank_of(np.mean([gp[g] for g in order], 0)) * 100; top_eq = eq < 1.0
        core = np.ones(P.n, bool); union = np.zeros(P.n, bool); res = {}
        for w in W:
            R = rank_of(sum(w[g] * gp[g] for g in order)) * 100
            top = R < 1.0; core &= top; union |= top
            res[key(w)] = dict(jaccard_vs_equal=round(float((top & top_eq).sum() / (top | top_eq).sum()), 3),
                               landmarks={n: round(float(R[col]), 1) for n, col in lm.items()})
            for sk, lst in nb.items():
                site_scores.setdefault((key(w), sk), []).append([float(np.median(R[s["cols"]])) for s in lst])
            pool_scores.setdefault(key(w), []).append(np.array([np.median(R[cc]) for cc in pool_nb], dtype=np.float32))
        ci = np.flatnonzero(core)
        bins = {}
        for la, lo in zip(np.round(G.lat[ci] / 2) * 2, np.round(G.lon[ci] / 2) * 2):
            bins[(float(la), float(lo))] = bins.get((float(la), float(lo)), 0) + 1
        per_target[t] = dict(weights=res, core_cells=int(core.sum()), top1_cells=int(top_eq.sum()),
                             core_share_of_top1=round(float(core.sum() / top_eq.sum()), 3), ever_top1_cells=int(union.sum()),
                             core_bins_2deg=[dict(lat=k[0], lon=k[1], cells=v) for k, v in sorted(bins.items(), key=lambda kv: -kv[1])[:12]])
        print(f"{body} {t:30s} core {core.sum()} of {top_eq.sum()} ({core.sum()/top_eq.sum():.0%}), ever-top1 {union.sum()}  {time.perf_counter()-t0:.0f}s", flush=True)
    valid = {}
    for k in pool_scores:
        pool = np.median(np.vstack(pool_scores[k]), axis=0)
        valid[k] = {}
        for sk, lst in nb.items():
            per = np.median(np.array(site_scores[(k, sk)]), axis=0); obs = float(per.mean()); n = per.size
            du = pool[rng.integers(0, pool.size, size=(N_NULL, n))].mean(1)
            li = [np.flatnonzero(np.abs(pool_abslat - abs(s["lat"])) <= 5.0) for s in lst]
            li = [x if x.size else np.arange(pool.size) for x in li]
            dl = np.stack([pool[x[rng.integers(0, x.size, size=N_NULL)]] for x in li], 1).mean(1)
            valid[k][sk] = dict(n=n, mean_percentile=round(obs, 1), best10=round(float(np.mean(per < 10) * 100)),
                                p_random=round(float((1 + np.sum(du <= obs)) / (1 + N_NULL)), 4),
                                p_latitude=round(float((1 + np.sum(dl <= obs)) / (1 + N_NULL)), 4))
    return dict(weight_sets=[key(w) for w in W], targets=per_target, validation=valid)

if __name__ == "__main__":
    rng = np.random.default_rng(SEED); sites = load_sites(); out = {}
    for body in ("moon", "mars"):
        out[body] = run_body(body, sites, rng)
    json.dump(out, open(os.path.join(HERE, "results", "weight_sensitivity.json"), "w"), indent=1); print("saved", flush=True)
