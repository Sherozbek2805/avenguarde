"""Usage: python paper/weight_crossval.py  ->  paper/results/weight_crossval.json (+ weight_crossval_scores.npz)

Sherozbek, 15 Dec 2026 ("Yes, run it"). The fair check of entry 15 Q3: choose the group weights
on ONE part of the published analogue sites, then test them on the OTHER part, which played no
part in the choice.

Step 1 (heavy): for every target, score every site neighbourhood and every null-pool
neighbourhood under (a) the current one-space model, (b) every weight set of
weight_sensitivity.py; take the median over targets.  -> weight_crossval_scores.npz
Step 2 (light): repeated splits. Train = choose the weight set with the lowest mean site
percentile; Test = mean percentile of the held-out sites under that set, compared with equal
weights and with the current model on the SAME held-out sites; latitude-matched p for the test."""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing, mean_dist, rank_of
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS, POOL, SEED
from merge_variants import LEAN_TERRAIN, whiten_matrix
from weight_sensitivity import weight_sets, key

SPLITS = 2000
NPZ = os.path.join(HERE, "results", "weight_crossval_scores.npz")

def score_body(body, sites_all, rng):
    P = Pairing(body); G = EarthGeo(P)
    sk = "moon_sites" if body == "moon" else "mars_sites"
    sites = [dict(s, cols=c) for s in sites_all[sk] for c in [G.cols_within(s["lat"], s["lon"], R_KM.get(s["extent"], 25.0))] if c.size >= MIN_CELLS]
    pool_c = rng.choice(P.n, size=POOL, replace=False)
    pnb = [(i, G.cols_within(G.lat[i], G.lon[i], 25.0)) for i in pool_c]
    pnb = [(i, c) for i, c in pnb if c.size >= MIN_CELLS]
    pool_lat = np.array([G.lat[i] for i, _ in pnb]); pnb = [c for _, c in pnb]
    samp = np.sort(rng.choice(P.n, 200_000, replace=False))
    S, Q, W = [], [], None
    for t, tgt in P.targets.items():
        t0 = time.perf_counter()
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); dims = c["dims"]; grp = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[c["rows"]][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix); VE = P.earth_vectors(parent)
        maps = [rank_of(mean_dist(VE, VT)) * 100]                     # index 0 = current model
        gp = {g: rank_of(mean_dist(np.ascontiguousarray(VE[:, a:b]), np.ascontiguousarray(VT[:, a:b]))) * 100 for g, (a, b) in grp.items() if g != "terrain"}
        ti = [dims.index(d) for d in LEAN_TERRAIN]
        ZE = ((P.E[[c["rows"][i] for i in ti]].T.astype(np.float64) - c["mean"][ti]) / c["sd"][ti])
        Wt = whiten_matrix(ZE[samp])
        ZT = (P.Bd[[c["rows"][i] for i in ti]][:, pix].T - c["mean"][ti]) / c["sd"][ti]
        gp["terrain"] = rank_of(mean_dist((ZE @ Wt).astype(np.float32), np.unique(np.round(ZT @ Wt, 6), axis=0).astype(np.float32))) * 100
        del ZE
        order = ["terrain"] + [g for g in grp if g != "terrain"]
        W = W or weight_sets(order)
        s_t, q_t = [], []
        for m in [None] + W:
            R = maps[0] if m is None else rank_of(sum(m[g] * gp[g] for g in order)) * 100
            s_t.append([np.median(R[s["cols"]]) for s in sites]); q_t.append([np.median(R[cc]) for cc in pnb])
        S.append(s_t); Q.append(q_t)
        print(f"{body} {t:30s} {time.perf_counter()-t0:.0f}s", flush=True)
    S = np.median(np.array(S, dtype=np.float32), axis=0)            # (1+W, sites)
    Q = np.median(np.array(Q, dtype=np.float32), axis=0)            # (1+W, pool)
    return dict(S=S, Q=Q, names=[s["name"] for s in sites], lat=np.array([s["lat"] for s in sites]), pool_lat=pool_lat, keys=["current"] + [key(w) for w in W])

def p_lat(scores_test, lat_test, pool, pool_lat, rng, n=2000):
    li = [np.flatnonzero(np.abs(np.abs(pool_lat) - abs(l)) <= 5.0) for l in lat_test]
    li = [x if x.size else np.arange(pool.size) for x in li]
    d = np.stack([pool[x[rng.integers(0, x.size, size=n)]] for x in li], 1).mean(1)
    return float((1 + np.sum(d <= scores_test.mean())) / (1 + n))

def crossval(D, rng, train_share):
    S, Q, keys = D["S"], D["Q"], list(D["keys"]); nW = len(keys); n = S.shape[1]
    eq_idx = int(np.argmin([np.ptp([float(x[4:]) for x in k.split()]) if k != "current" else 9 for k in keys]))  # most equal set
    ntr = int(round(n * train_share)) if train_share < 1 else n - 1
    chosen, test_ch, test_eq, test_cur, plat = [], [], [], [], []
    splits = SPLITS if train_share < 1 else n
    for k in range(splits):
        if train_share < 1:
            perm = rng.permutation(n); tr, te = perm[:ntr], perm[ntr:]
        else:
            te = np.array([k]); tr = np.setdiff1d(np.arange(n), te)
        j = 1 + int(np.argmin(S[1:, tr].mean(1)))                   # best weight set on train (current model excluded)
        chosen.append(keys[j])
        test_ch.append(S[j, te].mean()); test_eq.append(S[eq_idx, te].mean()); test_cur.append(S[0, te].mean())
        if train_share < 1 and k < 400:
            plat.append(p_lat(S[j, te], D["lat"][te], Q[j], D["pool_lat"], rng))
    test_ch, test_eq, test_cur = map(np.array, (test_ch, test_eq, test_cur))
    u, c = np.unique(chosen, return_counts=True); top = sorted(zip(c, u), reverse=True)[:5]
    return dict(n_sites=n, train=ntr, splits=splits, equal_set=keys[eq_idx],
                chosen_most_often=[dict(weights=w, share=round(float(cnt / len(chosen)), 3)) for cnt, w in top],
                test_mean_percentile=dict(chosen=round(float(test_ch.mean()), 1), equal=round(float(test_eq.mean()), 1), current=round(float(test_cur.mean()), 1)),
                share_chosen_beats_equal=round(float(np.mean(test_ch < test_eq)), 3),
                share_chosen_beats_current=round(float(np.mean(test_ch < test_cur)), 3),
                test_p_latitude_median=None if not plat else round(float(np.median(plat)), 4),
                test_p_latitude_share_below_005=None if not plat else round(float(np.mean(np.array(plat) < 0.05)), 3),
                all_sites_best_set=keys[1 + int(np.argmin(S[1:].mean(1)))])

if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    if not os.path.exists(NPZ):
        sites = load_sites(); arr = {}
        for body in ("moon", "mars"):
            D = score_body(body, sites, rng)
            for k, v in D.items(): arr[f"{body}_{k}"] = np.asarray(v)
        np.savez_compressed(NPZ, **arr)
    Z = np.load(NPZ, allow_pickle=False); out = {}
    for body in ("moon", "mars"):
        D = {k: Z[f"{body}_{k}"] for k in ("S", "Q", "names", "lat", "pool_lat", "keys")}
        out[body] = dict(half=crossval(D, np.random.default_rng(1), 0.5), leave_one_out=crossval(D, np.random.default_rng(2), 1.0),
                         per_site_current={str(n): round(float(x), 1) for n, x in zip(D["names"], D["S"][0])})
        print(body, json.dumps({k: out[body][k] for k in ("half", "leave_one_out")}, indent=1), flush=True)
    json.dump(out, open(os.path.join(HERE, "results", "weight_crossval.json"), "w"), indent=1); print("saved", flush=True)
