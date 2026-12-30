"""Usage: python paper/merge_variants.py  ->  paper/results/merge_variants.json

Sherozbek's proposal (14 Dec 2026): score terrain, temperature and composition in SEPARATE
spaces, normalise each, then merge; cut terrain to a few variables. Compared with the current
one-space model. Rankings (all targets, all_variables, primary construction):

  current         one space, all variables (the engine as it is)
  groups_8        terrain(8) / thermal / composition each scored in its own whitened space,
                  each turned into an Earth percentile, merged by the MEAN of the percentiles
  groups_lean     the same with terrain cut to 3 variables: slope, roughness_42km, tpi_7km
                  (one per measured terrain signal; all VIF <= 5, the project's own rule)
  variables_lean  every lean variable scored ALONE, percentiles merged by the mean (no whitening)

Reported: best-1% overlap with current, how strongly each group shapes the result,
landmarks, and the validation of analyses.py (same site lists, same nulls, same seed)."""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine")); sys.path.insert(0, HERE)
from analog_engine import Pairing, mean_dist, rank_of
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS, POOL, N_NULL, SEED

LEAN_TERRAIN = ["slope", "roughness_42km", "tpi_7km"]
LANDMARKS = {"Yungay (Atacama core)": (-24.08, -70.0), "Altiplano (Mars #1 cell)": (-18.13, -69.21),
             "Beacon Valley (Dry Valleys)": (-77.82, 160.66), "Mauna Kea": (19.82, -155.47),
             "Dalangtan (Qaidam)": (38.5, 91.4), "Haughton crater (Devon Is.)": (75.38, -89.68),
             "Iceland, Askja": (65.05, -16.78), "Meteor Crater": (35.03, -111.02)}

def whiten_matrix(Z):
    C = np.corrcoef(Z.T); lam, V = np.linalg.eigh(C)
    return (V / np.sqrt(np.maximum(lam, 0.10))) @ V.T

def spearman(a, b):
    return float(np.corrcoef(np.argsort(np.argsort(a)), np.argsort(np.argsort(b)))[0, 1])

def jacc(a, b):
    A, B = a < 1.0, b < 1.0
    return float((A & B).sum() / (A | B).sum())

def run_body(body, sites_all, rng):
    P = Pairing(body); G = EarthGeo(P)
    samp = np.sort(rng.choice(P.n, 200_000, replace=False))
    sets = {k: v for k, v in sites_all.items() if k.startswith(body)}
    nb = {k: [dict(s, cols=c) for s in ss for c in [G.cols_within(s["lat"], s["lon"], R_KM.get(s["extent"], 25.0))] if c.size >= MIN_CELLS] for k, ss in sets.items()}
    pool_c = rng.choice(P.n, size=POOL, replace=False)
    pool_nb = [G.cols_within(G.lat[i], G.lon[i], 25.0) for i in pool_c]
    pool_abslat = np.abs(G.lat[pool_c])
    lm = {n: c[0] for n, (la, lo) in LANDMARKS.items() for c in [G.cols_within(la, lo, 8.0)] if c.size}
    res, site_scores, pool_scores = {}, {}, {}
    for t, tgt in P.targets.items():
        t0 = time.perf_counter()
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); dims = c["dims"]; grp = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[c["rows"]][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix); VE = P.earth_vectors(parent)
        R = {}
        R["current"] = rank_of(mean_dist(VE, VT)) * 100
        gp = {g: rank_of(mean_dist(np.ascontiguousarray(VE[:, a:b]), np.ascontiguousarray(VT[:, a:b]))) * 100 for g, (a, b) in grp.items()}
        R["groups_8"] = rank_of(np.mean([gp[g] for g in grp], 0)) * 100
        # lean terrain: standardise like the engine, whiten the 3 variables on Earth
        ti = [dims.index(d) for d in LEAN_TERRAIN]
        ZE = ((P.E[[c["rows"][i] for i in ti]].T.astype(np.float64) - c["mean"][ti]) / c["sd"][ti])
        W = whiten_matrix(ZE[samp])
        ZT = (P.Bd[[c["rows"][i] for i in ti]][:, pix].T - c["mean"][ti]) / c["sd"][ti]
        VTl = np.unique(np.round(ZT @ W, 6), axis=0).astype(np.float32)
        gl = dict(gp); gl["terrain"] = rank_of(mean_dist((ZE @ W).astype(np.float32), VTl)) * 100
        R["groups_lean"] = rank_of(np.mean([gl[g] for g in grp], 0)) * 100
        # every lean variable alone
        lean = [dims.index(d) for d in LEAN_TERRAIN] + [i for g, (a, b) in grp.items() if g != "terrain" for i in range(a, b)]
        vp = []
        for i in lean:
            ze = ((P.E[c["rows"][i]].astype(np.float64) - c["mean"][i]) / c["sd"][i]).astype(np.float32)[:, None]
            zt = np.unique(np.round((P.Bd[c["rows"][i]][pix] - c["mean"][i]) / c["sd"][i], 6)).astype(np.float32)[:, None]
            vp.append(rank_of(mean_dist(ze, zt)) * 100)
        R["variables_lean"] = rank_of(np.mean(vp, 0)) * 100
        res[t] = dict(
            jaccard_top1_vs_current={k: round(jacc(R["current"], v), 3) for k, v in R.items() if k != "current"},
            follows_group={k: {g: round(spearman(v[samp], gl[g][samp] if k in ("groups_lean", "variables_lean") else gp[g][samp]), 3) for g in grp} for k, v in R.items()},
            landmarks={n: {k: round(float(v[col]), 2) for k, v in R.items()} for n, col in lm.items()},
            best_cell={k: dict(lat=round(float(G.lat[int(np.argmin(v))]), 2), lon=round(float(G.lon[int(np.argmin(v))]), 2)) for k, v in R.items()})
        for k, v in R.items():
            for sk, lst in nb.items():
                site_scores.setdefault((k, sk), []).append([float(np.median(v[s["cols"]])) for s in lst])
            pool_scores.setdefault(k, []).append(np.array([np.median(v[cc]) if cc.size >= MIN_CELLS else np.nan for cc in pool_nb]))
        print(f"{body} {t:30s} J {res[t]['jaccard_top1_vs_current']}  {time.perf_counter()-t0:.0f}s", flush=True)
    valid = {}
    for k in pool_scores:
        pool = np.nanmedian(np.vstack(pool_scores[k]), axis=0); ok = np.isfinite(pool); pool, pabs = pool[ok], pool_abslat[ok]
        valid[k] = {}
        for sk, lst in nb.items():
            per = np.median(np.array(site_scores[(k, sk)]), axis=0); obs = float(per.mean()); n = per.size
            du = pool[rng.integers(0, pool.size, size=(N_NULL, n))].mean(1)
            li = [np.flatnonzero(np.abs(pabs - abs(s["lat"])) <= 5.0) for s in lst]
            li = [x if x.size else np.arange(pool.size) for x in li]
            dl = np.stack([pool[x[rng.integers(0, x.size, size=N_NULL)]] for x in li], 1).mean(1)
            valid[k][sk] = dict(n=n, mean_percentile=round(obs, 1), best10=round(float(np.mean(per < 10) * 100), 0),
                                p_random=round(float((1 + np.sum(du <= obs)) / (1 + N_NULL)), 4),
                                p_latitude=round(float((1 + np.sum(dl <= obs)) / (1 + N_NULL)), 4))
    return dict(targets=res, validation=valid)

if __name__ == "__main__":
    rng = np.random.default_rng(SEED); sites = load_sites(); out = {}
    for body in ("moon", "mars"):
        out[body] = run_body(body, sites, rng)
        for k, v in out[body]["validation"].items(): print(body, k, v, flush=True)
    json.dump(out, open(os.path.join(HERE, "results", "merge_variants.json"), "w"), indent=1); print("saved")
