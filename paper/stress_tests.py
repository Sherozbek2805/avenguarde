"""Stress tests of the search, one table (27 Dec 2026).
    python paper/stress_tests.py [moon] [mars]  ->  paper/results/stress_tests_<body>.json
Every test changes ONE choice of the main model (all variables; Mars with composition, 9 variables), reruns every target
and reports the same four numbers against the main map:
  rank correlation of the two maps, overlap (Jaccard) of the best 1%, distance the best cell moved (km),
  mean score of the known analogue places (same scoring as validation_main.py; no random draws, so no p value).
A cell's vector is ((x - m) / s) @ A; a test changes m, s, A, the columns kept, or the target's values.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing, mean_dist, rank_of, GROUP  # noqa: E402
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS  # noqa: E402
from validation_main import clusters, gc_km  # noqa: E402
if os.environ.get("ANALOG_GPU") == "1":                      # optional: the distance step on the graphics card
    import gpu_dist
    mean_dist = gpu_dist.load() or mean_dist
def general_cpu(A, T, agg="mean", metric="l2"):
    out = np.empty(A.shape[0], dtype=np.float32); T = np.asarray(T, dtype=np.float32); step = max(1, int(2e8 // (T.shape[0] * (T.shape[1] if metric == "l1" else 1))))
    for i in range(0, A.shape[0], step):
        a = A[i:i + step]
        d = np.abs(a[:, None, :] - T[None]).sum(2) if metric == "l1" else np.sqrt(np.maximum((a * a).sum(1)[:, None] + (T * T).sum(1)[None] - 2.0 * (a @ T.T), 0.0))
        out[i:i + step] = d.mean(1) if agg == "mean" else d.min(1) if agg == "min" else np.median(d, axis=1)
    return out
general = getattr(mean_dist, "general", general_cpu)
PARENT = {"moon": "earth_moon", "mars": "earth_mars"}; FLOOR = 0.10


def whiten_matrix(R, floor):
    ev, V = np.linalg.eigh(R); return V @ np.diag(np.maximum(ev, floor) ** -0.5) @ V.T


def moments(X):
    """mean and second-moment matrix of the rows of X (cells x d)"""
    X = np.asarray(X, dtype=np.float64); return X.mean(0), (X.T @ X) / X.shape[0]


def cal_from(parts, c, floor=FLOOR):
    """m, s, A learned group by group from a list of (mean, second moment) per group and world; worlds weigh the same."""
    D = len(c["dims"]); m = np.zeros(D); s = np.ones(D); A = np.zeros((D, D))
    for g, v in c["groups"].items():
        a, b = v["a"], v["b"]
        mu = np.mean([p[g][0] for p in parts], axis=0); M2 = np.mean([p[g][1] for p in parts], axis=0)
        cov = M2 - np.outer(mu, mu); sd = np.sqrt(np.diag(cov)); R = cov / np.outer(sd, sd)
        m[a:b], s[a:b] = mu, sd; A[a:b, a:b] = whiten_matrix(R, floor)
    return m, s, A


def target_raw(P, c, pix):
    """min-max positions of the target's cells with the composition fill rule of the engine (body_vectors)"""
    pix = np.asarray(pix, dtype=np.int64); X = np.array(P.Bd[c["rows"]][:, pix].T, dtype=np.float64)
    comp = np.array([GROUP[d] == "composition" for d in c["dims"]])
    keep = np.isfinite(X[:, ~comp]).all(1); X = X[keep]; pix = pix[keep]
    if comp.any() and X.shape[0]:
        has = np.isfinite(X[:, comp]).all(1)
        if has.any() and not has.all():
            X[np.ix_(np.flatnonzero(~has), np.flatnonzero(comp))] = np.median(X[has][:, comp], axis=0)
    ok = np.isfinite(X).all(1); return X[ok], pix[ok]


def run(body, only=None):
    t0 = time.time(); P = Pairing(body); G = EarthGeo(P); parent = PARENT[body]; c = P.cal(parent)
    D = len(c["dims"]); gr = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}; n = P.n
    sites = load_sites()[f"{body}_sites"]
    nb = {r: [G.cols_within(s["lat"], s["lon"], r) for s in sites] for r in (25.0, 50.0, 100.0)}
    TP = {t: target_raw(P, c, P.usable_pixels(parent, tgt["healpix_pixels"])) for t, tgt in P.targets.items()}
    T = {t: v[0] for t, v in TP.items()}; climate_summary = None
    # ---- moments per group: Earth, and the target world (cells that have every variable of the group)
    pe, pb = {}, {}
    for g, (a, b) in gr.items():
        rows = c["rows"][a:b]; pe[g] = moments(P.E[rows].T)
        B = np.asarray(P.Bd[rows], dtype=np.float64); pb[g] = moments(B[:, np.isfinite(B).all(0)].T)
    m0, s0, W0 = c["mean"], c["sd"], c["W"]
    chk = cal_from([pe], c); assert np.allclose(chk[2], W0, atol=2e-4) and np.allclose(chk[1], s0, rtol=1e-4), "the stored whitening is not reproduced"
    I = np.eye(D); allc = np.arange(D)
    def wts(k):   # column weights by group
        d = np.ones(D)
        for g, x in k.items(): d[gr[g][0]:gr[g][1]] = x
        return W0 @ np.diag(d)
    tests = [("main", "Main model", dict())]
    for g in gr: tests.append((f"without_{g}", f"Variables: without {g}", dict(cols=np.concatenate([np.arange(*gr[x]) for x in gr if x != g]))))
    # ---- ablation by single variable: without one variable (its group whitened again without it), and with one variable only
    for j, name in enumerate(c["dims"]):
        g = [k for k, (a, b) in gr.items() if a <= j < b][0]; a, b = gr[g]; keep = [i for i in range(a, b) if i != j]
        A2 = W0.copy(); A2[a:b, a:b] = 0.0
        if keep:
            mu, M2 = pe[g]; ix = [i - a for i in keep]; cov = M2[np.ix_(ix, ix)] - np.outer(mu[ix], mu[ix]); sd = np.sqrt(np.diag(cov))
            A2[np.ix_(keep, keep)] = whiten_matrix(cov / np.outer(sd, sd), FLOOR)
        tests.append((f"var_without_{name}", f"Ablation: without {name}", dict(A=A2, cols=np.array([i for i in range(D) if i != j]))))
        tests.append((f"var_only_{name}", f"Ablation: only {name}", dict(A=I, cols=np.array([j]))))
    if body == "mars":
        j = c["dims"].index("temp_level"); v = P.var["temp_level"]; sh = np.zeros(D); sh[j] = 5.0 / (v["hi"] - v["lo"])
        tests.append(("temp_plus5K", "Variables: Mars temperature level +5K", dict(shift=sh)))
    tests.append(("no_whitening", "Whitening: none", dict(A=I)))
    mb = cal_from([pb], c); tests.append(("whiten_target_world", "Whitening: learned on the target world", dict(m=mb[0], s=mb[1], A=mb[2])))
    mp = cal_from([pe, pb], c); tests.append(("whiten_pooled", "Whitening: learned on Earth and the target world together", dict(m=mp[0], s=mp[1], A=mp[2])))
    for f in (0.01, 0.25): tests.append((f"floor_{f}", f"Whitening: eigenvalue floor {f}", dict(A=cal_from([pe], c, f)[2])))
    tests.append(("equal_groups", "Weights: equal groups", dict(A=wts({g: 1.0 / c["groups"][g]["d_bar"] for g in gr}))))
    for g in gr:
        for k in (0.5, 2.0): tests.append((f"weight_{g}_x{k}", f"Weights: {g} x{k}", dict(A=wts({g: k}))))
    if body == "mars":   # other versions of the targets' temperature: a second climate model, and our model with one input made uniform
        import climate_variants as CV
        cv, climate_summary = CV.variants({t: v[1] for t, v in TP.items()}); tcols = [c["dims"].index(d) for d in ("temp_level", "temp_range_diurnal", "temp_range_seasonal")]
        lo = np.array([P.var[c["dims"][j]]["lo"] for j in tcols]); hi = np.array([P.var[c["dims"][j]]["hi"] for j in tcols])
        for key, (label, vals) in cv.items():
            TX = {}
            for t, X in T.items():
                X2 = X.copy(); X2[:, tcols] = (vals[t] - lo) / (hi - lo); TX[t] = X2
                if key == "own": assert np.abs(X2 - X).max() < 2e-3, (t, np.abs(X2 - X).max())
            tests.append((f"climate_{key}", label, dict(T=TX)))
    # ================= wider set (28 Dec): every step from the variables to the DI =================
    dims = c["dims"]; lo_ = np.array([P.var[d]["lo"] for d in dims]); hi_ = np.array([P.var[d]["hi"] for d in dims])
    def e_rows(i, j): return P.E[c["rows"], i:j].T.astype(np.float64)
    def earth_moments(tf=None, sub=None):
        """group-wise and full moments of Earth after an optional transformation, on an optional subset of cells"""
        S = np.zeros(D); M = np.zeros((D, D)); cnt = 0
        for i in range(0, n, 400_000):
            X = e_rows(i, i + 400_000)
            if sub is not None: X = X[sub[i:i + 400_000]]
            if tf: X = tf(X)
            S += X.sum(0); M += X.T @ X; cnt += X.shape[0]
        mu, M2 = S / cnt, M / cnt
        return {g: (mu[a:b], M2[a:b, a:b]) for g, (a, b) in gr.items()}, (mu, M2)
    # 1) measurement error of the temperature level, both worlds and both directions
    j = dims.index("temp_level")
    for k in (-5.0, 5.0):
        sh = np.zeros(D); sh[j] = k / (hi_[j] - lo_[j]); tests.append((f"wide_temp_level_{k:+.0f}K", f"Input: target temperature level {k:+.0f}K", dict(shift=sh)))
    # 2) transformations before the standardization
    SK = {}
    for jj, d in enumerate(dims):
        x = P.E[c["rows"][jj]].astype(np.float64); z = (x - x.mean()) / x.std(); SK[d] = float(np.mean(z ** 3))
    logged = [d for d in dims if abs(SK[d]) > 2.0]
    def tf_log(X):
        X = X.copy()
        for jj, d in enumerate(dims):
            if d not in logged: continue
            raw = X[:, jj] * (hi_[jj] - lo_[jj]) + lo_[jj]
            X[:, jj] = -np.log(np.maximum(1.0 - raw, 0.0) + 0.001) if d.startswith("svf") else np.log(np.maximum(raw, 0.0) + (1.0 if d.startswith("rough") else 0.1))
        return X
    srt = [np.sort(P.E[r]) for r in c["rows"]]
    def tf_pct(X):
        return np.column_stack([np.searchsorted(srt[jj], X[:, jj].astype(np.float32), side="left") / n for jj in range(D)]).astype(np.float64)
    for key, label, tf in (("wide_transform_log", f"Transformation: log of the skewed variables ({', '.join(logged)})", tf_log),
                           ("wide_transform_percentile", "Transformation: every variable as its percentile on Earth", tf_pct)):
        cal = cal_from([earth_moments(tf)[0]], c); tests.append((key, label, dict(m=cal[0], s=cal[1], A=cal[2], tf=tf)))
    q = np.array([np.percentile(P.E[r], [25, 50, 75]) for r in c["rows"]])
    tests.append(("wide_scale_robust", "Scaling: median and interquartile range instead of mean and standard deviation", dict(m=q[:, 1], s=(q[:, 2] - q[:, 0]) / 1.349)))
    # 3) whitening over all variables at once (Mahalanobis distance) instead of group by group
    mu, M2 = earth_moments()[1]; cov = M2 - np.outer(mu, mu); sd = np.sqrt(np.diag(cov))
    tests.append(("wide_whiten_all_variables", "Whitening: all variables together instead of group by group", dict(A=whiten_matrix(cov / np.outer(sd, sd), FLOOR))))
    # 4) how the distance to a target is defined
    tests.append(("wide_dist_centroid", "Distance: to the mean of the target instead of every target cell", dict(agg="centroid")))
    tests.append(("wide_dist_median", "Distance: median over the target cells instead of the mean", dict(agg="median")))
    tests.append(("wide_dist_nearest", "Distance: to the nearest target cell", dict(agg="min")))
    tests.append(("wide_dist_manhattan", "Distance: Manhattan instead of Euclidean", dict(metric="l1")))
    # 5) reference land of Earth
    for key, label, sub in (("wide_land_no_antarctica", "Reference land: without Antarctica (south of 60S)", G.lat > -60.0),
                            ("wide_land_60S_60N", "Reference land: only between 60S and 60N", np.abs(G.lat) < 60.0)):
        cal = cal_from([earth_moments(sub=sub)[0]], c); tests.append((key, label, dict(m=cal[0], s=cal[1], A=cal[2], sub=sub)))
    # 5b) an Earth filter applied BEFORE the distance: only the cells that pass are the reference land (mean, sd and whitening learned on them)
    import earth_filters as EF
    FL = {"bare_ground": "bare ground", "uv": "strong UV-B", "permafrost": "permafrost", "aridity": "hyper-arid", "saline": "saline or evaporite"}
    for name, lab in FL.items():
        sub = np.asarray(EF._states_vec(name, P.epix) == "pass")
        cal = cal_from([earth_moments(sub=sub)[0]], c)
        tests.append((f"filter_{name}", f"Filter before the distance: only {lab} ({100*sub.mean():.1f}% of land, {int(sub.sum())} cells)", dict(m=cal[0], s=cal[1], A=cal[2], sub=sub)))
    # 6) grid size: cells joined in fours (one HEALPix level coarser) once and twice, on Earth and on the target
    for k in (1, 2): tests.append((f"wide_grid_coarser_x{2**k}", f"Grid: cells {2**k} times wider (variables averaged)", dict(coarse=k)))
    path = os.path.join(HERE, "results", f"stress_tests_{body}.json")
    k1 = int(np.ceil(0.01 * n)); main = {}; out = dict(body=body, parent=parent, dims=c["dims"], n_cells=n, tests={})
    if only:
        tests = [x for x in tests if x[0] == "main" or x[0].startswith(only)]; out = json.load(open(path, encoding="utf-8"))
    if climate_summary: out["climate_versions_of_target_temperature_K"] = dict(columns=["temp_level", "temp_range_diurnal", "temp_range_seasonal"], versions=climate_summary)

    def places(RP, radius=None, stat="median"):
        def score(cc):
            if cc.size < MIN_CELLS: return np.nan
            v = RP[:, cc]; ok = np.isfinite(v[0])
            if ok.sum() < MIN_CELLS: return np.nan
            v = v[:, ok]; return float(np.median(v.min(1) if stat == "min" else v.mean(1) if stat == "mean" else np.median(v, axis=1)))
        recs = []
        for i, s in enumerate(sites):
            r = radius or R_KM.get(s["extent"], 25.0); sc = score(nb[r][i])
            if np.isfinite(sc): recs.append(dict(s, score=sc))
        cl = clusters(recs); cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in cl])
        return dict(places=int(cs.size), mean_score=round(float(cs.mean()), 2), better_than_50=int((cs < 50).sum()))

    for key, label, o in tests:
        t1 = time.time(); m, s, A, cols, sh = o.get("m", m0), o.get("s", s0), o.get("A", W0), o.get("cols", allc), o.get("shift", 0.0)
        tf = o.get("tf", lambda X: X); sub = o.get("sub"); kc = o.get("coarse", 0); agg, metric = o.get("agg", "mean"), o.get("metric", "l2")
        VE = np.empty((n, cols.size), dtype=np.float32)
        for i in range(0, n, 400_000): VE[i:i + 400_000] = (((tf(P.E[c["rows"], i:i + 400_000].T.astype(np.float64)) - m) / s) @ A)[:, cols]
        if kc:   # join the cells in fours, kc times: the mean vector of the ranked cells of each wider cell
            par, inv = np.unique(P.epix >> (2 * kc), return_inverse=True); cnt = np.bincount(inv).astype(np.float64)
            VEc = np.column_stack([np.bincount(inv, weights=VE[:, jj].astype(np.float64)) / cnt for jj in range(cols.size)]).astype(np.float32)
        RP = np.empty((len(T), n), dtype=np.float32); per = {}
        for k, (t, X) in enumerate(o.get("T", T).items()):
            V = (((tf(X + sh) - m) / s) @ A)[:, cols]
            if kc:
                _, ti = np.unique(TP[t][1] >> (2 * kc), return_inverse=True); V = np.column_stack([np.bincount(ti, weights=V[:, jj]) / np.bincount(ti) for jj in range(V.shape[1])])
            VT = np.unique(np.round(V.astype(np.float32), 6), axis=0)
            if agg == "centroid": VT = VT.mean(0, keepdims=True)
            src = VEc if kc else VE
            di = mean_dist(src, VT) if (agg in ("mean", "centroid") and metric == "l2") else general(src, VT, agg, metric)
            if kc: di = di[inv]
            mrp = main[t]["rp"] if key != "main" else None
            if sub is not None:   # ranks, best 1% and best cell inside the kept land only; the main map is ranked again inside it
                idx = np.flatnonzero(sub); ks = int(np.ceil(0.01 * idx.size)); RP[k] = np.nan; RP[k, idx] = rank_of(di[idx]) * 100.0
                top = idx[np.argpartition(di[idx], ks)[:ks]]; best = int(idx[np.argmin(di[idx])])
                mt = dict(rp=np.where(sub, mrp, np.nan), top=set(idx[np.argpartition(mrp[idx], ks)[:ks]].tolist()), best=int(idx[np.argmin(main[t]["di"][idx])]))
                tp = set(top.tolist()); a64, b64 = rank_of(mrp[idx]).astype(np.float64), RP[k, idx].astype(np.float64)
            else:
                RP[k] = rank_of(di) * 100.0
                top = np.argpartition(di, k1)[:k1]; best = int(np.argmin(di))
                if key == "main": main[t] = dict(rp=RP[k].copy(), top=set(top.tolist()), best=best, di=di.copy())
                mt = main[t]; tp = set(top.tolist()); a64, b64 = mt["rp"].astype(np.float64), RP[k].astype(np.float64)
            per[t] = dict(rank_correlation=round(float(np.corrcoef(a64, b64)[0, 1]), 4), jaccard_best_1=round(len(tp & mt["top"]) / len(tp | mt["top"]), 3),
                          best_cell=[round(float(G.lat[best]), 2), round(float(G.lon[best]), 2)],
                          best_cell_moved_km=round(gc_km(dict(lat=G.lat[best], lon=G.lon[best]), dict(lat=G.lat[mt["best"]], lon=G.lon[mt["best"]])), 0))
        rc = [v["rank_correlation"] for v in per.values()]; jc = [v["jaccard_best_1"] for v in per.values()]; mv = [v["best_cell_moved_km"] for v in per.values()]
        res = dict(label=label, rank_correlation=dict(median=round(float(np.median(rc)), 3), min=min(rc)), jaccard_best_1=dict(median=round(float(np.median(jc)), 3), min=min(jc)),
                   best_cell_moved_km=dict(median=float(np.median(mv)), max=max(mv), targets_with_same_best_cell=int(sum(x == 0 for x in mv))), known_places=places(RP), targets=per)
        if sub is not None:   # the same places scored on the main map, ranked inside the kept land
            MR = np.full((len(T), n), np.nan, dtype=np.float32); idx = np.flatnonzero(sub)
            for k, t in enumerate(T): MR[k, idx] = rank_of(main[t]["rp"][idx]) * 100.0
            res["known_places_main_map_same_land"] = places(MR); del MR
            res["land_kept"] = dict(cells=int(idx.size), share=round(float(idx.size) / n, 4))
        if "skew" not in out: out["earth_skewness"] = {d: round(v, 2) for d, v in SK.items()}
        out["tests"][key] = res
        if key == "main":
            for st in ("min", "mean"): out["tests"][f"wide_eval_{st}"] = dict(label=f"Evaluation: site scored by the {'best cell' if st == 'min' else 'mean of the cells'} inside its radius", known_places=places(RP, None, st))
        if key == "main" and not only:
            for r in (25.0, 50.0, 100.0): out["tests"][f"radius_{int(r)}km"] = dict(label=f"Evaluation: every site with a {int(r)} km radius", known_places=places(RP, r))
        json.dump(out, open(path, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print(f"{body} {label:58s} r {res['rank_correlation']['median']:.3f} ({res['rank_correlation']['min']:.3f})  J {res['jaccard_best_1']['median']:.2f} ({res['jaccard_best_1']['min']:.2f})"
              f"  moved {res['best_cell_moved_km']['median']:.0f} km (max {res['best_cell_moved_km']['max']:.0f})  places {res['known_places']['mean_score']}  {time.time()-t1:.0f}s", flush=True)
        del VE, RP
    out["seconds"] = round(time.time() - t0, 1); json.dump(out, open(path, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k in ("radius_25km", "radius_50km", "radius_100km"): print(body, out["tests"][k]["label"], out["tests"][k]["known_places"])


if __name__ == "__main__":
    a = sys.argv[1:]; only = a[a.index("--only") + 1] if "--only" in a else None
    for b in ([x for x in a if x in ("moon", "mars")] or ["moon", "mars"]): run(b, only)
