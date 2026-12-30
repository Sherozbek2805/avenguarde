"""Sensitivity test: Earth's land WITH the two ice sheets (28 Dec 2026).
    python paper/ice_test.py [moon] [mars]  ->  paper/results/ice_test_<body>.json
The ice sheets have terrain (of the ice surface) and temperature but no composition, so every version here uses terrain and
temperature only. Three versions per target:
  base              ice-free land, as ranked in the paper but without composition
  ice_same_scaling  ice-free land + ice cells; mean, sd and whitening unchanged (learned on ice-free land)
  ice_relearned     ice-free land + ice cells; mean, sd and whitening learned again on all of them
Ice cells: not ranked today, terrain and temperature present (temperature support >= 0.5), ice-free-land fraction < 0.5,
and south of 60S or inside the Greenland box (north of 59.5N, 74W to 11W)."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing, rank_of, GROUP  # noqa: E402
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS  # noqa: E402
from validation_main import clusters  # noqa: E402
import stress_tests as ST  # noqa: E402
HPX = os.path.join(ROOT, "cube", "healpix")


def run(body):
    P = Pairing(body); parent = ST.PARENT[body]; c = P.cal(parent); dims = c["dims"]; D = len(dims)
    gr = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}
    cols = np.array([j for j, d in enumerate(dims) if GROUP[d] != "composition"]); names = [dims[j] for j in cols]
    lo = np.array([P.var[d]["lo"] for d in dims]); hi = np.array([P.var[d]["hi"] for d in dims])
    L = lambda f: np.load(os.path.join(HPX, f"earth_{f}_nside1024.npy"), mmap_mode="r")
    G0 = EarthGeo(P); N = L(names[0]).shape[0]
    from astropy_healpix import HEALPix
    lon, lat = HEALPix(nside=1024, order="nested").healpix_to_lonlat(np.arange(N)); lat = lat.deg; lon = ((lon.deg + 180.0) % 360.0) - 180.0
    ok = np.ones(N, bool)
    for d in names: ok &= np.isfinite(np.asarray(L(d)))
    ok &= np.asarray(L("temp_level_support")) >= 0.5; ok[P.epix] = False; ok &= np.asarray(L("reference_mask")) < 0.5
    ant = lat < -60.0; grn = (lat > 59.5) & (lon > -74.0) & (lon < -11.0)
    ipix = np.flatnonzero(ok & (ant | grn)); n0, n1 = P.n, ipix.size
    # raw layers -> min-max positions, checked against the stored positions of ranked cells
    chk = P.epix[::997]
    for j in cols:
        a = (np.asarray(L(dims[j])[chk], dtype=np.float64) - lo[j]) / (hi[j] - lo[j]); b = P.E[c["rows"][j]][::997]
        assert np.median(np.abs(a - b)) < 1e-4, (dims[j], np.median(np.abs(a - b)))
    XI = np.zeros((n1, D)); raw_ice = {}
    for j in cols:
        v = np.asarray(L(dims[j])[ipix], dtype=np.float64); raw_ice[dims[j]] = v; XI[:, j] = (v - lo[j]) / (hi[j] - lo[j])
    XE = P.E[c["rows"]].T.astype(np.float64)                                   # ranked cells, all dims
    upix = np.concatenate([P.epix, ipix]); is_ice = np.r_[np.zeros(n0, bool), np.ones(n1, bool)]
    ulat, ulon = lat[upix], lon[upix]; reg = np.where(~is_ice, "ice-free land", np.where(ulat < 0, "Antarctic ice", "Greenland ice"))
    GU = EarthGeo(type("X", (), {"epix": upix})()); sites = load_sites()[f"{body}_sites"]
    nbU = [GU.cols_within(s["lat"], s["lon"], R_KM.get(s["extent"], 25.0)) for s in sites]

    def places(RP):
        recs = []
        for s, cc in zip(sites, nbU):
            if cc.size >= MIN_CELLS: recs.append(dict(s, score=float(np.median(np.median(RP[:, cc], axis=1)))))
        cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in clusters(recs)])
        return dict(places=int(cs.size), mean_score=round(float(cs.mean()), 2), better_than_50=int((cs < 50).sum()))

    m0, s0, W0 = c["mean"], c["sd"], c["W"]
    XU = np.vstack([XE, XI]); pm = {}
    for g, (a, b) in gr.items():
        pm[g] = ST.moments(XU[:, a:b]) if GROUP[dims[a]] != "composition" else ST.moments(XE[:, a:b])
    m1, s1, W1 = ST.cal_from([pm], c)
    TP = {t: ST.target_raw(P, c, P.usable_pixels(parent, tgt["healpix_pixels"])) for t, tgt in P.targets.items()}
    jt = dims.index("temp_level"); K = lambda x: x * (hi[jt] - lo[jt]) + lo[jt]
    out = dict(body=body, variables=names, cells=dict(ice_free=int(n0), ice=int(n1), antarctic_ice=int((ulat[n0:] < 0).sum()), greenland_ice=int((ulat[n0:] > 0).sum())),
               earth_temp_level_K=dict(coldest_ice_free=round(float(K(XE[:, jt]).min()), 1), coldest_with_ice=round(float(raw_ice["temp_level"].min()), 1),
                                       ice_percentiles_1_10_50_90=[round(float(x), 1) for x in np.percentile(raw_ice["temp_level"], [1, 10, 50, 90])]),
               ice_medians={d: round(float(np.median(v)), 3) for d, v in raw_ice.items()}, targets={})
    RPs = {k: np.empty((len(TP), n0 + n1), dtype=np.float32) for k in ("ice_same_scaling", "ice_relearned")}; RPb = np.empty((len(TP), n0), dtype=np.float32)
    for k, (t, (X, _)) in enumerate(TP.items()):
        res = dict(target_temp_level_K=round(float(np.median(K(X[:, jt]))), 1))
        vec = lambda Z, m, s, A: (((Z - m) / s) @ A)[:, cols].astype(np.float32)
        VT = np.unique(np.round(vec(X, m0, s0, W0), 6), axis=0)
        d_base = ST.mean_dist(vec(XE, m0, s0, W0), VT); RPb[k] = rank_of(d_base) * 100.0; b0 = int(np.argmin(d_base))
        res["base"] = dict(best_cell=[round(float(G0.lat[b0]), 2), round(float(G0.lon[b0]), 2)], best_distance=round(float(d_base[b0]), 3))
        for key, (m, s, A) in (("ice_same_scaling", (m0, s0, W0)), ("ice_relearned", (m1, s1, W1))):
            VT = np.unique(np.round(vec(X, m, s, A), 6), axis=0)
            du = np.r_[ST.mean_dist(vec(XE, m, s, A), VT), ST.mean_dist(vec(XI, m, s, A), VT)]; rp = rank_of(du) * 100.0; RPs[key][k] = rp
            k1 = int(np.ceil(0.01 * du.size)); k5 = int(np.ceil(0.05 * du.size)); o = np.argsort(du); b = int(o[0])
            share = lambda idx: {r: round(100.0 * float((reg[idx] == r).mean()), 1) for r in ("ice-free land", "Antarctic ice", "Greenland ice")}
            res[key] = dict(best_cell=[round(float(ulat[b]), 2), round(float(ulon[b]), 2)], best_cell_is=str(reg[b]), best_distance=round(float(du[b]), 3),
                            best_distance_vs_base=round(float(du[b] / d_base[b0]), 3), best_1_percent=share(o[:k1]), best_5_percent=share(o[:k5]),
                            percentile_of_previous_best_cell=round(float(rp[b0]), 3), ice_cells_better_than_previous_best=int((du[n0:] < du[b0]).sum()),
                            rank_correlation_on_ice_free_land=round(float(np.corrcoef(rank_of(du[:n0]).astype(np.float64), RPb[k].astype(np.float64))[0, 1]), 4),
                            best_ice_free_cell=[round(float(ulat[int(np.argmin(du[:n0]))]), 2), round(float(ulon[int(np.argmin(du[:n0]))]), 2)])
        out["targets"][t] = res
        print(body, t, res["target_temp_level_K"], "K | same scaling:", res["ice_same_scaling"]["best_cell"], res["ice_same_scaling"]["best_cell_is"], res["ice_same_scaling"]["best_1_percent"],
              "dist x", res["ice_same_scaling"]["best_distance_vs_base"], "| relearned:", res["ice_relearned"]["best_cell"], res["ice_relearned"]["best_1_percent"], flush=True)
    RB = np.full((len(TP), n0 + n1), np.nan, dtype=np.float32); RB[:, :n0] = RPb
    nbU0 = [cc[cc < n0] for cc in nbU]; nbU_save = nbU
    nbU = nbU0; out["known_places"] = dict(base=places(RB)); nbU = nbU_save
    def places_u(RP):
        recs = []
        for s, cc in zip(sites, nbU_save):
            if cc.size >= MIN_CELLS: recs.append(dict(s, score=float(np.median(np.median(RP[:, cc], axis=1)))))
        cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in clusters(recs)])
        return dict(places=int(cs.size), mean_score=round(float(cs.mean()), 2), better_than_50=int((cs < 50).sum()))
    def places_b():
        recs = []
        for s, cc in zip(sites, nbU0):
            if cc.size >= MIN_CELLS: recs.append(dict(s, score=float(np.median(np.median(RPb[:, cc], axis=1)))))
        cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in clusters(recs)])
        return dict(places=int(cs.size), mean_score=round(float(cs.mean()), 2), better_than_50=int((cs < 50).sum()))
    out["known_places"] = dict(base=places_b(), **{k: places_u(v) for k, v in RPs.items()})
    print(body, out["cells"], out["earth_temp_level_K"], out["known_places"])
    json.dump(out, open(os.path.join(HERE, "results", f"ice_test_{body}.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    for b in ([x for x in sys.argv[1:] if x in ("moon", "mars")] or ["moon", "mars"]): run(b)
