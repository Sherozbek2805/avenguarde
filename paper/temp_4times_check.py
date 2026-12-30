"""Usage: python paper/temp_4times_check.py [build|compare|all]  ->  paper/results/temp_4times_check.json

Like-for-like temperature check (Methodology gaps audit, must-do 3, 16 Dec 2026).
Earth temperature is MODIS: 4 samples a day at about 01:30, 10:30, 13:30, 22:30 local solar time;
level = mean of the 4, daily range = max - min of the 4 (then averaged over months).
Here the Moon (Diviner 96 local-time bins) and Mars (KRC model, 12 local times x 12 Ls) are sampled
the SAME way: the 4 MODIS local times, level = mean of 4, daily range = max - min of 4;
Mars: averaged over Ls, seasonal = max - min over Ls of the 4-sample daily mean.
Moon local times are lunar local solar time (24 'hours' per lunation).
The rankings are then recomputed with these layers in place of the current ones and compared
(Spearman of all Earth cells, Jaccard of the best 1%), for every target, both ranking systems.
Nothing in cube/ or runs/ is changed; the alternative layers go to cube/_work/temp_4times/."""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "build")); sys.path.insert(0, os.path.join(ROOT, "engine"))
W = os.path.join(ROOT, "cube", "_work", "temp_4times"); os.makedirs(W, exist_ok=True)
MODIS_LT = (1.5, 10.5, 13.5, 22.5)

def regrid(layers, lat, lon, ns):
    from phase3_thermal import bin_grid, sample_grid
    acc = bin_grid(layers, lat, lon, ns, layers); filled, _ = sample_grid(layers, lat, lon, ns)
    out = {}
    for nm in layers:
        arr, _, _ = acc.finish(nm); gap = ~np.isfinite(arr) & np.isfinite(filled[nm]); arr[gap] = filled[nm][gap]; out[nm] = arr.astype(np.float32)
    return out

def build_moon():
    from diviner_tbol import read_band, BANDS, GCP, FILL, NLT
    ltc = 0.125 + 0.25 * np.arange(NLT)
    lev = np.full((360, 720), np.nan); rng = np.full((360, 720), np.nan)
    for b in BANDS:
        lon, lat, lt, tb = read_band(os.path.join(GCP, f"global_cumul_avg_cyl_{b}_002.tab"))
        v = np.where(np.isin(tb, FILL), np.nan, tb)
        li = np.rint((lat + 90.0 - 0.25) / 0.5).astype(np.int64); oi = np.rint((lon + 180.0 - 0.25) / 0.5).astype(np.int64) % 720
        ti = np.rint((lt - 0.125) / 0.25).astype(np.int64); rows = np.unique(li)
        Y = np.full((rows.size, 720, NLT), np.nan); Y[np.searchsorted(rows, li), oi, ti] = v; Y = Y.reshape(-1, NLT)
        S = np.full((Y.shape[0], 4), np.nan)
        for r in range(Y.shape[0]):
            ok = np.isfinite(Y[r])
            if ok.sum() >= 2: S[r] = np.interp(MODIS_LT, ltc[ok], Y[r, ok], period=24.0)
        lev[rows[:, None], np.arange(720)[None, :]] = S.mean(1).reshape(rows.size, 720)
        rng[rows[:, None], np.arange(720)[None, :]] = (S.max(1) - S.min(1)).reshape(rows.size, 720)
        print("  moon", b, flush=True)
    lev, rng = lev[::-1], rng[::-1]                               # row 0 = north
    lat = 90.0 - (np.arange(360) + 0.5) * 0.5; lon = -180.0 + (np.arange(720) + 0.5) * 0.5
    out = regrid(dict(temp_level=lev, temp_range_diurnal=rng), lat, lon, 256)
    for k, a in out.items(): np.save(os.path.join(W, f"moon_{k}.npy"), a)

def build_mars():
    import phase3f_mars_temperature as F
    from scipy.interpolate import RegularGridInterpolator as RGI
    tb = np.load(F.TABLE); ls_ax, ti_ax, alb_ax, elev_ax, lat_ax, tau_ax, lt_ax = (tb[k] for k in ("ls", "ti", "albedo", "elev_km", "lat", "tau", "local_time"))
    lon_px, lat_px = F.pixel_lonlat(); NS = F.NSIDE; HP = F.HP
    ti = np.load(os.path.join(HP, f"mars_thermal_inertia_nside{NS}.npy")); elev = np.load(os.path.join(HP, f"mars_elevation_nside{NS}.npy")) / 1000.0
    alb = F.build_albedo()[0]; tau_map, dlat, dlon, _ = F.dust_tau_ref(ls_ax)
    dlon_ext = np.concatenate([dlon, [dlon[0] + 360.0]]); lon_q = np.where(lon_px < dlon[0], lon_px + 360.0, lon_px)
    tau_px = np.empty((ls_ax.size, lon_px.size), dtype=np.float32)
    for i in range(ls_ax.size):
        grid = np.concatenate([tau_map[i], tau_map[i][:, :1]], axis=1)
        tau_px[i] = RGI((dlat, dlon_ext), grid, bounds_error=False, fill_value=None)(np.column_stack([np.clip(lat_px, dlat.min(), dlat.max()), lon_q]))
    idx = np.where(np.isfinite(ti) & np.isfinite(alb) & np.isfinite(elev))[0]
    lti = np.log(np.clip(ti[idx], ti_ax[0], ti_ax[-1])); alb_q = alb[idx]; elev_q = np.clip(elev[idx], elev_ax[0], elev_ax[-1]); lat_q = np.clip(lat_px[idx], lat_ax[0], lat_ax[-1])
    # weights mapping the 12 model local times (0,2,..,22 h) onto the 4 MODIS times, circular linear
    Wt = np.zeros((12, 4))
    for j, t in enumerate(MODIS_LT):
        k = int(t // 2) % 12; f = (t - 2 * (t // 2)) / 2.0; Wt[k, j] += 1 - f; Wt[(k + 1) % 12, j] += f
    axes = (np.log(ti_ax), alb_ax, elev_ax, lat_ax, tau_ax)
    dmean = np.empty((ls_ax.size, idx.size), np.float32); diu = np.empty_like(dmean)
    for i in range(ls_ax.size):
        tq = np.clip(tau_px[i, idx], tau_ax[0], tau_ax[-1]); f_ts = RGI(axes, tb["ts"][i], bounds_error=False, fill_value=None)
        for c0 in range(0, idx.size, 400_000):
            c1 = min(idx.size, c0 + 400_000)
            s4 = f_ts(np.column_stack([lti[c0:c1], alb_q[c0:c1], elev_q[c0:c1], lat_q[c0:c1], tq[c0:c1]])) @ Wt
            dmean[i, c0:c1] = s4.mean(1); diu[i, c0:c1] = s4.max(1) - s4.min(1)
        print(f"  mars Ls {ls_ax[i]:.0f}", flush=True)
    for nm, v in (("temp_level", dmean.mean(0)), ("temp_range_diurnal", diu.mean(0)), ("temp_range_seasonal", dmean.max(0) - dmean.min(0))):
        a = np.full(ti.size, np.nan, np.float32); a[idx] = v; np.save(os.path.join(W, f"mars_{nm}.npy"), a)

def compare():
    from analog_engine import Pairing, mean_dist
    from scipy.stats import spearmanr
    res = {}
    for body in ("moon", "mars"):
        Po = Pairing(body); Pn = Pairing(body); Pn.Bd = Pn.Bd.copy()
        tv = ["temp_level", "temp_range_diurnal"] + (["temp_range_seasonal"] if body == "mars" else [])
        lay = {}
        for v in tv:
            lo, hi = Po.var[v]["lo"], Po.var[v]["hi"]; new = np.load(os.path.join(W, f"{body}_{v}.npy")).astype(np.float64)
            old = np.load(os.path.join(ROOT, "cube", "healpix", f"{body}_{v}_nside{256 if body == 'moon' else 512}.npy")).astype(np.float64)
            Pn.Bd[Po.names.index(v)] = ((new - lo) / (hi - lo)).astype(Pn.Bd.dtype); lay[v] = (old, new)
        res[body] = {}
        for t, tgt in Po.targets.items():
            pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
            r = dict(target_median_old_new={v: [round(float(np.nanmedian(o[pix])), 1), round(float(np.nanmedian(n[pix])), 1)] for v, (o, n) in lay.items()})
            for system in ("all_variables", "earth_reachable_only"):
                info, _ = Po.ranking(t, tgt["primary_construction"], system); sid = info["ranking_set"]
                if not any(v in Po.cal(sid)["dims"] for v in tv): r[system] = "no temperature variable in this set: identical"; continue
                d = {}
                for tag, P in (("old", Po), ("new", Pn)):
                    c = P.cal(sid); VE = P.earth_vectors(sid); VT, _ = P.body_vectors(c, pix); d[tag] = mean_dist(VE, VT.astype(np.float32))
                q = lambda x: set(np.where(x <= np.quantile(x, 0.01))[0].tolist())
                a, b = q(d["old"]), q(d["new"]); jo = np.argmin(d["old"]); jn = np.argmin(d["new"])
                U = Po.geo()["U"] if False else None
                r[system] = dict(spearman=round(float(spearmanr(d["old"], d["new"]).correlation), 4), jaccard_top1pct=round(len(a & b) / len(a | b), 3),
                                 best_cell_same=bool(jo == jn), best_cell_new_rank_in_old_pct=round(float((d["old"] < d["old"][jn]).mean() * 100), 3))
            res[body][t] = r; print(body, t, r, flush=True)
    for body in res:
        for system in ("all_variables", "earth_reachable_only"):
            js = [v[system]["jaccard_top1pct"] for v in res[body].values() if isinstance(v.get(system), dict)]
            ss = [v[system]["spearman"] for v in res[body].values() if isinstance(v.get(system), dict)]
            if js: res[body][f"_summary_{system}"] = dict(jaccard_min=min(js), jaccard_median=float(np.median(js)), jaccard_max=max(js), spearman_min=min(ss), spearman_max=max(ss))
    json.dump(res, open(os.path.join(HERE, "results", "temp_4times_check.json"), "w"), indent=1); print("saved")

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    t0 = time.perf_counter()
    if what in ("build", "all"): build_moon(); build_mars()
    if what in ("compare", "all"): compare()
    print(f"done in {(time.perf_counter() - t0) / 60:.1f} min")
