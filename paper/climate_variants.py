"""Other versions of the Mars temperature of a target, for the sensitivity analysis (27 Dec 2026). Used by stress_tests.py.
  mcd                 the Mars Climate Database v6.2 surface temperature (12 seasons x 12 local times, 5.6 x 3.8 deg grid), read at each cell
  uniform_<input>     our own model (the KRC lookup table of build/phase3f_mars_temperature.py) with ONE input replaced by its median over Mars:
                      thermal inertia, albedo, elevation, dust opacity.  'own' recomputes the model unchanged (a check against the stored layers).
The three variables keep their definitions: level = mean over seasons of the daily mean; day-night swing = mean over seasons of (max - min over
12 local times); seasonal swing = max - min over seasons of the daily mean.
"""
import glob, os, sys
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HP = os.path.join(ROOT, "cube", "healpix"); NSIDE = 512
sys.path.insert(0, os.path.join(ROOT, "build"))


def lonlat(pix):
    from astropy import units as u
    from astropy_healpix import HEALPix
    lon, lat = HEALPix(nside=NSIDE, order="nested").healpix_to_lonlat(np.asarray(pix))
    lon = lon.to_value(u.deg); return np.where(lon > 180.0, lon - 360.0, lon), lat.to_value(u.deg)


def three(daily_mean, swing):
    """(seasons, cells) arrays -> (cells, 3): level, day-night swing, seasonal swing"""
    return np.column_stack([daily_mean.mean(0), swing.mean(0), daily_mean.max(0) - daily_mean.min(0)])


def mcd(lon, lat):
    files = sorted(glob.glob(os.path.join(ROOT, "sources", "mcd_prototype", "tsurf_ls*_lt*.txt"))); assert len(files) == 144, len(files)
    cube = {}
    for f in files:
        rows = [l for l in open(f, encoding="utf-8") if not l.startswith("#")]
        glat = np.array(rows[0].split("||")[1].split(), dtype=float)
        body = [l.split("||") for l in rows[1:] if "||" in l]
        glon = np.array([float(a) for a, _ in body]); val = np.array([b.split() for _, b in body], dtype=float)      # (lon, lat)
        b = os.path.basename(f); cube[(int(b[8:11]), int(b[14:16]))] = val
    ls = sorted({k[0] for k in cube}); lt = sorted({k[1] for k in cube}); pts = np.column_stack([lon, lat])
    ts = np.array([[RGI((glon, glat), cube[(a, b)], bounds_error=False, fill_value=None)(pts) for b in lt] for a in ls])   # (Ls, LT, cells)
    return three(ts.mean(1), ts.max(1) - ts.min(1))


def krc(pix, lat, replace=None):
    import phase3f_mars_temperature as F
    tb = np.load(F.TABLE); ls_ax, ti_ax, alb_ax, elev_ax, lat_ax, tau_ax = (tb[k] for k in ("ls", "ti", "albedo", "elev_km", "lat", "tau"))
    L = {k: np.load(os.path.join(HP, f"mars_{n}_nside{NSIDE}.npy")) for k, n in (("ti", "thermal_inertia"), ("albedo", "albedo"), ("elev", "elevation"))}
    L["elev"] = L["elev"] / 1000.0
    lon_all, lat_all = F.pixel_lonlat(); tau_map, dlat, dlon, _ = F.dust_tau_ref(ls_ax)
    dlon_ext = np.concatenate([dlon, [dlon[0] + 360.0]]); lon_px = lon_all[pix]; lon_q = np.where(lon_px < dlon[0], lon_px + 360.0, lon_px)
    q = {k: v[pix].astype(np.float64) for k, v in L.items()}
    tau = np.array([RGI((dlat, dlon_ext), np.concatenate([tau_map[i], tau_map[i][:, :1]], axis=1), bounds_error=False, fill_value=None)(
        np.column_stack([np.clip(lat, dlat.min(), dlat.max()), lon_q])) for i in range(ls_ax.size)])
    if replace in q: q[replace] = np.full(pix.size, np.nanmedian(L[replace]))
    if replace == "dust": tau = np.repeat(np.median(tau_map, axis=(1, 2))[:, None], pix.size, axis=1)
    axes = (np.log(ti_ax), alb_ax, elev_ax, lat_ax, tau_ax); dm, sw = [], []
    for i in range(ls_ax.size):
        p = np.column_stack([np.log(np.clip(q["ti"], ti_ax[0], ti_ax[-1])), q["albedo"], np.clip(q["elev"], elev_ax[0], elev_ax[-1]),
                             np.clip(lat, lat_ax[0], lat_ax[-1]), np.clip(tau[i], tau_ax[0], tau_ax[-1])])
        ts = RGI(axes, tb["ts"][i], bounds_error=False, fill_value=None)(p)
        sw.append(ts.max(1) - ts.min(1)); dm.append(RGI(axes, tb["ts_mean"][i], bounds_error=False, fill_value=None)(p))
    return three(np.array(dm), np.array(sw))


def variants(pix_by_target):
    """{key: (label, {target: (cells, 3) kelvin})} plus a summary of what each version does to the targets' temperatures"""
    stored = [np.load(os.path.join(HP, f"mars_{n}_nside{NSIDE}.npy")) for n in ("temp_level", "temp_range_diurnal", "temp_range_seasonal")]
    spec = [("own", "Climate model: our model recomputed (check)", None), ("mcd", "Climate model: Mars Climate Database instead of our model", "mcd"),
            ("uniform_ti", "Climate model: uniform thermal inertia", "ti"), ("uniform_albedo", "Climate model: uniform albedo", "albedo"),
            ("uniform_elev", "Climate model: uniform elevation", "elev"), ("uniform_dust", "Climate model: uniform dust opacity", "dust")]
    out, summ = {}, {}
    for key, label, rep in spec:
        vals, s = {}, {}
        for t, pix in pix_by_target.items():
            pix = np.asarray(pix, dtype=np.int64); lon, lat = lonlat(pix)
            v = mcd(lon, lat) if rep == "mcd" else krc(pix, lat, rep)
            ref = np.column_stack([a[pix] for a in stored]); ok = np.isfinite(v).all(1)
            if key == "own": assert np.nanmedian(np.abs(v - ref)) < 0.05, (t, np.nanmedian(np.abs(v - ref), axis=0))
            v[~ok] = ref[~ok]                     # a cell the table cannot model keeps its stored value
            vals[t] = v; s[t] = dict(median=[round(float(x), 2) for x in np.median(v, 0)], median_change=[round(float(x), 2) for x in np.median(v - ref, 0)])
        out[key] = (label, vals); summ[key] = s
    return out, summ


if __name__ == "__main__":
    import json
    sys.path.insert(0, os.path.join(ROOT, "engine")); from analog_engine import Pairing
    P = Pairing("mars"); o, s = variants({t: P.usable_pixels("earth_mars", g["healpix_pixels"]) for t, g in P.targets.items()})
    print(json.dumps(s, indent=1))
