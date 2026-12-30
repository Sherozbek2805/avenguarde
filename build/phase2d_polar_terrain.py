"""
PHASE 2d -- roughness (42 km) and TPI (21 km, 7 km) on POLAR STEREOGRAPHIC caps above 80 degrees latitude.

    python build/phase2d_polar_terrain.py moon|mars|earth [--dry]

WHY (Sherozbek, 26 Dec 2026: "Rebuild and rerun")
    The sky-view factor has used polar stereographic caps above 80 degrees since phase 2c. Roughness and TPI used the
    latitude-longitude grid everywhere, with the window widened east-west by 1/cos(lat). Near a pole that window is a wedge on the
    ground, not a square (7% out of shape at 80 degrees on the Moon, 35% at 88 degrees). One rule for all terrain variables now:
    above 80 degrees latitude they are computed on a polar stereographic grid with a square window.

WHAT IT DOES
    1. Reads the body's elevation source poleward of 77.5 degrees and brings it to the body's working grid (the same step as
       phase 1: Moon 4x4 block mean of LOLA, Mars area mean of the HRSC-MOLA blend to 1/128 degree, Earth ETOPO 15 arc-second tiles).
    2. Reprojects it (area average) to a polar stereographic grid, true scale at the pole, at the working cell size.
    3. Window standard deviation (roughness) and elevation minus window mean (TPI) with SQUARE windows; the half-widths are the
       ones phase 2 uses. A window needs at least half of its cells valid, as in phase 2.
    4. Area-weighted mean (weight 1/k^2, k the stereographic scale) into the HEALPix cells.
    5. Replaces the value of every HEALPix cell whose centre lies poleward of 80 degrees. Cells equatorward of that are untouched.
    The layers as they were are copied to cube/_work/terrain_before_polar/ first. --dry computes and compares but writes nothing.
    The stereographic scale k is at most 1.008 at 80 degrees, so a window is at most 0.8% smaller on the ground than its nominal size.
    Only the three terrain variables that are ranked are rebuilt (B45); slope and the three shorter roughness scales are not ranked.
"""
import glob, json, os, shutil, sys, time
import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.warp import reproject, transform as rtransform
from rasterio.windows import Window
from scipy.ndimage import uniform_filter
from astropy_healpix import HEALPix
import astropy.units as u

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R_M = {"earth": 6371000.0, "moon": 1737400.0, "mars": 3396200.0}
ROWS = {"earth": 43200, "moon": 11520, "mars": 23040}          # rows of the working grid (phase 1)
NSIDE = {"earth": 1024, "moon": 256, "mars": 512}
POLAR_LAT, CAP_EDGE = 80.0, 77.5
WINDOWS = {"roughness_42km": 42.0, "tpi_21km": 21.0, "tpi_7km": 7.0}
MIN_VALID_FRAC = 0.5
BACKUP = os.path.join(ROOT, "cube", "_work", "terrain_before_polar")


def half_for_window(window_km, cell): return max(1, int(round((window_km / cell - 1.0) / 2.0)))      # as phase 2


def band(body, south):
    """elevation on the working grid for the rows between the cap edge and the pole, north row first; (z, top_latitude)"""
    n = int(round((90.0 - CAP_EDGE) * ROWS[body] / 180.0))
    if body == "moon":
        with rasterio.open(os.path.join(ROOT, "Lunar_LRO_LOLA_Global_LDEM_118m_Mar2014.tif")) as ds:
            r0 = ds.height - 4 * n if south else 0
            z = ds.read(1, window=Window(0, r0, ds.width, 4 * n)).astype(np.float32); z[z == -32768] = np.nan; z *= 0.5
        z = np.nanmean(z.reshape(n, 4, z.shape[1] // 4, 4), axis=(1, 3))
    elif body == "mars":
        with rasterio.open(os.path.join(ROOT, "sources", "tier1_terrain", "Mars_HRSC_MOLA_BlendDEM_Global_200mp_v2.tif")) as ds:
            ppd = ds.height / (ds.bounds.top - ds.bounds.bottom); h = int(np.ceil((90.0 - CAP_EDGE) * ppd))
            r0 = ds.height - h if south else 0
            z = ds.read(1, window=Window(0, r0, ds.width, h), out_shape=(n, ROWS[body] * 2), resampling=Resampling.average, masked=True).astype(np.float32).filled(np.nan)
    else:
        tag = "S75" if south else "N90"; tiles = sorted(glob.glob(os.path.join(ROOT, "sources", "etopo_surface", f"ETOPO_2022_v1_15s_{tag}*_surface.tif")))
        if len(tiles) != 24: raise SystemExit(f"STOP: expected 24 ETOPO tiles for {tag}, found {len(tiles)}")
        z = np.full((n, ROWS[body] * 2), np.nan, dtype=np.float32)
        for t in tiles:
            with rasterio.open(t) as ds:
                c0 = int(round((ds.bounds.left + 180.0) * 240)); a = ds.read(1, window=Window(0, ds.height - n if south else 0, ds.width, n) if not south else Window(0, ds.height - n, ds.width, n)).astype(np.float32)
                a[a == ds.nodata] = np.nan; z[:, c0:c0 + ds.width] = a
    return z, (-CAP_EDGE if south else 90.0)


def cap(body, south):
    """the three layers on the HEALPix cells of one cap: {layer: (sum, weight)} accumulated per cell"""
    t0 = time.perf_counter(); R = R_M[body]; cell = (180.0 / ROWS[body]) * (np.pi * R / 1000.0 / 180.0); px = cell * 1000.0
    z, top = band(body, south); ppd = ROWS[body] / 180.0
    src_crs = CRS.from_proj4(f"+proj=longlat +R={R:.1f} +no_defs"); dst_crs = CRS.from_proj4(f"+proj=stere +lat_0={-90 if south else 90} +lon_0=0 +R={R:.1f} +units=m +no_defs")
    half = 2.0 * R * np.tan(np.radians(90.0 - CAP_EDGE) / 2.0) * 1.02; n = int(np.ceil(2 * half / px)); n += n % 2
    dst_tr = from_origin(-n / 2 * px, n / 2 * px, px, px); zs = np.full((n, n), np.nan, dtype=np.float32)
    reproject(z, zs, src_transform=from_origin(-180.0, top, 1.0 / ppd, 1.0 / ppd), src_crs=src_crs, dst_transform=dst_tr, dst_crs=dst_crs,
              resampling=Resampling.average, src_nodata=np.nan, dst_nodata=np.nan, num_threads=4)
    del z
    valid = np.isfinite(zs); off = float(np.nanmean(zs)); zc = np.where(valid, zs - off, 0.0).astype(np.float64); vf = valid.astype(np.float64); out = {}
    for name, km in WINDOWS.items():
        h = half_for_window(km, cell); size = 2 * h + 1
        nv = uniform_filter(vf, size, mode="constant"); ok = (nv >= MIN_VALID_FRAC) & valid
        with np.errstate(invalid="ignore", divide="ignore"):
            m1 = uniform_filter(zc, size, mode="constant") / nv
            if name.startswith("rough"):
                m2 = uniform_filter(zc * zc, size, mode="constant") / nv; out[name] = np.where(ok, np.sqrt(np.maximum(m2 - m1 * m1, 0.0)), np.nan)
            else:
                out[name] = np.where(ok, zc - m1, np.nan)
    xs = (np.arange(n) + 0.5) * px - n / 2 * px; ys = n / 2 * px - (np.arange(n) + 0.5) * px; X, Y = np.meshgrid(xs, ys)
    lons, lats = rtransform(dst_crs, src_crs, X.ravel(), Y.ravel()); lons = np.asarray(lons); lats = np.asarray(lats)
    hp = HEALPix(nside=NSIDE[body], order="nested"); pix = hp.lonlat_to_healpix(lons * u.deg, lats * u.deg)
    k = 2.0 / (1.0 + np.sin(np.radians(np.abs(lats)))); w = 1.0 / k ** 2; acc = {}
    for name, a in out.items():
        a = a.ravel(); g = np.isfinite(a)
        acc[name] = (np.bincount(pix[g], weights=a[g] * w[g], minlength=hp.npix), np.bincount(pix[g], weights=w[g], minlength=hp.npix), np.bincount(pix, weights=w, minlength=hp.npix))
    print(f"  {body} {'S' if south else 'N'} cap: {n}x{n} cells of {cell:.4f} km, halves {[half_for_window(v, cell) for v in WINDOWS.values()]}, {time.perf_counter()-t0:.0f} s", flush=True)
    return acc


def main():
    body = sys.argv[1]; dry = "--dry" in sys.argv; hp = HEALPix(nside=NSIDE[body], order="nested")
    plat = hp.healpix_to_lonlat(np.arange(hp.npix))[1].to_value(u.deg); summary = dict(body=body, polar_lat=POLAR_LAT, cap_edge_lat=CAP_EDGE, layers={})
    caps = {s: cap(body, s) for s in (False, True)}
    for name in WINDOWS:
        f = os.path.join(ROOT, "cube", "healpix", f"{body}_{name}_nside{NSIDE[body]}.npy"); old = np.load(f); new = old.copy(); e = {}
        for south, acc in caps.items():
            s, wv, wall = acc[name]; sel = (plat < -POLAR_LAT) if south else (plat > POLAR_LAT)
            with np.errstate(invalid="ignore", divide="ignore"):
                val = np.where(wv >= MIN_VALID_FRAC * np.maximum(wall, 1e-12), s / wv, np.nan)
            if not np.isfinite(val[sel]).all(): raise SystemExit(f"STOP: {name} {'S' if south else 'N'}: {int((~np.isfinite(val[sel])).sum())} cells poleward of {POLAR_LAT} have no value")
            o = old[sel].astype(np.float64); v = val[sel]; g = np.isfinite(o); d = np.abs(v[g] - o[g])
            e["S" if south else "N"] = dict(cells=int(sel.sum()), r=round(float(np.corrcoef(v[g], o[g])[0, 1]), 4), median_abs_diff=round(float(np.median(d)), 2), p95_abs_diff=round(float(np.percentile(d, 95)), 2),
                                            max_abs_diff=round(float(d.max()), 1), old_median=round(float(np.median(o[g])), 2), new_median=round(float(np.median(v[g])), 2))
            new[sel] = v.astype(old.dtype)
        summary["layers"][name] = e; print(" ", name, e, flush=True)
        if not dry:
            os.makedirs(BACKUP, exist_ok=True); b = os.path.join(BACKUP, os.path.basename(f))
            if not os.path.exists(b): shutil.copy2(f, b)
            np.save(f, new)
    summary["written"] = not dry; summary["built_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    json.dump(summary, open(os.path.join(ROOT, "cube", "_work" if dry else "healpix", f"{body}_polar_terrain_summary.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
