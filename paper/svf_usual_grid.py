"""Sky-view factor above 80 degrees on the USUAL latitude-longitude grid (27 Dec 2026), for the sensitivity test
"usual grid above 80 degrees". The stored SVF uses polar stereographic caps there; roughness and TPI had a usual-grid version
(the layers before the polar rebuild) but SVF did not, so that test changed three terrain variables and left SVF as it was.

    python paper/svf_usual_grid.py moon|mars|earth
  -> cube/_work/head_layers/<body>_svf_30km_nside<N>.npy   the stored layer, with every HEALPix cell whose centre lies poleward
                                                            of 80 degrees replaced by the usual-grid value
  -> paper/results/svf_usual_grid_<body>.json               checks

Same kernel as build/phase2c_svf.py (16 azimuths, 30 km, 2x2 block mean of the working grid, column step widened by 1/cos(lat)).
The working DEMs of phase 1 are no longer on disk, so elevation is read from the sources as build/phase2d_polar_terrain.py does,
in pieces to keep memory low. On Earth, cells below sea level are set to 0 m (the stored layer used the land mask, which is
also no longer on disk). Two checks say whether this reproduction is faithful:
  A  usual grid here against the stored layer between 78.5 and 79.5 degrees, where the stored layer is on the usual grid too
  B  polar caps computed here against the stored layer poleward of 80 degrees
"""
import glob, json, os, sys, time
import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.warp import reproject, transform as rtransform
from rasterio.windows import Window
from astropy_healpix import HEALPix
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "build")); sys.path.insert(0, os.path.join(ROOT, "engine"))
from phase2c_svf import svf_kernel, RADIUS_KM  # noqa: E402
import gpu_guard  # noqa: E402  (only its low-memory pause is used here)
R_M = {"earth": 6371000.0, "moon": 1737400.0, "mars": 3396200.0}; ROWS = {"earth": 43200, "moon": 11520, "mars": 23040}; NSIDE = {"earth": 1024, "moon": 256, "mars": 512}
EDGE = 77.5; POLAR = 80.0; CORE = 128


def band2(body, south):
    """elevation on the 2x2-block-mean working grid ('1 km') from the cap edge to the pole, north row first"""
    n2 = int(round((90.0 - EDGE) * ROWS[body] / 180.0)) // 2; W2 = ROWS[body]
    if body == "moon":
        out = np.empty((n2, W2), dtype=np.float32)
        with rasterio.open(os.path.join(ROOT, "Lunar_LRO_LOLA_Global_LDEM_118m_Mar2014.tif")) as ds:
            r0 = ds.height - 8 * n2 if south else 0
            for i in range(0, n2, 50):
                m = min(50, n2 - i); z = ds.read(1, window=Window(0, r0 + 8 * i, ds.width, 8 * m)).astype(np.float32); z[z == -32768] = np.nan; z *= 0.5
                out[i:i + m] = np.nanmean(z.reshape(m, 8, W2, 8), axis=(1, 3)); del z
    elif body == "mars":
        with rasterio.open(os.path.join(ROOT, "sources", "tier1_terrain", "Mars_HRSC_MOLA_BlendDEM_Global_200mp_v2.tif")) as ds:
            ppd = ds.height / (ds.bounds.top - ds.bounds.bottom); h = int(np.ceil((90.0 - EDGE) * ppd)); r0 = ds.height - h if south else 0
            out = ds.read(1, window=Window(0, r0, ds.width, h), out_shape=(n2, W2), resampling=Resampling.average, masked=True).astype(np.float32).filled(np.nan)
    else:
        tag = "S75" if south else "N90"; tiles = sorted(glob.glob(os.path.join(ROOT, "sources", "etopo_surface", f"ETOPO_2022_v1_15s_{tag}*_surface.tif")))
        if len(tiles) != 24: raise SystemExit(f"STOP: expected 24 ETOPO tiles for {tag}, found {len(tiles)}")
        out = np.full((n2, W2), np.nan, dtype=np.float32)
        for t in tiles:
            with rasterio.open(t) as ds:
                c0 = int(round((ds.bounds.left + 180.0) * 240)); a = ds.read(1, window=Window(0, ds.height - 2 * n2 if south else 0, ds.width, 2 * n2)).astype(np.float32)
                if ds.nodata is not None: a[a == ds.nodata] = np.nan
                a[a < 0] = 0.0                                         # the sea is a surface
                out[:, c0 // 2:(c0 + ds.width) // 2] = np.nanmean(a.reshape(n2, 2, ds.width // 2, 2), axis=(1, 3)); del a
    return out, (-EDGE if south else 90.0)


def run(body):
    t0 = time.time(); R = R_M[body]; ns = NSIDE[body]; hp = HEALPix(nside=ns, order="nested"); npix = hp.npix
    cell2 = 2.0 * (180.0 / ROWS[body]) * (np.pi * R / 1000.0 / 180.0); K = int(round(RADIUS_KM / cell2)); ppd2 = ROWS[body] / 360.0
    plon, plat = hp.healpix_to_lonlat(np.arange(npix)); plat = plat.deg
    stored = np.load(os.path.join(ROOT, "cube", "healpix", f"{body}_svf_30km_nside{ns}.npy")).astype(np.float64)
    su = np.zeros(npix); wu = np.zeros(npix); sp = np.zeros(npix); wp = np.zeros(npix)
    for south in (True, False):
        z, top = band2(body, south); n2, W2 = z.shape
        lat2 = top - (np.arange(n2) + 0.5) / ppd2; lon2 = -180.0 + (np.arange(W2) + 0.5) / ppd2; cos2 = np.maximum(np.cos(np.radians(lat2)), 1e-9)
        # ---- usual grid: bands of CORE rows with K halo rows, as in phase 2c
        rows = np.flatnonzero(np.abs(lat2) > 78.4)
        for c0 in range(int(rows[0]), int(rows[-1]) + 1, CORE):
            gpu_guard.wait_memory(); c1 = min(int(rows[-1]) + 1, c0 + CORE); e0, e1 = max(0, c0 - K), min(n2, c1 + K)
            cos_band = float(np.cos(np.radians(lat2[(c0 + c1) // 2])))
            s = svf_kernel(z[e0:e1], c0 - e0, c1 - e0, cell2, K, cos2[e0:e1], cos_band, wrap=True)
            LO, LA = np.meshgrid(lon2, lat2[c0:c1]); pix = hp.lonlat_to_healpix(LO.ravel() * u.deg, LA.ravel() * u.deg); w = np.repeat(cos2[c0:c1], W2); v = s.ravel(); g = np.isfinite(v)
            su += np.bincount(pix[g], weights=v[g] * w[g], minlength=npix); wu += np.bincount(pix[g], weights=w[g], minlength=npix); del s, LO, LA, pix, w, v
        # ---- polar stereographic cap from the same elevation (check B)
        gpu_guard.wait_memory(); px = cell2 * 1000.0; half = 2.0 * R * np.tan(np.radians(90.0 - EDGE) / 2.0) * 1.02; n = int(np.ceil(2 * half / px)); n += n % 2
        src = CRS.from_proj4(f"+proj=longlat +R={R:.1f} +no_defs"); dstc = CRS.from_proj4(f"+proj=stere +lat_0={-90 if south else 90} +lon_0=0 +R={R:.1f} +units=m +no_defs")
        dst = np.full((n, n), np.nan, dtype=np.float32)
        reproject(z, dst, src_transform=from_origin(-180.0, top, 1.0 / ppd2, 1.0 / ppd2), src_crs=src, dst_transform=from_origin(-n / 2 * px, n / 2 * px, px, px), dst_crs=dstc,
                  resampling=Resampling.average, src_nodata=np.nan, dst_nodata=np.nan, num_threads=2)
        del z; zp = np.full((n + 2 * K, n + 2 * K), np.nan, dtype=np.float32); zp[K:K + n, K:K + n] = dst
        s = svf_kernel(zp, K, K + n, cell2, K, np.ones(n + 2 * K, dtype=np.float32), 1.0, wrap=False)[:, K:K + n]; del zp
        xs = (np.arange(n) + 0.5) * px - n / 2 * px; ys = n / 2 * px - (np.arange(n) + 0.5) * px; X, Y = np.meshgrid(xs, ys)
        lons, lats = rtransform(dstc, src, X.ravel(), Y.ravel()); lons = np.asarray(lons); lats = np.asarray(lats); v = s.ravel()
        g = (np.abs(lats) > POLAR) & np.isfinite(v) & np.isfinite(dst.ravel()); k = 2.0 / (1.0 + np.sin(np.radians(np.abs(lats[g])))); w = 1.0 / k ** 2
        pix = hp.lonlat_to_healpix(lons[g] * u.deg, lats[g] * u.deg); sp += np.bincount(pix, weights=v[g] * w, minlength=npix); wp += np.bincount(pix, weights=w, minlength=npix)
        del s, dst, X, Y, lons, lats, v
        print(f"  {body} {'S' if south else 'N'} cap done, {time.time()-t0:.0f} s", flush=True)
    with np.errstate(invalid="ignore", divide="ignore"): usual = su / wu; polar = sp / wp
    A = (np.abs(plat) > 78.5) & (np.abs(plat) < 79.5) & np.isfinite(usual) & np.isfinite(stored)
    B = (np.abs(plat) > 80.05) & np.isfinite(polar) & np.isfinite(stored); Cc = (np.abs(plat) > POLAR) & np.isfinite(usual) & np.isfinite(stored)
    st = lambda d: dict(cells=int(d.size), median_abs_diff=round(float(np.median(np.abs(d))), 5), p95_abs_diff=round(float(np.percentile(np.abs(d), 95)), 5), mean_diff=round(float(d.mean()), 5))
    rep = dict(body=body, cell_km=round(cell2, 4), radius_cells=K,
               check_A_usual_here_vs_stored_78p5_to_79p5=st(usual[A] - stored[A]), check_B_polar_here_vs_stored_above_80=st(polar[B] - stored[B]),
               effect_usual_vs_stored_above_80=st(usual[Cc] - stored[Cc]), effect_usual_vs_polar_here_above_80=st(usual[Cc & np.isfinite(polar)] - polar[Cc & np.isfinite(polar)]),
               correlation_usual_vs_stored_above_80=round(float(np.corrcoef(usual[Cc], stored[Cc])[0, 1]), 4), cells_replaced=int(Cc.sum()), seconds=round(time.time() - t0))
    # the test layer: stored value + (usual grid - polar cap), both computed here from the same elevation, so that only the grid differs
    D2 = Cc & np.isfinite(polar); out = stored.astype(np.float32); out[D2] = np.clip(stored[D2] + (usual[D2] - polar[D2]), 0.0, 1.0).astype(np.float32)
    rep["cells_replaced"] = int(D2.sum()); rep["rule"] = "stored + (usual grid - polar cap), both recomputed from the same elevation"
    os.makedirs(os.path.join(ROOT, "cube", "_work", "head_layers"), exist_ok=True)
    np.save(os.path.join(ROOT, "cube", "_work", "head_layers", f"{body}_svf_30km_nside{ns}.npy"), out)
    np.save(os.path.join(ROOT, "cube", "_work", "head_layers", f"{body}_svf_30km_polar_check_nside{ns}.npy"), polar.astype(np.float32))
    json.dump(rep, open(os.path.join(HERE, "results", f"svf_usual_grid_{body}.json"), "w", encoding="utf-8"), indent=1); print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    for b in sys.argv[1:]: run(b)
