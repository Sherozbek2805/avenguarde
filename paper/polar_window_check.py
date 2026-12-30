"""How much does the wedge-shaped latitude-longitude window change roughness and TPI near the lunar south pole? (26 Dec 2026)
Recomputes roughness (42 km) and TPI (21 km, 7 km) south of 80 S on a polar stereographic grid with square windows, bins to the
HEALPix cells, and compares with the layers in use. Nothing in the cube is changed.
    python paper/polar_window_check.py  ->  paper/results/polar_window_check.json
"""
import json, sys
import numpy as np, rasterio
from rasterio.windows import Window
from scipy.ndimage import uniform_filter, map_coordinates
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, "engine"); from analog_engine import Pairing
R = 1737.4; CELL = 0.4738; LAT0 = -77.0                      # km; read from 77 S so every window south of 80 S is complete
with rasterio.open("Lunar_LRO_LOLA_Global_LDEM_118m_Mar2014.tif") as ds:
    ppd = ds.width/360.0; r0 = int(round((90-LAT0)*ppd)); z = ds.read(1, window=Window(0, r0, ds.width, ds.height-r0)).astype(np.float32)*0.5
z = z.reshape(z.shape[0]//4, 4, z.shape[1]//4, 4).mean((1, 3)); nlat, nlon = z.shape; d = 1/64.0     # the 474 m working grid, rows from 77 S to 90 S
# polar stereographic grid, true scale at the pole, 474 m
half = int(np.ceil(2*R*np.tan(np.radians((90+LAT0)/2))/CELL)); ax_ = (np.arange(-half, half+1))*CELL; X, Y = np.meshgrid(ax_, ax_)
rho = np.hypot(X, Y); lat = -(90-2*np.degrees(np.arctan(rho/(2*R)))); lon = np.degrees(np.arctan2(X, Y)) % 360
zs = map_coordinates(np.pad(z, ((0, 0), (1, 1)), mode="wrap"), [(LAT0-d/2-lat)/d, ((lon+180) % 360-d/2)/d+1], order=1, mode="nearest").astype(np.float64)
k = 2/(1+np.sin(np.radians(-lat)))                           # stereographic scale; at most 1.008 south of 80 S, 1.013 at 77 S
def stats(h):
    m = uniform_filter(zs, 2*h+1, mode="nearest"); m2 = uniform_filter(zs*zs, 2*h+1, mode="nearest"); return np.sqrt(np.maximum(m2-m*m, 0)), zs-m
rough, _ = stats(44); _, tpi21 = stats(22); _, tpi7 = stats(7)
hp = HEALPix(nside=256, order="nested"); pix = hp.lonlat_to_healpix(lon*u.deg, lat*u.deg); ok = lat < -80; w = (1/k**2)[ok]
def binned(a):
    s = np.bincount(pix[ok], weights=(a[ok]*w), minlength=hp.npix); n = np.bincount(pix[ok], weights=w, minlength=hp.npix); return np.where(n > 0, s/np.maximum(n, 1e-12), np.nan)
NEW = {"roughness_42km": binned(rough), "tpi_21km": binned(tpi21), "tpi_7km": binned(tpi7)}
OLD = {v: np.load(f"cube/healpix/moon_{v}_nside256.npy").astype(np.float64) for v in NEW}
plat = hp.healpix_to_lonlat(np.arange(hp.npix))[1].to_value(u.deg); J = {"by_latitude": {}, "targets": {}}
for a, b in ((-82, -80), (-84, -82), (-86, -84), (-88, -86), (-90, -88)):
    c = (plat >= a) & (plat < b) & np.isfinite(NEW["roughness_42km"]); e = {"cells": int(c.sum())}
    for v in NEW:
        dlt = NEW[v][c]-OLD[v][c]; e[v] = dict(r=round(float(np.corrcoef(NEW[v][c], OLD[v][c])[0, 1]), 4), median_abs_diff=round(float(np.median(np.abs(dlt))), 1), p95_abs_diff=round(float(np.percentile(np.abs(dlt), 95)), 1),
                                              median_rel_pct=round(float(100*np.median(np.abs(dlt)/np.maximum(np.abs(OLD[v][c]), 1e-9))), 1) if v == "roughness_42km" else None)
    J["by_latitude"][f"{-b}-{-a} S"] = e
P = Pairing("moon")
for t, e in P.targets.items():
    px = np.asarray(e["healpix_pixels"]); J["targets"][e.get("name", t)] = {"lat": round(float(np.mean(plat[px])), 1), **{v: [round(float(np.median(OLD[v][px])), 1), round(float(np.nanmedian(NEW[v][px])), 1)] for v in NEW}}
json.dump(J, open("paper/results/polar_window_check.json", "w"), indent=1)
for kk, e in J["by_latitude"].items(): print(kk, e)
for kk, e in J["targets"].items(): print(kk.ljust(24), e)
