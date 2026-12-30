"""Usage: python paper/msl_criteria_check.py  ->  paper/results/msl_criteria_check.json

Literature entry 23 check (Golombek et al. 2012), 15 Dec 2026. The MSL rover was designed for
ground temperatures of about -120 to +40 C (a fictitious low-thermal-inertia site at 27 S); Gale's
own range was about -100 to +10 C (173-283 K). The load-bearing rule needs albedo < 0.25.
For each of our six Mars zones: latitude, our thermal layers in kelvin (min-max positions turned
back with lo/hi from cube/phase4/minmax_description_b38.json), a rough implied coldest and warmest
(level -/+ half the diurnal range -/+ half the seasonal range), and the mean TES albedo
(sources/tes_albedo, 8 pixels/degree, east longitude, -180..180)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
desc = json.load(open(os.path.join(ROOT, "cube", "phase4", "minmax_description_b38.json")))["mars"]
alb = np.fromfile(os.path.join(ROOT, "sources", "tes_albedo", "global_albedo_8ppd.img"), dtype="<f4").reshape(1440, 2880)
P = Pairing("mars"); U = P.geo()["U"]
plat = np.degrees(np.arcsin(U[:, 2])); plon = np.degrees(np.arctan2(U[:, 1], U[:, 0]))
def phys(v, pix):
    x = P.Bd[P.names.index(v)][pix].astype(np.float64); lo, hi = desc[v]["lo"], desc[v]["hi"]
    return np.nanmean(lo + x * (hi - lo))
res = {}
for t, tgt in P.targets.items():
    pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
    lvl, di, se = (phys(v, pix) for v in ("temp_level", "temp_range_diurnal", "temp_range_seasonal"))
    i = np.clip(((90 - plat[pix]) * 8).astype(int), 0, 1439); j = np.clip(((plon[pix] + 180) * 8).astype(int), 0, 2879)
    a = alb[i, j]; a = a[(a > 0) & (a < 1)]
    r = dict(lat=round(float(tgt["center_lat"]), 2), level_K=round(lvl, 1), diurnal_K=round(di, 1), seasonal_K=round(se, 1),
             implied_coldest_C=round(lvl - di / 2 - se / 2 - 273.15, 0), implied_warmest_C=round(lvl + di / 2 + se / 2 - 273.15, 0),
             tes_albedo=round(float(a.mean()), 3) if a.size else None)
    res[t] = r; print(t, r, flush=True)
json.dump(res, open(os.path.join(HERE, "results", "msl_criteria_check.json"), "w"), indent=1); print("saved")
