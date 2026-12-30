"""Usage: python paper/illumination_check.py  ->  paper/results/illumination_check.json

Literature entry 21 check (Mazarico et al. 2011), 15 Dec 2026.
(a) Which of Mazarico's 50 most-illuminated south-polar spots (their Table 3, typed in here)
    fall inside or near our nine Artemis III regions (distance to the nearest region pixel centre,
    nside 256 ~7 km cells; 'inside' = within half a cell, 3.5 km)?
(b) Earth's range: the share of a year the Sun's disc is at least partly above a FLAT horizon
    (centre elevation > -0.833 deg, refraction + disc), by latitude, computed every 10 minutes
    for a year. This is the most a terrain-free Earth place gets; terrain only lowers it."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
TOP = [(222.69,-89.45,89.01),(222.73,-89.43,88.60),(223.28,-89.44,87.13),(204.27,-89.78,86.71),(203.46,-89.77,86.70),
       (37.07,-85.30,85.95),(123.64,-88.81,85.50),(197.05,-89.69,85.28),(222.14,-89.44,85.20),(37.01,-85.30,84.81),
       (291.90,-88.67,84.61),(198.43,-89.69,84.44),(202.69,-89.76,83.74),(222.59,-89.47,83.68),(223.25,-89.45,82.73),
       (291.58,-88.68,82.50),(205.14,-89.79,82.37),(37.57,-85.55,82.34),(123.95,-88.80,82.37),(31.73,-85.43,82.22),
       (37.00,-85.31,81.96),(196.63,-89.68,81.99),(357.70,-85.97,81.76),(291.77,-88.67,81.67),(223.21,-89.46,81.61),
       (222.54,-89.48,81.59),(205.25,-89.77,81.04),(357.59,-85.96,80.85),(198.90,-89.69,80.78),(356.80,-85.96,80.61),
       (37.59,-85.54,80.56),(357.58,-85.97,80.56),(1.87,-86.00,80.49),(292.19,-88.59,80.38),(123.43,-88.80,80.40),
       (223.32,-89.43,80.28),(223.17,-89.47,80.27),(31.81,-85.42,80.21),(37.09,-85.29,80.11),(292.31,-88.59,79.85),
       (221.89,-89.48,79.64),(243.65,-85.83,79.59),(37.65,-85.55,79.70),(243.22,-85.73,79.54),(243.32,-85.73,79.36),
       (197.49,-89.70,79.32),(243.41,-85.68,79.24),(221.23,-89.49,79.11),(243.60,-85.83,79.13),(356.80,-85.97,78.85)]
def unit(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)
P = Pairing("moon"); U = P.geo()["U"]; R = 1737.4
res = {"spots": [], "earth_flat_horizon_sunlit_share": {}}
for lon, lat, ill in TOP:
    u = unit(lon, lat); best = (None, 1e9)
    for t, tgt in P.targets.items():
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        d = float(R * np.arccos(np.clip(U[pix] @ u, -1, 1)).min())
        if d < best[1]: best = (t, d)
    res["spots"].append(dict(lon=lon, lat=lat, illum_pct=ill, nearest_region=best[0], km=round(best[1], 1)))
per = {}
for s in res["spots"]:
    if s["km"] <= 3.5: per.setdefault(s["nearest_region"], []).append(s["illum_pct"])
res["inside_by_region"] = {k: dict(n=len(v), best_pct=max(v)) for k, v in per.items()}
near = sorted({(s["nearest_region"], s["km"]) for s in res["spots"] if s["km"] <= 15}, key=lambda x: x[1])
print("spots inside a region (<=3.5 km):", res["inside_by_region"])
print("spots within 15 km:", near)
# Earth: share of the year with the Sun's centre above -0.833 deg (flat horizon)
t = np.arange(0, 365 * 24 * 6) / (24 * 6)                     # days, 10-minute steps
dec = np.radians(-23.44) * np.cos(2 * np.pi * (t + 10) / 365.0)
H = 2 * np.pi * (t % 1.0) - np.pi
for la in (0, 30, 45, 60, 66.5, 70, 75, 80, 85, 90):
    phi = np.radians(la)
    el = np.degrees(np.arcsin(np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.cos(H)))
    res["earth_flat_horizon_sunlit_share"][la] = round(100 * float((el > -0.833).mean()), 1)
print("Earth, flat horizon, % of year Sun at least partly up:", res["earth_flat_horizon_sunlit_share"])
json.dump(res, open(os.path.join(HERE, "results", "illumination_check.json"), "w"), indent=1); print("saved")
