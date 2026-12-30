"""Usage: python paper/healpix_check.py  ->  paper/results/healpix_check.json

Literature entry 24 check (Gorski et al. 2005, HEALPix), 15 Dec 2026.
(a) Cell size on each body: area = 4 pi R^2 / (12 nside^2), side = sqrt(area).
(b) Equal area is exact, but SHAPE is not: for pixels at the equator, at 45 deg and at 87 deg S
    (our Moon targets lie at 84-90 S), the ratio of the longest to shortest corner-to-corner
    distance (diagonals), from astropy_healpix boundaries.
(c) Compare with a 0.5 deg latitude-longitude grid (the Diviner GCP): cell area at 87 deg vs the
    equator, and east-west vs north-south size."""
import os, json, numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__))
R = {"earth": 6371.0, "mars": 3389.5, "moon": 1737.4}; NS = {"earth": 1024, "mars": 512, "moon": 256}
def hav(la1, lo1, la2, lo2, r):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    return 2 * r * np.arcsin(np.sqrt(np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin((lo2 - lo1) / 2) ** 2))
res = {"cells": {}, "shape": {}}
for b in R:
    a = 4 * np.pi * R[b] ** 2 / (12 * NS[b] ** 2); res["cells"][b] = dict(nside=NS[b], n_cells=12 * NS[b] ** 2, area_km2=round(a, 2), side_km=round(a ** 0.5, 2))
hp = HEALPix(nside=256, order="nested")
for lat in (0, 45, 70, 80, 85, 87, 89, 89.9):
    rats = []
    for lon in np.linspace(0, 350, 36):
        p = hp.lonlat_to_healpix(lon * u.deg, -lat * u.deg)
        lo, la = hp.boundaries_lonlat(p, step=1); lo = lo.to_value(u.deg)[0]; la = la.to_value(u.deg)[0]
        d1 = hav(la[0], lo[0], la[2], lo[2], 1); d2 = hav(la[1], lo[1], la[3], lo[3], 1); rats.append(max(d1, d2) / min(d1, d2))
    res["shape"][f"{lat}S"] = dict(diagonal_ratio_median=round(float(np.median(rats)), 2), diagonal_ratio_max=round(float(np.max(rats)), 2))
r = R["moon"]; ns = 0.5 * np.pi / 180 * r
res["latlon_0p5deg_moon"] = {f"{lat}": dict(north_south_km=round(ns, 2), east_west_km=round(ns * np.cos(np.radians(lat)), 2),
                             area_vs_equator=round(float(np.cos(np.radians(lat))), 3)) for lat in (0, 45, 85, 87, 89.75)}
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(HERE, "results", "healpix_check.json"), "w"), indent=1)
