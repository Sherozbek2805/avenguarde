"""All proposed Mars Exploration Zones as targets of the paper's scripts (30 Dec 2026).

The engine and the website keep the six preset zones of contract/targets_mars.json. For the paper's evaluation and sensitivity
analysis, Sherozbek asked for every zone proposed at the 2015 workshop (47: see zones()). This module adds the other zones to a Pairing in memory, with the engine's own rule for a disc (build/targets.py): a cell
belongs to a zone when its centre is within 100 km of the zone's centre, great-circle distance, Mars radius 3396.2 km.

    from all_zones import PairingAll           a Pairing whose Mars targets are all the zones (the six presets keep their names)
    set ANALOG_TARGETS=all_zones               paper/pipeline.py and paper/multiverse.py then use PairingAll and write *_all_zones files
"""
import csv, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing  # noqa: E402

R_MARS_KM = 3396.2; RADIUS_KM = 100.0; NSIDE = 512
# row of the candidate list -> name of the engine's preset zone
PRESET = {"Jezero crater watershed": "Jezero crater", "Gale crater": "Gale crater", "Southern Meridiani, Endeavour": "Meridiani Planum, Endeavour",
          "Gusev crater": "Gusev crater", "Erebus Montes": "Erebus Montes, Arcadia", "Deuteronilus Mensae": "Deuteronilus Mensae"}
_xyz = None


def zones():
    """the 2015 Exploration Zones: the 43 rows of the candidate list with a centre stated in the text, then the 4 proposals whose centre is
    given only in a figure and was measured on it (sources/mars_ez_2015/figure_centres_v1.csv, verified = "figure"). 47 zones."""
    rd = lambda *f: list(csv.DictReader(open(os.path.join(ROOT, "sources", *f), encoding="utf-8")))
    return [r for r in rd("mars_site_candidates_v1.csv") if r["list"] == "EZ 2015"] + rd("mars_ez_2015", "figure_centres_v1.csv")


def disc(lat, lon, r_km=RADIUS_KM):
    """nested HEALPix cells (Nside 512) whose centre is within r_km of (lat, lon)"""
    global _xyz
    if _xyz is None:
        from astropy_healpix import HEALPix
        lo, la = HEALPix(nside=NSIDE, order="nested").healpix_to_lonlat(np.arange(12 * NSIDE ** 2)); la, lo = la.rad, lo.rad
        _xyz = np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    a, o = np.radians(lat), np.radians(lon); c = np.array([np.cos(a) * np.cos(o), np.cos(a) * np.sin(o), np.sin(a)])
    return np.flatnonzero(np.arccos(np.clip(_xyz @ c, -1, 1)) * R_MARS_KM <= r_km).astype(np.int64)


def add_to(P):
    """adds the zones that are not presets to P.targets; checks that the rule gives the presets' own cells"""
    for z in zones():
        lat, lon = float(z["lat_N"]), float(z["lon_E_0_360"]); pix = disc(lat, lon)
        if z["name"] in PRESET:
            t = P.targets[PRESET[z["name"]]]; assert np.array_equal(np.sort(np.asarray(t["healpix_pixels"], dtype=np.int64)), pix), ("the disc rule does not give the preset's cells", z["name"])
            t["primary_construction"] = "all_dimensions"; t["first_author"] = z["first_author"]; t["abstract"] = z["abstract"]; t["list_name"] = z["name"]; continue
        P.targets[z["name"]] = dict(name=z["name"], body="mars", center_lat=lat, center_lon=((lon + 180.0) % 360.0) - 180.0, geometry=dict(type="disc", radius_km=RADIUS_KM),
                                    nside=NSIDE, ordering="nested", healpix_pixels=pix.tolist(), cells=int(pix.size), primary_construction="all_dimensions", kind="NASA Exploration Zone",
                                    first_author=z["first_author"], abstract=z["abstract"], list_name=z["name"])
    return P


class PairingAll(Pairing):
    def __init__(self, body):
        super().__init__(body)
        if body == "mars": add_to(self)


def climate_mcd(pix_by_target):
    """{"mcd": (label, {target: (cells, 3) kelvin})}: the Mars Climate Database read at each cell, as climate_variants.variants does for the six
    presets (a cell the database cannot give keeps its stored value). All targets are read in one pass."""
    import climate_variants as CV
    stored = [np.load(os.path.join(CV.HP, f"mars_{n}_nside{NSIDE}.npy")) for n in ("temp_level", "temp_range_diurnal", "temp_range_seasonal")]
    names = list(pix_by_target); allp = np.concatenate([np.asarray(pix_by_target[t], dtype=np.int64) for t in names]); lon, lat = CV.lonlat(allp)
    v = CV.mcd(lon, lat); ref = np.column_stack([a[allp] for a in stored]); ok = np.isfinite(v).all(1); v[~ok] = ref[~ok]
    out, i = {}, 0
    for t in names:
        k = len(pix_by_target[t]); out[t] = v[i:i + k]; i += k
    return {"mcd": ("Mars Climate Database instead of our model", out)}
