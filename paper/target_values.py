"""Raw median of every ranking variable over the cells of each target (27 Dec 2026; replaces the values first made by hand).
    python paper/target_values.py  ->  paper/results/target_values.json
Keeps the layout of the earlier file: median over all cells of the target, and over the cells that are used (all variables present)."""
import json, sys
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, "engine"); from analog_engine import Pairing
NS = {"moon": 256, "mars": 512}; old = json.load(open("paper/results/target_values.json", encoding="utf-8")); out = {}
VARS = {"moon": ["roughness_42km", "tpi_21km", "tpi_7km", "svf_30km", "temp_level", "temp_range_diurnal", "SiO2", "FeO"]}; VARS["mars"] = VARS["moon"][:6]+["temp_range_seasonal", "SiO2", "FeO"]
for body in NS:
    P = Pairing(body); L = {v: np.load(f"cube/healpix/{body}_{v}_nside{NS[body]}.npy").astype(np.float64) for v in VARS[body]}
    for t, e in P.targets.items():
        name = e.get("name", t); px = np.asarray(e["healpix_pixels"]); full = px[np.all([np.isfinite(L[v][px]) for v in L], axis=0)]; used = px[np.all([np.isfinite(L[v][px]) for v in L if v not in ("SiO2", "FeO")], axis=0)]; o = old.get(name, {})
        out[name] = dict(body=body, lat=o.get("lat"), lon=o.get("lon"), cells=int(px.size), cells_with_all_variables=int(full.size), cells_used=int(used.size),
                         median_all_cells={v: round(float(np.nanmedian(L[v][px])), 2) for v in L}, median_used_cells={v: round(float(np.nanmedian(L[v][used])), 2) for v in L})
miss = [k for k in old if k not in out]
if miss: raise SystemExit(f"STOP: targets in the old file but not rebuilt: {miss}")
json.dump(out, open("paper/results/target_values.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
for k, e in out.items():
    ch = {v: (old[k]["median_used_cells"][v], e["median_used_cells"][v]) for v in e["median_used_cells"] if abs(old[k]["median_used_cells"][v]-e["median_used_cells"][v]) > 0.011}
    print(k.ljust(30), e["cells"], e["cells_used"], e["cells_with_all_variables"], ch)
