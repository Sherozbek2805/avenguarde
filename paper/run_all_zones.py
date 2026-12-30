"""Real engine runs (analog_engine, all variables) for every proposed Mars Exploration Zone that is not one of the six presets. 30 Dec 2026.
    python paper/run_all_zones.py
-> runs_zones/mars_<zone>__all_variables/ (output.json of the contract, rank and DI maps), runs_zones/index.json
The six presets keep their runs in runs/. The website and the engine's presets are not touched: runs_zones/ is read only by the paper's scripts
(paper/mars_runs.py). A zone is run exactly like a preset: all its cells (composition filled from the zone itself), set earth_mars, 9 variables.
A finished zone is skipped, so the script can be started again after a stop.
"""
import json, os, re, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
import all_zones as AZ  # noqa: E402
OUT = os.path.join(ROOT, "runs_zones"); STOP = os.path.join(ROOT, "cube", "_work", "PIPELINE_STOP")
slug = lambda s: re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")

if __name__ == "__main__":
    P = AZ.PairingAll("mars"); dims = list(P.parents["earth_mars"]["dimensions"]); os.makedirs(OUT, exist_ok=True); index = []
    for z in AZ.zones():
        name = AZ.PRESET.get(z["name"], z["name"]); preset = z["name"] in AZ.PRESET
        d = os.path.join("runs", f"mars_{slug(name)}__all_variables") if preset else os.path.join("runs_zones", f"mars_{slug(name)}__all_variables")
        index.append(dict(name=name, list_name=z["name"], first_author=z["first_author"], abstract=z["abstract"], lat=float(z["lat_N"]), lon=float(z["lon_E_0_360"]), center=z["verified"], preset=preset, dir=d.replace(os.sep, "/")))
        if preset or os.path.exists(os.path.join(ROOT, d, "output.json")): continue
        if os.path.exists(STOP): print("stop file found: leaving", flush=True); break
        t0 = time.time(); pix = P.usable_pixels("earth_mars", np.asarray(P.targets[name]["healpix_pixels"], dtype=np.int64)); _, out = P.out_of_range(dims, pix)
        rk = dict(system="all_variables", rule=P.targets_ranking["rule"], ranking_set="earth_mars", ranked_variables=dims, out_of_range=out)
        sel = dict(method="named_feature", params=dict(catalogue="targets_mars", feature_id=name, construction="all_dimensions"))
        doc, det, _ = P._run(name, sel, pix, rk, "earth_mars", "all_dimensions", os.path.join(ROOT, d), True)
        for f in os.listdir(os.path.join(ROOT, d)):          # the pictures are not used by the paper
            if f.endswith(".png"): os.remove(os.path.join(ROOT, d, f))
        s = doc["sites"][0]; print(f"{name[:40]:40s} DI {s['di_combined']:.4f} best {s['lat']:.4f} {s['lon']:.4f}  {time.time() - t0:.0f} s", flush=True)
    json.dump(index, open(os.path.join(OUT, "index.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False); print("zones", len(index), "done")
