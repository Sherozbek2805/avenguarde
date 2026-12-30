"""Every Mars Exploration Zone of the 2015 NASA workshop that has a stated centre, searched with our model (29 Dec 2026). Needs the GPU (CuPy).
    python paper/mars_all_zones.py
  -> paper/results/mars_all_zones.json          one row per zone
     cube/_work/mars_all_zones/standing32.npy   rank percentile (0 = least different) of every ranked Earth cell, one row per zone

The zones come from sources/mars_site_candidates_v1.csv (list "EZ 2015"). Each one is a disc of 100 km, NASA's own radius, with the
engine's rule for its cells (paper/all_zones.py), so the six example zones have exactly the cells of the engine's presets. The search is the one of paper/target_sample.py (the random circles): all cells of the circle with terrain and
temperature, composition filled from the circle's own cells, and no composition group when the circle has none.
"""
import csv, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import target_sample as TS  # noqa: E402
import all_zones as AZ  # noqa: E402
from pipeline import cp, gpu_guard, ROOT  # noqa: E402

import analog_engine as AE, time  # noqa: E402
KOP = "Af Am Aw BWh BWk BSh BSk Csa Csb Csc Cwa Cwb Cwc Cfa Cfb Cfc Dsa Dsb Dsc Dsd Dwa Dwb Dwc Dwd Dfa Dfb Dfc Dfd ET EF".split()
REST = float(os.environ.get("ZONE_REST", 2.0))       # seconds of rest after each zone, so the laptop stays cool
SIX = {"Jezero crater watershed": "jezero_crater", "Gale crater": "gale_crater", "Southern Meridiani, Endeavour": "meridiani_planum_endeavour", "Gusev crater": "gusev_crater",
       "Erebus Montes": "erebus_montes_arcadia", "Deuteronilus Mensae": "deuteronilus_mensae"}


def main():
    zones = AZ.zones()
    S = TS.Sampler("mars"); G = S.G; kop = np.load(os.path.join(ROOT, "cube", "healpix", "earth_koppen_class_nside1024.npy"))[S.P.epix]; kop = np.where(np.isfinite(kop), kop, 0).astype(int)
    man = json.load(open(os.path.join(ROOT, "cube", "cube_manifest.json"), encoding="utf-8"))["layers"]["earth_lithology_l1"]; l1 = np.load(os.path.join(ROOT, "cube", "healpix", "earth_lithology_l1_nside1024.npy"))[S.P.epix]
    l1 = np.asarray(l1).astype(int); LN = {int(k): man["l1_meaning"].get(v, v) for k, v in man["vocabulary"].items()}
    reg = [r[0] for r in TS.REG] + ["Elsewhere"]; rows = []; maps = []
    for z in zones:
        lat, lon = float(z["lat_N"]), float(z["lon_E_0_360"]); gpu_guard.wait_cool(); res = S.search(AZ.disc(lat, lon))     # the engine's rule for a disc
        if res is None: rows.append(dict(name=z["name"], lat=lat, lon=lon, usable=False)); print("NOT USABLE", z["name"], flush=True); continue
        o, r, tm = res; b = o["best"]
        row = dict(name=z["name"], first_author=z["first_author"], abstract=z["abstract"], verified=z["verified"], lat=lat, lon=lon, usable=True, example=z["name"] in SIX,
                   n_cells=int(o["n_cells"]), n_used=o["n_used"], has_composition=bool(o["has_comp"]), target_median={d: (None if not np.isfinite(v) else round(float(v), 3)) for d, v in zip(S.dims, o["raw"])},
                   di_best=round(float(o["di"][0]), 3), di_median=round(float(o["di"][1]), 3), best_lat=round(float(G.lat[b]), 4), best_lon=round(float(G.lon[b]), 4),
                   best_region=reg[int(cp.asnumpy(S.reg_g[b]))], top1_share_by_region={reg[i]: round(float(v), 4) for i, v in enumerate(o["top_reg"]) if v > 0},
                   top1_two_plateaus=round(float(o["top_reg"][0] + o["top_reg"][1]), 4), known_places_mean_score=round(o["places"], 2), r_with_mean_map_of_six=round(o["corr_examples"], 4))
        # the 20 best sites with the engine's own rule (patches of the best 1%, analog_engine.patches) and the worst cell
        dg, dbar = S.last; dn = cp.asnumpy(dg).astype(np.float64); pt = S.P.patches(dn, AE.rank_of(dn)); w = int(np.argmax(dn)); cls = lambda i: KOP[kop[i] - 1] if kop[i] else None
        row.update(di_worst=round(float(dn[w] / dbar), 3), worst_lat=round(float(G.lat[w]), 4), worst_lon=round(float(G.lon[w]), 4), worst_climate=cls(w), best_climate=cls(b), best_rock=LN.get(int(l1[b])),
                   patches_total=len(pt), sites=[dict(lat=round(float(G.lat[q["best"]]), 4), lon=round(float(G.lon[q["best"]]), 4), di=round(q["di"] / dbar, 4), cells=int(q["cells"].size), climate=cls(q["best"]), rock=LN.get(int(l1[q["best"]]))) for q in pt[:20]])
        if row["example"]:   # the engine's stored main run of the same zone
            e = json.load(open(os.path.join(ROOT, "runs", f"mars_{SIX[z['name']]}__all_variables", "output.json"), encoding="utf-8")); s0 = e["sites"][0]
            row["engine_di_best"] = s0.get("di_combined"); row["engine_best"] = [s0.get("lat"), s0.get("lon")]; row["engine_patches_total"] = e["run"]["patches_total"]
            row["engine_sites_same"] = sum(abs(a["lat"] - c["lat"]) < 1e-3 and abs(a["lon"] - c["lon"]) < 1e-3 for a, c in zip(row["sites"], e["sites"]))
        rows.append(row); maps.append(cp.asnumpy(r).astype(np.float32)); del r, tm, dg, dn; time.sleep(REST)
        print(f"{z['name'][:38]:38s} cells {row['n_used']:4d}/{row['n_cells']:4d} comp {int(row['has_composition'])}  DI {row['di_best']:6.3f}  best {row['best_lat']:8.3f} {row['best_lon']:9.3f}  {row['best_region'][:28]:28s}"
              f" plateaus {row['top1_two_plateaus']:.3f}  places {row['known_places_mean_score']:5.1f}  r6 {row['r_with_mean_map_of_six']:.3f}", flush=True)
    M = np.array(maps, dtype=np.float32); ok = [r for r in rows if r["usable"]]
    Mg = cp.asarray(M); Mg -= Mg.mean(1, keepdims=True); Mg /= cp.sqrt((Mg * Mg).sum(1, keepdims=True)); Cm = cp.asnumpy(Mg @ Mg.T); iu = np.triu_indices(len(ok), 1)
    top = M < 1.0; tg = cp.asarray(top, dtype=cp.float32); inter = cp.asnumpy(tg @ tg.T); k = top.sum(1); jac = inter / (k[:, None] + k[None, :] - inter)
    q = lambda v: [round(float(x), 3) for x in (np.min(v), np.median(v), np.max(v))]
    summary = dict(zones=len(zones), usable=len(ok), with_composition=sum(r["has_composition"] for r in ok),
                   di_best_min_median_max=q([r["di_best"] for r in ok]), top1_two_plateaus_min_median_max=q([r["top1_two_plateaus"] for r in ok]),
                   best_cell_region_counts={a: sum(r["best_region"] == a for r in ok) for a in sorted({r["best_region"] for r in ok})},
                   known_places_mean_score_min_median_max=q([r["known_places_mean_score"] for r in ok]), r_with_mean_map_of_six_min_median_max=q([r["r_with_mean_map_of_six"] for r in ok]),
                   r_between_two_zones_min_median_max=q(Cm[iu]), top1_overlap_between_two_zones_min_median_max=q(jac[iu]),
                   mean_top1_share_by_region={a: round(float(np.mean([r["top1_share_by_region"].get(a, 0.0) for r in ok])), 4) for a in reg})
    summary["mean_top1_share_by_region"] = {a: v for a, v in summary["mean_top1_share_by_region"].items() if v > 0}
    json.dump(dict(what="All 2015 Exploration Zones with a stated centre, 100 km circles, our model (9 variables; 7 where a zone has no composition).", radius_km=100.0,
                   summary=summary, zones=rows), open(os.path.join(ROOT, "paper", "results", "mars_all_zones.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    out = os.path.join(ROOT, "cube", "_work", "mars_all_zones"); os.makedirs(out, exist_ok=True)
    np.save(os.path.join(out, "standing32.npy"), M)      # rank percentile of every ranked Earth cell, one row per zone, in the order of the json
    np.savez_compressed(os.path.join(out, "standing.npz"), standing=M.astype(np.float16), names=np.array([r["name"] for r in ok]), epix=S.P.epix, corr=Cm, top1_overlap=jac)
    print(json.dumps(summary, indent=1, ensure_ascii=False)); print("hottest", gpu_guard.stats.get("hottest"), "C")


if __name__ == "__main__":
    main()
