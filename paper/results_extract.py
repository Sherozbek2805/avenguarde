"""Numbers for the results section (22 Dec 2026). Reads the finished runs; changes nothing.
    python paper/results_extract.py   ->  paper/results/results_extract.json
"""
import json, glob, os, sys
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
NSIDE = 1024; CELL_KM2 = 4*np.pi*6371.0088**2/(12*NSIDE**2)
HP = "cube/healpix/"
KOP = "Af Am Aw BWh BWk BSh BSk Csa Csb Csc Cwa Cwb Cwc Cfa Cfb Cfc Dsa Dsb Dsc Dsd Dwa Dwb Dwc Dwd Dfa Dfb Dfc Dfd ET EF".split()
REG = [("Central Andes (Atacama, Altiplano, Puna)", -35, -5, -80, -60), ("Tibetan Plateau, Qaidam, Pamir", 27, 42, 68, 105),
       ("Hawaii", 18, 23, -161, -154), ("Antarctica", -90, -60, -180, 180), ("Arctic (north of 60 N)", 60, 90, -180, 180),
       ("Sahara and Arabia", 12, 35, -18, 60), ("Amazon basin", -15, 5, -75, -48), ("Congo basin", -8, 6, 10, 30),
       ("Maritime Southeast Asia", -11, 8, 95, 155)]
def runs(body, system):
    out = {}
    for d in sorted(glob.glob(f"runs/{body}_*__{system}")):
        if "_without_composition__" in d or "_all_dimensions__" in d: continue   # Mars main model: 9 variables, with composition. Since 29 Dec 2026 its folder has no suffix; the 7-variable run is '_without_composition'
        o = json.load(open(d+"/output.json", encoding="utf-8"))
        out[o["run"]["target"]["name"]] = (d, o)
    return out
def region_shares(lat, lon):
    n = len(lat); used = np.zeros(n, bool); res = {}
    for name, a, b, c, d in REG:
        m = (lat >= a) & (lat < b) & (lon >= c) & (lon < d) & ~used; used |= m; res[name] = round(100*m.mean(), 1)
    res["elsewhere"] = round(100*(~used).mean(), 1); return res
def kop_shares(k, top=6):
    c = np.bincount(k, minlength=31)[1:]; o = np.argsort(-c)[:top]
    return {KOP[i]: round(100*c[i]/c.sum(), 1) for i in o if c[i]}
def main():
    lon, lat = HEALPix(nside=NSIDE, order="nested").healpix_to_lonlat(np.arange(12*NSIDE**2))
    LAT = lat.to_value(u.deg); LON = (lon.to_value(u.deg)+180) % 360-180
    kop = np.load(HP+"earth_koppen_class_nside1024.npy")
    lay = {v: np.load(HP+f"earth_{v}_nside1024.npy") for v in ("temp_level", "temp_range_diurnal", "temp_range_seasonal", "roughness_42km", "svf_30km")}
    R = {}
    for body in ("moon", "mars"):
        for system in ("all_variables", "earth_reachable_only"):
            rr = runs(body, system); key = f"{body}/{system}"; R[key] = {"targets": {}}
            best = []; worst = []; ref = None
            for name, (d, o) in rr.items():
                rank = np.load(d+"/rank_combined_nside1024.npy"); di = np.load(d+"/di_combined_nside1024.npy")
                ok = np.isfinite(rank); ref = ok if ref is None else ref
                b = ok & (rank < 0.01); w = ok & (rank >= 0.99); best.append(b); worst.append(w)
                iw = np.nanargmax(np.where(ok, di, np.nan)); s0 = o["sites"][0]
                cat = [(s["catalogue"]["name"], round(s["catalogue"]["distance_km"])) for s in o["sites"] if s["catalogue"]["status"] != "new candidate"]
                R[key]["targets"][name] = dict(
                    n_ref=int(ok.sum()), di_best=round(float(np.nanmin(di[ok])), 2), di_median=round(float(np.median(di[ok])), 2), di_worst=round(float(di[iw]), 2),
                    best_site=dict(lat=s0["lat"], lon=s0["lon"], koppen=s0["koppen"]["symbol"], rock=s0["lithology"]["description"], di_group=s0["di_group"]),
                    worst_cell=dict(lat=round(float(LAT[iw]), 2), lon=round(float(LON[iw]), 2), koppen=KOP[kop[iw]-1] if kop[iw] else None),
                    patches=o["run"]["patches_total"], near_catalogue=cat, n_sites=len(o["sites"]),
                    best1_regions=region_shares(LAT[b], LON[b]), worst1_regions=region_shares(LAT[w], LON[w]),
                    best1_filters=o["run"]["earth_filters"])
            B = np.sum(best, 0); W = np.sum(worst, 0); n = len(best)
            allb = B == n; anyb = B > 0; allw = W == n
            def desc(m):
                return dict(cells=int(m.sum()), km2=round(float(m.sum()*CELL_KM2)), regions=region_shares(LAT[m], LON[m]), koppen=kop_shares(kop[m]),
                            medians={v: round(float(np.nanmedian(lay[v][m])), 1) for v in lay}) if m.sum() else dict(cells=0)
            R[key]["n_targets"] = n
            R[key]["best1_all_targets"] = desc(allb); R[key]["best1_any_target"] = desc(anyb); R[key]["worst1_all_targets"] = desc(allw)
            R[key]["reference"] = dict(cells=int(ref.sum()), regions=region_shares(LAT[ref], LON[ref]), koppen=kop_shares(kop[ref], 8),
                                       medians={v: round(float(np.nanmedian(lay[v][ref])), 1) for v in lay})
            np.save(f"cube/_work/results_best1_count_{body}_{system}.npy", B.astype(np.uint8))
            np.save(f"cube/_work/results_worst1_count_{body}_{system}.npy", W.astype(np.uint8))
    json.dump(R, open("paper/results/results_extract.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    return R
if __name__ == "__main__":
    R = main()
    for key, v in R.items():
        print("=====", key, v["n_targets"], "targets")
        for k in ("reference", "best1_all_targets", "best1_any_target", "worst1_all_targets"): print(k, json.dumps(v[k], ensure_ascii=False))
        for t, x in v["targets"].items():
            print(f"  {t}: DI best/median/worst {x['di_best']}/{x['di_median']}/{x['di_worst']} | best {x['best_site']['lat']:.1f},{x['best_site']['lon']:.1f} {x['best_site']['koppen']} groupDI {x['best_site']['di_group']} | worst {x['worst_cell']} | patches {x['patches']} | near cat {x['near_catalogue']}")
