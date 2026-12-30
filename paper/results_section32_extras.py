"""Extras for the user's notes of 25 Dec 2026: (1) variables at the known analogue places, (2) filters at the best 1% and 5% and at
the known places, (3) share of each target's best 1% by region, (4) climate-class land shares and band medians.
    python paper/results_section32_extras.py  ->  paper/results/section32_extras.json
"""
import json, glob, os, sys
import numpy as np
exec(open("paper/results_tables.py", encoding="utf-8").read().split("out = []; J = {}")[0])
sys.path.insert(0, "paper"); from analyses import load_sites, R_KM
J = {}; pos = np.full(hp.npix, -1); pos[px] = np.arange(n)
V = {k: np.load(HPD+f"earth_{k}_nside1024.npy")[px] for k, _ in VARS}; V["aridity_index"] = np.load(HPD+"earth_filter_aridity_index_nside1024.npy")[px].astype(float)
names = EF.available(); ST = {nm: EF._states_vec(nm, px) for nm in names}
def cells(s):
    p = hp.cone_search_lonlat(s["lon"]*u.deg, s["lat"]*u.deg, radius=(R_KM.get(s["extent"], 25.0)/6371.0)*u.rad); q = pos[p]; return q[q >= 0]
S = load_sites(); VAL = {"mars": json.load(open("paper/results/validation_main_mars9.json"))["mars"]["mars_sites"]["clusters"], "moon": json.load(open("paper/results/validation_main.json"))["moon"]["moon_sites"]["clusters"]}
for body in ("moon", "mars"):
    by = {s["name"]: s for s in S[f"{body}_sites"]}; rows = []
    for c in VAL[body]:
        cc = np.concatenate([cells(by[nm]) for nm in c["sites"]]); r = dict(place=" + ".join(c["sites"]), score=c["score"], cells=int(cc.size), lat=round(float(np.mean([by[nm]["lat"] for nm in c["sites"]])), 2))
        for k in V: r[k] = round(float(np.nanmedian(V[k][cc])), 3 if k in ("svf_30km", "aridity_index") else 1)
        kk = kop[cc]; kk = kk[kk > 0]; r["koppen"] = KOP[np.bincount(kk).argmax()-1] if kk.size else ""
        for nm in names: st = ST[nm][cc]; r["f_"+nm] = "pass" if (st == "pass").mean() >= 0.5 else ("fail" if (st == "fail").mean() >= 0.5 else "unknown")
        rows.append(r)
    rows.sort(key=lambda r: r["score"]); J[f"places_{body}"] = rows
    sc = np.array([r["score"] for r in rows]); J[f"places_{body}_corr_with_score"] = {k: round(float(np.corrcoef(sc, [r[k] for r in rows])[0, 1]), 2) for k in V}
    J[f"filters_places_{body}"] = {nm: dict(passing=sum(r["f_"+nm] == "pass" for r in rows), failing=sum(r["f_"+nm] == "fail" for r in rows), unknown=sum(r["f_"+nm] == "unknown" for r in rows), of=len(rows)) for nm in names}
# target maps
T = {}
for d in sorted(glob.glob("runs/*__all_variables")):
    b = os.path.basename(d).split("_")[0]
    if "_without_composition__" in d or "_all_dimensions__" in d: continue   # Mars main model: 9 variables, with composition. Since 29 Dec 2026 its folder has no suffix; the 7-variable run is '_without_composition'
    T[json.load(open(d+"/output.json", encoding="utf-8"))["run"].get("target_name", os.path.basename(d))] = (b, np.load(d+"/rank_combined_nside1024.npy")[px])
J["target_region_best1"] = {t: dict(body=b, **{RN[i]: round(100*((reg == i) & (r < 0.01)).sum()/(r < 0.01).sum(), 1) for i in range(len(RN))}) for t, (b, r) in T.items()}
J["filters"] = {"all land": {nm: round(100*(ST[nm] == "pass").mean(), 1) for nm in names}}
for body in ("moon", "mars"):
    R = np.stack([r for b, r in T.values() if b == body])
    for cut in (0.01, 0.05):
        k = (R < cut).any(0); J["filters"][f"{body} best {int(cut*100)}% any target"] = dict(cells=int(k.sum()), **{nm: round(100*(ST[nm][k] == "pass").mean(), 1) for nm in names})
        k = pc[body] < cut*100; J["filters"][f"{body} best {int(cut*100)}% mean map"] = dict(cells=int(k.sum()), **{nm: round(100*(ST[nm][k] == "pass").mean(), 1) for nm in names})
J["koppen_land_share"] = {KOP[i-1]: round(100*(kop == i).mean(), 1) for i in range(1, 31) if (kop == i).mean() > 0.005}
J["koppen_bands"] = {f"{b} {bn}": {KOP[i-1]: round(100*(kop[k] == i).mean(), 1) for i in range(1, 31) if (kop[k] == i).mean() > 0.02} for b in ("moon", "mars") for bn, k in band[b].items() if bn != "all land"}
for b in ("moon", "mars"):
    band[b]["best 5%"] = pc[b] < 5
J["band_medians"] = {f"{b} {bn}": {k: round(float(np.nanmedian(V[k][kk])), 3) for k in V} for b in ("moon", "mars") for bn, kk in band[b].items()}
json.dump(J, open("paper/results/section32_extras.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
for b in ("mars", "moon"):
    for r in J[f"places_{b}"]: print(r["place"][:34].ljust(34), r["score"], r["cells"], r["temp_level"], r["temp_range_diurnal"], r["roughness_42km"], r["aridity_index"], r["SiO2"], r["FeO"], r["koppen"])
    print(J[f"places_{b}_corr_with_score"]); print(J[f"filters_places_{b}"])
print(json.dumps(J["filters"], indent=0)); print(J["koppen_land_share"]); print(json.dumps(J["koppen_bands"])[:1500]); print(json.dumps(J["band_medians"]))
for t, e in J["target_region_best1"].items(): print(t, {k: v for k, v in e.items() if v not in (0.0,)})
