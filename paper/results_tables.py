"""Tables on the best and the worst places (22 Dec 2026). Run fig_heatmaps.py and results_extract.py first.
    python paper/results_tables.py  ->  paper/results/best_worst_tables.md and .json
"Standing" = rank in percent (0 best, 100 worst), averaged over the targets of one world (main system).
"""
import json, glob, sys, os
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, "engine"); import earth_filters as EF
HPD = "cube/healpix/"
KOP = "Af Am Aw BWh BWk BSh BSk Csa Csb Csc Cwa Cwb Cwc Cfa Cfb Cfc Dsa Dsb Dsc Dsd Dwa Dwb Dwc Dwd Dfa Dfb Dfc Dfd ET EF".split()
KOPN = {"Af": "tropical rainforest", "Am": "tropical monsoon", "Aw": "tropical savanna", "BWh": "hot desert", "BWk": "cold desert", "BSh": "hot steppe", "BSk": "cold steppe",
        "ET": "tundra", "EF": "ice cap climate", "Dfc": "subarctic, no dry season", "Dfb": "humid continental, warm summer", "Dwc": "subarctic, dry winter", "Cfa": "humid subtropical",
        "Cfb": "oceanic", "Cwa": "subtropical, dry winter", "Csa": "Mediterranean, hot summer", "Dfa": "humid continental, hot summer", "Cwb": "subtropical highland", "Dwb": "continental, dry winter",
        "Dfd": "subarctic, very cold winter", "Dsb": "continental, dry summer", "Csb": "Mediterranean, warm summer", "Dwa": "continental, dry winter, hot summer", "Dsc": "subarctic, dry summer"}
REG = [("Central Andes (Atacama, Altiplano, Puna)", -35, -5, -80, -60), ("Tibetan Plateau, Qaidam, Pamir", 27, 42, 68, 105), ("Hawaii", 18, 23, -161, -154),
       ("Antarctica (ice-free rock)", -90, -60, -180, 180), ("Mongolia and Gobi", 42, 52, 88, 120), ("Iran and Afghanistan", 29, 40, 48, 68),
       ("Sahara and Arabia", 12, 35, -18, 60), ("Western North America", 30, 50, -125, -104), ("Australia", -40, -10, 112, 155), ("Southern Africa", -35, -17, 11, 36),
       ("Patagonia", -56, -35, -76, -62), ("Arctic (north of 60°N)", 60, 90, -180, 180), ("Southern Siberia and Kazakhstan", 42, 60, 48, 140), ("Europe", 36, 60, -10, 48),
       ("Eastern North America", 25, 60, -104, -52), ("Amazon basin", -15, 5, -75, -48), ("Congo basin", -8, 6, 10, 30), ("Maritime Southeast Asia", -11, 8, 95, 155),
       ("India and mainland Southeast Asia", 8, 27, 68, 110), ("Eastern China", 20, 42, 105, 125)]
VARS = [("temp_level", "Temperature level (K)"), ("temp_range_diurnal", "Day–night swing (K)"), ("temp_range_seasonal", "Seasonal swing (K)"), ("roughness_42km", "Roughness, 42 km (m)"),
        ("tpi_21km", "TPI, 21 km (m)"), ("tpi_7km", "TPI, 7 km (m)"), ("svf_30km", "Sky-view factor"), ("SiO2", "SiO₂ (wt%)"), ("FeO", "FeO (wt%)")]
FN = {"permafrost": "Permafrost", "aridity": "Hyper-arid", "bare_ground": "Bare ground", "saline": "Saline or evaporite", "uv": "Strong UV-B"}
def md(head, rows): return "| " + " | ".join(head) + " |\n|" + "---|"*len(head) + "\n" + "\n".join("| " + " | ".join(str(c) for c in r) + " |" for r in rows) + "\n"
f1 = lambda x: f"{x:.1f}"
hp = HEALPix(nside=1024, order="nested")
M = {b: np.load(f"cube/_work/results_mean_rank_{b}.npy").astype(np.float64)*100 for b in ("moon", "mars")}
ref = np.isfinite(M["moon"]); px = np.flatnonzero(ref); n = len(px)
lon, lat = hp.healpix_to_lonlat(px); lat = lat.to_value(u.deg); lon = (lon.to_value(u.deg)+180) % 360-180
m = {b: M[b][px] for b in M}
pc = {b: np.argsort(np.argsort(m[b]))/n*100 for b in m}                  # standing of the mean map itself, 0-100
band = {b: {"best 1%": pc[b] < 1, "best 10%": pc[b] < 10, "all land": np.ones(n, bool), "worst 10%": pc[b] >= 90, "worst 1%": pc[b] >= 99} for b in m}
reg = np.full(n, len(REG))
for i, (nm, a, b_, c, d) in reversed(list(enumerate(REG))): reg[(lat >= a) & (lat < b_) & (lon >= c) & (lon < d)] = i
RN = [r[0] for r in REG]+["Elsewhere"]
kop = np.load(HPD+"earth_koppen_class_nside1024.npy")[px]
man = json.load(open("cube/cube_manifest.json", encoding="utf-8"))["layers"]["earth_lithology_l1"]; l1 = np.load(HPD+"earth_lithology_l1_nside1024.npy")[px]
LN = {int(k): man["l1_meaning"].get(v, v) for k, v in man["vocabulary"].items()}
out = []; J = {}
def add(title, note, head, rows): out.append(f"**Table {len(out)+1}. {title}**\n\n" + md(head, rows) + (f"\n*{note}*\n" if note else "")); J[title] = dict(head=head, rows=rows)

# 1 regions
rows = []
for i, nm in enumerate(RN):
    k = reg == i
    if k.sum() < 200: continue
    rows.append((nm, f1(100*k.mean()), f1(m["moon"][k].mean()), f1(100*band["moon"]["best 10%"][k].mean()), f1(100*band["moon"]["worst 10%"][k].mean()),
                 f1(m["mars"][k].mean()), f1(100*band["mars"]["best 10%"][k].mean()), f1(100*band["mars"]["worst 10%"][k].mean())))
rows.sort(key=lambda r: float(r[2])+float(r[5]))
add("Mean standing by world region (rough boxes), from best to worst", "Standing: 0 = most similar on Earth, 100 = least similar; 50 is average. 'In best 10%' is the share of the region's land in the best tenth of the mean map (10% is average).",
    ["Region", "Share of ice-free land (%)", "Moon: mean standing", "Moon: in best 10% (%)", "Moon: in worst 10% (%)", "Mars: mean standing", "Mars: in best 10% (%)", "Mars: in worst 10% (%)"], rows)
# 2, 3 where the best 1% and the worst 1% lie
for which in ("best 1%", "worst 1%"):
    rows = []
    for i, nm in enumerate(RN):
        a, b_ = 100*(reg[band["moon"][which]] == i).mean(), 100*(reg[band["mars"][which]] == i).mean()
        if max(a, b_) >= 0.5: rows.append((nm, f1(100*(reg == i).mean()), f1(a), f1(b_)))
    rows.sort(key=lambda r: -(float(r[2])+float(r[3])))
    add(f"Where the {which} of the mean map lies", "Regions with under 0.5% in both columns are left out.", ["Region", "Share of all ice-free land (%)", f"Share of the lunar {which} (%)", f"Share of the Mars {which} (%)"], rows)
# 4 climate classes
rows = []
for c in range(1, 31):
    k = kop == c
    if k.mean() < 0.005: continue
    rows.append((f"{KOP[c-1]} ({KOPN.get(KOP[c-1], '')})", f1(100*k.mean()), f1(m["moon"][k].mean()), f1(m["mars"][k].mean()),
                 f1(100*(kop[band['moon']['best 1%']] == c).mean()), f1(100*(kop[band['mars']['best 1%']] == c).mean()),
                 f1(100*(kop[band['moon']['worst 1%']] == c).mean()), f1(100*(kop[band['mars']['worst 1%']] == c).mean())))
rows.sort(key=lambda r: float(r[2])+float(r[3]))
add("Mean standing by climate class (Köppen–Geiger), from best to worst", "Classes with under 0.5% of the land are left out.",
    ["Climate class", "Share of land (%)", "Moon: mean standing", "Mars: mean standing", "Share of lunar best 1% (%)", "Share of Mars best 1% (%)", "Share of lunar worst 1% (%)", "Share of Mars worst 1% (%)"], rows)
# 5 rock classes
rows = []
for c, nm in LN.items():
    k = l1 == c
    if k.mean() < 0.005: continue
    rows.append((nm, f1(100*k.mean()), f1(m["moon"][k].mean()), f1(m["mars"][k].mean()), f1(100*(l1[band['moon']['best 1%']] == c).mean()), f1(100*(l1[band['mars']['best 1%']] == c).mean()),
                 f1(100*(l1[band['moon']['worst 1%']] == c).mean()), f1(100*(l1[band['mars']['worst 1%']] == c).mean())))
rows.sort(key=lambda r: float(r[2])+float(r[3]))
add("Mean standing by rock class (GLiM level 1), from best to worst", "", ["Rock class", "Share of land (%)", "Moon: mean standing", "Mars: mean standing", "Share of lunar best 1% (%)", "Share of Mars best 1% (%)", "Share of lunar worst 1% (%)", "Share of Mars worst 1% (%)"], rows)
# 6 latitude
rows = []
for a in range(60, -61, -15):
    k = (lat >= a) & (lat < a+15) if a < 60 else lat >= 60
    if a == -60: k = lat < -45
    lab = "north of 60°N" if a == 60 else "south of 45°S" if a == -60 else f"{abs(a+15) if a+15 else 0}°{'N' if a+15 > 0 else 'S' if a+15 < 0 else ''} to {abs(a) if a else 0}°{'N' if a > 0 else 'S' if a < 0 else ''}"
    if a == -60: pass
    rows.append((lab, f1(100*k.mean()), f1(m["moon"][k].mean()), f1(100*band["moon"]["best 1%"][k].sum()/band["moon"]["best 1%"].sum()), f1(m["mars"][k].mean()), f1(100*band["mars"]["best 1%"][k].sum()/band["mars"]["best 1%"].sum())))
rows = [r for i, r in enumerate(rows) if not (i == len(rows)-2 and False)]
add("Mean standing by latitude band", "", ["Latitude", "Share of land (%)", "Moon: mean standing", "Share of lunar best 1% (%)", "Mars: mean standing", "Share of Mars best 1% (%)"], rows)
# 7, 8 variables
lay = {v: np.load(HPD+f"earth_{v}_nside1024.npy")[px] for v, _ in VARS}
for b in ("moon", "mars"):
    rows = [(lab, *[f"{np.nanmedian(lay[v][band[b][w]]):.3g}" if v != "svf_30km" else f"{np.nanmedian(lay[v][band[b][w]]):.3f}" for w in band[b]]) for v, lab in VARS]
    add(f"Median of each variable on Earth, from the best to the worst ground for {'the lunar regions' if b == 'moon' else 'the Mars zones'}", "Bands are taken from the mean map of that world.", ["Variable"]+list(band[b]), rows)
# 9 filters
rows = []
for nm in EF.available():
    st = EF._states_vec(nm, px) == "pass"
    rows.append((FN.get(nm, nm), f1(100*st.mean()), *[f1(100*st[band[b][w]].mean()) for b in ("moon", "mars") for w in ("best 1%", "best 10%", "worst 10%", "worst 1%")]))
add("Share of cells that pass each Earth-only filter (%)", "The filters were never used in the ranking.", ["Filter", "All land", "Moon best 1%", "Moon best 10%", "Moon worst 10%", "Moon worst 1%", "Mars best 1%", "Mars best 10%", "Mars worst 10%", "Mars worst 1%"], rows)
# 10, 11 per target
R = json.load(open("paper/results/results_extract.json", encoding="utf-8")); rows = []; rows2 = []
for b in ("moon", "mars"):
    for t, x in R[f"{b}/all_variables"]["targets"].items():
        s = x["best_site"]; g = s["di_group"]; w = x["worst_cell"]
        rows.append((t, f"{abs(s['lat']):.1f}°{'N' if s['lat'] > 0 else 'S'}, {abs(s['lon']):.1f}°{'E' if s['lon'] > 0 else 'W'}", s["koppen"], s["rock"], x["di_best"], f"{g['terrain']:.1f}", f"{g['thermal']:.1f}", "–" if g["composition"] is None else f"{g['composition']:.1f}"))
        rows2.append((t, x["di_best"], x["di_median"], x["di_worst"], f"{100*(1-x['di_best']/x['di_median']):.0f}", f"{abs(w['lat']):.1f}°{'N' if w['lat'] > 0 else 'S'}, {abs(w['lon']):.1f}°{'E' if w['lon'] > 0 else 'W'}", w["koppen"]))
add("The best cell for each target", "Distances: 1 = as different as two typical Earth places.", ["Target", "Best cell", "Climate", "Rock", "Distance, all groups", "Terrain", "Temperature", "Composition"], rows)
add("Distance of the best, middle and worst cell for each target", "", ["Target", "Best", "Middle", "Worst", "Best is closer than middle by (%)", "Worst cell", "Climate there"], rows2)
# 12 per-target regional shares of best 1%
rows = []
for b in ("moon", "mars"):
    for t, x in R[f"{b}/all_variables"]["targets"].items():
        r = x["best1_regions"]; rows.append((t, r["Central Andes (Atacama, Altiplano, Puna)"], r["Tibetan Plateau, Qaidam, Pamir"], r["Hawaii"], r["Sahara and Arabia"], r["Arctic (north of 60 N)"], r["elsewhere"]))
add("Where each target's own best 1% lies (%)", "", ["Target", "Central Andes", "Tibetan Plateau, Qaidam, Pamir", "Hawaii", "Sahara and Arabia", "Arctic", "Elsewhere"], rows)
# 13 agreement between targets and worlds
maps = {}
for b in ("moon", "mars"):
    for d in sorted(glob.glob(f"runs/{b}_*__all_variables")):
        if "_without_composition__" in d or "_all_dimensions__" in d: continue   # Mars main model: 9 variables, with composition. Since 29 Dec 2026 its folder has no suffix; the 7-variable run is '_without_composition'
        maps.setdefault(b, {})[json.load(open(d+"/output.json", encoding="utf-8"))["run"]["target"]["name"]] = np.load(d+"/rank_combined_nside1024.npy")[px].astype(np.float64)
def pair(A, B, same):
    c = []; j = []; jw = []
    for i, a in enumerate(A):
        for k, b_ in enumerate(B):
            if same and k <= i: continue
            c.append(np.corrcoef(a, b_)[0, 1]); j.append(((a < .01) & (b_ < .01)).sum()/((a < .01) | (b_ < .01)).sum()); jw.append(((a >= .99) & (b_ >= .99)).sum()/((a >= .99) | (b_ >= .99)).sum())
    return (len(c), f"{np.median(c):.2f}", f"{np.min(c):.2f}", f"{np.median(j):.2f}", f"{np.min(j):.2f}", f"{np.median(jw):.2f}", f"{np.min(jw):.2f}")
mo, ma = list(maps["moon"].values()), list(maps["mars"].values())
rows = [("Two lunar regions", *pair(mo, mo, True)), ("Two Mars zones", *pair(ma, ma, True)), ("A lunar region and a Mars zone", *pair(mo, ma, False))]
add("How much the maps of different targets agree", "Correlation is between rank maps (the same as Spearman correlation). Overlap is the Jaccard index.", ["Pair", "Number of pairs", "Correlation, median", "Correlation, lowest", "Best 1% overlap, median", "Best 1% overlap, lowest", "Worst 1% overlap, median", "Worst 1% overlap, lowest"], rows)
# 14 spread between targets by region
sd = {b: np.std(np.stack(list(maps[b].values())), 0)*100 for b in maps}; rows = []
for i, nm in enumerate(RN):
    k = reg == i
    if k.sum() < 200: continue
    rows.append((nm, f1(sd["moon"][k].mean()), f1(sd["mars"][k].mean())))
rows.sort(key=lambda r: -float(r[1])); rows.append(("All ice-free land", f1(sd["moon"].mean()), f1(sd["mars"].mean())))
add("Where the targets disagree: spread of the standing between targets (standard deviation, percentage points)", "A high value means the region is good for some targets and poor for others.", ["Region", "Between the 9 lunar regions", "Between the 6 Mars zones"], rows)
open("paper/results/best_worst_tables.md", "w", encoding="utf-8", newline="\n").write("\n".join(out))
json.dump(J, open("paper/results/best_worst_tables.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print("\n".join(out))
