"""Figures for the results section (22 Dec 2026). Run paper/results_extract.py first.
    python paper/figures/fig_results.py
Writes fig4_best_worst_{moon,mars}, fig5_validation_strip, fig6_earth_reach, fig7_filters, fig8_group_distance
as .png in paper/figures/<section folder>/ (see WHERE) and paper/results/results_figures.json.
"""
import json, glob, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, "engine"); import earth_filters as EF
NSIDE = 1024; HPD = "cube/healpix/"; OUT = "paper/figures/"
WHERE = {"fig4_best_worst_moon": "3.1_search_results/best_worst_moon", "fig4_best_worst_mars": "3.1_search_results/best_worst_mars",
         "fig5_validation_strip": "3.2_evaluation/validation_strip", "fig9_recovery_curve": "3.2_evaluation/recovery_curve", "fig7_filters": "3.2_evaluation/filters",
         "fig6_earth_reach": "3.3_drivers_and_reach/earth_reach", "fig8_group_distance": "3.3_drivers_and_reach/group_distance"}   # one folder per section of the paper
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
def save(fig, name):
    path = OUT+WHERE[name]+".png"; os.makedirs(os.path.dirname(path), exist_ok=True); fig.savefig(path, dpi=300, bbox_inches="tight"); plt.close(fig)
hpx = HEALPix(nside=NSIDE, order="nested")
ref = np.isfinite(np.load("runs/moon_haworth__all_variables/rank_combined_nside1024.npy"))   # the cells the runs ranked
R = json.load(open("paper/results/results_extract.json", encoding="utf-8")); J = {}

# ---- fig 4: where the best 1% and the worst 1% are
lon = np.linspace(-180, 180, 2880, endpoint=False)+0.0625; lat = np.linspace(90, -90, 1440, endpoint=False)-0.0625
LON, LAT = np.meshgrid(lon, lat); PIX = hpx.lonlat_to_healpix(LON*u.deg, LAT*u.deg)
for body, n in (("moon", 9), ("mars", 6)):
    B = np.load(f"cube/_work/results_best1_count_{body}_all_variables.npy")[PIX]
    W = np.load(f"cube/_work/results_worst1_count_{body}_all_variables.npy")[PIX]
    land = ref[PIX]
    img = np.ones(PIX.shape+(3,)); img[land] = (0.82, 0.82, 0.82)
    img[land & (W == n)] = (0.23, 0.42, 0.72)
    img[land & (B > 0)] = (0.98, 0.72, 0.35); img[land & (B == n)] = (0.80, 0.15, 0.10)
    fig, ax = plt.subplots(figsize=(7.2, 3.5)); ax.imshow(img, extent=(-180, 180, -90, 90), interpolation="nearest")
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
    h = [plt.Rectangle((0, 0), 1, 1, color=c) for c in ((0.80, 0.15, 0.10), (0.98, 0.72, 0.35), (0.23, 0.42, 0.72), (0.82, 0.82, 0.82))]
    ax.legend(h, ["best 1%, all targets", "best 1%, any target", "worst 1%, all targets", "other land"],
              loc="lower left", fontsize=7, frameon=True, framealpha=0.9)
    save(fig, f"fig4_best_worst_{body}")

# ---- fig 5: validation strip
v = json.load(open("paper/results/validation_main.json", encoding="utf-8"))
_mf = next(f for f in ("paper/results/validation_main_mars_all_zones.json", "paper/results/validation_main_mars9.json") if os.path.exists(f))
v["mars"] = json.load(open(_mf, encoding="utf-8"))["mars"]   # Mars main model, 9 variables; since 30 Dec the targets are all proposed Exploration Zones
fig, axes = plt.subplots(2, 1, figsize=(7.2, 2.9), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
for ax, body, key, lab in ((axes[0], "mars", "mars_sites", "Mars"), (axes[1], "moon", "moon_sites", "Moon")):
    s = np.sort([c["score"] for c in v[body][key]["clusters"]]); y = np.zeros(len(s))
    for i in range(1, len(s)):
        lev = 0
        while any((y[:i] == lev) & (s[i]-s[:i] < 1.6)): lev += 1
        y[i] = lev
    ax.scatter(s, y, s=26, color="#0F6E56", zorder=3, linewidths=0)
    m = float(np.mean(s)); ax.axvline(m, color="#0F6E56", lw=1.2); ax.axvline(50, color="0.5", lw=1, ls="--")
    ax.set_ylim(-0.8, max(y.max(), 2)+1.6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.text(m+1, ax.get_ylim()[1]-0.2, f"{m:.0f}", va="top", color="#0F6E56"); ax.text(51, ax.get_ylim()[1]-0.2, "50", va="top", color="0.4")
    ax.text(100, ax.get_ylim()[1]-0.2, lab, ha="right", va="top")
    J[f"validation_{body}"] = dict(n=len(s), mean=round(m, 2), in_best_10=int((s <= 10).sum()), in_best_25=int((s <= 25).sum()), worse_than_50=int((s > 50).sum()))
axes[1].set_xlim(0, 100); axes[1].set_xlabel("rank (%)")
save(fig, "fig5_validation_strip")

# ---- fig 6: what Earth can and cannot reach, variable by variable
VARS = [("roughness_42km", "Roughness, 42 km (m)"), ("tpi_21km", "TPI, 21 km (m)"), ("tpi_7km", "TPI, 7 km (m)"), ("svf_30km", "Sky-view factor"),
        ("temp_level", "Temperature level (K)"), ("temp_range_diurnal", "Day–night swing (K)"), ("temp_range_seasonal", "Seasonal swing (K)"),
        ("SiO2", "SiO$_2$ (wt%)"), ("FeO", "FeO (wt%)")]
tm = {"moon": {}, "mars": {}}
for d in sorted(glob.glob("runs/*__all_variables")):
    o = json.load(open(d+"/output.json", encoding="utf-8")); body = o["run"]["target"]["body"]; name = o["run"]["target"]["name"]
    for x in o["sites"][0]["variables"]: tm[body].setdefault(x["name"], {})[name] = x["target_median"]
fig, axes = plt.subplots(len(VARS), 1, figsize=(7.2, 7.4)); J["reach"] = {}
for ax, (var, lab) in zip(axes, VARS):
    e = np.load(HPD+f"earth_{var}_nside1024.npy")[ref]; e = e[np.isfinite(e)]
    lo, p1, p99, hi = float(e.min()), *np.percentile(e, [1, 99]).tolist(), float(e.max())
    ax.plot([lo, hi], [0, 0], color="0.6", lw=1.2, solid_capstyle="butt"); ax.plot([p1, p99], [0, 0], color="0.3", lw=6, solid_capstyle="butt")
    row = dict(earth_min=round(lo, 2), earth_p1=round(p1, 2), earth_p99=round(p99, 2), earth_max=round(hi, 2))
    for body, col, mk, yy in (("moon", "#185FA5", "v", 0.55), ("mars", "#D85A30", "^", -0.55)):
        vals = np.array(list(tm[body].get(var, {}).values()))
        if len(vals):
            ax.scatter(vals, np.full(len(vals), yy), marker=mk, s=22, color=col, zorder=3, linewidths=0)
            row[body] = dict(min=round(float(vals.min()), 2), max=round(float(vals.max()), 2), outside_minmax=int(((vals < lo) | (vals > hi)).sum()),
                             outside_1_99=int(((vals < p1) | (vals > p99)).sum()), n=len(vals))
    J["reach"][var] = row
    ax.set_ylim(-1.3, 1.3); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_title(lab, loc="left", fontsize=8, pad=1)
h = [plt.Line2D([], [], color="0.3", lw=6), plt.Line2D([], [], color="0.6", lw=1.2), plt.Line2D([], [], color="#185FA5", marker="v", ls=""), plt.Line2D([], [], color="#D85A30", marker="^", ls="")]
fig.legend(h, ["Earth, 1–99%", "Earth, full range", "Moon", "Mars"], loc="lower center", ncol=4, fontsize=7, frameon=False)
fig.subplots_adjust(hspace=1.7, bottom=0.07); save(fig, "fig6_earth_reach")

# ---- fig 7: the filter layers, never used in the ranking: all land against the best 1%
names = EF.available(); allpix = np.flatnonzero(ref); J["filters"] = {}
sets = {"all ice-free land": allpix}
for body in ("moon", "mars"):
    for system, lab in (("all_variables", "all variables"), ("earth_reachable_only", "Earth-reachable only")):
        B = np.load(f"cube/_work/results_best1_count_{body}_{system}.npy"); sets[f"{body.capitalize()}, best 1%, {lab}"] = np.flatnonzero(B > 0)
for lab, px in sets.items():
    J["filters"][lab] = {"cells": int(len(px))}
    for nm in names:
        st = EF._states_vec(nm, px); J["filters"][lab][nm] = dict(pass_pct=round(100*float((st == "pass").mean()), 1), fail_pct=round(100*float((st == "fail").mean()), 1), unknown_pct=round(100*float((st == "unknown").mean()), 1))
show = ["all ice-free land", "Moon, best 1%, all variables", "Mars, best 1%, all variables"]; short = ["all land", "Moon, best 1%", "Mars, best 1%"]; cols = ["0.6", "#185FA5", "#D85A30"]
fig, ax = plt.subplots(figsize=(7.2, 2.8)); w = 0.26
for i, (lab, c) in enumerate(zip(show, cols)):
    ax.bar(np.arange(len(names))+(i-1)*w, [J["filters"][lab][nm]["pass_pct"] for nm in names], w, color=c, label=short[i])
ax.set_xticks(range(len(names))); ax.set_xticklabels({"permafrost": "permafrost", "aridity": "hyper-arid", "bare_ground": "bare ground", "saline": "saline", "uv": "UV-B"}.get(n, n) for n in names)
ax.set_ylabel("pass (%)"); ax.legend(fontsize=7, frameon=False); save(fig, "fig7_filters")

# ---- fig 8: distance of the best site, group by group
fig, ax = plt.subplots(figsize=(7.2, 2.8)); labs = []; k = 0; J["group_di_best_site"] = {}
for body in ("moon", "mars"):
    for t, x in R[f"{body}/all_variables"]["targets"].items():
        g = x["best_site"]["di_group"]; J["group_di_best_site"][t] = g
        for j, (grp, c) in enumerate((("terrain", "#639922"), ("thermal", "#D85A30"), ("composition", "#7F77DD"))):
            if g.get(grp) is not None: ax.bar(k+(j-1)*0.27, g[grp], 0.27, color=c, label={"thermal": "temperature"}.get(grp, grp) if k == 0 else None)
        labs.append(t.replace(" crater", "").replace(", Endeavour", "").replace(", Arcadia", "")); k += 1
ax.axhline(1, color="0.4", lw=0.8, ls="--")
ax.set_xticks(range(k)); ax.set_xticklabels(labs, rotation=40, ha="right", fontsize=7); ax.set_ylabel("DI")
ax.legend(["terrain", "temperature", "composition"], fontsize=7, frameon=False, ncol=3) if False else ax.legend(fontsize=7, frameon=False, ncol=3)
save(fig, "fig8_group_distance")
# ---- fig 9: recovery curve
fig, ax = plt.subplots(figsize=(3.6, 3.2))
for body, key, col in (("mars", "mars_sites", "#D85A30"), ("moon", "moon_sites", "#185FA5")):
    sc = np.sort([c["score"] for c in v[body][key]["clusters"]])
    ax.step(np.r_[0, sc, 100], np.r_[0, np.arange(1, len(sc)+1)/len(sc)*100, 100], where="post", color=col, lw=1.4, label=body.capitalize())
ax.plot([0, 100], [0, 100], color="0.5", lw=0.8, ls="--", label="chance")
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_xlabel("rank (%)"); ax.set_ylabel("places recovered (%)"); ax.legend(fontsize=7, frameon=False, loc="lower right")
save(fig, "fig9_recovery_curve")
json.dump(J, open("paper/results/results_figures.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(json.dumps(J, ensure_ascii=False))
