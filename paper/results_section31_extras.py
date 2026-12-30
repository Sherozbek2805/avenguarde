"""Extras for Section 3.1 (24 Dec 2026): zoomed regional maps and extra tables asked for in the user's draft notes.
    python paper/results_section31_extras.py
Writes paper/figures/3.1_search_results/regions/*.png and paper/results/section31_extras.json. Reads the mean-rank maps made by fig_heatmaps.py.
"""
import json, os, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from astropy_healpix import HEALPix
import astropy.units as u
exec(open("paper/results_tables.py", encoding="utf-8").read().split("out = []; J = {}")[0])      # same regions, bands and layers as the tables
OUT = "paper/figures/3.1_search_results/regions/"; os.makedirs(OUT, exist_ok=True); plt.rcParams.update({"font.size": 8})
PC = {b: np.full(hp.npix, np.nan) for b in pc}
for b in pc: PC[b][px] = pc[b]
J = {}
# ---- tables
rows = {}
for cut in (1, 5, 10):
    rows[f"best {cut}%"] = {RN[i]: [round(100*((reg == i) & (pc[b] < cut)).sum()/(pc[b] < cut).sum(), 1) for b in ("moon", "mars")] for i in range(len(RN))}
J["share_of_best_by_region_moon_mars"] = rows
J["land_share"] = {RN[i]: round(100*(reg == i).mean(), 1) for i in range(len(RN))}
# what 'elsewhere' is: cells in the best 1% of at least one target, outside the two plateaus
for body in ("moon", "mars"):
    cnt = np.load(f"cube/_work/results_best1_count_{body}_all_variables.npy")[px]; k = (cnt > 0) & (reg != 0) & (reg != 1)
    J[f"elsewhere_any_target_{body}"] = dict(cells=int(k.sum()), of_any=int((cnt > 0).sum()), regions={RN[i]: int(((reg == i) & k).sum()) for i in range(len(RN)) if ((reg == i) & k).sum()})
    lo, la = lon[k & (reg == len(REG))], lat[k & (reg == len(REG))]
    J[f"elsewhere_unboxed_{body}"] = [[float(a), float(b_), int(c)] for (a, b_), c in sorted(__import__("collections").Counter(zip(np.round(la/4)*4, np.round(lo/4)*4)).items(), key=lambda x: -x[1])[:14]]
# variable medians per region (to test the reasons for the second tier)
V = {k: np.load(HPD+f"earth_{k}_nside1024.npy")[px] for k, _ in VARS}
J["region_medians"] = {RN[i]: dict(mean_rank_moon=round(float(m["moon"][reg == i].mean()), 1), mean_rank_mars=round(float(m["mars"][reg == i].mean()), 1), **{k: round(float(np.nanmedian(V[k][reg == i])), 2) for k in V}) for i in range(len(RN)) if (reg == i).sum() >= 200}
J["region_medians"]["All ranked land"] = {k: round(float(np.nanmedian(V[k])), 2) for k in V}
json.dump(J, open("paper/results/section31_extras.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
# ---- zoomed maps: best 10% in heat colours (or worst 10% in blues), other ranked land grey
HOT = plt.get_cmap("YlOrRd_r"); COLD = plt.get_cmap("Blues")
def panel(ax, body, box, worst):
    a, b_, c, d = box; res = 0.03
    lo = np.arange(c, d, res)+res/2; la = np.arange(b_, a, -res)-res/2; LO, LA = np.meshgrid(lo, la)
    r = PC[body][hp.lonlat_to_healpix(LO*u.deg, LA*u.deg)]
    ax.imshow(np.where(np.isfinite(r), 1.0, np.nan), extent=(c, d, a, b_), cmap=ListedColormap(["#d9d9d9"]), interpolation="nearest", aspect="auto")
    sel = np.where(r >= 90, r, np.nan) if worst else np.where(r < 10, r, np.nan)
    im = ax.imshow(sel, extent=(c, d, a, b_), cmap=COLD if worst else HOT, vmin=90 if worst else 0, vmax=100 if worst else 10, interpolation="nearest", aspect="auto")
    ax.set_aspect(1/np.cos(np.radians((a+b_)/2))); ax.text(0.02, 0.03, body.capitalize(), transform=ax.transAxes, fontsize=8, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
    return im
MAPS = [("best_tibetan_plateau", (25, 44, 66, 106), False), ("best_central_andes", (-36, -4, -82, -58), False),
        ("second_mongolia_gobi", (38, 54, 86, 122), False), ("second_iran_afghanistan", (24, 42, 44, 72), False), ("second_western_north_america", (28, 52, -127, -102), False),
        ("second_patagonia", (-57, -34, -78, -60), False), ("second_southern_africa", (-36, -16, 10, 38), False), ("second_hawaii", (18.7, 22.4, -160.5, -154.5), False),
        ("worst_amazon_basin", (-18, 8, -80, -44), True), ("worst_maritime_southeast_asia", (-12, 10, 94, 156), True), ("worst_india_mainland_southeast_asia", (5, 30, 66, 112), True)]
for name, box, worst in MAPS:
    w = (box[3]-box[2])*np.cos(np.radians((box[0]+box[1])/2)); h = box[1]-box[0]; fw = 3.5; fh = fw*h/w
    fig, axes = plt.subplots(1, 2, figsize=(2*fw+0.3, fh+0.9), sharey=True)
    for ax, body in zip(axes, ("moon", "mars")): im = panel(ax, body, box, worst)
    fig.subplots_adjust(wspace=0.04)
    fig.colorbar(im, ax=axes, orientation="horizontal", pad=0.5/(fh+0.9)+0.04, shrink=0.45, aspect=35, label="mean rank (%)")
    fig.savefig(OUT+name+".png", dpi=300, bbox_inches="tight"); plt.close(fig)
# Antarctica: south-polar view, ranked ice-free rock only
fig, axes = plt.subplots(1, 2, figsize=(7.3, 3.9))
k = lat < -60; rr = 90+lat[k]; x = rr*np.sin(np.radians(lon[k])); y = rr*np.cos(np.radians(lon[k])); t = np.linspace(0, 2*np.pi, 361)
for ax, body in zip(axes, ("moon", "mars")):
    for R in (10, 20, 30): ax.plot(R*np.sin(t), R*np.cos(t), color="#bbbbbb", lw=0.4)
    v = pc[body][k]; ax.scatter(x, y, s=1.2, c="#d9d9d9", lw=0); s = v < 10; sc = ax.scatter(x[s], y[s], s=1.6, c=v[s], cmap=HOT, vmin=0, vmax=10, lw=0)
    ax.set_aspect(1); ax.set_xlim(-31, 31); ax.set_ylim(-31, 31); ax.set_xticks([]); ax.set_yticks([])
    ax.text(0.02, 0.03, body.capitalize(), transform=ax.transAxes, fontsize=8); ax.text(0, 30.5, "0°", ha="center", va="bottom", fontsize=6); ax.text(30.5, 0, "90°E", va="center", fontsize=6)
fig.subplots_adjust(wspace=0.04); fig.colorbar(sc, ax=axes, orientation="horizontal", pad=0.04, shrink=0.45, aspect=35, label="mean rank (%)")
fig.savefig(OUT+"second_antarctica.png", dpi=300, bbox_inches="tight"); plt.close(fig)
print(json.dumps({k: J[k] for k in J if k != "region_medians"}, ensure_ascii=False)[:6000]); print(json.dumps(J["region_medians"], ensure_ascii=False))
