"""Global heat maps of the full ranking, 0-100% (22 Dec 2026).
    python paper/figures/fig_heatmaps.py
One map per target (15), one grid per world, and the mean over targets per world.
Writes paper/figures/3.1_search_results/heatmap_*.png and heatmaps_single/*.png and cube/_work/results_mean_rank_{moon,mars}.npy
"""
import json, glob, os, re
import sys as _s; _s.path.insert(0, "paper"); from mars_runs import moon_dirs, zone_maps   # 30 Dec: the Mars targets are all 47 proposed zones
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy_healpix import HEALPix
import astropy.units as u
OUT = "paper/figures/3.1_search_results/"; os.makedirs(OUT+"heatmaps_single", exist_ok=True)
plt.rcParams.update({"font.size": 8})
hpx = HEALPix(nside=1024, order="nested")
lon = np.linspace(-180, 180, 2880, endpoint=False)+0.0625; lat = np.linspace(90, -90, 1440, endpoint=False)-0.0625
LON, LAT = np.meshgrid(lon, lat); PIX = hpx.lonlat_to_healpix(LON*u.deg, LAT*u.deg)
CMAP = plt.get_cmap("RdYlBu").copy(); CMAP.set_bad("white")
def draw(ax, rank, label=None, ticks=True):
    im = ax.imshow(np.ma.masked_invalid(100*rank[PIX]), extent=(-180, 180, -90, 90), cmap=CMAP, vmin=0, vmax=100, interpolation="nearest")
    ax.set_ylim(-60, 85)
    if ticks: ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-60, 91, 30))
    else: ax.set_xticks([]); ax.set_yticks([])
    if label: ax.text(-176, -56, label, fontsize=7, va="bottom", ha="left", bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5))
    return im
def save(fig, name):
    fig.savefig(OUT+name+".png", dpi=300, bbox_inches="tight"); plt.close(fig)
CB = "rank (%)"
for body in (_s.argv[1:] or ("moon", "mars")):            # 30 Dec: one map at a time (47 Martian maps do not fit in memory together)
    small = {}; tot = None; tot2 = None
    src = ((json.load(open(d+"/output.json", encoding="utf-8"))["run"]["target"]["name"], np.load(d+"/rank_combined_nside1024.npy")) for d in moon_dirs()) if body == "moon" else ((f"{z['no']:02d} {z['name']}", m) for z, m in zone_maps())
    for name, r in src:
        r = r.astype(np.float64); small[name] = r[PIX].astype(np.float32)
        tot = r.copy() if tot is None else tot + r; tot2 = r*r if tot2 is None else tot2 + r*r
        fig, ax = plt.subplots(figsize=(7.2, 3.3)); im = draw(ax, r)
        fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.16, shrink=0.7, aspect=40, label=CB)
        save(fig, f"heatmaps_single/heatmap_{body}_" + re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_")); del r
    small = dict(sorted(small.items())) if body == "mars" else small
    n = len(small); shape = (3, 3) if n == 9 else (2, 3) if n == 6 else (-(-n // 6), 6)
    fig, axes = plt.subplots(*shape, figsize=(7.2, 1.18*shape[0]+0.7) if shape[1] == 3 else (7.4, 0.62*shape[0]+0.6))
    for ax in axes.ravel(): ax.axis("off")
    for k, (ax, (name, img)) in enumerate(zip(axes.ravel(), small.items())):
        ax.axis("on"); im = ax.imshow(np.ma.masked_invalid(100*img), extent=(-180, 180, -90, 90), cmap=CMAP, vmin=0, vmax=100, interpolation="nearest"); ax.set_ylim(-60, 85); ax.set_xticks([]); ax.set_yticks([])
        ax.text(-176, -56, name if shape[1] == 3 else name[:2].lstrip("0"), fontsize=7 if shape[1] == 3 else 5.5, va="bottom", ha="left", bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.5 if shape[1] == 3 else 0.8))
    fig.subplots_adjust(wspace=0.03, hspace=0.05)
    fig.colorbar(im, ax=axes, orientation="horizontal", pad=0.03 if shape[1] == 3 else 0.015, shrink=0.6, aspect=45, label=CB)
    save(fig, f"heatmap_{body}_all_targets")
    mean = tot/n
    if body == "moon":          # the Mars mean and spread maps are written by paper/section31_all_zones.py
        np.save(f"cube/_work/results_mean_rank_{body}.npy", mean.astype(np.float32)); np.save(f"cube/_work/results_sd_rank_{body}.npy", np.sqrt(np.maximum(tot2/n - mean*mean, 0)).astype(np.float32))
    del tot, tot2
    fig, ax = plt.subplots(figsize=(7.2, 3.3)); im = draw(ax, mean)
    fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.16, shrink=0.7, aspect=40, label="mean rank (%)")
    save(fig, f"heatmap_{body}_mean")
    print(body, n, "maps; mean range", round(float(np.nanmin(mean))*100, 2), round(float(np.nanmax(mean))*100, 2))
