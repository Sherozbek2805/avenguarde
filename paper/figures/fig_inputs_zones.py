"""Two figures of Section 3.3 drawn again with all 47 Martian zones (30 Dec 2026): the coverage map and the distributions with the targets as ticks.
    python paper/figures/fig_inputs_zones.py
Same drawing as paper/results_inputs.py (which made them with the six preset zones); layers are read one at a time to save memory.
Writes paper/figures/3.3_inputs/coverage_reference_land_and_mars_composition.png and distributions.png
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from astropy_healpix import HEALPix
import astropy.units as u
sys.path.insert(0, "paper"); from mars_runs import zones
H = "cube/healpix/"; OUT = "paper/figures/3.3_inputs/"; plt.rcParams.update({"font.size": 7}); NS = {"earth": 1024, "moon": 256, "mars": 512}
VARS = [("roughness_42km", "roughness (m)"), ("tpi_21km", "TPI, 21 km (m)"), ("tpi_7km", "TPI, 7 km (m)"), ("svf_30km", "sky-view factor"), ("temp_level", "temperature level (K)"),
        ("temp_range_diurnal", "day–night swing (K)"), ("temp_range_seasonal", "seasonal swing (K)"), ("SiO2", "SiO$_2$ (wt%)"), ("FeO", "FeO (wt%)")]
lon = np.linspace(-180, 180, 1440, endpoint=False)+0.125; lat = np.linspace(90, -90, 720, endpoint=False)-0.125; LON, LAT = np.meshgrid(lon, lat)   # the picture grid of results_inputs.py
ref = np.isfinite(np.load("runs/moon_haworth__all_variables/rank_combined_nside1024.npy")); mask = np.load(H + "earth_reference_mask_nside1024.npy")
T = json.load(open("paper/results/target_values.json", encoding="utf-8")); Z = zones()
ticks = [("moon", e["median_used_cells"]) for e in T.values() if e["body"] == "moon"] + [("mars", z["target_median"]) for z in Z]
# ---- coverage
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.1))
hp = HEALPix(nside=1024, order="nested"); PIX = hp.lonlat_to_healpix(LON * u.deg, LAT * u.deg); land = np.where(ref[PIX], 2.0, np.where(mask[PIX] > 0, 1.0, np.nan))
axes[0].imshow(land, extent=(-180, 180, -90, 90), cmap=ListedColormap(["#9ecae1", "#8c6d31"]), vmin=1, vmax=2, interpolation="nearest")
hp = HEALPix(nside=512, order="nested"); PIX = hp.lonlat_to_healpix(LON * u.deg, LAT * u.deg); si = np.load(H + "mars_SiO2_nside512.npy")
axes[1].imshow(np.where(np.isfinite(si[PIX]), 1.0, 0.0), extent=(-180, 180, -90, 90), cmap=ListedColormap(["#dddddd", "#b2182b"]), interpolation="nearest")
for z in Z: axes[1].plot(z["lon180"], z["lat"], "o", ms=3, mfc="none", mec="black", mew=0.55)
for ax, Lt in zip(axes, "ab"):
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30)); ax.tick_params(labelsize=5, length=2); ax.text(0.015, 0.95, Lt, transform=ax.transAxes, fontweight="bold", fontsize=8, va="top", bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
fig.subplots_adjust(wspace=0.1); fig.savefig(OUT + "coverage_reference_land_and_mars_composition.png", dpi=300, bbox_inches="tight"); plt.close(fig)
# ---- distributions
fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.2)); COL = {"earth": "#2166ac", "moon": "#666666", "mars": "#b2182b"}
for ax, (v, n), Lt in zip(axes.ravel(), VARS, "abcdefghi"):
    xs = {}
    for b in NS:
        f = H + f"{b}_{v}_nside{NS[b]}.npy"
        if os.path.exists(f): x = np.load(f).astype(np.float64); xs[b] = x[ref] if b == "earth" else x[np.isfinite(x)]
    lo = min(np.percentile(x, 0.5) for x in xs.values()); hi = max(np.percentile(x, 99.5) for x in xs.values()); bins = np.linspace(lo, hi, 90)
    for b, x in xs.items(): ax.hist(x, bins=bins, density=True, histtype="step", color=COL[b], lw=0.9, label=b.capitalize())
    top = ax.get_ylim()[1]
    for b, m in ticks:
        if m.get(v) is not None: ax.plot([m[v]] * 2, [0, 0.12 * top], color=COL[b], lw=0.6)
    ax.set_yticks([]); ax.set_xlabel(n, fontsize=6, labelpad=1); ax.tick_params(labelsize=5, length=2); ax.text(0.03, 0.95, Lt, transform=ax.transAxes, fontweight="bold", fontsize=8, va="top")
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    del xs
axes[0, 0].legend(frameon=False, fontsize=6, loc="upper right"); fig.subplots_adjust(wspace=0.08, hspace=0.42); fig.savefig(OUT + "distributions.png", dpi=300, bbox_inches="tight"); plt.close(fig)
print("saved; ticks", len(ticks))
