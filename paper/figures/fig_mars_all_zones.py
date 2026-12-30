"""
Every Mars Exploration Zone that was searched (paper/results/mars_all_zones.json), numbered from west to east.

    python paper/figures/fig_mars_all_zones.py

The base map is the one of fig2_targets.py: colour = elevation, shading = relief (not a photograph).
All zones have one colour (30 Dec: every zone is a target of the paper). Each disc has the true radius of 100 km.
Writes paper/figures/3.1_search_results/mars_all_zones.png (300 dpi)
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from astropy_healpix import HEALPix
from astropy import units as u
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "3.1_search_results", "mars_all_zones.png")
INK, ACC, ACCM = "#191919", "#f47230", "#35c9f0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK})
R_MARS = 3389.5; HALO = [pe.withStroke(linewidth=1.6, foreground="white")]


def ordered():
    """the zones from west to east, with their number"""
    z = [r for r in json.load(open(os.path.join(ROOT, "paper", "results", "mars_all_zones.json"), encoding="utf-8"))["zones"] if r["usable"]]
    for r in z: r["lon180"] = (r["lon"] + 180.0) % 360.0 - 180.0
    z.sort(key=lambda r: (r["lon180"], r["lat"]))
    for i, r in enumerate(z): r["no"] = i + 1
    return z


if __name__ == "__main__":
    Z = ordered(); th = np.linspace(0, 2 * np.pi, 120)
    fig = plt.figure(figsize=(7.2, 3.75)); ax = fig.add_axes([0.065, 0.08, 0.915, 0.89])
    hs = np.asarray(Image.open(os.path.join(ROOT, "docs", "figures", "mars_shaded_relief_3840px_az315_alt45_z10.png")).convert("L")).astype(np.float32) / 255.0
    elev = np.load(os.path.join(ROOT, "cube", "healpix", "mars_elevation_nside512.npy")); hpx = HEALPix(nside=512, order="nested")
    glo, gla = np.meshgrid(np.linspace(-180, 180, hs.shape[1], endpoint=False) + 180.0 / hs.shape[1], np.linspace(90, -90, hs.shape[0], endpoint=False) - 90.0 / hs.shape[0])
    ez = elev[hpx.lonlat_to_healpix(glo * u.deg, gla * u.deg)]; ez = np.where(np.isfinite(ez), ez, np.nanmedian(ez)); en = np.clip((ez + 7000.0) / 16000.0, 0, 1)
    MARSC = LinearSegmentedColormap.from_list("mars", ["#3b1f17", "#6e2f1c", "#a4441f", "#c8672f", "#dc9457", "#ecc79a"])
    ax.imshow(np.clip(MARSC(en)[..., :3] * (0.20 + 1.05 * hs)[..., None], 0, 1), extent=[-180, 180, -90, 90], interpolation="bilinear")
    # where the number of a zone is written: around the disc, away from the nearest other zone
    P = np.array([[r["lon180"], r["lat"]] for r in Z])
    for i, r in enumerate(Z):
        lo, la = P[i]; col = ACC; rdeg = np.degrees(100.0 / R_MARS)
        ax.fill(lo + rdeg / np.cos(np.radians(la)) * np.cos(th), la + rdeg * np.sin(th), facecolor=col, edgecolor="white", linewidth=0.3, zorder=3)
        d = P - P[i]; d[i] = np.nan; near = d[(np.abs(d[:, 0]) < 16) & (np.abs(d[:, 1]) < 12)]
        v = -np.nansum(near / (np.hypot(near[:, 0], near[:, 1])[:, None] ** 2 + 1e-9), axis=0) if len(near) else np.array([0.0, 1.0])
        v = v / (np.hypot(*v) + 1e-9) if np.hypot(*v) > 1e-6 else np.array([0.0, 1.0])
        ax.text(lo + 5.2 * v[0], la + 4.6 * v[1], str(r["no"]), fontsize=5.4, ha="center", va="center", path_effects=HALO, zorder=4)
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
    ax.set_xticklabels([f"{abs(v)}°{'E' if v > 0 else ('W' if v < 0 else '')}" for v in range(-180, 181, 60)])
    ax.set_yticklabels([f"{abs(v)}°{'N' if v > 0 else ('S' if v < 0 else '')}" for v in range(-90, 91, 30)])
    ax.tick_params(length=2, labelsize=6); ax.set_xlim(-180, 180); ax.set_ylim(-90, 90)
    for s in ax.spines.values(): s.set_linewidth(0.5)
    fig.savefig(OUT, dpi=300); print("saved", OUT, "zones", len(Z))
