"""
FIGURE 1 -- the method, from data to evaluation, drawn from the project's own maps.

    python paper/figures/fig1_methodology.py

Writes paper/figures/fig1_methodology.png (300 dpi) and .pdf
Every map in the figure is an existing product of this repository:
  docs/figures/*_shaded_relief_*.png       base maps of the three worlds
  docs/figures/earth_ice_free_land_mask    Earth's reference land
  export/site_assets/<body>/temp_level     one variable on three worlds
  runs/<target>__all_variables/rank_combined_global.png   rank maps (8-bit, rank = (v/255)^2)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "fig1_methodology")

# palette: reference categorical slots 1-3 (validated all-pairs), text inks, neutral boxes
TERRAIN, THERMAL, COMPO = "#257de0", "#f47230", "#00b894"
INK, INK2, EDGE, FILL = "#191919", "#666666", "#cfcfcf", "#f6f6f6"
RANK = ["#174a8b", "#4f86c6", "#a9c6e8", "#ececec"]          # one hue, dark = best

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK,
                     "mathtext.fontset": "dejavusans"})
fig = plt.figure(figsize=(7.4, 9.6))


def img(path, size=None):
    im = Image.open(os.path.join(ROOT, path)).convert("RGBA")
    if size:
        im = im.resize(size, Image.LANCZOS)
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    bg.alpha_composite(im)
    return np.asarray(bg.convert("RGB"))


def map_ax(rect, arr, title=None, sub=None):
    ax = fig.add_axes(rect)
    ax.imshow(arr, interpolation="lanczos", aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(EDGE); s.set_linewidth(0.6)
    if title:
        ax.set_title(title, fontsize=7.5, fontweight="bold", pad=2, loc="left")
    if sub:
        ax.text(0, -0.04, sub, transform=ax.transAxes, va="top", fontsize=6.2, color=INK2)
    return ax


def box(x, y, w, h, title, lines, colour=None):
    fig.patches.append(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.006",
                                      transform=fig.transFigure, fc=FILL, ec=EDGE, lw=0.6))
    if colour:
        fig.patches.append(Rectangle((x, y + h - 0.004), w, 0.004, transform=fig.transFigure, fc=colour, ec="none"))
    fig.text(x + 0.008, y + h - 0.012, title, fontsize=7.2, fontweight="bold", va="top")
    fig.text(x + 0.008, y + h - 0.032, "\n".join(lines), fontsize=6.3, va="top", linespacing=1.55, color=INK)


def arrow(x0, y0, x1, y1):
    fig.patches.append(FancyArrowPatch((x0, y0), (x1, y1), transform=fig.transFigure, arrowstyle="-|>",
                                       mutation_scale=7, lw=0.8, color=INK2))


def stage(y0, y1, n, name):
    fig.patches.append(Rectangle((0.012, y0), 0.028, y1 - y0, transform=fig.transFigure, fc=INK, ec="none"))
    fig.text(0.026, (y0 + y1) / 2, f"{n}  {name}", rotation=90, ha="center", va="center",
             color="white", fontsize=8, fontweight="bold")


def item(x, y, colour, text):
    fig.patches.append(Rectangle((x, y - 0.0035), 0.007, 0.007, transform=fig.transFigure, fc=colour, ec="none"))
    fig.text(x + 0.011, y, text, fontsize=6.3, va="center")


L, R = 0.055, 0.985
W3 = (R - L - 0.03) / 3

# ---------------------------------------------------------------- 1 data acquisition
stage(0.775, 0.99, 1, "Data acquisition")
worlds = [("Earth", "docs/figures/earth_shaded_relief_4320px_az315_alt45_z14.png",
           ["ETOPO 2022 elevation, 15″ (~460 m)", "MODIS land surface temp., Terra + Aqua, 2025",
            "GLiM / GeoMAP rock class → SiO₂, FeO"]),
          ("Moon", "docs/figures/moon_shaded_relief_3840px_az315_alt45_z12.png",
           ["LRO LOLA elevation, 118 m", "LRO Diviner surface temp. (day max, night min)",
            "Lunar Prospector GRS, SiO₂ and FeO"]),
          ("Mars", "docs/figures/mars_shaded_relief_3840px_az315_alt45_z10.png",
           ["MOLA–HRSC elevation, 200 m", "1-D thermal model (TES inertia, albedo, dust)",
            "TES mineral maps → SiO₂, FeO"])]
for i, (name, path, lines) in enumerate(worlds):
    x = L + i * (W3 + 0.015)
    map_ax([x, 0.858, W3, W3 / 2 * 7.4 / 9.6], img(path, (1200, 600)), name)
    for j, (c, t) in enumerate(zip((TERRAIN, THERMAL, COMPO), lines)):
        item(x, 0.843 - j * 0.0165, c, t)
fig.text(L, 0.793, "Targets: 9 Artemis III candidate regions (NASA 2024) · 6 Mars Exploration Zones (2015, 100 km discs).\n"
                   "Validation only, never used in the search: USGS analog catalogue.",
         fontsize=6.2, color=INK2, va="top", linespacing=1.4)

# ---------------------------------------------------------------- 2 pre-processing
stage(0.525, 0.765, 2, "Pre-processing")
# (a) the HEALPix grid, drawn at Nside 4 so the cells are visible
ax = fig.add_axes([L, 0.62, W3, 0.135], projection="mollweide")
try:
    from astropy_healpix import HEALPix
    import astropy.units as u
    lon = np.linspace(-np.pi, np.pi, 721); lat = np.linspace(-np.pi / 2, np.pi / 2, 361)
    LO, LA = np.meshgrid(lon, lat)
    pix = HEALPix(nside=4, order="nested").lonlat_to_healpix(LO.ravel() * u.rad, LA.ravel() * u.rad).reshape(LO.shape)
    shade = (pix * 7919 % 5) / 4.0
    ax.pcolormesh(LO, LA, shade, cmap=matplotlib.colors.ListedColormap(["#e3ecf8", "#c9daf1", "#adc7ea", "#92b4e2", "#7aa2d8"]),
                  shading="auto", rasterized=True)
except Exception as e:                                                   # pragma: no cover
    ax.text(0, 0, f"HEALPix drawing unavailable: {e}", ha="center")
ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)
ax.set_title("(a) One equal-area grid (HEALPix)", fontsize=7.5, fontweight="bold", pad=2, loc="left")
fig.text(L, 0.612, "Equal-area cells (Nside 4 shown). Used:\nEarth 6.37 km · Moon 6.95 km · Mars 6.79 km;\neach cell = area-weighted mean of ~460 m\ndata, with a provenance code.",
         fontsize=6.2, color=INK2, va="top", linespacing=1.4)
# (b) Earth's reference land
x = L + W3 + 0.015
map_ax([x, 0.62, W3, 0.135], img("docs/figures/earth_ice_free_land_mask_4320px.png", (1200, 600)),
       "(b) Earth's reference land")
fig.text(x, 0.612, "Land minus ice (ETOPO surface − bed)\nand water; south of 60°S, exposed rock\n(GeoMAP). 3,245,417 cells are ranked.",
         fontsize=6.2, color=INK2, va="top", linespacing=1.4)
# (c) the same variable on three worlds
x = L + 2 * (W3 + 0.015)
fig.text(x, 0.766, "(c) Same quantities, every world", fontsize=7.5, fontweight="bold", va="top")
for j, b in enumerate(["earth", "moon", "mars"]):
    hh = 0.042
    a = map_ax([x, 0.705 - j * (hh + 0.004), W3 * 0.55, hh], img(f"export/site_assets/{b}/temp_level_global.png", (600, 300)))
    a.text(1.04, 0.5, b.title() + "\ntemperature level\n(own colour scale)", transform=a.transAxes, fontsize=6, va="center", color=INK2)
item(x, 0.598, TERRAIN, "Terrain (8): slope, roughness ×4, TPI ×2, SVF")
item(x, 0.581, THERMAL, "Thermal (2–3): level, day–night, seasonal")
item(x, 0.564, COMPO, "Composition (2): SiO₂, FeO")
fig.text(L, 0.538, "Every layer passes quality gates fixed before the build (range, coverage, support); a validator checks all 131 layers.",
         fontsize=6.2, color=INK2)

# ---------------------------------------------------------------- 3 search
stage(0.24, 0.515, 3, "Search algorithm")
steps = [
    ("① Shared scale", TERRAIN, [r"$z=(x-\min)/(\max-\min)$", "min and max over Earth", "and the target together"]),
    ("② Whitening by group", THERMAL, [r"$u=(z-\mu_E)/\sigma_E$", r"$v_g=u_g\,R_g^{-1/2}$", "within each group;", "eigenvalue floor 0.10"]),
    ("③ Dissimilarity index", COMPO, [r"$\mathrm{DI}(e)=\overline{d(e,t)}\,/\,\bar d$", "mean over target cells t;", r"$\bar d$: mean Earth–Earth", "distance (whitened)"]),
    ("④ Rank and sites", INK2, ["rank = share of Earth cells", "with a smaller DI", "best 1% → touching cells", "form one site (≤ 20)"]),
    ("⑤ Describe", INK2, ["per variable: gap in", "physical units → agrees /", "partial / differs; Köppen,", "rock class, nearest analog"]),
]
bw, gap = (R - L - 4 * 0.012) / 5, 0.012
for i, (t, c, lines) in enumerate(steps):
    x = L + i * (bw + gap)
    box(x, 0.395, bw, 0.11, t, lines, c)
    if i < 4:
        arrow(x + bw + 0.001, 0.45, x + bw + gap - 0.001, 0.45)
fig.text(L, 0.383, "Two ranking systems: all_variables (main) and earth_reachable_only (drops a variable when the target lies outside "
                   "Earth's whole range; reported as a limit).", fontsize=6.2, color=INK2)

for i, (path, label) in enumerate([("runs/moon_haworth__all_variables/rank_combined_global.png", "Target Haworth (Moon): rank of every Earth cell"),
                                   ("runs/mars_jezero_crater__all_variables/rank_combined_global.png", "Target Jezero crater (Mars): rank of every Earth cell")]):
    im = Image.open(os.path.join(ROOT, path)).convert("LA").resize((1200, 600), Image.NEAREST)
    a = np.asarray(im).astype(float)
    v, alpha = a[..., 0], a[..., 1]
    rank = (v / 255.0) ** 2
    rgb = np.ones(v.shape + (3,))
    for cls, (lo, hi) in enumerate([(0, 0.01), (0.01, 0.05), (0.05, 0.25), (0.25, 1.01)]):
        m = (alpha > 0) & (rank >= lo) & (rank < hi)
        rgb[m] = matplotlib.colors.to_rgb(RANK[cls])
    x = L + i * ((R - L) / 2 + 0.005)
    map_ax([x, 0.262, (R - L) / 2 - 0.01, 0.1], rgb, None)
    fig.text(x, 0.372, label, fontsize=6.5, fontweight="bold", va="top")
for k, (c, t) in enumerate(zip(RANK, ["best 1%", "1–5%", "5–25%", "rest"])):
    item(L + k * 0.09, 0.25, c, t)
fig.text(L + 0.37, 0.25, "Ice, water and ocean are white (not ranked).", fontsize=6.2, color=INK2, va="center")

# ---------------------------------------------------------------- 4 evaluation
stage(0.03, 0.23, 4, "Evaluation")
half = (R - L - 0.015) / 2
box(L, 0.035, half, 0.19, "Validation  (does it find the sites experts use?)", [
    "Site lists fixed before any result was seen:",
    "  · 9 lunar analog sites (Apollo training, PISCES …)",
    "  · 34 Mars-tagged USGS sites; 10 climate/terrain subset",
    "  · 177 impact craters as a contrast (below cell size)",
    "Site score = median rank of Earth cells within 25 km",
    "  (100 km for regional sites); list score = mean; chance = 50",
    "Compared with 10,000 random lists:",
    "  random land   and   random land at the same latitude (±5°)",
    "p = (1 + draws as good) / (1 + 10,000)",
], INK2)
box(L + half + 0.015, 0.035, half, 0.19, "Ablation  (which variables drive the ranking?)", [
    "Whitening is block-diagonal, so a group is removed",
    "by dropping its columns; nothing is re-fitted.",
    "Variants per target:",
    "  without terrain · without thermal · without composition",
    "  terrain only · thermal only · composition only",
    "Compared with the full model by:",
    "  overlap of the best 1% (Jaccard index)",
    "  the validation score above",
], INK2)

fig.savefig(OUT + ".png", dpi=300)
fig.savefig(OUT + ".pdf")
print("wrote", OUT + ".png / .pdf")
