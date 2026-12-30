"""
FIGURE 2 -- where the targets are.

    python paper/figures/fig2_targets.py

(a) the nine lunar south-polar candidate regions (NASA, 28 Oct 2024), drawn from
    contract/targets_moon.json on a hillshade of the LOLA 118 m elevation model,
    south polar stereographic, 82 S to 90 S.
(b) the six Mars Exploration Zones (100 km radius discs, contract/targets_mars.json)
    on docs/figures/mars_shaded_relief_3840px (plate carree).
Writes TWO pictures: paper/figures/3.3_inputs/targets_moon.png and targets_mars.png (300 dpi)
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
import rasterio
from rasterio.windows import Window
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "3.3_inputs", "targets"); os.makedirs(os.path.dirname(OUT), exist_ok=True)
INK, ACC, ACCM = "#191919", "#f47230", "#35c9f0"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK})
R_MOON, R_MARS = 1737.4, 3389.5
HALO = [pe.withStroke(linewidth=1.8, foreground="white")]

def stereo(lat, lon, R):
    """South polar stereographic, km; lon 0 points up."""
    r = 2 * R * np.tan(np.radians(90 + np.asarray(lat, float)) / 2)
    lo = np.radians(np.asarray(lon, float))
    return r * np.sin(lo), r * np.cos(lo)

# ---------- (a) Moon
LAT0 = -82.0
with rasterio.open(os.path.join(ROOT, "Lunar_LRO_LOLA_Global_LDEM_118m_Mar2014.tif")) as src:
    H, W = src.shape
    nrow = int(round((90 + LAT0) * 256))
    z = src.read(1, window=Window(0, H - nrow, W, nrow)).astype(np.float32) * 0.5   # metres
half = 2 * R_MOON * np.tan(np.radians(90 + LAT0) / 2)
N = 1800
xs = np.linspace(-half, half, N); X, Y = np.meshgrid(xs, xs[::-1])
rr = np.hypot(X, Y)
lat = 2 * np.degrees(np.arctan(rr / (2 * R_MOON))) - 90
lon = np.degrees(np.arctan2(X, Y))
ri = np.clip(((90 + lat) * 256).astype(int), 0, nrow - 1)        # rows counted from the pole
ri = nrow - 1 - ri
ci = np.clip(((lon + 180) / 360 * W).astype(int), 0, W - 1)
# average along longitude near the pole so that the sampling is roughly isotropic
zz = np.zeros((N, N), np.float32)
k = np.clip(np.round(1 / np.maximum(np.cos(np.radians(lat)), 1e-3) / 4).astype(int), 1, 64)
cs = np.cumsum(np.concatenate([z, z[:, :64]], axis=1, dtype=np.float64), axis=1)
a = np.clip(ci - k // 2, 0, W - 1); b = a + k
zz = ((cs[ri, b] - cs[ri, a]) / k).astype(np.float32)
del cs, z
px = 2 * half / N * 1000.0
gy, gx = np.gradient(zz, px)
az, alt = np.radians(315), np.radians(35)
slope = np.arctan(np.hypot(gx, gy) * 1.5); aspect = np.arctan2(gy, -gx)
shade = np.sin(alt) * np.cos(slope) + np.cos(alt) * np.sin(slope) * np.cos(az - np.pi / 2 - aspect)
shade = np.clip(shade, 0, 1); shade[rr > half] = np.nan

moon = json.load(open(os.path.join(ROOT, "contract", "targets_moon.json"), encoding="utf-8"))["targets"]
mars = json.load(open(os.path.join(ROOT, "contract", "targets_mars.json"), encoding="utf-8"))["targets"]

fig = plt.figure(figsize=(6.0, 6.0))        # picture 1: the Moon
ax = fig.add_axes([0.06, 0.06, 0.88, 0.88])
zn = np.clip((zz - np.nanpercentile(zz[rr <= half], 2)) / (np.nanpercentile(zz[rr <= half], 98) - np.nanpercentile(zz[rr <= half], 2)), 0, 1)
MOONC = LinearSegmentedColormap.from_list("moon", ["#55524f", "#8a8783", "#b9b6b1", "#dedbd5"])
rgb = MOONC(zn)[..., :3] * (0.30 + 0.80 * np.clip(shade, 0, 1))[..., None]
rgba = np.dstack([np.clip(rgb, 0, 1), (rr <= half).astype(float)])
ax.imshow(rgba, extent=[-half, half, -half, half], interpolation="bilinear")
th = np.linspace(0, 2 * np.pi, 400)
for la in (-88, -86, -84, -82):
    r = 2 * R_MOON * np.tan(np.radians(90 + la) / 2)
    ax.plot(r * np.sin(th), r * np.cos(th), color="white", lw=0.35, alpha=0.6)
    if la > LAT0:
        ax.text(r * np.sin(np.radians(135)), r * np.cos(np.radians(135)), f"{-la}°S", color="white",
                fontsize=5.5, ha="center", va="center", alpha=0.9)
for lo in range(0, 360, 30):
    x, y = stereo([LAT0, -89.5], [lo, lo], R_MOON); ax.plot(x, y, color="white", lw=0.3, alpha=0.5)
    l = lo if lo <= 180 else lo - 360
    xl, yl = stereo(LAT0 + 0.3, lo, R_MOON)
    ax.text(xl, yl, f"{abs(l)}°{'E' if 0 < l < 180 else ('W' if l < 0 else '')}", fontsize=5.5, ha="center", va="center", color="#666666")
# label positions chosen by hand (km offsets) so that labels do not overlap
OFF = {"Peak near Cabeus B": (-55, 22), "Haworth": (-70, 18), "Malapert Massif": (0, 34), "Mons Mouton Plateau": (45, 34),
       "Mons Mouton": (92, 22), "Nobile Rim 1": (95, 2), "Nobile Rim 2": (60, -28), "de Gerlache Rim 2": (-88, -12),
       "Slater Plain": (62, -30)}
for i, t in enumerate(moon, 1):
    v = np.array(t["geometry"]["vertices_lonlat"]); v = np.vstack([v, v[:1]])
    x, y = stereo(v[:, 1], v[:, 0], R_MOON)
    ax.fill(x, y, facecolor=ACC, alpha=0.30, edgecolor=ACC, lw=1.0)
    ax.plot(x, y, color=ACC, lw=1.0)
    cx, cy = stereo(t["center_lat"], t["center_lon"], R_MOON)
    dx, dy = OFF.get(t["name"], (40, 20))
    ax.annotate(t["name"], (cx, cy), (cx + dx, cy + dy), fontsize=6.3, ha="center", va="center", color=INK,
                path_effects=HALO, arrowprops=dict(arrowstyle="-", color="white", lw=0.6))
ax.plot([0], [0], marker="+", color="white", ms=5, mew=0.8)
ax.plot([-half + 20, -half + 120], [-half + 12, -half + 12], color=INK, lw=1.5, clip_on=False)
ax.text(-half + 70, -half + 20, "100 km", ha="center", fontsize=6)
ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect("equal"); ax.axis("off")
fig.savefig(OUT + "_moon.png", dpi=300); plt.close(fig)
print("moon targets:", [t["name"] for t in moon])

# ---------- (b) Mars
fig = plt.figure(figsize=(7.2, 3.75))       # picture 2: Mars
ax2 = fig.add_axes([0.065, 0.08, 0.915, 0.89])
img = np.asarray(Image.open(os.path.join(ROOT, "docs", "figures", "mars_shaded_relief_3840px_az315_alt45_z10.png")).convert("L"))
hs = img.astype(np.float32) / 255.0                       # hillshade, 1920 x 3840
elev = np.load(os.path.join(ROOT, "cube", "healpix", "mars_elevation_nside512.npy"))
hpx = HEALPix(nside=512, order="nested")
glo, gla = np.meshgrid(np.linspace(-180, 180, hs.shape[1], endpoint=False) + 180.0 / hs.shape[1],
                       np.linspace(90, -90, hs.shape[0], endpoint=False) - 90.0 / hs.shape[0])
ez = elev[hpx.lonlat_to_healpix(glo * u.deg, gla * u.deg)]
ez = np.where(np.isfinite(ez), ez, np.nanmedian(ez))
en = np.clip((ez + 7000.0) / 16000.0, 0, 1)               # -7 km .. +9 km
# rust tones: dark basalt-brown lowlands -> red-orange -> pale dusty highlands (colour = elevation, not a photograph)
MARSC = LinearSegmentedColormap.from_list("mars", ["#3b1f17", "#6e2f1c", "#a4441f", "#c8672f", "#dc9457", "#ecc79a"])
mrgb = np.clip(MARSC(en)[..., :3] * (0.20 + 1.05 * hs)[..., None], 0, 1)
ax2.imshow(mrgb, extent=[-180, 180, -90, 90], interpolation="bilinear")
OFFM = {"Jezero crater": (0, 13), "Gale crater": (0, 13), "Meridiani Planum, Endeavour": (0, 13), "Gusev crater": (-4, -13),
        "Erebus Montes, Arcadia": (6, 13), "Deuteronilus Mensae": (0, 13)}
for t in mars:
    la, lo = t["center_lat"], t["center_lon"]
    rdeg = np.degrees(t["geometry"]["radius_km"] / R_MARS)
    ax2.fill(lo + rdeg / np.cos(np.radians(la)) * np.cos(th), la + rdeg * np.sin(th), facecolor=ACCM, edgecolor="none")
    ax2.plot([lo], [la], "o", ms=7.5, mfc="none", mec=ACCM, mew=1.1)
    dx, dy = OFFM.get(t["name"], (0, 13))
    ax2.text(lo + dx, la + dy, t["name"].replace(", Endeavour", "").replace(", Arcadia", ""), fontsize=6.3,
             ha="center", va="center", path_effects=HALO)
ax2.set_xticks(range(-180, 181, 60)); ax2.set_yticks(range(-90, 91, 30))
ax2.set_xticklabels([f"{abs(v)}°{'E' if v > 0 else ('W' if v < 0 else '')}" for v in range(-180, 181, 60)])
ax2.set_yticklabels([f"{abs(v)}°{'N' if v > 0 else ('S' if v < 0 else '')}" for v in range(-90, 91, 30)])
ax2.tick_params(length=2, labelsize=6); ax2.set_xlim(-180, 180); ax2.set_ylim(-90, 90)
for s in ax2.spines.values(): s.set_linewidth(0.5)
fig.savefig(OUT + "_mars.png", dpi=300)
print("saved", OUT)
