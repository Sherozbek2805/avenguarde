"""
Where the targets are, drawn so that every target can be seen with its border (30 Dec 2026).

    python paper/figures/fig_targets_detail.py moon      # two pictures
    python paper/figures/fig_targets_detail.py mars      # four pictures (12 zones each)

Moon (contract/targets_moon.json, the polygons published by NASA, edges straight in south polar stereographic):
    3.3_inputs/targets_moon_overview.png   the south polar cap (82 S to 90 S) with the nine regions, and a globe of the Moon that marks this cap
    3.3_inputs/targets_moon_regions.png    nine close-ups, one per region, each with its border
Mars (the 47 zones of the paper, numbered as in eval_numbers.ZR; border = 100 km great-circle distance, radius 3396.2 km as in paper/all_zones.py):
    3.3_inputs/targets_mars_zones_{1..4}.png   close-ups of 200 km x 200 km, one per zone (the square around the 100 km circle; no circle drawn)
Base maps: colour = elevation, shading = relief computed from the elevation models (LOLA 118 m, MOLA 463 m). They are not photographs.
The world map of the zones (3.1_search_results/mars_all_zones.png) is drawn by fig_mars_all_zones.py and is kept.
"""
import json, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import map_coordinates
import numpy as np
import rasterio
from rasterio.windows import Window
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "3.3_inputs")
INK, ACC = "#191919", "#f47230"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK})
HALO = [pe.withStroke(linewidth=2.0, foreground="white")]
R_MOON, R_ZONE = 1737.4, 3396.2
MOONC = LinearSegmentedColormap.from_list("moon", ["#4a4744", "#807d79", "#b3b0ab", "#e0ddd7"])
MARSC = LinearSegmentedColormap.from_list("mars", ["#3b1f17", "#6e2f1c", "#a4441f", "#c8672f", "#dc9457", "#ecc79a"])


def stereo(lat, lon, R=R_MOON):
    """south polar stereographic, km; longitude 0 points up"""
    r = 2 * R * np.tan(np.radians(90 + np.asarray(lat, float)) / 2); lo = np.radians(np.asarray(lon, float))
    return r * np.sin(lo), r * np.cos(lo)


def hillshade(z, px_m, zfac=1.0, az=315.0, alt=38.0):
    gy, gx = np.gradient(z, px_m); a, h = np.radians(az), np.radians(alt)
    slope = np.arctan(np.hypot(gx, gy) * zfac); aspect = np.arctan2(gy, -gx)
    return np.clip(np.sin(h) * np.cos(slope) + np.cos(h) * np.sin(slope) * np.cos(a - np.pi / 2 - aspect), 0, 1)


# ------------------------------------------------------------------ Moon
def moon():
    LAT0, LATR, RED = -82.0, -80.5, 8                       # the cap of picture 1; the cap that is read (wider, for the close-ups); columns averaged in blocks of 8 (they are 16 m apart or less here)
    with rasterio.open(os.path.join(ROOT, "Lunar_LRO_LOLA_Global_LDEM_118m_Mar2014.tif")) as src:
        H, W = src.shape; nrow = int(round((90 + LATR) * 256)); zr = np.empty((nrow, W // RED), np.float32)
        for i in range(0, nrow, 128):                       # small pieces, so that memory stays low
            blk = src.read(1, window=Window(0, H - nrow + i, W, min(128, nrow - i))).astype(np.float32) * 0.5
            zr[i:i + blk.shape[0]] = blk.reshape(blk.shape[0], W // RED, RED).mean(axis=2)
        coarse = np.stack([src.read(1, window=Window(0, r, W, 1))[0, ::48] for r in range(0, H, 48)]).astype(np.float32) * 0.5      # 960 x 1920, for the globe
    Wr = zr.shape[1]

    def sample(X, Y):
        """elevation (m) at stereographic km coordinates"""
        rr = np.hypot(X, Y); lat = 2 * np.degrees(np.arctan(rr / (2 * R_MOON))) - 90; lon = np.degrees(np.arctan2(X, Y))
        return map_coordinates(zr, [np.clip((LATR - lat) * 256 - 0.5, 0, nrow - 1), ((lon + 180) / 360 * Wr - 0.5) % Wr], order=1, mode="grid-wrap")

    T = json.load(open(os.path.join(ROOT, "contract", "targets_moon.json"), encoding="utf-8"))["targets"]
    order = ["Slater Plain", "de Gerlache Rim 2", "Nobile Rim 2", "Haworth", "Mons Mouton Plateau", "Peak near Cabeus B", "Malapert Massif", "Mons Mouton", "Nobile Rim 1"]
    T.sort(key=lambda t: order.index(t["name"]))
    for t in T:
        v = np.array(t["geometry"]["vertices_lonlat"]); v = np.vstack([v, v[:1]]); t["x"], t["y"] = stereo(v[:, 1], v[:, 0])
    th = np.linspace(0, 2 * np.pi, 400)

    # ---- picture 1: the polar cap, with a globe that shows where it is
    half = 2 * R_MOON * np.tan(np.radians(90 + LAT0) / 2); N = 2000
    xs = np.linspace(-half, half, N); X, Y = np.meshgrid(xs, xs[::-1]); rr = np.hypot(X, Y)
    zz = sample(X, Y); sh = hillshade(zz, 2 * half / N * 1000.0, 1.5, alt=35.0)
    lo_, hi_ = np.percentile(zz[rr <= half], [2, 98]); zn = np.clip((zz - lo_) / (hi_ - lo_), 0, 1)
    rgba = np.dstack([np.clip(MOONC(zn)[..., :3] * (0.28 + 0.82 * sh)[..., None], 0, 1), (rr <= half).astype(float)])
    fig = plt.figure(figsize=(7.2, 7.2)); ax = fig.add_axes([0.04, 0.04, 0.92, 0.92])
    ax.imshow(rgba, extent=[-half, half, -half, half], interpolation="bilinear")
    for la in (-88, -86, -84, -82):
        r = 2 * R_MOON * np.tan(np.radians(90 + la) / 2); ax.plot(r * np.sin(th), r * np.cos(th), color="white", lw=0.35, alpha=0.6)
        if la > LAT0: ax.text(r * np.sin(np.radians(158)), r * np.cos(np.radians(158)), f"{-la}°S", color="white", fontsize=6, ha="center", va="center", alpha=0.95)
    for lo in range(0, 360, 30):
        x, y = stereo([LAT0, -89.5], [lo, lo]); ax.plot(x, y, color="white", lw=0.3, alpha=0.5); l = lo if lo <= 180 else lo - 360
        xl, yl = stereo(LAT0 + 0.3, lo); ax.text(xl, yl, f"{abs(l)}°{'E' if 0 < l < 180 else ('W' if l < 0 else '')}", fontsize=6, ha="center", va="center", color="#666666")
    OFF = {"Peak near Cabeus B": (10, -36), "Haworth": (-72, 20), "Malapert Massif": (0, 36), "Mons Mouton Plateau": (-18, 60), "Mons Mouton": (98, 24), "Nobile Rim 1": (100, 2),
           "Nobile Rim 2": (64, -30), "de Gerlache Rim 2": (-92, -12), "Slater Plain": (66, -32)}
    for t in T:
        ax.plot(t["x"], t["y"], color="white", lw=2.4); ax.plot(t["x"], t["y"], color=ACC, lw=1.4)          # only the border line (user, 30 Dec: no fill)
        cx, cy = stereo(t["center_lat"], t["center_lon"]); dx, dy = OFF[t["name"]]
        ax.annotate(t["name"], (cx, cy), (cx + dx, cy + dy), fontsize=7.6, ha="center", va="center", color=INK, path_effects=HALO, arrowprops=dict(arrowstyle="-", color="white", lw=0.8))
    ax.plot([0], [0], marker="+", color="white", ms=7, mew=1.0); ax.text(7, -7, "South pole", color="white", fontsize=6.5, ha="left", va="top")
    ax.plot([-half + 14, -half + 114], [-half + 10, -half + 10], color=INK, lw=1.6, clip_on=False); ax.text(-half + 64, -half + 17, "100 km", ha="center", fontsize=6.5)
    ax.set_xlim(-half, half); ax.set_ylim(-half, half); ax.set_aspect("equal"); ax.axis("off")
    # the globe: orthographic view from above 40 S, 0 E (the near side); the cap of the main map is marked
    la0 = np.radians(-40.0); M = 700; g = np.linspace(-1, 1, M); GX, GY = np.meshgrid(g, g[::-1]); rho = np.hypot(GX, GY); vis = rho <= 1
    c = np.arcsin(np.clip(rho, 0, 1)); rs = np.where(rho == 0, 1, rho)
    glat = np.arcsin(np.clip(np.cos(c) * np.sin(la0) + GY * np.sin(c) * np.cos(la0) / rs, -1, 1)); glon = np.arctan2(GX * np.sin(c), rs * np.cos(c) * np.cos(la0) - GY * np.sin(c) * np.sin(la0))
    hs = np.asarray(Image.open(os.path.join(ROOT, "docs", "figures", "moon_shaded_relief_3840px_az315_alt45_z12.png")).convert("L")).astype(np.float32) / 255.0
    ri = np.clip(((90 - np.degrees(glat)) / 180 * hs.shape[0]).astype(int), 0, hs.shape[0] - 1); ci = ((np.degrees(glon) + 180) / 360 * hs.shape[1]).astype(int) % hs.shape[1]
    ce = coarse[np.clip(((90 - np.degrees(glat)) / 180 * coarse.shape[0]).astype(int), 0, coarse.shape[0] - 1), ((np.degrees(glon) + 180) / 360 * coarse.shape[1]).astype(int) % coarse.shape[1]]
    en = np.clip((ce + 6000.0) / 12000.0, 0, 1)                                          # the low maria come out darker
    lamb = np.clip(0.42 * (-GX) + 0.42 * GY + 0.80 * np.sqrt(np.clip(1 - rho ** 2, 0, 1)), 0, 1)   # a lit ball: light from the upper left
    grgb = np.clip(MOONC(en)[..., :3] * ((0.25 + 0.95 * hs[ri, ci]) * (0.30 + 0.85 * lamb))[..., None], 0, 1)
    ag = fig.add_axes([0.792, 0.792, 0.2, 0.2]); ag.imshow(np.dstack([grgb, vis.astype(float)]), extent=[-1, 1, -1, 1], interpolation="bilinear")
    cl, cn = np.radians(np.full(400, LAT0)), th
    cx_ = np.cos(cl) * np.sin(cn); cy_ = np.cos(la0) * np.sin(cl) - np.sin(la0) * np.cos(cl) * np.cos(cn); cz_ = np.sin(la0) * np.sin(cl) + np.cos(la0) * np.cos(cl) * np.cos(cn)
    ag.plot(np.r_[cx_[cz_ >= 0], cx_[cz_ >= 0][:1]], np.r_[cy_[cz_ >= 0], cy_[cz_ >= 0][:1]], color=ACC, lw=1.3)
    px_, py_ = 0.0, np.cos(la0) * np.sin(-np.pi / 2); ag.plot([px_], [py_], marker="+", color="white", ms=4, mew=0.8)
    ag.plot(np.cos(th), np.sin(th), color="#555555", lw=0.5); ag.set_xlim(-1.12, 1.12); ag.set_ylim(-1.12, 1.12); ag.set_aspect("equal"); ag.set_xticks([]); ag.set_yticks([]); ag.set_facecolor("white")
    for sp in ag.spines.values(): sp.set_linewidth(0.8); sp.set_color(INK)                    # the globe sits in a box at the top right (user, 30 Dec)
    fig.savefig(os.path.join(OUT, "targets_moon_overview.png"), dpi=300); plt.close(fig)

    # ---- picture 2: one close-up per region
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 7.2)); n = 620
    for ax, t, L in zip(axes.ravel(), T, "abcdefghi"):
        x0, x1, y0, y1 = t["x"].min(), t["x"].max(), t["y"].min(), t["y"].max(); cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        side = max(1.7 * max(x1 - x0, y1 - y0), 44.0); h2 = side / 2
        xs = np.linspace(cx - h2, cx + h2, n); ys = np.linspace(cy + h2, cy - h2, n); X, Y = np.meshgrid(xs, ys); zz = sample(X, Y)
        sh = hillshade(zz, side / n * 1000.0, 1.3, alt=35.0); lo_, hi_ = np.percentile(zz, [1, 99]); zn = np.clip((zz - lo_) / max(hi_ - lo_, 1.0), 0, 1)
        ax.imshow(np.clip(MOONC(zn)[..., :3] * (0.25 + 0.88 * sh)[..., None], 0, 1), extent=[cx - h2, cx + h2, cy - h2, cy + h2], interpolation="bilinear")
        ax.plot(t["x"], t["y"], color="white", lw=2.6); ax.plot(t["x"], t["y"], color=ACC, lw=1.5)
        bar = 20 if side > 90 else 10
        ax.plot([cx - h2 + 0.06 * side, cx - h2 + 0.06 * side + bar], [cy - h2 + 0.07 * side] * 2, color="white", lw=2.6); ax.plot([cx - h2 + 0.06 * side, cx - h2 + 0.06 * side + bar], [cy - h2 + 0.07 * side] * 2, color=INK, lw=1.4)
        ax.text(cx - h2 + 0.06 * side, cy - h2 + 0.10 * side, f"{bar} km", fontsize=6, va="bottom", path_effects=HALO)
        ax.text(0.035, 0.965, L, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top", path_effects=HALO)
        ax.text(0.115, 0.958, t["name"], transform=ax.transAxes, fontsize=7.2, va="top", path_effects=HALO)
        ax.set_xlim(cx - h2, cx + h2); ax.set_ylim(cy - h2, cy + h2); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_linewidth(0.5)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99, wspace=0.03, hspace=0.03)
    fig.savefig(os.path.join(OUT, "targets_moon_regions.png"), dpi=300); plt.close(fig)
    json.dump({"order": [t["name"] for t in T]}, open(os.path.join(OUT, "targets_moon_regions.json"), "w", encoding="utf-8"), indent=1)
    print("moon saved:", [t["name"] for t in T])


# ------------------------------------------------------------------ Mars
def mars():
    sys.path.insert(0, os.path.join(ROOT, "paper", "draft")); from eval_numbers import EV
    Z = EV["ZR"]; SIDE, n, PER = 200.0, 560, 12; half_deg = np.degrees(SIDE / 2 / R_ZONE); bear = np.linspace(0, 2 * np.pi, 361)
    # SIDE = the square around the circle of 100 km: the picture is the zone, no circle is drawn (user, 30 Dec)

    def border(la, lo, la0, lo0):
        """the points 100 km (great circle) from a zone centre, in km east and north of the panel centre"""
        p1, l1, d = np.radians(la), np.radians(lo), 100.0 / R_ZONE
        p2 = np.arcsin(np.sin(p1) * np.cos(d) + np.cos(p1) * np.sin(d) * np.cos(bear)); l2 = l1 + np.arctan2(np.sin(bear) * np.sin(d) * np.cos(p1), np.cos(d) - np.sin(p1) * np.sin(p2))
        return R_ZONE * np.cos(np.radians(la0)) * np.radians((np.degrees(l2) - lo0 + 180) % 360 - 180), R_ZONE * (p2 - np.radians(la0))

    with rasterio.open(os.path.join(ROOT, "Mars_MGS_MOLA_DEM_mosaic_global_463m.tif")) as src:
        H, W = src.shape; ppd = W / 360.0
        for f0 in range(0, len(Z), PER):
            part = Z[f0:f0 + PER]; fig, axes = plt.subplots(4, 3, figsize=(7.2, 9.55))
            for ax in axes.ravel()[len(part):]: ax.axis("off")
            for ax, r in zip(axes.ravel(), part):
                la0, lo0 = r["lat"], (r["lon"] + 180.0) % 360.0 - 180.0; dlo = half_deg / np.cos(np.radians(la0))
                r0 = int(np.floor((90 - la0 - half_deg) * ppd)) - 2; r1 = int(np.ceil((90 - la0 + half_deg) * ppd)) + 2
                c0 = int(np.floor((lo0 - dlo + 180) * ppd)) - 2; c1 = int(np.ceil((lo0 + dlo + 180) * ppd)) + 2
                blk = src.read(1, window=Window(0, r0, W, r1 - r0))[:, np.arange(c0, c1) % W].astype(np.float32)
                x = np.linspace(-SIDE / 2, SIDE / 2, n); X, Y = np.meshgrid(x, x[::-1])
                lat = la0 + np.degrees(Y / R_ZONE); lon = lo0 + np.degrees(X / (R_ZONE * np.cos(np.radians(la0))))
                zz = map_coordinates(blk, [(90 - lat) * ppd - 0.5 - r0, (lon + 180) * ppd - 0.5 - c0], order=1, mode="nearest")
                sh = hillshade(zz, SIDE / n * 1000.0, 4.0, alt=40.0); en = np.clip((zz + 7000.0) / 16000.0, 0, 1)
                ax.imshow(np.clip(MARSC(en)[..., :3] * (0.22 + 1.0 * sh)[..., None], 0, 1), extent=[-SIDE / 2, SIDE / 2, -SIDE / 2, SIDE / 2], interpolation="bilinear")
                ax.text(0.035, 0.965, f"{r['no']}", transform=ax.transAxes, fontsize=9, fontweight="bold", va="top", path_effects=HALO)
                ax.text(0.035 + 0.058 * len(str(r["no"])) + 0.025, 0.955, r["short"] + ("†" if r["center"] == "figure" else ""), transform=ax.transAxes, fontsize=6.3, va="top", path_effects=HALO, wrap=False)
                if r is part[0]:
                    ax.plot([-SIDE / 2 + 12, -SIDE / 2 + 62], [-SIDE / 2 + 13] * 2, color="white", lw=2.6); ax.plot([-SIDE / 2 + 12, -SIDE / 2 + 62], [-SIDE / 2 + 13] * 2, color=INK, lw=1.4)
                    ax.text(-SIDE / 2 + 12, -SIDE / 2 + 19, "50 km", fontsize=6, va="bottom", path_effects=HALO)
                ax.set_xlim(-SIDE / 2, SIDE / 2); ax.set_ylim(-SIDE / 2, SIDE / 2); ax.set_xticks([]); ax.set_yticks([])
                for s in ax.spines.values(): s.set_linewidth(0.5)
            fig.subplots_adjust(left=0.01, right=0.99, bottom=0.008, top=0.992, wspace=0.03, hspace=0.025)
            k = f0 // PER + 1; fig.savefig(os.path.join(OUT, f"targets_mars_zones_{k}.png"), dpi=300); plt.close(fig); print("mars picture", k, "zones", part[0]["no"], "to", part[-1]["no"])


if __name__ == "__main__":
    {"moon": moon, "mars": mars}[sys.argv[1]]()
