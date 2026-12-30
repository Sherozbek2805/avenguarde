"""
FIGURE 3 -- Mars surface temperature: the coarse climate database and our model.

    python paper/figures/fig3_mars_temperature.py

(a) Mars Climate Database v6.2 surface temperature (sources/mcd_prototype, 12 seasons x 12
    local times, climatology scenario), annual mean of the daily mean, on its own grid.
(b) our modelled temp_level (cube/healpix/mars_temp_level_nside512.npy), 6.8 km cells.
(c),(d) the same two maps around Gale crater.
(e) our model averaged into the database's grid boxes against the database value.
Writes THREE pictures: fig3_mars_temperature_global, _gale and _agreement
(.png at 300 dpi, in paper/figures/3.4_models/), and prints the statistics.
"""
import glob, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy_healpix import HEALPix
from astropy import units as u

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "3.4_models", "mars_temperature"); os.makedirs(os.path.dirname(OUT), exist_ok=True)
INK = "#191919"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK})

def read_mcd(p):
    rows, lats = [], None
    for line in open(p, encoding="utf-8"):
        if line.startswith("#") or "||" not in line: continue
        a, b = line.split("||")
        if a.strip().startswith("-") and a.strip("- ") == "":
            lats = np.array(b.split(), float); continue
        rows.append([float(a)] + [float(v) for v in b.split()])
    r = np.array(rows)
    return r[:, 0], lats, r[:, 1:]                 # lon, lat, T[lon, lat]

files = sorted(glob.glob(os.path.join(ROOT, "sources", "mcd_prototype", "tsurf_ls*_lt*.txt")))
acc = None
for f in files:
    lon, lat, T = read_mcd(f)
    acc = T if acc is None else acc + T
mcd = (acc / len(files)).T                          # [lat, lon], annual mean of the daily mean
print("MCD files", len(files), "grid", mcd.shape, "lon", lon[:3], "lat", lat[:3])
if lon[1] - lon[0] > 5.9:                           # longitudes are printed rounded
    lon = -180.0 + 360.0 / len(lon) * np.arange(len(lon))   # 64 columns, 5.625 deg, no repeated meridian

NS = 512
m = np.load(os.path.join(ROOT, "cube", "healpix", f"mars_temp_level_nside{NS}.npy"))
hp = HEALPix(nside=NS, order="nested")
def sample(lo, la):
    return m[hp.lonlat_to_healpix(lo * u.deg, la * u.deg)]
glo, gla = np.meshgrid(np.linspace(-180, 180, 2880, endpoint=False) + 0.0625, np.linspace(90, -90, 1440, endpoint=False) - 0.0625)
ours = sample(glo, gla)

# our model averaged into the database's boxes (nearest database node)
plon, plat = hp.healpix_to_lonlat(np.arange(hp.npix))
plon = ((plon.deg + 180) % 360) - 180; plat = plat.deg
dlon, dlat = lon[1] - lon[0], lat[1] - lat[0]
i = np.clip(np.round((plat - lat[0]) / dlat).astype(int), 0, len(lat) - 1)
j = np.round((plon - lon[0]) / dlon).astype(int) % len(lon)
ok = np.isfinite(m); idx = i * len(lon) + j
cnt = np.bincount(idx[ok], minlength=mcd.size); s = np.bincount(idx[ok], weights=m[ok], minlength=mcd.size)
mine = (s / np.maximum(cnt, 1)).reshape(mcd.shape); use = (cnt.reshape(mcd.shape) > 50)
x, y = mcd[use], mine[use]; d = y - x
stats = dict(boxes=int(use.sum()), pearson_r=float(np.corrcoef(x, y)[0, 1]), mean_diff_K=float(d.mean()),
             median_abs_diff_K=float(np.median(np.abs(d))), p95_abs_diff_K=float(np.percentile(np.abs(d), 95)),
             mcd_values=int(len(lon) * len(lat)), our_cells=int(ok.sum()))
print(json.dumps(stats, indent=1))
json.dump(stats, open(OUT + ".json", "w"), indent=1)

VMIN, VMAX, CM = 150, 230, "inferno"
fig = plt.figure(figsize=(7.2, 2.75))       # picture 1: the whole planet
ext = [lon[0] - dlon / 2, lon[-1] + dlon / 2, lat[0] - dlat / 2, lat[-1] + dlat / 2]
def deco(ax, xt, yt):
    ax.set_xticks(xt); ax.set_yticks(yt)
    ax.set_xticklabels([f"{abs(v)}°{'E' if v > 0 else ('W' if v < 0 else '')}" for v in xt])
    ax.set_yticklabels([f"{abs(v)}°{'N' if v > 0 else ('S' if v < 0 else '')}" for v in yt])
    ax.tick_params(length=2, labelsize=5.5)
    for sp in ax.spines.values(): sp.set_linewidth(0.5)
a1 = fig.add_axes([0.06, 0.12, 0.40, 0.76]); a2 = fig.add_axes([0.52, 0.12, 0.40, 0.76])
a1.imshow(mcd, origin="lower", extent=ext, cmap=CM, vmin=VMIN, vmax=VMAX, interpolation="nearest", aspect="auto")
im = a2.imshow(ours, extent=[-180, 180, -90, 90], cmap=CM, vmin=VMIN, vmax=VMAX, interpolation="nearest", aspect="auto")
for a in (a1, a2):
    a.set_xlim(-180, 180); a.set_ylim(-90, 90); deco(a, list(range(-180, 181, 60)), list(range(-90, 91, 30)))
a1.set_title(f"(a) Mars Climate Database: {stats['mcd_values']:,} values", fontsize=7.5, loc="left")
a2.set_title(f"(b) Our model: {stats['our_cells']:,} cells of 6.8 km", fontsize=7.5, loc="left")
cax = fig.add_axes([0.935, 0.12, 0.012, 0.76]); cb = fig.colorbar(im, cax=cax); cb.ax.tick_params(labelsize=5.5, length=2)
cb.set_label("annual mean surface temperature (K)", fontsize=6)
# zoom: Gale crater
LO, LA, HW = 137.4, -4.6, 15
box = [LO - HW, LO + HW, LA - HW, LA + HW]
for a in (a1, a2):
    a.plot([box[0], box[1], box[1], box[0], box[0]], [box[2], box[2], box[3], box[3], box[2]], color="white", lw=0.8)
zlo, zla = np.meshgrid(np.linspace(box[0], box[1], 900), np.linspace(box[3], box[2], 900))
zo = sample(zlo, zla); zv = zo[np.isfinite(zo)]
z0, z1 = np.floor(np.percentile(zv, 1)), np.ceil(np.percentile(zv, 99))
fig.savefig(OUT + "_global.png", dpi=300); plt.close(fig)
fig = plt.figure(figsize=(7.2, 3.9))        # picture 2: around Gale crater
b1 = fig.add_axes([0.06, 0.08, 0.40, 0.84]); b2 = fig.add_axes([0.52, 0.08, 0.40, 0.84])
b1.imshow(mcd, origin="lower", extent=ext, cmap=CM, vmin=z0, vmax=z1, interpolation="nearest", aspect="auto")
im2 = b2.imshow(zo, extent=box, cmap=CM, vmin=z0, vmax=z1, interpolation="nearest", aspect="auto")
for a in (b1, b2):
    a.set_xlim(box[0], box[1]); a.set_ylim(box[2], box[3]); deco(a, [125, 135, 145], [-15, -5, 5])
    a.plot([LO], [LA], "o", ms=9, mfc="none", mec="white", mew=0.9)
b2.set_yticklabels([])
b1.set_title("(a) Mars Climate Database", fontsize=7.5, loc="left")
b2.set_title("(b) Our model", fontsize=7.5, loc="left")
cax2 = fig.add_axes([0.935, 0.08, 0.012, 0.84]); cb2 = fig.colorbar(im2, cax=cax2)
cb2.ax.tick_params(labelsize=5.5, length=2)
cb2.set_label("annual mean surface temperature (K)", fontsize=6)
fig.savefig(OUT + "_gale.png", dpi=300); plt.close(fig)
fig = plt.figure(figsize=(3.6, 3.5))        # picture 3: agreement
c = fig.add_axes([0.17, 0.13, 0.78, 0.83])
c.plot(x, y, ".", ms=2.2, color="#257de0", alpha=0.5, rasterized=True)
lim = [min(x.min(), y.min()) - 3, max(x.max(), y.max()) + 3]
c.plot(lim, lim, color=INK, lw=0.6); c.set_xlim(lim); c.set_ylim(lim); c.set_aspect("equal")
c.set_xlabel("database (K)", fontsize=6.5); c.set_ylabel("our model, averaged to the database grid (K)", fontsize=6.5)
c.tick_params(length=2, labelsize=5.5)
for sp in ("top", "right"): c.spines[sp].set_visible(False)
c.text(0.05, 0.95, f"r = {stats['pearson_r']:.3f}\nn = {stats['boxes']:,}",
       transform=c.transAxes, va="top", fontsize=6.5)
fig.savefig(OUT + "_agreement.png", dpi=300)
print("saved", OUT)

# ---- where the disagreement sits: difference (model minus database) by latitude band
LATB = np.repeat(lat[:, None], len(lon), 1)[use]
band = {}
for lo_, hi_ in [(-90, -75), (-75, -60), (-60, -30), (-30, 0), (0, 30), (30, 60), (60, 75), (75, 90)]:
    k = (LATB >= lo_) & (LATB < hi_ + (hi_ == 90))
    band[f"{lo_}..{hi_}"] = dict(n=int(k.sum()), mean_diff_K=round(float(d[k].mean()), 2), database_mean_K=round(float(x[k].mean()), 1))
    print(f"  lat {lo_:4d}..{hi_:3d}: n={k.sum():4d}  model-database {d[k].mean():+6.2f} K   database mean {x[k].mean():6.1f} K")
stats["diff_by_latitude"] = band
json.dump(stats, open(OUT + ".json", "w"), indent=1)
