"""Regional close-ups of the best and of the least similar ground, one picture per world (24 Dec 2026; panels chosen again on 30 Dec for all 47 Mars zones).
    python paper/figures/fig_regions.py
Best ground: ten square panels (a-j) for each world, two flat colours (best 1% and best 5% of the mean map), other ranked land grey.
    The panels are NOT the same for the two worlds: each world shows the regions that hold its own best 5%
    (the Mars best 5% reaches the Mexican Plateau, East Africa, the northern Andes and the Arctic, which the Lunar one does not).
Least similar ground: eight panels (a-h), the same for both worlds, two flat colours (lowest 1% and lowest 5%).
Writes paper/figures/3.1_search_results/regions/regions_{moon,mars}.png, lowest_{moon,mars}.png and paper/results/regional_figures.json
(how much of each band the panels show, and the share of each band inside each panel). Needs cube/_work/results_mean_rank_*.npy (fig_heatmaps.py).
"""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from astropy_healpix import HEALPix
import astropy.units as u
OUT = "paper/figures/3.1_search_results/regions/"; os.makedirs(OUT, exist_ok=True); plt.rcParams.update({"font.size": 7})
hp = HEALPix(nside=1024, order="nested"); C1, C5, LAND = "#99000d", "#fc9272", "#dcdcdc"; W1, W5 = "#08306b", "#9ecae1"; N = 700
# name, centre lat, centre lon, side of the square panel in km (0 = polar view to 60 degrees), scale bar in km
TIB, AND, ANT = ("Tibetan Plateau, Qaidam, Pamir", 34.5, 87, 3300, 500), ("Central Andes", -20, -70, 2900, 500), ("Antarctica (ice-free rock)", -90, 0, 0, 1000)
BEST = {"moon": [TIB, AND, ("Mongolia and Gobi", 46, 104, 2400, 500), ("Southern Siberia and Kazakhstan", 50, 75, 3000, 500), ("Iran and Afghanistan", 33, 58, 2400, 500),
                 ("Western North America", 40, -114, 2600, 500), ("Patagonia", -45.5, -69, 2500, 500), ("Southern Africa", -26, 24, 2600, 500), ("Hawaii", 20.5, -157.5, 600, 100), ANT],
        "mars": [TIB, AND, ("Patagonia", -45.5, -69, 2500, 500), ("Western North America", 40, -114, 2600, 500), ("Mexican Plateau", 23.5, -102, 2200, 500),
                 ("Northern Andes", 0, -76, 2000, 500), ("Ethiopian Highlands and East Africa", 5, 38, 2800, 500), ("Southern Africa", -22, 19, 2600, 500),
                 ("Arctic (north of 60°N)", 90, 0, 0, 1000), ANT]}
LOW = [("Amazon Basin", -3, -62, 4000, 1000), ("Congo Basin", 0, 20, 3400, 1000), ("Sumatra, Borneo and the Malay Peninsula", 0, 108, 3400, 1000), ("New Guinea", -5, 140, 2400, 500),
       ("India and mainland Southeast Asia", 20, 92, 4000, 1000), ("Eastern China", 30, 115, 2400, 500), ("Caspian lowlands, Mesopotamia and the Persian Gulf", 36, 50, 3000, 500),
       ("Eastern North America", 37, -88, 3600, 1000)]
J = {}


def inside(la, lo, p):
    """cells of the ranked land that the panel shows"""
    name, la0, lo0, side, bar = p
    if not side: return la < -60 if la0 < 0 else la > 60
    dla = side/2/111.32; dlo = dla/np.cos(np.radians(la0)); return (np.abs(la-la0) < dla) & (np.abs((lo-lo0+180) % 360-180) < dlo)


def draw(body, panels, cls, px, la, lo, colours, labels, shape, size, fname):
    fig, axes = plt.subplots(*shape, figsize=size)
    for ax, (name, la0, lo0, side, bar), L in zip(axes.ravel(), panels, "abcdefghijkl"):
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_linewidth(0.5)
        if side:
            dla = side/2/111.32; dlo = dla/np.cos(np.radians(la0)); x = np.linspace(lo0-dlo, lo0+dlo, N, endpoint=False)+dlo/N; y = np.linspace(la0+dla, la0-dla, N, endpoint=False)-dla/N
            LO, LA = np.meshgrid(x, y); r = cls[hp.lonlat_to_healpix(LO*u.deg, LA*u.deg)]
            ax.imshow(r, extent=(0, side, 0, side), cmap=ListedColormap([LAND, colours[1], colours[0]]), vmin=0, vmax=2, interpolation="nearest")
        else:                                           # polar view down to 60 degrees; 1 degree of latitude = 111.32 km
            k = la < -60 if la0 < 0 else la > 60; side = 2*31*111.32; sg = 1 if la0 < 0 else -1
            rr = (90-np.abs(la[k]))*111.32; x = side/2+rr*np.sin(np.radians(lo[k])); y = side/2+sg*rr*np.cos(np.radians(lo[k])); c = cls[px][k]; t = np.linspace(0, 2*np.pi, 361)
            for R in (10, 20, 30): ax.plot(side/2+R*111.32*np.sin(t), side/2+R*111.32*np.cos(t), color="#bbbbbb", lw=0.3)
            for v, col in ((0, LAND), (1, colours[1]), (2, colours[0])): ax.scatter(x[c == v], y[c == v], s=0.9, c=col, lw=0, zorder=2+v)
            ax.set_xlim(0, side); ax.set_ylim(0, side); ax.set_aspect(1)
        ax.plot([0.06*side, 0.06*side+bar], [0.07*side]*2, color="k", lw=1); ax.text(0.06*side, 0.10*side, f"{bar:,} km", fontsize=5, va="bottom")
        ax.text(0.04, 0.96, L, transform=ax.transAxes, fontsize=8, fontweight="bold", va="top")
    fig.subplots_adjust(wspace=0.04, hspace=0.04)
    fig.legend(handles=[Patch(fc=colours[0], label=labels[0]), Patch(fc=colours[1], label=labels[1]), Patch(fc=LAND, label="other land")], loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.savefig(OUT+fname, dpi=300, bbox_inches="tight"); plt.close(fig)


def record(key, panels, bands, la, lo):
    shown = np.zeros(len(la), bool); per = []                # panels can overlap: 'only' counts a cell for the first panel that shows it, so that the shares add up
    for p in panels:
        k = inside(la, lo, p); per.append(dict(name=p[0], **{b: round(100*float((k & m).sum()/m.sum()), 1) for b, m in bands.items()}, only={b: round(100*float((k & ~shown & m).sum()/m.sum()), 1) for b, m in bands.items()})); shown |= k
    J[key] = dict(shown={b: round(100*float((shown & m).sum()/m.sum()), 1) for b, m in bands.items()}, panels=per)
    print(key, J[key]["shown"]); [print("   ", q) for q in per]


for body in ("moon", "mars"):
    m = np.load(f"cube/_work/results_mean_rank_{body}.npy").astype(np.float64); ok = np.isfinite(m); px = np.flatnonzero(ok)
    pc = np.argsort(np.argsort(m[px]))/len(px)*100
    lo_, la_ = hp.healpix_to_lonlat(px); la = la_.to_value(u.deg); lo = (lo_.to_value(u.deg)+180) % 360-180
    cls = np.full(hp.npix, np.nan); cls[px] = np.where(pc < 1, 2, np.where(pc < 5, 1, 0))
    draw(body, BEST[body], cls, px, la, lo, (C1, C5), ("best 1%", "best 5%"), (2, 5), (7.2, 3.15), f"regions_{body}.png")
    record(f"best_{body}", BEST[body], {"1%": pc < 1, "5%": pc < 5}, la, lo)
    cls = np.full(hp.npix, np.nan); cls[px] = np.where(pc >= 99, 2, np.where(pc >= 95, 1, 0))
    draw(body, LOW, cls, px, la, lo, (W1, W5), ("lowest 1%", "lowest 5%"), (2, 4), (7.2, 3.9), f"lowest_{body}.png")
    record(f"lowest_{body}", LOW, {"1%": pc >= 99, "5%": pc >= 95, "10%": pc >= 90}, la, lo)
    # lake surfaces that the reference land holds: cells of the Caspian area with a day-night swing below 3 K (open water), in the lowest 1%
    sw = np.load("cube/healpix/earth_temp_range_diurnal_nside1024.npy")[px]; low1 = pc >= 99; casp = (la > 36) & (la < 47.5) & (lo > 46.5) & (lo < 55) & (sw < 3)
    iran = (la >= 29) & (la < 40) & (lo >= 48) & (lo < 68)
    J[f"water_{body}"] = dict(caspian_cells_ranked=int(casp.sum()), caspian_cells_in_lowest1=int((casp & low1).sum()), lowest1_cells=int(low1.sum()), share_of_lowest1=round(100*float((casp & low1).sum()/low1.sum()), 1),
                              iran_box_lowest1=int((iran & low1).sum()), iran_box_lowest1_water=int((iran & low1 & (sw < 3)).sum()), ranked_cells_swing_below_3K=int((sw < 3).sum()), their_share_of_lowest1=round(100*float(((sw < 3) & low1).sum()/low1.sum()), 1))
    print(J[f"water_{body}"])
    print(body, "saved")
json.dump(J, open("paper/results/regional_figures.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
