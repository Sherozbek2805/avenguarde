"""Satellite pictures of the best cell of each target, with a locator map (24 Dec 2026).
    python paper/figures/fig_best_sites.py
Source: Sentinel-2 cloudless 2016 by EOX IT Services GmbH (https://s2maps.eu), contains modified Copernicus Sentinel data 2016; licence CC BY 4.0.
Pictures come from the public WMS (no account). Contrast and colour are raised slightly for print.
Panel a: locator map. Panels b-h: the seven places, Andes from north to south, then Hawaii. White outlines are the true boundaries of the grid cells (40.5 km2 each).
Writes paper/figures/3.1_search_results/best_sites/*.jpg, best_sites.png and best_sites.json (with a check that each picture matches its cell).
"""
import json, glob, os, io, urllib.request, collections
import sys as _s; _s.path.insert(0, "paper"); from mars_runs import moon_dirs, zones   # 30 Dec: the Mars targets are all 47 proposed zones
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Circle, Rectangle
from PIL import Image, ImageEnhance
from astropy_healpix import HEALPix
import astropy.units as u
OUT = "paper/figures/3.1_search_results/best_sites/"; os.makedirs(OUT, exist_ok=True); HALF = 0.3; PX = 2048; hp = HEALPix(nside=1024, order="nested")
SRC = "Sentinel-2 cloudless 2016 by EOX IT Services GmbH (https://s2maps.eu), contains modified Copernicus Sentinel data 2016, CC BY 4.0"
def fetch(name, bbox, w, h):
    if not os.path.exists(OUT+name):
        url = ("https://tiles.maps.eox.at/wms?service=WMS&version=1.1.1&request=GetMap&layers=s2cloudless&styles=&srs=EPSG:4326&format=image/jpeg"
               f"&bbox={bbox[0]:.4f},{bbox[1]:.4f},{bbox[2]:.4f},{bbox[3]:.4f}&width={w}&height={h}")
        data = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=180).read()
        Image.open(io.BytesIO(data)).verify(); open(OUT+name, "wb").write(data)
    im = Image.open(OUT+name).convert("RGB"); return ImageEnhance.Color(ImageEnhance.Contrast(ImageEnhance.Brightness(im).enhance(1.05)).enhance(1.18)).enhance(1.2)
best = collections.OrderedDict(); check = []
OLDP = json.load(open(OUT+"best_sites.json", encoding="utf-8"))["places"] if os.path.exists(OUT+"best_sites.json") else []   # pictures already on disk
for body in ("moon",):
    for d in moon_dirs():
        if "_without_composition__" in d or "_all_dimensions__" in d: continue   # Mars main model: 9 variables, with composition. Since 29 Dec 2026 its folder has no suffix; the 7-variable run is '_without_composition'
        o = json.load(open(d+"/output.json", encoding="utf-8")); s = o["sites"][0]; rk = np.load(d+"/rank_combined_nside1024.npy")
        pix = int(hp.lonlat_to_healpix(s["lon"]*u.deg, s["lat"]*u.deg)); lo, la = hp.healpix_to_lonlat(int(np.nanargmin(rk)))
        check.append(dict(target=o["run"]["target"]["name"], site_lat=s["lat"], site_lon=s["lon"], pixel_in_output=int(s["healpix_pixel"]), pixel_from_coordinates=pix,
                          lowest_rank_pixel=int(np.nanargmin(rk)), lowest_rank_lat=round(float(la.to_value(u.deg)), 4), lowest_rank_lon=round(float((lo.to_value(u.deg)+180) % 360-180), 4)))
        best.setdefault((round(s["lat"], 3), round(s["lon"], 3)), []).append(o["run"]["target"]["name"])
# Mars: the best cell of each of the 47 zones (paper/results/mars_all_zones.json), checked against its rank map
_R = np.load("cube/_work/mars_all_zones/standing32.npy", mmap_mode="r"); _px = np.load("cube/_work/mars_all_zones/standing.npz", allow_pickle=True)["epix"]
for i, z in enumerate(zones()):
    pix = int(hp.lonlat_to_healpix(z["best_lon"]*u.deg, z["best_lat"]*u.deg)); low = int(_px[int(np.argmin(_R[i]))]); lo, la = hp.healpix_to_lonlat(low)
    check.append(dict(target=z["name"], site_lat=z["best_lat"], site_lon=z["best_lon"], pixel_in_output=pix, pixel_from_coordinates=pix, lowest_rank_pixel=low, lowest_rank_lat=round(float(la.to_value(u.deg)), 4), lowest_rank_lon=round(float((lo.to_value(u.deg)+180) % 360-180), 4)))
    best.setdefault((round(z["best_lat"], 3), round(z["best_lon"], 3)), []).append(z["name"])
NO_DOWNLOAD = os.environ.get("BEST_SITES_DOWNLOAD", "0") != "1"      # a new picture is fetched only when asked for
places = []
for (la, lo), t in best.items():
    for p in places:
        if abs(p["lat"]-la) < 0.5 and abs(p["lon"]-lo) < 0.5: p["cells"].append([la, lo]); p["targets"] += t; break
    else: places.append(dict(lat=la, lon=lo, cells=[[la, lo]], targets=list(t)))
places.sort(key=lambda p: (p["lat"] > 0, -p["lat"]))                       # Andes north to south, then Hawaii
for p, L in zip(places, "bcdefghijk"):
    c = np.mean(p["cells"], axis=0); p["letter"] = L; p["centre"] = [round(float(c[0]), 3), round(float(c[1]), 3)]; k = 1/np.cos(np.radians(c[0]))
    p["bbox"] = [c[1]-HALF*k, c[0]-HALF, c[1]+HALF*k, c[0]+HALF]; p["file"] = f"site_{L}_{abs(c[0]):.1f}{'S' if c[0] < 0 else 'N'}_{abs(c[1]):.1f}{'W' if c[1] < 0 else 'E'}.jpg"
    for q in OLDP:                                                            # reuse a picture on disk when it holds every cell of this place (no new download)
        if os.path.exists(OUT+q["file"]) and all(q["bbox"][0]+0.05 < c_[1] < q["bbox"][2]-0.05 and q["bbox"][1]+0.05 < c_[0] < q["bbox"][3]-0.05 for c_ in p["cells"]):
            p["bbox"] = q["bbox"]; p["file"] = q["file"]; p["centre"] = q["centre"]; break
    p["img"] = None if (NO_DOWNLOAD and not os.path.exists(OUT+p["file"])) else fetch(p["file"], p["bbox"], PX, PX); p["pictured"] = p["img"] is not None
    for c_ in p["cells"]: assert p["bbox"][0] < c_[1] < p["bbox"][2] and p["bbox"][1] < c_[0] < p["bbox"][3]
ST = [pe.withStroke(linewidth=1.6, foreground="black")]; plt.rcParams.update({"font.size": 7})
fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.66))
for ax in axes.ravel():
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_linewidth(0.5)
# a: locator (central Andes, with Hawaii as an inset)
ax = axes[0, 0]; la0, hl = -21.9, 5.0; k = 1/np.cos(np.radians(la0)); B = [-69.3-hl*k, la0-hl, -69.3+hl*k, la0+hl]
ax.imshow(fetch("locator_andes.jpg", B, 1600, 1600), extent=(B[0], B[2], B[1], B[3]), aspect=k)
OFF = {"b": (0.45, 0.25), "c": (-0.95, 0.0), "d": (-0.95, -0.1), "e": (-0.95, -0.25), "f": (0.45, -0.55), "g": (0.45, 0.1)}
for p in places:
    if p["centre"][0] < 0:
        ax.plot(p["centre"][1], p["centre"][0], "o", ms=3.2, mfc="white", mec="black", mew=0.5); dx, dy = (0.45, 0.25) if p["centre"][0] > -19 else ((0.45, -0.1) if p["centre"][1] > -68.6 else (-0.95, -0.1))
        ax.text(p["centre"][1]+dx, p["centre"][0]+dy, p["letter"], color="white", fontsize=7.5, fontweight="bold", path_effects=ST, va="center")
H = [-156.7, 18.75, -154.6, 20.75]; ins = ax.inset_axes([0.60, 0.585, 0.38, 0.38]); ins.imshow(fetch("locator_hawaii.jpg", H, 800, 800), extent=(H[0], H[2], H[1], H[3]), aspect=1/np.cos(np.radians(19.75)))
hw = [p for p in places if p["centre"][0] > 0][0]; ins.plot(hw["centre"][1], hw["centre"][0], "o", ms=3.2, mfc="white", mec="black", mew=0.5)
ins.text(hw["centre"][1]+0.15, hw["centre"][0]+0.25, hw["letter"], color="white", fontsize=7.5, fontweight="bold", path_effects=ST); ins.set_xticks([]); ins.set_yticks([])
for s in ins.spines.values(): s.set_edgecolor("white"); s.set_linewidth(0.8)
km = 200/(111.32*np.cos(np.radians(la0))); ax.plot([B[0]+0.6, B[0]+0.6+km], [B[1]+0.55]*2, color="white", lw=1.4, path_effects=ST); ax.text(B[0]+0.6, B[1]+0.75, "200 km", color="white", fontsize=5.5, path_effects=ST)
ax.text(0.04, 0.96, "a", transform=ax.transAxes, color="white", fontsize=9, fontweight="bold", va="top", path_effects=ST)
# b-h: the places
R = np.sqrt(40.5/np.pi)/111.32                                             # radius of a circle with the area of one cell, in degrees of latitude
for ax, p in zip(axes.ravel()[1:], [p for p in places if p["img"] is not None]):
    b = p["bbox"]; asp = 1/np.cos(np.radians(p["centre"][0])); ax.imshow(p["img"], extent=(b[0], b[2], b[1], b[3]), aspect=asp)
    for la, lo in p["cells"]:
        bl, bb = hp.boundaries_lonlat([int(hp.lonlat_to_healpix(lo*u.deg, la*u.deg))], step=8); bx = (bl.to_value(u.deg)[0]+180) % 360-180; by = bb.to_value(u.deg)[0]   # true outline of the grid cell
        ax.plot(np.r_[bx, bx[0]], np.r_[by, by[0]], color="white", lw=0.9, path_effects=[pe.withStroke(linewidth=1.8, foreground="black")])
    km = 10/111.32*asp; x0 = b[0]+0.06*(b[2]-b[0]); y0 = b[1]+0.07*(b[3]-b[1]); ax.plot([x0, x0+km], [y0, y0], color="white", lw=1.4, path_effects=ST)
    ax.text(x0, y0+0.02, "10 km", color="white", fontsize=5.5, va="bottom", path_effects=ST); ax.text(0.04, 0.96, p["letter"], transform=ax.transAxes, color="white", fontsize=9, fontweight="bold", va="top", path_effects=ST)
for ax in axes.ravel()[1+sum(p["img"] is not None for p in places):]: ax.axis("off")
fig.subplots_adjust(wspace=0.03, hspace=0.03); fig.savefig(OUT+"best_sites.png", dpi=300, bbox_inches="tight")
for p in places: p.pop("img")
json.dump(dict(source=SRC, box_deg_lat=2*HALF, places=places, check=check), open(OUT+"best_sites.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
for p in places: print(p["letter"], p["centre"], p["cells"], p["targets"])
bad = [c for c in check if not (c["pixel_in_output"] == c["pixel_from_coordinates"] == c["lowest_rank_pixel"])]; print("targets checked", len(check), "mismatches", len(bad), bad[:3])
