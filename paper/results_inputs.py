"""Section 3.3, inputs step by step (25 Dec 2026): coverage and range of every ranking variable on each body, reference land,
scaling and whitening, with figures.     python paper/results_inputs.py
Writes paper/results/inputs_extract.json and paper/figures/3.3_inputs/*.png. Reads finished layers only; nothing is rebuilt.
"""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy_healpix import HEALPix
import astropy.units as u
H = "cube/healpix/"; OUT = "paper/figures/3.3_inputs/"; os.makedirs(OUT, exist_ok=True); plt.rcParams.update({"font.size": 7})
NS = {"earth": 1024, "moon": 256, "mars": 512}
VARS = [("roughness_42km", "roughness (m)"), ("tpi_21km", "TPI, 21 km (m)"), ("tpi_7km", "TPI, 7 km (m)"), ("svf_30km", "sky-view factor"), ("temp_level", "temperature level (K)"),
        ("temp_range_diurnal", "day–night swing (K)"), ("temp_range_seasonal", "seasonal swing (K)"), ("SiO2", "SiO$_2$ (wt%)"), ("FeO", "FeO (wt%)")]
L = {b: {v: np.load(H+f"{b}_{v}_nside{NS[b]}.npy").astype(np.float64) for v, _ in VARS if os.path.exists(H+f"{b}_{v}_nside{NS[b]}.npy")} for b in NS}
ref = np.isfinite(np.load("runs/moon_haworth__all_variables/rank_combined_nside1024.npy")); mask = np.load(H+"earth_reference_mask_nside1024.npy")
T = json.load(open("paper/results/target_values.json", encoding="utf-8")); J = {}
def st(x):
    x = x[np.isfinite(x)]; q = np.percentile(x, [0, 1, 50, 99, 100]); m, s = x.mean(), x.std()
    return dict(min=float(q[0]), p1=float(q[1]), median=float(q[2]), p99=float(q[3]), max=float(q[4]), mean=float(m), sd=float(s), skew=float(((x-m)**3).mean()/s**3))
J["layers"] = {}
for b in NS:
    for v, _ in VARS:
        if v not in L[b]: continue
        x = L[b][v]; e = dict(cells=int(x.size), with_value=int(np.isfinite(x).sum()), coverage_pct=round(100*np.isfinite(x).mean(), 2), all_cells=st(x))
        if b == "earth": e["reference_land"] = st(x[ref]); e["coverage_of_mask_gt_half_pct"] = round(100*np.isfinite(x[mask > 0.5]).mean(), 3)
        J["layers"][f"{b}_{v}"] = e
J["mars_elevation"] = st(np.load(H+"mars_elevation_nside512.npy"))
# coverage by latitude for the two patchy layers
for b, v in (("mars", "SiO2"), ("moon", "SiO2"), ("moon", "temp_level"), ("mars", "temp_level"), ("earth", "temp_level")):
    hp = HEALPix(nside=NS[b], order="nested"); la = hp.healpix_to_lonlat(np.arange(hp.npix))[1].to_value(u.deg); ok = np.isfinite(L[b][v]); base = (mask > 0.5) if b == "earth" else np.ones(hp.npix, bool)
    J[f"coverage_by_latitude_{b}_{v}"] = {f"{a}..{a+30}": round(100*ok[base & (la >= a) & (la < a+30)].mean(), 1) if (base & (la >= a) & (la < a+30)).any() else None for a in range(-90, 90, 30)}
# reference land
J["reference_land"] = dict(earth_cells=int(mask.size), mask_gt_half=int((mask > 0.5).sum()), ranked=int(ref.sum()), lost_for_missing_variable=int((mask > 0.5).sum()-ref.sum()),
                           missing_by_variable={v: int(((mask > 0.5) & ~np.isfinite(L["earth"][v])).sum()) for v, _ in VARS})
# correlation on Earth before whitening, and after (Mars set, 9 variables; Moon set, 8)
S = json.load(open("cube/phase4/phase4c_summary.json", encoding="utf-8")); rng = np.random.default_rng(1); sub = rng.choice(np.flatnonzero(ref), 300_000, replace=False); J["whitening"] = {}
for key in ("earth_moon", "earth_mars"):
    dims = S[key]["dimensions"]; X = np.stack([L["earth"][d][sub] for d in dims], 1); Z = (X-X.mean(0))/X.std(0)
    W = np.load(f"cube/phase4/whiten_{key}.npy"); C = np.load(f"cube/phase4/center_{key}.npy"); mm = np.load(f"cube/phase4/minmax_{key}.npy", mmap_mode="r")
    names = S[key]["pooled_names"]; P = np.stack([np.asarray(mm[names.index(d)])[np.searchsorted(np.flatnonzero(ref), sub)] for d in dims], 1).astype(np.float64)
    Y = ((P-C[0])/C[1]) @ W; c0 = np.corrcoef(Z.T); c1 = np.corrcoef(Y.T)
    J["whitening"][key] = dict(dims=dims, corr_before=np.round(c0, 3).tolist(), corr_after=np.round(c1, 3).tolist(), sd_after=np.round(Y.std(0), 3).tolist(),
                               max_abs_offdiag_before=float(np.abs(c0-np.eye(len(dims))).max()), max_abs_offdiag_after=float(np.abs(c1-np.eye(len(dims))).max()),
                               groups={g: dict(eigenvalues=[round(x, 3) for x in e["eigenvalues"]], floored=e["eigenvalues_floored"], share=round(e["share_of_squared_distance_between_earth_cells"], 3)) for g, e in S[key]["groups"].items()},
                               d_bar=S[key]["d_bar"], cross_group=S[key]["cross_group_max_abs_correlation"])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5)); lab = [dict(VARS)[d].split(" (")[0] for d in dims]
    for ax, c in zip(axes, (c0, c1)):
        im = ax.imshow(c, cmap="RdBu_r", vmin=-1, vmax=1); ax.set_xticks(range(len(dims))); ax.set_yticks(range(len(dims))); ax.set_xticklabels(lab, rotation=60, ha="right", fontsize=6); ax.set_yticklabels(lab if ax is axes[0] else [], fontsize=6)
        for i in range(len(dims)):
            for j in range(len(dims)): ax.text(j, i, f"{c[i, j]:.2f}".replace("-0.00", "0.00"), ha="center", va="center", fontsize=4.6, color="white" if abs(c[i, j]) > 0.6 else "black")
    axes[0].text(0.0, 1.03, "a", transform=axes[0].transAxes, fontweight="bold", fontsize=9); axes[1].text(0.0, 1.03, "b", transform=axes[1].transAxes, fontweight="bold", fontsize=9)
    fig.colorbar(im, ax=axes, shrink=0.7, pad=0.02, label="correlation"); fig.savefig(OUT+f"whitening_correlation_{key}.png", dpi=300, bbox_inches="tight"); plt.close(fig)
json.dump(J, open("paper/results/inputs_extract.json", "w", encoding="utf-8"), indent=1)
# ---- maps of every ranking variable, one figure per body
lon = np.linspace(-180, 180, 1440, endpoint=False)+0.125; lat = np.linspace(90, -90, 720, endpoint=False)-0.125; LON, LAT = np.meshgrid(lon, lat)
CM = {"roughness_42km": "viridis", "tpi_21km": "RdBu_r", "tpi_7km": "RdBu_r", "svf_30km": "cividis", "temp_level": "inferno", "temp_range_diurnal": "magma", "temp_range_seasonal": "magma", "SiO2": "YlGnBu", "FeO": "YlOrBr"}
for b in NS:
    hp = HEALPix(nside=NS[b], order="nested"); PIX = hp.lonlat_to_healpix(LON*u.deg, LAT*u.deg); vs = [(v, n) for v, n in VARS if v in L[b]]
    fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.3))
    for ax in axes.ravel(): ax.axis("off")
    for ax, (v, n), Lt in zip(axes.ravel(), vs, "abcdefghi"):
        x = L[b][v].copy()
        if b == "earth": x[~(mask > 0.5)] = np.nan
        lo, hi = np.nanpercentile(x, [2, 98])
        if v.startswith("tpi"): hi = max(abs(lo), abs(hi)); lo = -hi
        cm = plt.get_cmap(CM[v]).copy(); cm.set_bad("#eeeeee" if b != "earth" else "white")
        im = ax.imshow(np.ma.masked_invalid(x[PIX]), extent=(-180, 180, -90, 90), cmap=cm, vmin=lo, vmax=hi, interpolation="nearest"); ax.axis("on"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_linewidth(0.4)
        cb = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.04, shrink=0.85, aspect=30); cb.set_label(n, fontsize=6); cb.ax.tick_params(labelsize=5, length=2)
        ax.text(0.02, 0.95, Lt, transform=ax.transAxes, fontweight="bold", fontsize=8, va="top", bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
    fig.subplots_adjust(wspace=0.05, hspace=0.42); fig.savefig(OUT+f"input_maps_{b}.png", dpi=300, bbox_inches="tight"); plt.close(fig)
# ---- coverage: Earth reference land, Mars composition
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.1))
hp = HEALPix(nside=1024, order="nested"); PIX = hp.lonlat_to_healpix(LON*u.deg, LAT*u.deg); land = np.where(ref[PIX], 2.0, np.where(mask[PIX] > 0, 1.0, np.nan))
from matplotlib.colors import ListedColormap
axes[0].imshow(land, extent=(-180, 180, -90, 90), cmap=ListedColormap(["#9ecae1", "#8c6d31"]), vmin=1, vmax=2, interpolation="nearest")
hp = HEALPix(nside=512, order="nested"); PIX = hp.lonlat_to_healpix(LON*u.deg, LAT*u.deg); axes[1].imshow(np.where(np.isfinite(L["mars"]["SiO2"][PIX]), 1.0, 0.0), extent=(-180, 180, -90, 90), cmap=ListedColormap(["#dddddd", "#b2182b"]), interpolation="nearest")
for t, e in T.items():
    if e["body"] == "mars": axes[1].plot((e["lon"]+180) % 360-180, e["lat"], "o", ms=4, mfc="none", mec="black", mew=0.7)
for ax, Lt in zip(axes, "ab"):
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30)); ax.tick_params(labelsize=5, length=2); ax.text(0.015, 0.95, Lt, transform=ax.transAxes, fontweight="bold", fontsize=8, va="top", bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
fig.subplots_adjust(wspace=0.1); fig.savefig(OUT+"coverage_reference_land_and_mars_composition.png", dpi=300, bbox_inches="tight"); plt.close(fig)
# ---- distributions: Earth reference land, Moon, Mars, with the targets as ticks
fig, axes = plt.subplots(3, 3, figsize=(7.2, 5.2)); COL = {"earth": "#2166ac", "moon": "#666666", "mars": "#b2182b"}
for ax, (v, n), Lt in zip(axes.ravel(), VARS, "abcdefghi"):
    xs = {b: (L[b][v][ref] if b == "earth" else L[b][v][np.isfinite(L[b][v])]) for b in NS if v in L[b]}
    lo = min(np.percentile(x, 0.5) for x in xs.values()); hi = max(np.percentile(x, 99.5) for x in xs.values()); bins = np.linspace(lo, hi, 90)
    for b, x in xs.items(): ax.hist(x, bins=bins, density=True, histtype="step", color=COL[b], lw=0.9, label=b.capitalize())
    top = ax.get_ylim()[1]
    for t, e in T.items():
        if v in e["median_used_cells"]: ax.plot([e["median_used_cells"][v]]*2, [0, 0.12*top], color=COL[e["body"]], lw=0.8)
    ax.set_yticks([]); ax.set_xlabel(n, fontsize=6, labelpad=1); ax.tick_params(labelsize=5, length=2); ax.text(0.03, 0.95, Lt, transform=ax.transAxes, fontweight="bold", fontsize=8, va="top")
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
axes[0, 0].legend(frameon=False, fontsize=6, loc="upper right"); fig.subplots_adjust(wspace=0.08, hspace=0.42); fig.savefig(OUT+"distributions.png", dpi=300, bbox_inches="tight"); plt.close(fig)
for k, e in J["layers"].items(): print(k.ljust(28), e["coverage_pct"], {a: round(b_, 2) for a, b_ in (e.get("reference_land") or e["all_cells"]).items()})
print({k: v for k, v in J.items() if k.startswith("coverage_by") or k == "reference_land"}); print("mars elevation", J["mars_elevation"])
for k, e in J["whitening"].items(): print(k, "max offdiag before", round(e["max_abs_offdiag_before"], 3), "after", round(e["max_abs_offdiag_after"], 3), "sd after", e["sd_after"], e["groups"])
