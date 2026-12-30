"""Figures of the sensitivity analysis (28 Dec 2026), from paper/results/multiverse_<body>.jsonl (single-change runs, o = -1).
    python paper/figures/fig_sensitivity.py
Writes PNG files to paper/figures/3.4_sensitivity/: single_change.png, eigenvalue_floor.png, combination_stages.png"""
import json, os
import numpy as np

CATS = [("Input data", [("polar", "usual_grid", "Usual grid above 80°")]),
        ("Climate model of Mars", [("climate", "mcd", "Mars Climate Database")]),
        ("Variable groups", [("variables", "without_group_terrain", "Without terrain"), ("variables", "without_group_thermal", "Without temperature"),
                             ("variables", "without_group_composition", "Without composition")]),
        ("Single variables", [("variables", "without_roughness_42km", "Without roughness"), ("variables", "without_tpi_21km", "Without TPI at 21 km"),
                              ("variables", "without_tpi_7km", "Without TPI at 7 km"), ("variables", "without_svf_30km", "Without SVF"),
                              ("variables", "without_temp_level", "Without temperature level"), ("variables", "without_temp_range_diurnal", "Without day-night swing"),
                              ("variables", "without_temp_range_seasonal", "Without seasonal swing"), ("variables", "without_SiO2", "Without silica content"),
                              ("variables", "without_FeO", "Without iron content")]),
        ("Land of Earth searched", [("land", "60S_60N", "Only 60°S-60°N"), ("land", "with_ice", "With the ice sheets"), ("land", "filter_bare_ground", "Only bare ground"),
                                    ("land", "filter_uv", "Only strong UV-B"), ("land", "filter_permafrost", "Only permafrost"), ("land", "filter_aridity", "Only hyper-arid ground"),
                                    ("land", "filter_saline", "Only saline or evaporite ground")]),
        ("Transformation and scaling", [("transform", "log", "Logarithm of skewed variables"), ("transform", "percentile", "Percentile instead of min-max"),
                                        ("scaling", "median_iqr", "Median and interquartile range")]),
        ("Whitening and weights", [("whitening", "group_0.05", "Eigenvalue floor 0.05"), ("whitening", "group_0.15", "Eigenvalue floor 0.15"), ("whitening", "group_0.20", "Eigenvalue floor 0.20"),
                                   ("whitening", "group_0.25", "Eigenvalue floor 0.25"), ("whitening", "none", "No whitening"), ("weights", "equal_groups", "Equal weights for the groups"),
                                   ("weights", "pca", "Weights from principal components")]),
        ("Grid and distance", [("cells", "x2", "Cells 2 times wider"), ("distance", "nearest", "Nearest cell of the target")])]

# 30 Dec 2026: the Mars tests are run on all proposed Exploration Zones (paper/all_zones.py); the six-zone files multiverse_mars.* are kept
FILES = {"mars": "mars_all_zones"} if os.path.exists("paper/results/multiverse_mars_all_zones_meta.json") else {}


def load(body):
    """{(stage, option): record} for the single-change runs, plus the meta file"""
    f = FILES.get(body, body)
    m = json.load(open(f"paper/results/multiverse_{f}_meta.json", encoding="utf-8")); st = m["stages"]; names = list(st); out = {}
    for l in open(f"paper/results/multiverse_{f}.jsonl", encoding="utf-8"):
        r = json.loads(l)
        if r["o"] != -1: continue
        c = np.unravel_index(r["i"], m["sizes"]); ch = [(names[a], list(st[names[a]])[j]) for a, j in enumerate(c) if j]
        assert len(ch) == 1, ch; out[ch[0]] = r
    return out, m

if __name__ == "__main__":
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    plt.rcParams.update({"font.family": "Arial", "font.size": 9})
    OUT = "paper/figures/3.4_sensitivity"; os.makedirs(OUT, exist_ok=True)
    R = {b: load(b) for b in ("moon", "mars")}; CM, CR = "#5b6f8a", "#c1502e"
    # ---------------------------------------------------------------- single-change dot plot
    rows = [(c, k, o, l) for c, tests in CATS for k, o, l in tests]; n = len(rows)
    fig, ax = plt.subplots(1, 3, figsize=(9.2, 0.235*n+1.3), sharey=True, gridspec_kw={"wspace": 0.08})
    y = 0; ys = []; ticks = []; seps = []; last = None
    for c, k, o, l in rows:
        if c != last: seps.append((y, c)); y += 1; last = c
        ys.append(y); ticks.append(l); y += 1
    for a, (key, lab, base) in zip(ax, (("r", "Rank correlation with our map", {"moon": 1, "mars": 1}), ("j", "Overlap of the best 1%", {"moon": 1, "mars": 1}),
                                         ("p_default", "Mean score of known places", {b: R[b][1]["main"]["p_default"] for b in R}))):
        for (c, k, o, l), yy in zip(rows, ys):
            for b, col, dy in (("moon", CM, -0.17), ("mars", CR, 0.17)):
                r = R[b][0].get((k, o))
                if r is None or r[key] is None: continue
                a.plot([r[key]], [yy+dy], "o" if b == "moon" else "s", color=col, ms=4.6, mec="white", mew=0.5, zorder=3)
        for yy, c in seps:
            a.axhline(yy, color="#dddddd", lw=0.6)
            if a is ax[0]: a.text(-0.02, yy, c, transform=a.get_yaxis_transform(), ha="right", va="center", fontweight="bold", fontsize=8.5)
        if key == "p_default":
            for b, col in (("moon", CM), ("mars", CR)): a.axvline(base[b], color=col, lw=0.8, ls=":")
            a.axvline(50, color="#888888", lw=0.8); a.set_xlim(8, 62)
        else: a.axvline(1, color="#888888", lw=0.8); a.set_xlim(-0.03, 1.04)
        a.set_xlabel(lab); a.grid(axis="x", color="#eeeeee", lw=0.6); a.set_axisbelow(True)
        for s in ("top", "right", "left"): a.spines[s].set_visible(False)
        a.tick_params(axis="y", length=0)
    ax[0].set_yticks(ys); ax[0].set_yticklabels(ticks, fontsize=8); ax[0].set_ylim(y-0.3, -0.7)
    ax[2].plot([], [], "o", color=CM, label="Moon"); ax[2].plot([], [], "s", color=CR, label="Mars"); ax[2].legend(frameon=False, loc="lower left", fontsize=8, handletextpad=0.2)
    fig.savefig(f"{OUT}/single_change.png", dpi=220, bbox_inches="tight", facecolor="white"); plt.close(fig)
    # ---------------------------------------------------------------- eigenvalue floor at five values
    fl = [0.05, 0.10, 0.15, 0.20, 0.25]; fig, ax = plt.subplots(1, 3, figsize=(8.2, 2.5), gridspec_kw={"wspace": 0.34})
    for a, (key, lab) in zip(ax, (("r", "Rank correlation with our map"), ("j", "Overlap of the best 1%"), ("p_default", "Mean score of known places"))):
        for b, col, mk in (("moon", CM, "o"), ("mars", CR, "s")):
            v = [R[b][1]["main"][key] if f == 0.10 else R[b][0][("whitening", f"group_{f:.2f}")][key] for f in fl]
            a.plot(fl, v, "-", color=col, lw=1.2); a.plot(fl, v, mk, color=col, ms=5, mec="white", mew=0.6, label="Moon" if b == "moon" else "Mars")
        a.set_xticks(fl); a.set_xlabel("Eigenvalue floor"); a.set_ylabel(lab); a.grid(color="#eeeeee", lw=0.6); a.set_axisbelow(True)
        a.set_ylim((0.6, 1.02) if key != "p_default" else (28, 40))
        for s in ("top", "right"): a.spines[s].set_visible(False)
    ax[0].legend(frameon=False, loc="lower left", fontsize=8)
    fig.savefig(f"{OUT}/eigenvalue_floor.png", dpi=220, bbox_inches="tight", facecolor="white"); plt.close(fig)
    # ---------------------------------------------------------------- process map of the combination stages
    S = [("1  Variables", "All variables; one group removed (3);\none variable removed (8 Moon, 9 Mars)", "12 / 13"),
         ("2  Terrain above 80°", "Polar grid; usual grid", "2"),
         ("3  Climate model", "Our model; Mars Climate Database\n(Mars only)", "1 / 2"),
         ("4  Size of cells", "About 7 km; 2 times wider", "2"),
         ("5  Land of Earth searched", "Ice-free land; 60°S-60°N; with the ice sheets;\nfive filters, one at a time", "8"),
         ("6  Transformation", "Min-max; logarithm of skewed variables;\npercentile over both worlds", "3"),
         ("7  Scaling", "Mean and standard deviation;\nmedian and interquartile range", "2"),
         ("8  Whitening", "Inside each group with a floor of\n0.05, 0.10, 0.15, 0.20, 0.25; no whitening", "6"),
         ("9  Weights of the groups", "No weights; equal weights;\nweights from principal components", "3"),
         ("10  Distance to the target", "Mean over all cells of the target;\nnearest cell of the target", "2")]
    fig, a = plt.subplots(figsize=(7.6, 8.4)); a.set_xlim(0, 10); a.set_ylim(-1.5, len(S)+0.9); a.axis("off"); H = 0.66
    a.text(1.75, len(S)+0.45, "Step", ha="center", fontweight="bold"); a.text(3.75, len(S)+0.45, "Options", ha="left", fontweight="bold"); a.text(9.35, len(S)+0.45, "Number\n(Moon / Mars)", ha="center", va="center", fontweight="bold", fontsize=8)
    for i, (s, o, k) in enumerate(S):
        yy = len(S)-1-i
        a.add_patch(FancyBboxPatch((0.15, yy-H/2), 3.2, H, boxstyle="round,pad=0.02,rounding_size=0.08", fc="#eef1f5", ec="#5b6f8a", lw=1))
        a.text(1.75, yy, s, ha="center", va="center", fontsize=9.5); a.text(3.75, yy, o, ha="left", va="center", fontsize=8.5); a.text(9.35, yy, k, ha="center", va="center", fontsize=9.5)
        if i < len(S)-1: a.annotate("", xy=(1.75, yy-1+H/2+0.03), xytext=(1.75, yy-H/2-0.03), arrowprops=dict(arrowstyle="-|>", color="#5b6f8a", lw=1))
    a.annotate("", xy=(1.75, -1+H/2+0.03), xytext=(1.75, -H/2-0.03), arrowprops=dict(arrowstyle="-|>", color="#5b6f8a", lw=1))
    a.add_patch(FancyBboxPatch((0.15, -1-H/2), 3.2, H, boxstyle="round,pad=0.02,rounding_size=0.08", fc="#f7ece8", ec="#c1502e", lw=1))
    a.text(1.75, -1, "Map and four measures", ha="center", va="center", fontsize=9.5)
    tm, tr = R["moon"][1]["total"], R["mars"][1]["total"]
    a.text(3.75, -1, f"All combinations: {tm:,} (Moon) and {tr:,} (Mars)", ha="left", va="center", fontsize=8.5)
    fig.savefig(f"{OUT}/combination_stages.png", dpi=220, bbox_inches="tight", facecolor="white"); plt.close(fig)
    print("saved 3 figures; totals", tm, tr)
