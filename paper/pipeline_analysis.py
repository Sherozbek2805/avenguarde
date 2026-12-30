"""Which stage of the search moves the result most (27 Dec 2026).
    python paper/pipeline_analysis.py  ->  paper/results/pipeline_summary.json  +  paper/figures/3.4_sensitivity/*.png
Reads paper/results/pipeline_<body>.json (paper/pipeline.py).
  single changes   one option changed, every other stage as in our model
  random runs      one random option at every stage; the share of the spread of a result that a stage explains is
                   (spread of the stage's option means) / (spread of all runs), the usual first-order sensitivity index
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "figures", "3.4_sensitivity"); os.makedirs(OUT, exist_ok=True)
MEAS = {"rank_correlation": "Rank correlation with our map", "jaccard_best_1": "Overlap of the best 1%", "best_cell_moved_km": "Best cell moved (km)", "known_places": "Score of known places"}
NAME = {"input": "Input data", "variables": "Variables", "land": "Reference land", "transform": "Transformation", "scaling": "Scaling", "world": "World of scaling",
        "whitening": "Whitening", "weights": "Group weights", "grid": "Grid size", "distance": "Distance", "evaluation": "Evaluation"}
COL = {"moon": "#4c6a92", "mars": "#b5532f"}; plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})


def share(runs, stage, meas):
    y = np.array([r[meas] for r in runs], dtype=float); lv = np.array([r["config"][stage] for r in runs]); tot = ((y - y.mean()) ** 2).sum()
    if tot <= 0: return 0.0
    eta = float(sum((lv == l).sum() * (y[lv == l].mean() - y.mean()) ** 2 for l in np.unique(lv)) / tot); L = np.unique(lv).size
    return max(0.0, 1.0 - (1.0 - eta) * (y.size - 1) / (y.size - L))   # corrected for the number of options: a stage with many options explains some spread by chance


summary = {}; DOC = {}
for body in ("moon", "mars"):
    doc = DOC[body] = json.load(open(os.path.join(HERE, "results", f"pipeline_{body}.json"), encoding="utf-8")); st = doc["stages"]
    rnd = [r for r in doc["runs"] if r["kind"] == "random"]; sing = [r for r in doc["runs"] if r["kind"] == "single"]
    rnd2 = [r for r in rnd if not r["config"]["variables"].startswith("only_")]
    S = dict(runs=dict(single=len(sing), random=len(rnd), random_without_single_variable_runs=len(rnd2)), our_model=doc["main"]["known_places"])
    if not rnd:   # no combinations yet for this world: only the single changes
        S["options"] = {f"{s_}:{o}": dict(label=lab, random_runs=0, **{f"single_{m}": (next((r[m] for r in sing if r["config"][s_] == o), None)) for m in MEAS}, **{f"random_mean_{m}": None for m in MEAS})
                        for s_, opts in st.items() for o, lab in opts.items()}
        summary[body] = S; continue
    S["spread_of_random_runs"] = {m: dict(median=round(float(np.median([r[m] for r in rnd])), 3), p10=round(float(np.percentile([r[m] for r in rnd], 10)), 3),
                                        p90=round(float(np.percentile([r[m] for r in rnd], 90)), 3)) for m in MEAS}
    for tag, rr in (("share_of_spread_explained", rnd), ("share_of_spread_explained_without_single_variable_runs", rnd2)):
        S[tag] = {m: {s: round(share(rr, s, m), 3) for s in st if s != "evaluation" or m == "known_places"} for m in MEAS}
    # option means inside the random runs, and the single change of the same option
    S["options"] = {}
    for s, opts in st.items():
        for o, lab in opts.items():
            sel = [r for r in rnd if r["config"][s] == o]; one = [r for r in sing if r["config"][s] == o]
            e = dict(label=lab, random_runs=len(sel))
            for m in MEAS:
                e[f"random_mean_{m}"] = round(float(np.mean([r[m] for r in sel])), 3) if sel else None
                e[f"single_{m}"] = (one[0][m] if one else (doc["main"].get(m, 1.0 if m != "best_cell_moved_km" else 0.0) if o == next(iter(opts)) else None))
            S["options"][f"{s}:{o}"] = e
    summary[body] = S
json.dump(summary, open(os.path.join(HERE, "results", "pipeline_summary.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)

stages = [s for s in DOC["mars"]["stages"] if s != "evaluation"]

# ---------------------------------------------------------------- figure 1: the pipeline, and the share each stage explains
fig, ax = plt.subplots(figsize=(11.5, 3.6)); ax.set_xlim(-0.6, len(stages) - 0.4); ax.set_ylim(-0.05, 1.5); ax.axis("off")
for i, s in enumerate(stages):
    ax.add_patch(FancyBboxPatch((i - 0.42, 1.12), 0.84, 0.3, boxstyle="round,pad=0.02", fc="#f2f2f2", ec="#555555", lw=0.8))
    ax.text(i, 1.27, NAME[s].replace(" ", "\n", 1), ha="center", va="center", fontsize=7)
    if i < len(stages) - 1: ax.annotate("", xy=(i + 0.56, 1.27), xytext=(i + 0.44, 1.27), arrowprops=dict(arrowstyle="-|>", color="#555555", lw=0.9))
    for k, body in enumerate(("moon", "mars")):
        if "share_of_spread_explained" not in summary[body]: continue
        v = summary[body]["share_of_spread_explained_without_single_variable_runs"]["rank_correlation"][s]
        ax.bar(i - 0.17 + 0.34 * k, v, width=0.3, color=COL[body]); ax.text(i - 0.17 + 0.34 * k, v + 0.015, f"{100*v:.0f}", ha="center", va="bottom", fontsize=7.5)
ax.plot([-0.5, len(stages) - 0.5], [0, 0], color="#555555", lw=0.8)
ax.bar([0], [0], color=COL["moon"], label="Moon"); ax.bar([0], [0], color=COL["mars"], label="Mars"); ax.legend(frameon=False, loc="center right", fontsize=8.5)
fig.savefig(os.path.join(OUT, "pipeline_stage_shares.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- figure 2: every stage x every result (heat map of shares)
fig, axs = plt.subplots(1, 2, figsize=(10.5, 3.4), sharey=True)
allst = list(DOC["mars"]["stages"])
for ax, body in zip(axs, ("moon", "mars")):
    if "share_of_spread_explained" not in summary[body]: ax.axis("off"); continue
    Sx = summary[body]["share_of_spread_explained_without_single_variable_runs"]; M = np.array([[Sx[m].get(s, np.nan) for s in allst] for m in MEAS]) * 100
    im = ax.imshow(M, cmap="YlOrRd", vmin=0, vmax=60, aspect="auto")
    for a in range(M.shape[0]):
        for b in range(M.shape[1]):
            if np.isfinite(M[a, b]): ax.text(b, a, f"{M[a, b]:.0f}", ha="center", va="center", fontsize=7.5, color="white" if M[a, b] > 35 else "black")
    ax.set_xticks(range(len(allst))); ax.set_xticklabels([NAME[s] for s in allst], rotation=45, ha="right"); ax.set_yticks(range(len(MEAS))); ax.set_yticklabels(list(MEAS.values()))
    ax.set_xlabel("Moon" if body == "moon" else "Mars")
fig.colorbar(im, ax=axs, fraction=0.025, pad=0.02, label="% of spread explained")
fig.savefig(os.path.join(OUT, "pipeline_shares_heatmap.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- figure 3: the combinations, one line per run
for body in ("moon", "mars"):
    doc = DOC[body]; st = doc["stages"]; rnd = [r for r in doc["runs"] if r["kind"] == "random"]; rng = np.random.default_rng(1)
    if not rnd: continue
    fig, ax = plt.subplots(figsize=(11.5, 4.6)); cols = [s for s in st if s != "evaluation"]; cm = plt.get_cmap("viridis")
    pos = {s: {o: 1.0 - i / max(1, len(st[s]) - 1) for i, o in enumerate(st[s])} for s in cols}
    order = np.argsort([r["rank_correlation"] for r in rnd])
    for i in order:
        r = rnd[i]; y = [pos[s][r["config"][s]] + rng.uniform(-0.012, 0.012) for s in cols]
        ax.plot(range(len(cols)), y, color=cm(np.clip(r["rank_correlation"], 0, 1)), lw=0.35, alpha=0.35)
    for j, s in enumerate(cols):
        ax.scatter([j] * len(st[s]), list(pos[s].values()), s=14, color="white", edgecolor="#333333", lw=0.6, zorder=3)
        ax.scatter([j], [1.0], s=22, color="#333333", zorder=4)
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([NAME[s].replace(" ", "\n", 1) for s in cols]); ax.set_yticks([]); ax.set_ylim(-0.05, 1.05)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, 1)); fig.colorbar(sm, ax=ax, fraction=0.02, pad=0.01, label="Rank correlation with our map")
    fig.savefig(os.path.join(OUT, f"pipeline_combinations_{body}.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- figure 4: every option, alone and inside the combinations
for body in ("moon", "mars"):
    doc = DOC[body]; st = doc["stages"]; S = summary[body]["options"]; cols = [s for s in st if s != "evaluation"]
    fig, ax = plt.subplots(figsize=(11.5, 3.8))
    for j, s in enumerate(cols):
        opts = list(st[s]); a = [S[f"{s}:{o}"]["single_rank_correlation"] for o in opts]; b = [S[f"{s}:{o}"]["random_mean_rank_correlation"] for o in opts]
        a = [1.0 if x is None else x for x in a]; b = [np.nan if x is None else x for x in b]
        ax.scatter([j - 0.16] * len(opts), a, s=16, color=COL[body], alpha=0.8, lw=0); ax.scatter([j + 0.16] * len(opts), b, s=16, facecolor="none", edgecolor=COL[body], lw=0.8)
    ax.scatter([], [], s=16, color=COL[body], label="Changed alone"); ax.scatter([], [], s=16, facecolor="none", edgecolor=COL[body], label="Mean inside the combinations")
    ax.set_xticks(range(len(cols))); ax.set_xticklabels([NAME[s].replace(" ", "\n", 1) for s in cols]); ax.set_ylabel("Rank correlation with our map"); ax.set_ylim(-0.15, 1.05)
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    fig.savefig(os.path.join(OUT, f"pipeline_options_{body}.png"), dpi=300, bbox_inches="tight"); plt.close(fig)
print(json.dumps({b: {k: summary[b][k] for k in summary[b] if k in ("runs", "spread_of_random_runs", "share_of_spread_explained", "share_of_spread_explained_without_single_variable_runs")} for b in summary}, indent=1))
