"""Redraws only the two evaluation figures (validation strip, recovery curve) with the code of fig_results.py. 30 Dec 2026.
    python paper/figures/fig_evaluation.py
"""
import json, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = "paper/figures/"; WHERE = {"fig5_validation_strip": "3.2_evaluation/validation_strip", "fig9_recovery_curve": "3.2_evaluation/recovery_curve"}; J = {}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
def save(fig, name):
    path = OUT+WHERE[name]+".png"; os.makedirs(os.path.dirname(path), exist_ok=True); fig.savefig(path, dpi=300, bbox_inches="tight"); plt.close(fig)
# ---- fig 5: validation strip
v = json.load(open("paper/results/validation_main.json", encoding="utf-8"))
_mf = next(f for f in ("paper/results/validation_main_mars_all_zones.json", "paper/results/validation_main_mars9.json") if os.path.exists(f))
v["mars"] = json.load(open(_mf, encoding="utf-8"))["mars"]   # Mars main model, 9 variables; since 30 Dec the targets are all proposed Exploration Zones
fig, axes = plt.subplots(2, 1, figsize=(7.2, 2.9), sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
for ax, body, key, lab in ((axes[0], "mars", "mars_sites", "Mars"), (axes[1], "moon", "moon_sites", "Moon")):
    s = np.sort([c["score"] for c in v[body][key]["clusters"]]); y = np.zeros(len(s))
    for i in range(1, len(s)):
        lev = 0
        while any((y[:i] == lev) & (s[i]-s[:i] < 1.6)): lev += 1
        y[i] = lev
    ax.scatter(s, y, s=26, color="#0F6E56", zorder=3, linewidths=0)
    m = float(np.mean(s)); ax.axvline(m, color="#0F6E56", lw=1.2); ax.axvline(50, color="0.5", lw=1, ls="--")
    ax.set_ylim(-0.8, max(y.max(), 2)+1.6); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.text(m+1, ax.get_ylim()[1]-0.2, f"{m:.0f}", va="top", color="#0F6E56"); ax.text(51, ax.get_ylim()[1]-0.2, "50", va="top", color="0.4")
    ax.text(100, ax.get_ylim()[1]-0.2, lab, ha="right", va="top")
    J[f"validation_{body}"] = dict(n=len(s), mean=round(m, 2), in_best_10=int((s <= 10).sum()), in_best_25=int((s <= 25).sum()), worse_than_50=int((s > 50).sum()))
axes[1].set_xlim(0, 100); axes[1].set_xlabel("rank (%)")
save(fig, "fig5_validation_strip")
# ---- fig 9: recovery curve
fig, ax = plt.subplots(figsize=(3.6, 3.2))
for body, key, col in (("mars", "mars_sites", "#D85A30"), ("moon", "moon_sites", "#185FA5")):
    sc = np.sort([c["score"] for c in v[body][key]["clusters"]])
    ax.step(np.r_[0, sc, 100], np.r_[0, np.arange(1, len(sc)+1)/len(sc)*100, 100], where="post", color=col, lw=1.4, label=body.capitalize())
ax.plot([0, 100], [0, 100], color="0.5", lw=0.8, ls="--", label="chance")
ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_xlabel("rank (%)"); ax.set_ylabel("places recovered (%)"); ax.legend(fontsize=7, frameon=False, loc="lower right")
save(fig, "fig9_recovery_curve")
print(J)
