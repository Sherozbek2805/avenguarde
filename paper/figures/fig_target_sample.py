"""Where the best 1% of Earth lies for random circles on the Moon and Mars, by the latitude of the circle (28 Dec 2026).
    python paper/figures/fig_target_sample.py   -> paper/figures/3.1_search_results/target_sample_regions.png
Reads cube/_work/target_sample/<body>/sample_000.npz, made by paper/target_sample.py."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = ["90–60°S", "60–30°S", "30°S–0°", "0°–30°N", "30–60°N", "60–90°N"]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
for a, body, name in zip(ax, ("moon", "mars"), ("Moon", "Mars")):
    z = np.load(f"cube/_work/target_sample/{body}/sample_000.npz"); tr = z["top_reg"] * 100; band = z["band"]
    ti = [tr[band == b, 1].mean() for b in range(6)]; an = [tr[band == b, 0].mean() for b in range(6)]; ot = [100 - x - y for x, y in zip(ti, an)]; y = np.arange(6)
    a.barh(y, ti, color="#3b6ea5", label="Tibetan Plateau, Qaidam, Pamir"); a.barh(y, an, left=ti, color="#d98b3a", label="Central Andes"); a.barh(y, ot, left=np.add(ti, an), color="#bdbdbd", label="Elsewhere")
    a.set_yticks(y); a.set_yticklabels(B); a.set_xlim(0, 100); a.set_xlabel("Share of the best 1% (%)"); a.text(0.02, 1.03, name, transform=a.transAxes, fontsize=11, fontweight="bold")
    for s in ("top", "right"): a.spines[s].set_visible(False)
ax[0].set_ylabel("Latitude of the target"); ax[0].legend(loc="lower center", bbox_to_anchor=(1.05, -0.42), ncol=3, frameon=False, fontsize=9)
plt.subplots_adjust(bottom=0.27, wspace=0.08, left=0.12, right=0.98, top=0.9); plt.savefig("paper/figures/3.1_search_results/target_sample_regions.png", dpi=200)
