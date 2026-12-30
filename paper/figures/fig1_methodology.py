"""
FIGURE 1 -- the method as a process map: boxes and arrows only, no maps and no results.

    python paper/figures/fig1_methodology.py

Writes paper/figures/2_methodology/pipeline.png (300 dpi). Drawn with matplotlib patches; nothing is read from disk.
(The earlier version, built from the project's maps, is in git history.)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(ROOT, "paper", "figures", "2_methodology", "pipeline"); os.makedirs(os.path.dirname(OUT), exist_ok=True)
TERRAIN, THERMAL, COMPO = "#257de0", "#f47230", "#00b894"
INK, INK2, EDGE, FILL = "#191919", "#666666", "#bdbdbd", "#f6f6f6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7, "text.color": INK})
fig, ax = plt.subplots(figsize=(7.2, 8.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 120); ax.axis("off")


def box(x, y, w, h, head, lines=(), fc=FILL, ec=EDGE, hc=INK, lw=0.8):
    """a rounded box with a bold first line and smaller grey lines under it; (x, y) is the lower-left corner"""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fc, ec=ec, lw=lw))
    n = len(lines); top = y+h/2+1.35*n
    ax.text(x+w/2, top, head, ha="center", va="center", fontsize=7.4, fontweight="bold", color=hc)
    for i, s in enumerate(lines): ax.text(x+w/2, top-2.9*(i+1), s, ha="center", va="center", fontsize=6.3, color=INK2)


def arrow(x0, y0, x1, y1, color=INK2, style="-|>", ls="-"):
    ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle=style, color=color, lw=0.9, ls=ls, shrinkA=0, shrinkB=0, mutation_scale=8))


def stage(y0, y1, label):
    ax.text(1.0, (y0+y1)/2, label, ha="left", va="center", fontsize=6.6, color=INK2, fontweight="bold", linespacing=1.3)
    ax.plot([0, 100], [y1+1.6, y1+1.6], color="#e6e6e6", lw=0.6)


L, W = 17, 81                                     # left edge and width of the drawing column
# ---- 1 data
stage(104, 117, "Data\ncollection")
for i, (b, s) in enumerate((("Earth", ("elevation", "surface temperature", "rock classes")), ("Moon", ("elevation", "surface temperature", "composition")),
                            ("Mars", ("elevation", "temperature-model inputs", "mineral maps")))):
    box(L+i*28, 104, 25, 13, b, s)
    arrow(L+i*28+12.5, 104, L+i*28+12.5, 99.4)
# ---- 2 harmonisation
stage(72, 99, "Harmonisation")
box(L, 92, W, 7, "Common working grid, about 463 m", fc="white")
for i, (g, s, c) in enumerate((("Terrain", ("roughness", "topographic position, 7 km", "topographic position, 21 km", "sky-view factor"), TERRAIN),
                               ("Temperature", ("level", "day–night swing", "seasonal swing (Mars)"), THERMAL), ("Composition", ("SiO$_2$", "FeO"), COMPO))):
    x = L+i*28; arrow(x+12.5, 92, x+12.5, 88.4); box(x, 72, 25, 16, g, s, fc="white", ec=c, hc=c, lw=1.2); arrow(x+12.5, 72, x+12.5, 67.4)
# ---- 3 gridding
stage(60, 67, "Gridding")
box(L, 60, W, 7, "Equal-area cells, about 7 km, on all three worlds", fc="white")
arrow(L+19, 60, L+19, 55.4); arrow(L+62, 60, L+62, 55.4)
# ---- 4 the two sides of the comparison
stage(44, 55, "Reference\nand targets")
box(L, 44, 38, 11, "Earth's reference land", ("ice-free, no inland water", "a value in every variable"))
box(L+43, 44, 38, 11, "Targets", ("9 lunar regions", "6 Mars zones"))
arrow(L+19, 44, L+19, 39.4); arrow(L+62, 44, L+62, 39.4)
# ---- 5 scaling and whitening
stage(32, 39, "Normalisation\nand whitening")
box(L, 32, W, 7, "Min–max scaling, then whitening inside each group", fc="white")
arrow(L+19, 32, L+19, 27.4)
# ---- 6 search
stage(17, 27, "Search")
box(L, 17, 38, 10, "Dissimilarity index", ("distance from the target", "to every Earth cell")); box(L+43, 17, 38, 10, "Rank of every Earth cell", ("0% most similar", "100% least similar"))
arrow(L+38, 22, L+43, 22)
# ---- 7 after the search: one line from the rank feeds the three boxes
stage(2, 12, "After\nthe search")
ax.plot([L+62, L+62], [17, 14.6], color=INK2, lw=0.9); ax.plot([L+12.5, L+68.5], [14.6, 14.6], color=INK2, lw=0.9)
for i, (h, t) in enumerate((("Evaluation", ("known analogue sites", "against random places")), ("Sensitivity analysis", ("choices changed one", "at a time and together")), ("Filters", ("properties not ranked,", "shown on the result")))):
    box(L+i*28, 2, 25, 10, h, t); arrow(L+i*28+12.5, 14.6, L+i*28+12.5, 12.2)
fig.savefig(OUT + ".png", dpi=300, bbox_inches="tight", facecolor="white"); print("wrote", OUT + ".png")
