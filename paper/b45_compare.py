"""Usage: python -I paper/b45_compare.py  ->  paper/results/b45_compare.json

VARIABLES.md §B45 (17 Dec 2026): terrain cut from 8 to 4 variables (VIF <= 5).
OLD = cube/_work/before_B45/runs (13-variable model, after §B44); NEW = runs/.
Per run: Spearman of the Earth ranking (the stored ranks are percentiles, so their Pearson
correlation is the Spearman correlation), Jaccard of Earth's best 1%, and whether the best site moved.
"""
import io, json, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OLD = os.path.join(ROOT, "cube", "_work", "before_B45", "runs")
NEW = os.path.join(ROOT, "runs")


def load(d):
    return np.load(os.path.join(d, "rank_combined_nside1024.npy"))


def main():
    res = {}
    for name in sorted(os.listdir(OLD)):
        od, nd = os.path.join(OLD, name), os.path.join(NEW, name)
        if not os.path.exists(os.path.join(od, "rank_combined_nside1024.npy")):
            continue
        a, b = load(od), load(nd)
        m = np.isfinite(a) & np.isfinite(b)
        assert m.sum() == np.isfinite(a).sum() == np.isfinite(b).sum()
        x, y = a[m].astype(np.float64), b[m].astype(np.float64)
        rho = float(np.corrcoef(x, y)[0, 1])
        ta, tb = x <= 0.01, y <= 0.01
        jac = float((ta & tb).sum() / (ta | tb).sum())
        oo = json.load(io.open(os.path.join(od, "output.json"), encoding="utf-8"))
        no = json.load(io.open(os.path.join(nd, "output.json"), encoding="utf-8"))
        s0, s1 = oo["sites"][0], no["sites"][0]
        old_best_new_rank = float(b[s0["healpix_pixel"]])
        r = dict(spearman=round(rho, 4), jaccard_top1pct=round(jac, 3),
                 best_site_old=[s0["lat"], s0["lon"]], best_site_new=[s1["lat"], s1["lon"]],
                 best_site_same_cell=s0["healpix_pixel"] == s1["healpix_pixel"],
                 old_best_cell_new_percentile=round(100 * old_best_new_rank, 2),
                 dims_used_old=oo["run"].get("dims_used"), dims_used_new=no["run"].get("dims_used"))
        res[name] = r
        print(name, r, flush=True)
    with io.open(os.path.join(ROOT, "paper", "results", "b45_compare.json"), "w", newline="\n") as f:
        json.dump(res, f, indent=1)
    print("saved", len(res))


if __name__ == "__main__":
    main()
