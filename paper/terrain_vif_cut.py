"""VARIABLES.md §B45: cut the terrain family to VIF <= 5 (rule written before this ran).

    python -I paper/terrain_vif_cut.py

Earth reference population, min-max positions (a linear map, so VIFs equal the raw ones).
Remove the highest-VIF terrain variable, recompute, repeat until all VIF <= 5.
Writes paper/results/terrain_vif_cut.json.
"""
import io, json, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P4 = os.path.join(ROOT, "cube", "phase4")
TERRAIN = ["slope", "roughness_5.25km", "roughness_10.5km", "roughness_21km",
           "roughness_42km", "tpi_21km", "tpi_7km", "svf_30km"]
LIMIT = 5.0


def vifs(X):
    R = np.corrcoef(X)
    return np.diag(np.linalg.inv(R))


def main():
    summ = json.load(open(os.path.join(P4, "minmax_scale_summary.json")))
    out = dict(rule="VARIABLES.md §B45(b): drop highest VIF until all <= 5, Earth reference population",
               limit=LIMIT, by_pairing={})
    for body, fname in (("moon", "minmax_earth_moon.npy"), ("mars", "minmax_earth_mars.npy")):
        names = summ["pairings"][body]["names"]
        E = np.load(os.path.join(P4, fname), mmap_mode="r")
        X = np.asarray(E[[names.index(d) for d in TERRAIN]], dtype=np.float64)
        assert np.isfinite(X).all()
        keep = list(range(len(TERRAIN)))
        steps = []
        while True:
            v = vifs(X[keep])
            step = {TERRAIN[k]: round(float(x), 2) for k, x in zip(keep, v)}
            steps.append(step)
            if v.max() <= LIMIT:
                break
            drop = keep[int(np.argmax(v))]
            keep.remove(drop)
        R = np.corrcoef(X[keep])
        out["by_pairing"][body] = dict(
            n_cells=int(X.shape[1]), steps=steps, kept=[TERRAIN[k] for k in keep],
            dropped=[d for d in TERRAIN if d not in [TERRAIN[k] for k in keep]],
            kept_correlation=np.round(R, 3).tolist())
        print(body, "kept:", [TERRAIN[k] for k in keep])
        for s in steps:
            print("  ", s)
    a, b = out["by_pairing"]["moon"]["kept"], out["by_pairing"]["mars"]["kept"]
    out["same_set_both_pairings"] = a == b
    with io.open(os.path.join(ROOT, "paper", "results", "terrain_vif_cut.json"), "w", newline="\n") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
