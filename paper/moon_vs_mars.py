"""
MOON OR MARS? -- does the engine tell a Moon-like place on Earth from a Mars-like one?

    python paper/moon_vs_mars.py          # about 10-20 minutes

Asked by Sherozbek, 14 Dec 2026, after literature entry 9 (Xiao et al. 2017): the Qaidam box has
69 % of its cells in Earth's best 1 % for the Moon but 15 % for Mars. Is the engine just finding
"high, cold, dry, rough" for both bodies?

The engine is NOT changed. Main ranking system (all_variables); every target in its primary
construction, exactly as paper/analyses.py.

QUESTIONS AND MEASURES, fixed before the run
  Q1 pairwise   For every Moon target x Mars target: overlap (Jaccard) of the two best-1 % sets, and
                Spearman correlation of the two full rank maps (200,000 random scored cells).
                Reference: the same numbers WITHIN the Moon and WITHIN Mars. If Moon-Mars overlap is
                as high as within-body overlap, the engine does not separate the bodies.
                Chance Jaccard of two independent 1 % sets = 0.005.
  Q2 body score A cell's Moon score = median rank percentile over the 9 Moon targets; Mars score =
                median over the 6 Mars zones. Overlap of the best 1 % by Moon score with the best 1 %
                by Mars score (chance 1 %).
  Q3 groups     Cells in the best 1 % of one body score are labelled
                  both       also in the other body's best 1 %
                  mostly X   other body's percentile between 1 and 10
                  only X     other body's percentile 10 or worse
                Report counts, Koppen classes and the five known-region boxes in each group.
  Q4 boxes      For each known-region box: median Moon score and median Mars score of its cells.

Writes paper/results/moon_vs_mars.json and paper/results/moon_vs_mars.md
"""
import io
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
sys.path.insert(0, os.path.join(ROOT, "build"))
from analog_engine import Pairing, mean_dist, rank_of, NSIDE  # noqa: E402
from known_regions import REGIONS  # noqa: E402

OUT = os.path.join(HERE, "results")
SEED = 20261214
N_SPEAR = 200_000


def rank_maps(body):
    P = Pairing(body)
    maps = {}
    for t, tgt in P.targets.items():
        t0 = time.perf_counter()
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent)
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[prow][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix)
        di = mean_dist(P.earth_vectors(parent), VT)
        maps[t] = (rank_of(di) * 100.0).astype(np.float32)
        print(f"  {body} {t:32s} {len(c['dims'])} dims  {time.perf_counter() - t0:5.1f} s", flush=True)
    epix = P.epix.copy()
    del P
    return maps, epix


def jacc(a, b):
    return float(np.sum(a & b) / max(np.sum(a | b), 1))


def spearman(x, y):
    rx = np.argsort(np.argsort(x)).astype(np.float64)
    ry = np.argsort(np.argsort(y)).astype(np.float64)
    return float(np.corrcoef(rx, ry)[0, 1])


def pair_stats(A, B, idx, same):
    J, S = [], []
    ka, kb = list(A), list(B)
    for i, a in enumerate(ka):
        for j, b in enumerate(kb):
            if same and j <= i:
                continue
            J.append(jacc(A[a] < 1.0, B[b] < 1.0))
            S.append(spearman(A[a][idx], B[b][idx]))
    q = lambda v: dict(n=len(v), median=round(float(np.median(v)), 3), min=round(float(np.min(v)), 3), max=round(float(np.max(v)), 3))
    return dict(jaccard_best1=q(J), spearman=q(S))


def main():
    t0 = time.perf_counter()
    moon, ep_m = rank_maps("moon")
    mars, ep_r = rank_maps("mars")
    assert np.array_equal(ep_m, ep_r), "the two pairings score different Earth cells"
    epix = ep_m
    n = epix.size
    rng = np.random.default_rng(SEED)
    idx = rng.choice(n, size=N_SPEAR, replace=False)

    q1 = dict(moon_vs_mars=pair_stats(moon, mars, idx, False),
              within_moon=pair_stats(moon, moon, idx, True),
              within_mars=pair_stats(mars, mars, idx, True),
              chance_jaccard_best1=0.005)
    q1["per_pair_jaccard"] = {m: {r: round(jacc(moon[m] < 1, mars[r] < 1), 3) for r in mars} for m in moon}

    sm = np.median(np.stack(list(moon.values())), axis=0)
    sr = np.median(np.stack(list(mars.values())), axis=0)
    pm = rank_of(sm) * 100.0          # percentile of the body score itself
    pr = rank_of(sr) * 100.0
    tm, tr = pm < 1.0, pr < 1.0
    q2 = dict(best1_moon=int(tm.sum()), best1_mars=int(tr.sum()), both=int((tm & tr).sum()),
              share_of_mars_best1_also_moon_best1=round(100 * float((tm & tr).sum() / tr.sum()), 1),
              share_of_moon_best1_also_mars_best1=round(100 * float((tm & tr).sum() / tm.sum()), 1),
              chance_percent=1.0, spearman_body_scores=round(spearman(pm[idx], pr[idx]), 3))

    from astropy_healpix import HEALPix
    hp = HEALPix(nside=NSIDE["earth"], order="nested")
    lon, lat = hp.healpix_to_lonlat(epix)
    lat, lon = lat.deg, ((lon.deg + 180.0) % 360.0) - 180.0
    kc = np.load(os.path.join(ROOT, "cube", "healpix", "earth_koppen_class_nside1024.npy"))[epix]
    leg = json.load(io.open(os.path.join(ROOT, "cube", "koppen_legend.json"), encoding="utf-8"))["classes"]
    sym = lambda k: leg.get(str(int(k)), {}).get("symbol", "?")
    box = {k: (lat >= a) & (lat <= b) & (lon >= c) & (lon <= d) for k, (a, b, c, d) in REGIONS.items()}

    def describe(mask):
        k = Counter(sym(x) for x in kc[mask])
        tot = max(int(mask.sum()), 1)
        return dict(cells=int(mask.sum()),
                    koppen_top=[(s, round(100 * c / tot, 1)) for s, c in k.most_common(6)],
                    abs_lat_median=round(float(np.median(np.abs(lat[mask]))), 1) if mask.any() else None,
                    known_regions={r: int((mask & b).sum()) for r, b in box.items() if (mask & b).any()})

    groups = {"both": tm & tr,
              "mostly_moon": tm & (pr >= 1) & (pr < 10), "only_moon": tm & (pr >= 10),
              "mostly_mars": tr & (pm >= 1) & (pm < 10), "only_mars": tr & (pm >= 10)}
    q3 = {g: describe(m) for g, m in groups.items()}
    q4 = {r: dict(cells=int(b.sum()), moon_score_median=round(float(np.median(pm[b])), 1),
                  mars_score_median=round(float(np.median(pr[b])), 1),
                  in_moon_best1_pct=round(100 * float(tm[b].mean()), 1),
                  in_mars_best1_pct=round(100 * float(tr[b].mean()), 1)) for r, b in box.items() if b.any()}

    res = dict(script="paper/moon_vs_mars.py", seed=SEED, system="all_variables", construction="primary",
               scored_earth_cells=int(n), moon_targets=list(moon), mars_targets=list(mars),
               q1_pairwise=q1, q2_body_scores=q2, q3_groups=q3, q4_known_regions=q4,
               run_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
               elapsed_min=round((time.perf_counter() - t0) / 60, 1))
    os.makedirs(OUT, exist_ok=True)
    io.open(os.path.join(OUT, "moon_vs_mars.json"), "w", encoding="utf-8", newline="\n").write(json.dumps(res, indent=1, ensure_ascii=False))
    print(json.dumps({k: res[k] for k in ("q1_pairwise", "q2_body_scores", "q4_known_regions")}, indent=1)[:6000])
    print(json.dumps(q3, indent=1, ensure_ascii=False))
    print(f"done {res['elapsed_min']} min")


if __name__ == "__main__":
    main()
