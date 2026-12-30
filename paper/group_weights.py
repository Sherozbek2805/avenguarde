"""Usage: python paper/group_weights.py  ->  paper/results/group_weights.json

Literature-game question (Sherozbek, 14 Dec 2026): why does the thermal group dominate,
and what changes with equal group weights or without thermal?
For every target (all_variables, primary construction):
  1. share of the squared distance to the target centre carried by each group, at Earth's best 1% and at all Earth
  2. how closely the combined ranking follows each single-group ranking (Spearman, 200k-cell sample)
  3. three alternative rankings vs the current one (best-1% overlap, Jaccard):
       equal  : each group's distance divided by its own d_bar, then combined (sqrt of the mean square)
       no_thermal : terrain (+ composition) only
       thermal_only
  4. landmark sites' percentiles under each ranking (0 = best on Earth)"""
import os, sys, json, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing, mean_dist, rank_of
from astropy_healpix import HEALPix; import astropy.units as u

LANDMARKS = {"Yungay (Atacama core)": (-24.08, -70.0), "Altiplano (Mars #1 cell)": (-18.13, -69.21),
             "Beacon Valley (Dry Valleys)": (-77.82, 160.66), "Mauna Kea": (19.82, -155.47),
             "Dalangtan (Qaidam)": (38.5, 91.4), "Haughton crater (Devon Is.)": (75.38, -89.68),
             "Iceland, Askja": (65.05, -16.78)}
rng = np.random.default_rng(20261214)

def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])

def jacc(a, b, q=1.0):
    A = a <= np.percentile(a, q); B = b <= np.percentile(b, q)
    return float((A & B).sum() / (A | B).sum())

hp = HEALPix(nside=1024, order="nested")
out = {}
for body in ("mars", "moon"):
    P = Pairing(body)
    order = np.argsort(P.epix); sp = P.epix[order]
    lm_col = {}
    for n, (la, lo) in LANDMARKS.items():
        p = int(hp.lonlat_to_healpix(lo * u.deg, la * u.deg))
        for q in [p] + [int(x) for x in hp.neighbours(p).ravel() if x >= 0]:
            k = np.searchsorted(sp, q)
            if k < sp.size and sp[k] == q: lm_col[n] = int(order[k]); break
    samp = np.sort(rng.choice(P.n, 200_000, replace=False))
    for t, tgt in P.targets.items():
        t0 = time.perf_counter()
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); grp = P.parents[parent]["groups"]
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[prow][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix); VE = P.earth_vectors(parent)
        cur = mean_dist(VE, VT)
        per = {g: mean_dist(np.ascontiguousarray(VE[:, v["index_range"][0]:v["index_range"][1]]),
                            np.ascontiguousarray(VT[:, v["index_range"][0]:v["index_range"][1]])) for g, v in grp.items()}
        eq = np.sqrt(np.mean([(per[g] / grp[g]["d_bar"]) ** 2 for g in grp], axis=0))
        nt_cols = np.concatenate([np.arange(*grp[g]["index_range"]) for g in grp if g != "thermal"])
        nth = mean_dist(np.ascontiguousarray(VE[:, nt_cols]), np.ascontiguousarray(VT[:, nt_cols]))
        # squared-distance shares to the target centre
        cen = VT.mean(0); top = cur <= np.percentile(cur, 1.0)
        def shares(mask):
            D2 = (VE[mask] - cen) ** 2; tot = D2.sum(1)
            return {g: round(float(np.median(D2[:, v["index_range"][0]:v["index_range"][1]].sum(1) / tot)), 3) for g, v in grp.items()}
        R = {"current": cur, "equal_groups": eq, "no_thermal": nth, "thermal_only": per["thermal"]}
        pct = {k: rank_of(v) * 100 for k, v in R.items()}
        out[f"{body}:{t}"] = dict(
            dims={g: v["index_range"][1] - v["index_range"][0] for g, v in grp.items()},
            share_top1={**shares(top)}, share_all_earth=shares(samp),
            spearman_with_group_only={g: round(spearman(cur[samp], per[g][samp]), 3) for g in grp},
            jaccard_top1_vs_current={k: round(jacc(cur, v), 3) for k, v in R.items() if k != "current"},
            landmarks={n: {k: round(float(pct[k][col]), 2) for k in R} for n, col in lm_col.items()})
        r = out[f"{body}:{t}"]
        print(f"{body} {t:30s} shareTop1 {r['share_top1']}  rho {r['spearman_with_group_only']}  J {r['jaccard_top1_vs_current']}  {time.perf_counter()-t0:.0f}s", flush=True)
    del P
json.dump(out, open(os.path.join(HERE, "results", "group_weights.json"), "w"), indent=1)
print("saved")
