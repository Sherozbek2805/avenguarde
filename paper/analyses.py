"""
PAPER ANALYSES -- independent validation and variable-group ablation.

    python paper/analyses.py            # both bodies, about 15-25 minutes
    python paper/analyses.py moon       # one body

Two questions, both asked of the FINISHED engine (engine/analog_engine.py), changing nothing in it:

1. VALIDATION. Published analog sites were never given to the engine. Do they rank better than
   random places on Earth? Site lists (fixed BEFORE looking at results):
     moon_sites   sources/tier4_catalogues/lunar_analog_sites.csv            (9, Apollo-era and later lunar analogs)
     mars_sites   known_analog_sites_v2.csv rows with body == mars             (34 with coordinates)
     mars_env     mars_sites whose description names a climate/terrain setting (desert, arid, polar,
                  permafrost, glaciation, periglacial, playa): the sites the engine's variables CAN see
     craters      known_analog_sites_v2.csv impact craters with no body (expected NOT to rank: a 6 km
                  cell does not resolve most craters; a contrast set, not a test of success)
   A site's score for one target = median rank percentile (0 = best on Earth) of the scored Earth cells
   within R km of it (25 km for point/local sites, 100 km for regional ones). Across targets of a body
   the site takes its median. The set statistic is the mean over its sites; chance is 50.
   Two nulls, 10,000 draws each: random land centres (uniform over scored cells), and latitude-matched
   random centres (each site replaced by a random centre within +-5 deg of its |latitude|). The second
   removes the advantage a site gets just from being in a cold or high latitude band.

2. ABLATION. Whitening is block-diagonal by group (terrain, thermal, composition; checked: off-block
   entries are 0), so leaving a group out means dropping its whitened columns. For each target and
   variant: overlap of its best 1% with the full model's (Jaccard), the five known regions' share of the
   best 1%, and the validation statistic above.

Writes paper/results/analyses.json and paper/results/analyses.md
"""
import csv
import io
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
sys.path.insert(0, os.path.join(ROOT, "build"))
from analog_engine import Pairing, mean_dist, rank_of, NSIDE  # noqa: E402
from known_regions import REGIONS  # noqa: E402

OUT = os.path.join(HERE, "results")
SEED = 20261209
N_NULL = 10_000
POOL = 20_000
R_KM = {"point": 25.0, "local": 25.0, "regional": 100.0}
MIN_CELLS = 3
ENV_WORDS = ("desert", "arid", "polar", "permafrost", "glaciation", "periglacial", "playa")
CAT = os.path.join(ROOT, "sources", "tier4_catalogues")


# ---------------------------------------------------------------- site lists
def load_sites():
    v2 = list(csv.DictReader(io.open(os.path.join(CAT, "known_analog_sites_v2.csv"), encoding="utf-8")))
    moon = list(csv.DictReader(io.open(os.path.join(CAT, "lunar_analog_sites.csv"), encoding="utf-8")))

    def rec(r, extent="point"):
        try:
            return dict(name=r["name"], lat=float(r["lat"]), lon=float(r["lon"]), extent=extent)
        except (ValueError, TypeError):
            return None

    sets = {
        "moon_sites": [rec(r) for r in moon],
        "mars_sites": [rec(r, r["extent"]) for r in v2 if r["body"] == "mars"],
        "mars_env": [rec(r, r["extent"]) for r in v2 if r["body"] == "mars"
                     and any(w in r["what_it_analogs"].lower() for w in ENV_WORDS)],
        "craters": [rec(r, r["extent"]) for r in v2 if r["body"] == "unspecified" and "crater" in r["what_it_analogs"].lower()],
    }
    return {k: [s for s in v if s] for k, v in sets.items()}


# ---------------------------------------------------------------- Earth geometry
class EarthGeo:
    def __init__(self, P):
        from astropy_healpix import HEALPix
        self.hp = HEALPix(nside=NSIDE["earth"], order="nested")
        self.epix = P.epix
        self.order = np.argsort(self.epix)
        self.sorted = self.epix[self.order]
        lon, lat = self.hp.healpix_to_lonlat(self.epix)
        self.lat, self.lon = lat.deg, ((lon.deg + 180.0) % 360.0) - 180.0

    def cols_within(self, lat, lon, r_km):
        import astropy.units as u
        pix = self.hp.cone_search_lonlat(lon * u.deg, lat * u.deg, radius=(r_km / 6371.0) * u.rad)
        pos = np.clip(np.searchsorted(self.sorted, pix), 0, self.sorted.size - 1)
        hit = self.sorted[pos] == pix
        return self.order[pos[hit]]

    def box_cols(self, a, b, c, d):
        return np.flatnonzero((self.lat >= a) & (self.lat <= b) & (self.lon >= c) & (self.lon <= d))


# ---------------------------------------------------------------- variants
def variants(P, parent):
    c = P.cal(parent)
    g = {k: (v["a"], v["b"]) for k, v in c["groups"].items()}

    def cols(keep):
        return np.concatenate([np.arange(*g[k]) for k in keep if k in g])

    groups = list(g)
    out = {"full": dict(set_id=parent, cols=cols(groups))}
    for k in groups:
        rest = [x for x in groups if x != k]
        out["without_" + k] = dict(set_id=parent, cols=cols(rest))
        out["only_" + k] = dict(set_id=parent, cols=cols([k]))
    return out


def rank_pct(P, set_id, cols, pixels):
    c = P.cal(set_id)
    VT, _ = P.body_vectors(c, pixels)
    VE = P.earth_vectors(set_id)
    VT = np.unique(np.round(VT[:, cols], 6), axis=0)
    di = mean_dist(VE[:, cols], VT)
    return rank_of(di) * 100.0, di


# ---------------------------------------------------------------- per body
def run_body(body, sites_all, rng):
    t0 = time.perf_counter()
    P = Pairing(body)
    G = EarthGeo(P)
    site_sets = {k: v for k, v in sites_all.items()
                 if (k.startswith(body)) or k == "craters"}

    # neighbourhoods of real sites
    nb = {}
    for k, ss in site_sets.items():
        lst = []
        for s in ss:
            cc = G.cols_within(s["lat"], s["lon"], R_KM.get(s["extent"], 25.0))
            if cc.size >= MIN_CELLS:
                lst.append(dict(s, cols=cc))
        nb[k] = lst
    # pool of random land centres for the nulls
    pool_c = rng.choice(P.n, size=POOL, replace=False)
    pool_nb = [G.cols_within(G.lat[i], G.lon[i], 25.0) for i in pool_c]
    pool_abslat = np.abs(G.lat[pool_c])
    boxes = {k: G.box_cols(*v) for k, v in REGIONS.items()}

    targets = list(P.targets)
    tres, site_scores, pool_scores = {}, {}, {}
    vnames = None
    for t in targets:
        tgt = P.targets[t]
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[prow][:, pix]).all(0)]
        V = variants(P, parent)
        vnames = vnames or list(V)
        top_full = None
        tres[t] = {}
        for vn, v in V.items():
            t1 = time.perf_counter()
            rp, di = rank_pct(P, v["set_id"], v["cols"], pix)
            top = np.flatnonzero(rp < 1.0)
            if vn == "full":
                top_full = top
            jac = float(np.intersect1d(top, top_full).size / np.union1d(top, top_full).size)
            best = int(np.argmin(di))
            tres[t][vn] = dict(
                jaccard_top1_vs_full=round(jac, 3),
                best_cell=dict(lat=round(float(G.lat[best]), 2), lon=round(float(G.lon[best]), 2)),
                known_regions_top1_share={k: round(float(np.mean(rp[c] < 1.0) * 100), 1) for k, c in boxes.items() if c.size},
                seconds=round(time.perf_counter() - t1, 1))
            for k, lst in nb.items():
                site_scores.setdefault((vn, k), []).append([float(np.median(rp[s["cols"]])) for s in lst])
            pool_scores.setdefault(vn, []).append(np.array([np.median(rp[c]) if c.size >= MIN_CELLS else np.nan for c in pool_nb]))
            print(f"  {body} {t:32s} {vn:22s} J={jac:.2f}  {time.perf_counter()-t1:5.1f}s", flush=True)
        del rp, di

    # validation per variant and site set
    valid = {}
    for vn in vnames:
        pool = np.nanmedian(np.vstack(pool_scores[vn]), axis=0)          # median over targets, per pool centre
        ok = np.isfinite(pool)
        pool, pabs = pool[ok], pool_abslat[ok]
        valid[vn] = {}
        for k, lst in nb.items():
            if not lst:
                continue
            per_site = np.median(np.array(site_scores[(vn, k)]), axis=0)
            obs = float(per_site.mean())
            n = per_site.size
            draws_u = pool[rng.integers(0, pool.size, size=(N_NULL, n))].mean(1)
            # latitude-matched
            lat_idx = []
            for s in lst:
                cand = np.flatnonzero(np.abs(pabs - abs(s["lat"])) <= 5.0)
                lat_idx.append(cand if cand.size else np.arange(pool.size))
            draws_l = np.stack([pool[c[rng.integers(0, c.size, size=N_NULL)]] for c in lat_idx], 1).mean(1)
            valid[vn][k] = dict(
                n_sites=n, mean_percentile=round(obs, 2), chance=50.0,
                share_in_best5=round(float(np.mean(per_site < 5) * 100), 1),
                share_in_best10=round(float(np.mean(per_site < 10) * 100), 1),
                p_random_land=round(float((1 + np.sum(draws_u <= obs)) / (1 + N_NULL)), 4),
                null_random_land_median=round(float(np.median(draws_u)), 2),
                p_latitude_matched=round(float((1 + np.sum(draws_l <= obs)) / (1 + N_NULL)), 4),
                null_latitude_matched_median=round(float(np.median(draws_l)), 2),
                sites={s["name"]: round(float(x), 2) for s, x in zip(lst, per_site)} if vn == "full" else None)
    return dict(targets=tres, validation=valid, variants=vnames, seconds=round(time.perf_counter() - t0, 1),
                sites_used={k: len(v) for k, v in nb.items()}, sites_listed={k: len(v) for k, v in site_sets.items()})


def write_md(res):
    L = ["# Paper analyses: validation and ablation", "",
         "Generated by `paper/analyses.py`. Rank percentile: 0 = best cell on Earth, chance = 50.", ""]
    for body, r in res["bodies"].items():
        L += [f"## {body.title()}", "", "### Validation: published analog sites vs random places", "",
              "| variant | site set | n | mean pct | p (random land) | null median | p (lat-matched) | null median | in best 5% | in best 10% |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for vn, d in r["validation"].items():
            for k, v in d.items():
                L.append(f"| {vn} | {k} | {v['n_sites']} | {v['mean_percentile']} | {v['p_random_land']} | {v['null_random_land_median']} | "
                         f"{v['p_latitude_matched']} | {v['null_latitude_matched_median']} | {v['share_in_best5']}% | {v['share_in_best10']}% |")
        L += ["", "### Ablation: overlap of each variant's best 1% with the full model (Jaccard), per target", ""]
        vn = r["variants"]
        L += ["| target | " + " | ".join(vn) + " |", "|---" * (len(vn) + 1) + "|"]
        for t, d in r["targets"].items():
            L.append(f"| {t} | " + " | ".join(str(d[v]["jaccard_top1_vs_full"]) for v in vn) + " |")
        L += ["", "### Known regions: % of the region's cells in the best 1% (median over targets; chance 1%)", ""]
        regs = list(next(iter(r["targets"].values()))["full"]["known_regions_top1_share"])
        L += ["| variant | " + " | ".join(regs) + " |", "|---" * (len(regs) + 1) + "|"]
        for v in vn:
            L.append(f"| {v} | " + " | ".join(str(round(float(np.median([r['targets'][t][v]['known_regions_top1_share'][g] for t in r['targets']])), 1)) for g in regs) + " |")
        L += ["", "### Per-site scores, full model", ""]
        for k, v in r["validation"]["full"].items():
            L.append(f"**{k}**: " + ", ".join(f"{n} {x}" for n, x in sorted(v["sites"].items(), key=lambda z: z[1])))
            L.append("")
    io.open(os.path.join(OUT, "analyses.md"), "w", encoding="utf-8").write("\n".join(L))


def main():
    bodies = sys.argv[1:] or ["moon", "mars"]
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    sites = load_sites()
    print({k: len(v) for k, v in sites.items()}, flush=True)
    res = dict(seed=SEED, n_null=N_NULL, radius_km=R_KM, env_words=ENV_WORDS, bodies={})
    for b in bodies:
        res["bodies"][b] = run_body(b, sites, rng)
    io.open(os.path.join(OUT, "analyses.json"), "w", encoding="utf-8").write(json.dumps(res, indent=1))
    write_md(res)
    print("done", flush=True)


if __name__ == "__main__":
    main()
