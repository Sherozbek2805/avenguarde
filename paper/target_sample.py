"""Stratified random targets across the whole Moon or Mars (28 Dec 2026). Needs the GPU (CuPy).
    python paper/target_sample.py moon --samples 80 --per 150      80 samples; each has 150 circles in every stratum
    python paper/target_sample.py mars --samples 1 --per 5 --time  a short timing run, nothing is saved
  -> cube/_work/target_sample/<body>/sample_###.npz   one row per circle
     cube/_work/target_sample/<body>/maps.npz         per stratum: sum of the standing and count of "in the best 1%", for every Earth cell

A target is a circle on the target world. Strata = 6 latitude bands (30 degrees each) x 3 sizes (radius 10, 30, 100 km):
10 km is about one Artemis III candidate region, 100 km is a Mars Exploration Zone. Centres are uniform on the sphere inside a band.
Every circle is searched with our model exactly as the 15 example targets are: all its cells that have terrain and temperature,
composition filled from the circle's own cells (the engine's rule). A circle with no composition at all is searched without the
composition group and marked (has_comp = 0). A circle is drawn again when under half of its cells (or under 3) are usable.
Resumable: a sample is finished when it is in maps.npz; stop cleanly with the file cube/_work/PIPELINE_STOP.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pipeline as PL  # noqa: E402
from pipeline import cp, gpu_guard, STOP, ROOT, R_KM, MIN_CELLS, clusters  # noqa: E402
from astropy_healpix import HEALPix  # noqa: E402
sys.path.insert(0, HERE)
BANDS = [(-90, -60), (-60, -30), (-30, 0), (0, 30), (30, 60), (60, 90)]; RADII = (10.0, 30.0, 100.0); R_BODY = {"moon": 1737.4, "mars": 3389.5}
REG = [("Central Andes (Atacama, Altiplano, Puna)", -35, -5, -80, -60), ("Tibetan Plateau, Qaidam, Pamir", 27, 42, 68, 105), ("Hawaii", 18, 23, -161, -154),
       ("Antarctica (ice-free rock)", -90, -60, -180, 180), ("Mongolia and Gobi", 42, 52, 88, 120), ("Iran and Afghanistan", 29, 40, 48, 68),
       ("Sahara and Arabia", 12, 35, -18, 60), ("Western North America", 30, 50, -125, -104), ("Australia", -40, -10, 112, 155), ("Southern Africa", -35, -17, 11, 36),
       ("Patagonia", -56, -35, -76, -62), ("Arctic (north of 60°N)", 60, 90, -180, 180), ("Southern Siberia and Kazakhstan", 42, 60, 48, 140), ("Europe", 36, 60, -10, 48),
       ("Eastern North America", 25, 60, -104, -52), ("Amazon basin", -15, 5, -75, -48), ("Congo basin", -8, 6, 10, 30), ("Maritime Southeast Asia", -11, 8, 95, 155),
       ("India and mainland Southeast Asia", 8, 27, 68, 110), ("Eastern China", 20, 42, 105, 125)]          # as in results_tables.py; the first box that fits wins
ELAT = [(60, 90), (45, 60), (30, 45), (15, 30), (0, 15), (-15, 0), (-30, -15), (-45, -30), (-90, -45)]
SEED = 20261228


class Sampler(PL.Pipe):
    def __init__(self, body):
        super().__init__(body); G = self.G; n = self.n; D = self.D
        self.cfg = {k: next(iter(v)) for k, v in self.stages.items()}
        # ---- Earth in the whitened space, with and without the composition group
        self.V = {}
        for key, var in (("all", "all"), ("nocomp", "without_group_composition")):
            tE, _, m, s, A, keep = self.calibrate(dict(self.cfg, variables=var)); mg, sg, Ag = (cp.asarray(x, dtype=cp.float32) for x in (m, s, A))
            VE = cp.ascontiguousarray((((tE - mg) / sg) @ Ag)[:, keep]); S = VE[::max(1, n // 3000)][:3000]; q = (S * S).sum(1)
            d = cp.sqrt(cp.maximum(q[:, None] + q[None, :] - 2.0 * (S @ S.T), 0.0)); m_ = S.shape[0]; dbar = float(d.sum() / (m_ * (m_ - 1)))
            self.V[key] = (VE, mg, sg, Ag, cp.asarray(keep), self.c["d_bar"] if key == "all" else dbar)
        del self.gE, self.gI; cp.get_default_memory_pool().free_all_blocks()
        # ---- classes of the Earth cells
        reg = np.full(n, len(REG))
        for i, (_, a, b, c, d) in reversed(list(enumerate(REG))): reg[(G.lat >= a) & (G.lat < b) & (G.lon >= c) & (G.lon < d)] = i
        lb = np.zeros(n, int)
        for i, (a, b) in enumerate(ELAT): lb[(G.lat >= a) & (G.lat < b)] = i
        kop = np.load(os.path.join(PL.HPX, "earth_koppen_class_nside1024.npy"))[self.P.epix]; kop = np.where(np.isfinite(kop), kop, 0).astype(int)
        self.reg_g, self.lb_g, self.kop_g = cp.asarray(reg), cp.asarray(lb), cp.asarray(kop); self.nreg = len(REG) + 1
        self.reg_n = cp.asarray(np.bincount(reg, minlength=self.nreg).astype(np.float64))
        f = os.path.join(ROOT, "cube", "_work", os.environ.get("ANALOG_REF_MAP", f"results_mean_rank_{body}.npy")); self.ref = None
        if os.path.exists(f):
            v = np.load(f)[self.P.epix].astype(np.float64); v = np.where(np.isfinite(v), v, np.nanmean(v)); self.ref = cp.asarray(v - v.mean()); self.ref_sd = float(v.std())
        # ---- cells of the target world
        nside = PL.NSIDE[body]; lon, lat = HEALPix(nside=nside, order="nested").healpix_to_lonlat(np.arange(12 * nside ** 2)); la, lo = lat.rad, lon.rad
        self.xyz = cp.asarray(np.column_stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]).astype(np.float32))
        B = self.Bd["new"]; self.rest_ok = np.isfinite(B[~self.comp]).all(0); self.comp_ok = np.isfinite(B[self.comp]).all(0)
        # ---- known analogue places of this world (groups of nearby places count once, as in the evaluation)
        self.pl = [(i, self.nb[R_KM.get(s["extent"], 25.0)][i]) for i, s in enumerate(self.sites)]; self.pl = [(i, c) for i, c in self.pl if c.size >= MIN_CELLS]
        self.pl_groups = clusters([dict(self.sites[i], score=0.0) for i, _ in self.pl])

    def circle(self, lat, lon, r_km):
        la, lo = np.radians(lat), np.radians(lon); c = cp.asarray(np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], dtype=np.float32))
        return cp.asnumpy(cp.flatnonzero(self.xyz @ c >= np.cos(r_km / R_BODY[self.body]))).astype(np.int64)

    def search(self, pix):
        """one target -> a dict of numbers and (standing of every Earth cell, mask of the best 1%), or None when the circle is not usable"""
        use = pix[self.rest_ok[pix]]
        if use.size < max(3, 0.5 * pix.size): return None
        has = bool(self.comp_ok[use].any()); key = "all" if has else "nocomp"; VE, mg, sg, Ag, keep, dbar = self.V[key]
        X, _ = self.target_raw("new", use)
        if not has: X = np.array(self.Bd["new"][:, use].T, dtype=np.float64); X[:, self.comp] = 0.0
        if X.shape[0] < 3: return None
        raw = np.median(X, axis=0) * (self.hi - self.lo) + self.lo
        if not has: raw = np.where(self.comp, np.nan, raw)
        V = cp.asnumpy(((cp.asarray(X, dtype=cp.float32) - mg) / sg) @ Ag)[:, cp.asnumpy(keep)]; VT = np.unique(np.round(V.astype(np.float32), 6), axis=0)
        di = self.dist(VE, VT, "mean"); n = self.n
        r = cp.searchsorted(cp.sort(di), di, side="left").astype(cp.float32) * (100.0 / n)
        top = cp.argpartition(di, self.k1)[:self.k1]; best = int(cp.argmin(di)); tm = cp.zeros(n, dtype=cp.bool_); tm[top] = True
        dm = float(cp.partition(di, n // 2)[n // 2])
        out = dict(n_cells=pix.size, n_used=int(X.shape[0]), has_comp=int(has), raw=raw, di=np.array([float(di[best]), dm, float(di.max())]) / dbar, best=best,
                   top_reg=cp.asnumpy(cp.bincount(self.reg_g[top], minlength=self.nreg)) / self.k1, top_kop=cp.asnumpy(cp.bincount(self.kop_g[top], minlength=31)) / self.k1,
                   top_lat=cp.asnumpy(cp.bincount(self.lb_g[top], minlength=len(ELAT))) / self.k1,
                   mean_reg=cp.asnumpy(cp.bincount(self.reg_g, weights=r.astype(cp.float64), minlength=self.nreg) / cp.maximum(self.reg_n, 1)))
        rs = cp.asnumpy(r[self.gsc]); sc = [float(np.median(rs[c])) for _, c in self.pl]; out["places"] = float(np.mean([np.mean([sc[i] for i in g]) for g in self.pl_groups]))
        if self.ref is not None:
            r64 = r.astype(cp.float64); out["corr_examples"] = float(((r64 - r64.mean()) * self.ref).mean() / (float(r64.std()) * self.ref_sd))
        else: out["corr_examples"] = np.nan
        self.last = (di, dbar)                      # the distances of this search, for a caller that needs the sites (paper/mars_all_zones.py)
        return out, r, tm


def main(body, n_samples, per, timing):
    t0 = time.time(); S = Sampler(body); n = S.n; G = S.G; D = S.D; ns = len(BANDS) * len(RADII)
    out = os.path.join(ROOT, "cube", "_work", "target_sample", body); os.makedirs(out, exist_ok=True); mf = os.path.join(out, "maps.npz")
    done = []; SUM = cp.zeros((ns, n), dtype=cp.float32); CNT = cp.zeros((ns, n), dtype=cp.uint16); NT = np.zeros(ns, int)
    if os.path.exists(mf) and not timing:
        z = np.load(mf); assert int(z["per"]) == per, "maps.npz was made with another number of circles per stratum"
        done = list(z["done"]); SUM = cp.asarray(z["sum"]); CNT = cp.asarray(z["count"]); NT = z["n_targets"].copy()
    print(body, "loaded", round(time.time() - t0), "s; strata", ns, "circles per stratum", per, "samples finished", len(done), flush=True)
    for s in range(n_samples):
        if s in done: continue
        t1 = time.time(); rows = []; sm = cp.zeros_like(SUM); ct = cp.zeros_like(CNT); nt = np.zeros(ns, int); tries = np.zeros(ns, int); stop = False; secs = np.zeros(ns)
        for st in range(ns):
            b, k = divmod(st, len(RADII)); (a, c), rk = BANDS[b], RADII[k]; rng = np.random.default_rng([SEED, body == "mars", s, st]); got = 0; t2 = time.time()
            while got < per:
                if os.path.exists(STOP): stop = True; break
                tries[st] += 1; lat = float(np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(a)), np.sin(np.radians(c)))))); lon = float(rng.uniform(-180, 180))
                gpu_guard.wait_cool(); res = S.search(S.circle(lat, lon, rk))
                if res is None: continue
                o, r, tm = res; sm[st] += r; ct[st] += tm.astype(cp.uint16); nt[st] += 1; got += 1
                rows.append(dict(o, lat=lat, lon=lon, radius=rk, band=b, size=k, best_lat=float(G.lat[o["best"]]), best_lon=float(G.lon[o["best"]])))
                del r, tm
            secs[st] = time.time() - t2
            if stop: break
        if stop: print(body, "stop file found: leaving (the unfinished sample is not kept)", flush=True); break
        dt = time.time() - t1
        if timing:
            print(body, f"sample of {len(rows)} circles: {dt:.1f}s; seconds per circle by stratum (band x size):", np.round(secs / per, 3).reshape(len(BANDS), len(RADII)).tolist(), "| tries", tries.tolist(), "| guard", gpu_guard.stats, flush=True)
            r0 = rows[0]; print({k: (np.round(v, 3).tolist() if isinstance(v, np.ndarray) else v) for k, v in r0.items()}); return
        keys = [k for k in rows[0]]; np.savez_compressed(os.path.join(out, f"sample_{s:03d}.npz"), tries=tries, **{k: np.array([r[k] for r in rows]) for k in keys})
        SUM += sm; CNT += ct; NT += nt; done.append(s); del sm, ct
        tmp = mf + ".tmp.npz"; np.savez(tmp, sum=cp.asnumpy(SUM), count=cp.asnumpy(CNT), n_targets=NT, done=np.array(done), per=per, epix=S.P.epix); os.replace(tmp, mf)
        json.dump(dict(body=body, bands=BANDS, radii_km=RADII, per=per, samples_done=len(done), seed=SEED, dims=S.dims, regions=[r[0] for r in REG] + ["Elsewhere"], earth_lat_bands=ELAT,
                       cells=n, d_bar={k: v[5] for k, v in S.V.items()}), open(os.path.join(out, "meta.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
        print(body, f"sample {s+1}/{n_samples}: {len(rows)} circles in {dt/60:.1f} min; drawn again {int(tries.sum()-len(rows))}; without composition {sum(1-r['has_comp'] for r in rows)}; hottest {gpu_guard.stats['hottest']:.0f} C", flush=True)
    print(body, "finished samples:", len(done), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; g = lambda k, d: int(a[a.index(k) + 1]) if k in a else d
    for b in [x for x in ("moon", "mars") if x in a]: main(b, g("--samples", 80), g("--per", 150), "--time" in a)
