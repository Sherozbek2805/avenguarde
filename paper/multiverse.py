"""All combinations of the sensitivity tests that were kept (28 Dec 2026). Needs the GPU (CuPy).
    python paper/multiverse.py moon --single        every option alone, all other stages as in our model
    python paper/multiverse.py moon --n 1000        the first 1000 combinations of a fixed random order of ALL combinations
    python paper/multiverse.py moon --all           every combination (resumable; stop cleanly with the file cube/_work/PIPELINE_STOP)
  -> paper/results/multiverse_<body>.jsonl (one line per run) and multiverse_<body>_meta.json (stages, our model's result)

A run picks one option per stage, in the order of the work:
  variables   all; without one group; without one variable
  polar       terrain above 80 degrees on the polar grid (ours) or on the usual grid
  climate     (Mars) our climate model or the Mars Climate Database
  cells       native cells or cells 2 times wider (the variables are averaged BEFORE anything else)
  land        the land of Earth that is searched: ice-free; 60S-60N; one of five filters; or ice-free with the two ice sheets added to
              what the scaling is learned on (ice has no composition, so the ice cells themselves are not ranked)
  transform   none; log of the skewed variables; percentile over Earth and the target world together
  scaling     mean and standard deviation; median and interquartile range      (learned on the searched land)
  whitening   group by group with floor 0.10 / 0.05 / 0.15 / 0.20 / 0.25; none      (Manhattan distance was cut on 28 Dec)
  weights     as is; equal groups; from principal components   (a group's typical distance is measured again in every run)
  distance    mean over the target's cells; nearest target cell
The ranking is made inside the searched land and compared with our model's ranking on the same cells:
  rank correlation, overlap of the best 1%, km the best cell moved, score of the known places (four radius rules, no extra cost).
The random order is a seeded permutation of all combinations, so any first part of it is a random sample without repeats;
sample number = position // 1000.
"""
import itertools, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pipeline as PL  # noqa: E402
from pipeline import cp, gpu_guard, whiten, R_KM, MIN_CELLS, clusters, gc_km, STOP  # noqa: E402
FLOORS = ("0.10", "0.05", "0.15", "0.20", "0.25"); EVALS = ("default", "radius_25", "radius_50", "radius_100"); NS = 3000


def rank(x): return cp.searchsorted(cp.sort(x), x, side="left").astype(cp.float32)


class Multi(PL.Pipe):
    def __init__(self, body):
        super().__init__(body); dims = self.dims
        var = {"all": "All variables"}
        for g in self.gr: var[f"without_group_{g}"] = f"Without {g}"
        for d in dims: var[f"without_{d}"] = f"Without {d}"
        land = {k: self.lands[k][0] for k in ("ice_free", "60S_60N", "with_ice", *[f"filter_{f}" for f in PL.FILTERS])}
        st = {"variables": var, "polar": {"polar_grid": "Polar grid above 80 deg", "usual_grid": "Usual grid above 80 deg"}}
        if body == "mars": st["climate"] = {"ours": "Our climate model", "mcd": "Mars Climate Database"}
        st.update({"cells": {"x1": "Native cells", "x2": "Cells 2 times wider"}, "land": land,
                   "transform": {"none": "No transformation", "log": "Log of the skewed variables", "percentile": "Percentile on Earth and the target world"},
                   "scaling": {"mean_sd": "Mean and standard deviation", "median_iqr": "Median and interquartile range"},
                   "whitening": {**{f"group_{f}": f"Group by group, floor {f}" for f in FLOORS}, "none": "No whitening"},
                   "weights": {"as_is": "As in our model", "equal_groups": "Equal groups", "pca": "Weights from principal components"},
                   "distance": {"mean": "Mean distance to the target cells", "nearest": "To the nearest target cell"}})
        self.stages = st; self.names = list(st); self.sizes = [len(v) for v in st.values()]; self.total = int(np.prod(self.sizes))
        # ---- targets for every (polar, climate)
        self.TT = {("new", "ours"): self.T["main"], ("old", "ours"): self.T["usual_grid_80"]}
        if body == "mars":
            tc = [dims.index(d) for d in ("temp_level", "temp_range_diurnal", "temp_range_seasonal")]; self.TT[("new", "mcd")] = self.T["climate_mcd"]; o = {}
            for t, (X, pix) in self.T["usual_grid_80"].items():
                Xm, pm = self.T["climate_mcd"][t]; assert np.array_equal(pix, pm); X2 = X.copy(); X2[:, tc] = Xm[:, tc]; o[t] = (X2, pix)
            self.TT[("old", "mcd")] = o
        # ---- searched lands: index of their cells, and where the cells of the known places sit inside them
        self.idx = {}; self.sc_in = {}; self.sc_pos = {}
        for k in land:
            sub = self.lands[k][1]
            if sub is None: self.idx[k] = None; self.sc_in[k] = np.ones(self.sc.size, bool); self.sc_pos[k] = self.sc
            else:
                ii = np.flatnonzero(sub); self.idx[k] = cp.asarray(ii); p = np.searchsorted(ii, self.sc); p[p >= ii.size] = 0
                self.sc_in[k] = ii[p] == self.sc; self.sc_pos[k] = p[self.sc_in[k]]
        self.ipix_g = cp.asarray(self.ipix.astype(np.int64)); self._body = {}; self.mainD = None; self.T.clear()

    # ------------------------------------------------------------------ helpers
    def cfg_of(self, i): return {n: list(self.stages[n])[j] for n, j in zip(self.names, np.unravel_index(int(i), self.sizes))}

    def body_cells(self, which, coarse):
        if (which, coarse) not in self._body:
            B = self.Bd[which]
            if coarse:
                with np.errstate(invalid="ignore"): B = np.nanmean(B.reshape(B.shape[0], -1, 4), axis=2)
            self._body[(which, coarse)] = cp.asarray(np.ascontiguousarray(B.T), dtype=cp.float32)
        return self._body[(which, coarse)]

    @staticmethod
    def coarsen(X, pix):
        _, inv = cp.unique(pix >> 2, return_inverse=True); out = []
        for j in range(X.shape[1]):
            v = X[:, j]; ok = ~cp.isnan(v); c = cp.bincount(inv, weights=ok.astype(cp.float32)); s = cp.bincount(inv, weights=cp.where(ok, v, 0).astype(cp.float32))
            out.append(cp.where(c > 0, s / cp.maximum(c, 1), cp.nan).astype(cp.float32))
        return cp.stack(out, axis=1), inv

    @staticmethod
    def dist(A, T, agg, l1):
        Tg = cp.asarray(T, dtype=cp.float32); nt = Tg.shape[0]; centre = Tg.mean(0); Tg = Tg - centre; t2 = (Tg * Tg).sum(1); out = cp.empty(A.shape[0], dtype=cp.float32)
        step = max(1, min(400_000, int(2.0e8 // (4 * nt))))
        for i in range(0, A.shape[0], step):
            gpu_guard.wait_cool(); a = A[i:i + step] - centre
            if l1:
                d = cp.zeros((a.shape[0], nt), dtype=cp.float32)
                for j in range(a.shape[1]): d += cp.abs(a[:, j:j + 1] - Tg[None, :, j])
            else:
                d = (a * a).sum(1)[:, None] + t2[None, :] - 2.0 * (a @ Tg.T); cp.maximum(d, 0.0, out=d); cp.sqrt(d, out=d)
            out[i:i + step] = d.min(1) if agg == "nearest" else d.mean(1)
            del a, d
        return out

    @staticmethod
    def typical(V, l1):
        """mean distance between pairs of a systematic sample of the searched cells"""
        S = V[::max(1, V.shape[0] // NS)][:NS]; m = S.shape[0]
        if l1:
            d = cp.zeros((m, m), dtype=cp.float32)
            for j in range(S.shape[1]): d += cp.abs(S[:, j:j + 1] - S[None, :, j])
        else:
            q = (S * S).sum(1); d = cp.sqrt(cp.maximum(q[:, None] + q[None, :] - 2.0 * (S @ S.T), 0.0))
        return float(d.sum()) / (m * (m - 1))

    # ------------------------------------------------------------------ one run
    def run(self, cfg, is_main=False):
        dims, D = self.dims, self.D; which = "old" if cfg["polar"] == "usual_grid" else "new"; coarse = cfg["cells"] == "x2"; land = cfg["land"]; ice = self.lands[land][2]
        idx = self.idx[land]; X = self.gE[which] if idx is None else self.gE[which][idx]; nS = int(X.shape[0]); I = self.gI if ice else None; inv = None
        if coarse:
            X, inv = self.coarsen(X, self.epix_g if idx is None else self.epix_g[idx])
            if ice: I, _ = self.coarsen(I, self.ipix_g)
        # ---- transformation
        ref = None; kind = cfg["transform"]
        if kind == "percentile":
            Bg = self.body_cells(which, coarse); ref = []
            for j in range(D):
                v = cp.concatenate([X[:, j]] + ([I[:, j]] if ice else []) + [Bg[:, j]]); ref.append(cp.sort(v[~cp.isnan(v)]))
        tX = self.tf(X, kind, ref); robust = cfg["scaling"] == "median_iqr"
        # ---- scaling and correlations, learned on the searched land (with the ice cells where the land says so)
        m, s, mu, cov = self.stats([tX] + ([self.tf(I, kind, ref)] if ice else []), robust); sd = np.sqrt(np.diag(cov))
        if not robust: m, s = mu, sd
        z = ~(sd > 0); sd = np.where(z, 1.0, sd); R = cov / np.outer(sd, sd); R[z, :] = 0.0; R[:, z] = 0.0; R[z, z] = 1.0; s = np.where(np.asarray(s) > 0, s, sd)
        # ---- variables kept
        v = cfg["variables"]
        if v == "all": keep = list(range(D))
        elif v.startswith("without_group_"): keep = [j for j in range(D) if self.gof[j] != v[len("without_group_"):]]
        else: keep = [j for j in range(D) if dims[j] != v[len("without_"):]]
        # ---- whitening
        w = cfg["whitening"]; l1 = w == "none_manhattan"; A = np.zeros((D, D))
        if w.startswith("none"): A[keep, keep] = 1.0
        else:
            for g, (a, b) in self.gr.items():
                kg = [j for j in keep if a <= j < b]
                if kg: A[np.ix_(kg, kg)] = whiten(R[np.ix_(kg, kg)], float(w.split("_")[1]))
        mg, sg, Ag = cp.asarray(m, dtype=cp.float32), cp.asarray(s, dtype=cp.float32), cp.asarray(A, dtype=cp.float32); kp = cp.asarray(np.array(keep))
        VE = (((tX - mg) / sg) @ Ag)[:, kp]; del tX
        # ---- weights of the groups
        kcol = np.ones(len(keep)); wt = cfg["weights"]; gcols = {g: [i for i, j in enumerate(keep) if a <= j < b] for g, (a, b) in self.gr.items()}; gcols = {g: c for g, c in gcols.items() if c}
        if wt != "as_is":
            share = {g: 1.0 / len(gcols) for g in gcols}
            if wt == "pca":
                ev, Vv = np.linalg.eigh(R[np.ix_(keep, keep)]); kq = ev > 1.0
                if not kq.any(): kq = ev >= ev.max()
                wv = (Vv[:, kq] ** 2) @ (ev[kq] / ev[kq].sum()); share = {g: float(wv[c].sum()) for g, c in gcols.items()}
            for g, c in gcols.items():
                tb = self.typical(VE[:, cp.asarray(np.array(c))], l1); kcol[c] = (share[g] * len(gcols) if l1 else np.sqrt(share[g] * len(gcols))) / (tb if tb > 0 else 1.0)
            VE = VE * cp.asarray(kcol, dtype=cp.float32)
        # ---- every target
        Tset = self.TT[(which, cfg.get("climate", "ours"))]; agg = cfg["distance"]; per = {}; k1 = int(np.ceil(0.01 * nS)); G = self.G
        RS = np.full((len(Tset), self.sc.size), np.nan, dtype=np.float32); RM = RS.copy(); sin, spos = self.sc_in[land], cp.asarray(self.sc_pos[land]); newmain = {}
        for k, (t, (Xt, pix)) in enumerate(Tset.items()):
            Xg = cp.asarray(Xt, dtype=cp.float32)
            if coarse: Xg, _ = self.coarsen(Xg, cp.asarray(pix))
            V = (((self.tf(Xg, kind, ref) - mg) / sg) @ Ag)[:, kp]
            if wt != "as_is": V = V * cp.asarray(kcol, dtype=cp.float32)
            VT = np.unique(np.round(cp.asnumpy(V), 6), axis=0); gpu_guard.wait_cool()
            di = self.dist(VE, VT, agg, l1)
            if coarse: di = di[inv]
            r = rank(di)
            if is_main: newmain[t] = di; RS[k, sin] = cp.asnumpy(r[spos]) * (100.0 / nS); per[t] = (1.0, 1.0, 0.0); continue
            dm = self.mainD[t] if idx is None else self.mainD[t][idx]; rm = rank(dm)
            a = r.astype(cp.float64); b = rm.astype(cp.float64); sa, sb = float(a.std()), float(b.std()); rc = float(((a - a.mean()) * (b - b.mean())).mean()) / (sa * sb) if sa > 0 and sb > 0 else 0.0
            top = cp.argpartition(di, k1)[:k1]; tm = cp.zeros(nS, dtype=cp.bool_); tm[cp.argpartition(dm, k1)[:k1]] = True; inter = int(tm[top].sum())
            b1, b0 = int(cp.argmin(di)), int(cp.argmin(dm))
            if idx is not None: b1, b0 = int(idx[b1]), int(idx[b0])
            per[t] = (rc, inter / (2 * k1 - inter), gc_km(dict(lat=G.lat[b1], lon=G.lon[b1]), dict(lat=G.lat[b0], lon=G.lon[b0])))
            RS[k, sin] = cp.asnumpy(r[spos]) * (100.0 / nS); RM[k, sin] = cp.asnumpy(rm[spos]) * (100.0 / nS); del di, r, rm, top, tm
        if is_main: self.mainD = newmain
        vv = np.array(list(per.values()))
        out = dict(r=round(float(np.median(vv[:, 0])), 4), r_min=round(float(vv[:, 0].min()), 4), j=round(float(np.median(vv[:, 1])), 4), km=round(float(np.median(vv[:, 2])), 1), same=int((vv[:, 2] == 0).sum()))
        for ek in EVALS: out[f"p_{ek}"], n = self.places(RS, ek); out["p_n"] = n if ek == "default" else out["p_n"]
        out["p_main_same_land"] = out["p_default"] if is_main else self.places(RM, "default")[0]
        del VE; cp.get_default_memory_pool().free_all_blocks(); return out

    def places(self, RS, ek):
        radius = {"radius_25": 25.0, "radius_50": 50.0, "radius_100": 100.0}.get(ek); recs = []
        for i, s in enumerate(self.sites):
            x = RS[:, self.nb[radius or R_KM.get(s["extent"], 25.0)][i]]; x = x[:, np.isfinite(x[0])]
            if x.shape[1] >= MIN_CELLS: recs.append(dict(s, score=float(np.median(np.median(x, axis=1)))))
        if not recs: return None, 0
        return round(float(np.mean([np.mean([recs[i]["score"] for i in g]) for g in clusters(recs)])), 2), len(recs)


def main(body, single, n, timing):
    try:
        import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
    except Exception: pass
    rest = float(os.environ.get("PIPE_REST", 0.5)); t0 = time.time(); M = Multi(body); res = os.path.join(HERE, "results")
    path = os.path.join(res, f"multiverse_{body}{PL.SUF}.jsonl"); main_cfg = M.cfg_of(0); mres = M.run(main_cfg, is_main=True)
    json.dump(dict(body=body, targets=list(M.mainD), stages=M.stages, sizes=M.sizes, total=M.total, seed=0, main=mres, note="line: i = index of the combination (numpy.unravel_index over sizes), o = position in the random order (-1 for a single change)"),
              open(os.path.join(res, f"multiverse_{body}{PL.SUF}_meta.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(body, "loaded", round(time.time() - t0), "s; combinations", M.total, M.sizes, "| our model: known places", mres["p_default"], flush=True)
    done = set()
    if os.path.exists(path):
        for l in open(path, encoding="utf-8"):
            try:
                if l.strip(): done.add(json.loads(l)["i"])
            except ValueError: pass          # a line cut off by a power loss: that combination is simply run again
    todo = []
    if single:
        for a, sz in enumerate(M.sizes):
            for j in range(1, sz): c = [0] * len(M.sizes); c[a] = j; todo.append((int(np.ravel_multi_index(c, M.sizes)), -1))
    if n: perm = np.random.default_rng(0).permutation(M.total); todo += [(int(perm[o]), o) for o in range(min(n, M.total))]
    f = None if timing else open(path, "a", encoding="utf-8"); secs = []; hardest = (0, None)
    for q, (i, o) in enumerate(todo):
        if i in done and not timing: continue
        if os.path.exists(STOP): print(body, "stop file found: leaving", flush=True); break
        cfg = M.cfg_of(i); gpu_guard.wait_memory(); gpu_guard.wait_cool(force=True); t1 = time.time()
        try: r = M.run(cfg)
        except cp.cuda.memory.OutOfMemoryError:
            cp.get_default_memory_pool().free_all_blocks(); print(body, "card memory full: retrying", flush=True); r = M.run(cfg)
        dt = time.time() - t1; secs.append(dt); done.add(i)
        if dt > hardest[0]: hardest = (dt, cfg)
        if f: f.write(json.dumps(dict(i=i, o=o, s=round(dt, 2), **r)) + "\n"); f.flush()
        if single or timing or q % 200 == 0:
            print(f"{body} {q+1}/{len(todo)} r {r['r']:.3f} J {r['j']:.2f} km {r['km']:.0f} places {r['p_default']} ({r['p_n']})  {dt:.1f}s  " + "; ".join(f"{k}={v}" for k, v in cfg.items() if v != main_cfg[k])[:170], flush=True)
        time.sleep(max(0.05, rest * dt))
    if secs:
        s = np.array(secs); print(body, f"runs {s.size}: median {np.median(s):.2f}s mean {s.mean():.2f}s max {s.max():.1f}s | hardest:", hardest[1], "| guard", gpu_guard.stats, flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]; n = int(a[a.index("--n") + 1]) if "--n" in a else 0
    for b in [x for x in a if x in ("moon", "mars")]:
        M_total = None
        main(b, "--single" in a, 10 ** 9 if "--all" in a else n, "--time" in a)
