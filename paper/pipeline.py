"""One pipeline for every sensitivity test (27 Dec 2026). Needs the GPU (CuPy).
    python paper/pipeline.py mars --single            every option alone, all other stages as in our model
    python paper/pipeline.py mars --random 600        600 random combinations of the options (seeded, resumable)
  -> paper/results/pipeline_<body>.json

The search is a chain of stages. Each stage has the option of our model (first in its list) and the alternatives that the
sensitivity tests tried. A run picks one option per stage, reruns every target on all ice-free land and is compared with
the map of our model by the same four numbers as before:
  rank correlation, overlap (Jaccard) of the best 1%, km the best cell moved, mean score of the known analogue places.

Stages, in the order of the search:
  input       values of the target (temperature error, other climate model, usual grid above 80 deg, cells with composition)
  variables   which variables enter (all; without one group; without one variable; one variable alone)
  land        the land of Earth on which the transformation and the scaling are learned
  transform   none, log of the skewed variables, percentile on Earth and the target world together
  scaling     mean and standard deviation, or median and interquartile range
  world       the world on which the scaling and the correlations are learned (Earth, target world, both)
  whitening   group by group (eigenvalue floor 0.10 / 0.01 / 0.25), none, all variables together
  weights     weights of the three groups
  grid        cell size (native, 2 and 4 times wider)
  distance    how the distance to a target is taken
  evaluation  how a known place is scored (changes only the fourth number)
Every run ranks the same 3,245,417 ice-free cells, so all runs can be compared; the land stage changes only what the
scaling is learned on. Where the ice sheets themselves would rank is a separate test (paper/ice_test.py).
"""
import glob, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
for _d in glob.glob(r"D:\subtitles\.venv\Lib\site-packages\nvidia\*\bin"):
    os.add_dll_directory(_d); os.environ["PATH"] = _d + os.pathsep + os.environ["PATH"]
import cupy as cp  # noqa: E402
cp.get_default_memory_pool().set_limit(size=int(float(os.environ.get('PIPE_GPU_GB', 2.0)) * 1024 ** 3))   # the card's memory also counts against Windows' memory
from analog_engine import Pairing, GROUP  # noqa: E402
TAG = os.environ.get("ANALOG_TARGETS", "")      # "all_zones": Mars targets are all proposed Exploration Zones (paper/all_zones.py), files get this suffix
if TAG == "all_zones": from all_zones import PairingAll as Pairing  # noqa: E402,F811
SUF = f"_{TAG}" if TAG else ""
from analyses import load_sites, EarthGeo, R_KM, MIN_CELLS  # noqa: E402
from validation_main import clusters, gc_km  # noqa: E402
import earth_filters as EF  # noqa: E402
import gpu_guard  # noqa: E402
PARENT = {"moon": "earth_moon", "mars": "earth_mars"}; NSIDE = {"moon": 256, "mars": 512}
STOP = os.path.join(ROOT, "cube", "_work", "PIPELINE_STOP")
FLOOR = 0.10; LOGGED = ("roughness_42km", "svf_30km", "FeO"); HPX = os.path.join(ROOT, "cube", "healpix"); OLD = os.path.join(ROOT, "cube", "_work", "head_layers")
FILTERS = {"bare_ground": "bare ground", "uv": "strong UV-B", "permafrost": "permafrost", "aridity": "hyper-arid", "saline": "saline or evaporite"}


def whiten(R, floor):
    ev, V = np.linalg.eigh(R); return V @ np.diag(np.maximum(ev, floor) ** -0.5) @ V.T


class Pipe:
    def __init__(self, body):
        self.body = body; P = self.P = Pairing(body); self.parent = PARENT[body]; c = self.c = P.cal(self.parent)
        self.dims = dims = c["dims"]; self.D = D = len(dims); self.n = n = P.n; rows = c["rows"]
        self.gr = {g: (v["a"], v["b"]) for g, v in c["groups"].items()}; self.gof = [GROUP[d] for d in dims]
        self.lo = lo = np.array([P.var[d]["lo"] for d in dims]); self.hi = hi = np.array([P.var[d]["hi"] for d in dims])
        self.comp = np.array([g == "composition" for g in self.gof]); self.G = EarthGeo(P)
        XE = P.E[rows].T.astype(np.float32); self.gE = {"new": cp.asarray(XE)}
        Bd = np.asarray(P.Bd[rows], dtype=np.float64); self.Bd = {"new": Bd}
        # ---- terrain as it was before the polar rebuild (usual grid above 80 deg), from the committed layers
        XO = XE.copy(); BO = Bd.copy()
        for j, d in enumerate(dims):
            fe = os.path.join(OLD, f"earth_{d}_nside1024.npy"); fb = os.path.join(OLD, f"{body}_{d}_nside{NSIDE[body]}.npy")
            if os.path.exists(fe) and os.path.exists(fb):
                v = (np.load(fe)[P.epix].astype(np.float64) - lo[j]) / (hi[j] - lo[j]); ok = np.isfinite(v); XO[ok, j] = v[ok]
                w = (np.load(fb).astype(np.float64) - lo[j]) / (hi[j] - lo[j]); ok = np.isfinite(w) & np.isfinite(Bd[j]); BO[j, ok] = w[ok]
        self.gE["old"] = cp.asarray(XO); self.Bd["old"] = BO; del XO
        # ---- ice-sheet cells (terrain and temperature only), as in ice_test.py
        L = lambda f: np.load(os.path.join(HPX, f"earth_{f}_nside1024.npy"), mmap_mode="r")
        from astropy_healpix import HEALPix
        N = 12 * 1024 ** 2; lon, lat = HEALPix(nside=1024, order="nested").healpix_to_lonlat(np.arange(N)); lat = lat.deg; lon = ((lon.deg + 180.0) % 360.0) - 180.0
        ok = np.ones(N, bool); nc = [j for j in range(D) if not self.comp[j]]
        for j in nc: ok &= np.isfinite(np.asarray(L(dims[j])))
        ok &= np.asarray(L("temp_level_support")) >= 0.5; ok[P.epix] = False; ok &= np.asarray(L("reference_mask")) < 0.5
        ipix = np.flatnonzero(ok & ((lat < -60.0) | ((lat > 59.5) & (lon > -74.0) & (lon < -11.0)))); XI = np.full((ipix.size, D), np.nan, dtype=np.float32)
        for j in nc: XI[:, j] = (np.asarray(L(dims[j])[ipix], dtype=np.float64) - lo[j]) / (hi[j] - lo[j])
        self.gI = cp.asarray(XI); self.ipix = ipix; del lon, lat, ok
        # ---- lands
        G = self.G; self.lands = {"ice_free": ("All ice-free land", None, False), "no_antarctica": ("Without Antarctica", G.lat > -60.0, False),
                                  "60S_60N": ("Only between 60S and 60N", np.abs(G.lat) < 60.0, False)}
        for k, lab in FILTERS.items(): self.lands[f"filter_{k}"] = (f"Only {lab}", np.asarray(EF._states_vec(k, P.epix) == "pass"), False)
        self.lands["with_ice"] = ("Ice-free land and the two ice sheets", None, True)
        # ---- targets and their versions
        self.tpix = {t: P.usable_pixels(self.parent, tgt["healpix_pixels"]) for t, tgt in P.targets.items()}
        self.T = {"main": {t: self.target_raw("new", p) for t, p in self.tpix.items()}}
        self.inputs = {"main": "As in our model", "level_minus5K": "Temperature level -5K", "level_plus5K": "Temperature level +5K", "usual_grid_80": "Usual grid above 80 deg"}
        self.T["usual_grid_80"] = {t: self.target_raw("old", p) for t, p in self.tpix.items()}
        if body == "mars":
            self.inputs["only_composition_cells"] = "Only target cells with composition"
            self.T["only_composition_cells"] = {t: self.target_raw("new", p, True) for t, p in self.tpix.items()}
            cache = os.path.join(ROOT, "cube", "_work", f"pipeline_climate_mars{SUF}.npz")   # the climate versions take minutes and much memory: computed once
            if os.path.exists(cache):
                z = np.load(cache, allow_pickle=True); cv = z["cv"].item()
            else:
                if TAG == "all_zones":
                    import all_zones as AZ; cv = AZ.climate_mcd({t: v[1] for t, v in self.T["main"].items()})
                else:
                    import climate_variants as CV; cv, _ = CV.variants({t: v[1] for t, v in self.T["main"].items()})
                np.savez(cache, cv=np.array(cv, dtype=object))
            tc = [dims.index(d) for d in ("temp_level", "temp_range_diurnal", "temp_range_seasonal")]
            for key, (label, vals) in cv.items():
                if key == "own": continue
                TX = {}
                for t, (X, pix) in self.T["main"].items():
                    X2 = X.copy(); X2[:, tc] = (vals[t] - lo[tc]) / (hi[tc] - lo[tc]); TX[t] = (X2, pix)
                self.T[f"climate_{key}"] = TX; self.inputs[f"climate_{key}"] = label.replace("Climate model: ", "")
        # ---- stages: option key -> label; the first option is our model
        var = {"all": "All variables"}
        for g in self.gr: var[f"without_group_{g}"] = f"Without {g}"
        for d in dims: var[f"without_{d}"] = f"Without {d}"
        for d in dims: var[f"only_{d}"] = f"Only {d}"
        wts = {"as_is": "As in our model", "equal_groups": "Equal groups", "pca": "Weights from principal components"}
        for g in self.gr:
            for k in (0.5, 2.0): wts[f"{g}_x{k}"] = f"{g} x{k}"
        self.stages = {
            "input": self.inputs, "variables": var, "land": {k: v[0] for k, v in self.lands.items()},
            "transform": {"none": "No transformation", "log": "Log of the skewed variables", "percentile": "Percentile on Earth and the target world"},
            "scaling": {"mean_sd": "Mean and standard deviation", "median_iqr": "Median and interquartile range"},
            "world": {"earth": "Learned on Earth", "target_world": "Learned on the target world", "both": "Learned on Earth and the target world"},
            "whitening": {"group_0.10": "Group by group, floor 0.10", **{f"group_{f/100:.2f}": f"Group by group, floor {f/100:.2f}" for f in range(1, 34) if f != 10}, "none": "No whitening", "all_variables": "All variables together"},
            "weights": wts, "grid": {"x1": "Native cells", "x2": "Cells 2 times wider", "x4": "Cells 4 times wider"},
            "distance": {"mean": "Mean Euclidean distance to the target cells", "centroid": "To the mean of the target", "median": "Median over the target cells", "nearest": "To the nearest target cell", "manhattan": "Manhattan distance"},
            "evaluation": {"default": "Median, radius by site type", "radius_25": "Every site 25 km", "radius_50": "Every site 50 km", "radius_100": "Every site 100 km", "mean": "Mean of the cells", "best_cell": "Best cell of the site"}}
        # ---- known places: one list of Earth cells, and the position of every site's cells inside it
        self.sites = sites = load_sites()[f"{body}_sites"]
        nb = {r: [G.cols_within(s["lat"], s["lon"], r) for s in sites] for r in (25.0, 50.0, 100.0)}
        self.sc = np.unique(np.concatenate([x for r in nb for x in nb[r]])); self.gsc = cp.asarray(self.sc)
        self.nb = {r: [np.searchsorted(self.sc, x) for x in nb[r]] for r in nb}
        self.Bd = {k: v.astype(np.float32) for k, v in self.Bd.items()}; P.E = None; P.Bd = None; import gc; gc.collect()   # free the processor's copies
        self.epix_g = cp.asarray(P.epix.astype(np.int64)); self.k1 = int(np.ceil(0.01 * n)); self.main = None; self._bodyg = {}

    def target_raw(self, which, pix, only_comp=False):
        """positions of the target's cells with the composition fill rule of the engine"""
        pix = np.asarray(pix, dtype=np.int64); X = np.array(self.Bd[which][:, pix].T, dtype=np.float64); comp = self.comp
        keep = np.isfinite(X[:, ~comp]).all(1); X = X[keep]; pix = pix[keep]
        if comp.any() and X.shape[0]:
            has = np.isfinite(X[:, comp]).all(1)
            if only_comp and has.any(): X = X[has]; pix = pix[has]
            elif has.any() and not has.all(): X[np.ix_(np.flatnonzero(~has), np.flatnonzero(comp))] = np.median(X[has][:, comp], axis=0)
        ok = np.isfinite(X).all(1); return X[ok], pix[ok]

    # ---------------------------------------------------------------- transformation
    def tf(self, X, kind, ref):
        """X: cupy (cells, D) positions; ref: list of sorted cupy columns of the land (for the percentile)"""
        if kind == "none": return X
        X = X.copy()
        for j, d in enumerate(self.dims):
            if kind == "log":
                if d not in LOGGED: continue
                raw = X[:, j] * float(self.hi[j] - self.lo[j]) + float(self.lo[j])
                X[:, j] = -cp.log(cp.maximum(1.0 - raw, 0.0) + 0.001) if d.startswith("svf") else cp.log(cp.maximum(raw, 0.0) + (1.0 if d.startswith("rough") else 0.1))
            else:
                bad = cp.isnan(X[:, j]); v = cp.searchsorted(ref[j], X[:, j], side="left").astype(X.dtype) / float(ref[j].size); v[bad] = cp.nan; X[:, j] = v
        return X

    # ---------------------------------------------------------------- mean, spread and covariance of a population
    def stats(self, parts, robust):
        """parts: list of cupy (cells, D) blocks (NaN allowed). Group-wise mean and covariance from the cells that have the whole
        group; cross-group covariance from the cells that have everything; with robust, median and IQR/1.349 per variable."""
        D = self.D; X = cp.concatenate(parts) if len(parts) > 1 else parts[0]
        full = X[~cp.isnan(X).any(1)].astype(cp.float64); mu = full.mean(0); cov = (full.T @ full) / full.shape[0] - cp.outer(mu, mu); del full
        mu = cp.asnumpy(mu); cov = cp.asnumpy(cov)
        for g, (a, b) in self.gr.items():
            Z = X[:, a:b]; Z = Z[~cp.isnan(Z).any(1)].astype(cp.float64); m = Z.mean(0)
            mu[a:b] = cp.asnumpy(m); cov[a:b, a:b] = cp.asnumpy((Z.T @ Z) / Z.shape[0] - cp.outer(m, m)); del Z
        m, s = mu.copy(), np.sqrt(np.diag(cov))
        if robust:
            for j in range(D):
                v = X[:, j]; q = cp.asnumpy(cp.percentile(v[~cp.isnan(v)], cp.asarray([25.0, 50.0, 75.0]))); m[j] = q[1]; s[j] = (q[2] - q[0]) / 1.349
        return m, s, mu, cov

    def calibrate(self, cfg):
        """returns the transformed Earth matrix (cupy), m, s, A and the kept columns"""
        dims, D = self.dims, self.D; _, sub, ice = self.lands[cfg["land"]]; E = self.gE["old" if cfg["input"] == "usual_grid_80" else "new"]
        land = E if sub is None else E[cp.asarray(sub)]; parts = [land] + ([self.gI] if ice else [])
        ref = None
        if cfg["transform"] == "percentile":
            ref = []
            wb = "old" if cfg["input"] == "usual_grid_80" else "new"      # both worlds together, as min-max does (27 Dec, the user's rule)
            if wb not in self._bodyg: self._bodyg[wb] = cp.asarray(np.ascontiguousarray(self.Bd[wb].T))
            for j in range(D):
                v = cp.concatenate([p[:, j] for p in parts] + [self._bodyg[wb][:, j]]); ref.append(cp.sort(v[~cp.isnan(v)]))
        tE = self.tf(E, cfg["transform"], ref); robust = cfg["scaling"] == "median_iqr"; pops = []
        if cfg["world"] in ("earth", "both"):
            tparts = [tE if sub is None else tE[cp.asarray(sub)]] + ([self.tf(self.gI, cfg["transform"], ref)] if ice else [])
            pops.append(self.stats(tparts, robust))
        if cfg["world"] in ("target_world", "both"):
            which = "old" if cfg["input"] == "usual_grid_80" else "new"
            if which not in self._bodyg: self._bodyg[which] = cp.asarray(np.ascontiguousarray(self.Bd[which].T))
            pops.append(self.stats([self.tf(self._bodyg[which], cfg["transform"], ref)], robust))
        m = np.mean([p[0] for p in pops], axis=0); s = np.mean([p[1] for p in pops], axis=0) if robust else None
        mu = np.mean([p[2] for p in pops], axis=0); M2 = np.mean([p[3] + np.outer(p[2], p[2]) for p in pops], axis=0); cov = M2 - np.outer(mu, mu); sd = np.sqrt(np.diag(cov))
        if not robust: m, s = mu, sd
        z = ~(sd > 0); sd = np.where(z, 1.0, sd); R = cov / np.outer(sd, sd); R[z, :] = 0.0; R[:, z] = 0.0; R[z, z] = 1.0   # a variable with no spread in this population
        s = np.where(np.asarray(s) > 0, s, sd)                                                                          # e.g. an interquartile range of zero
        # ---- variables kept
        v = cfg["variables"]
        if v == "all": keep = list(range(D))
        elif v.startswith("without_group_"): keep = [j for j in range(D) if self.gof[j] != v[len("without_group_"):]]
        elif v.startswith("without_"): keep = [j for j in range(D) if dims[j] != v[len("without_"):]]
        else: keep = [dims.index(v[len("only_"):])]
        # ---- whitening on the kept variables
        w = cfg["whitening"]; A = np.zeros((D, D))
        if w == "none": A[keep, keep] = 1.0
        elif w == "all_variables": A[np.ix_(keep, keep)] = whiten(R[np.ix_(keep, keep)], FLOOR)
        else:
            f = float(w.split("_")[1])
            for g, (a, b) in self.gr.items():
                kg = [j for j in keep if a <= j < b]
                if kg: A[np.ix_(kg, kg)] = whiten(R[np.ix_(kg, kg)], f)
        # ---- weights of the groups (columns after whitening)
        k = np.ones(D); wt = cfg["weights"]
        if wt == "equal_groups":
            for g, (a, b) in self.gr.items(): k[a:b] = 1.0 / self.c["groups"][g]["d_bar"]
        elif wt == "pca":
            # weights from the principal components of Earth's correlation matrix (components with eigenvalue above 1; a variable's weight is
            # its squared loading share in each component, weighted by the component's share of the retained variance); a group's weight is the
            # sum over its variables; groups are first brought to equal mean distance, then weighted (weights act on squared distances)
            ev, V = np.linalg.eigh(R[np.ix_(keep, keep)]); kp = ev > 1.0
            if not kp.any(): kp = ev >= ev.max()
            wv = (V[:, kp] ** 2) @ (ev[kp] / ev[kp].sum()); self.pca_weights = {}
            for g, (a, b) in self.gr.items():
                wg = float(sum(wv[i] for i, j in enumerate(keep) if a <= j < b)); self.pca_weights[g] = round(wg, 4)
                k[a:b] = np.sqrt(wg * len(self.gr)) / self.c["groups"][g]["d_bar"]
        elif wt != "as_is":
            g, x = wt.rsplit("_x", 1); a, b = self.gr[g]; k[a:b] = float(x)
        return tE, ref, m, s, (A @ np.diag(k)), np.array(keep)

    # ---------------------------------------------------------------- distance on the card
    @staticmethod
    def dist(A, T, how):
        Tg = cp.asarray(T, dtype=cp.float32); nt = Tg.shape[0]
        if how == "centroid": Tg = Tg.mean(0, keepdims=True); nt = 1
        centre = Tg.mean(0); Tg = Tg - centre; t2 = (Tg * Tg).sum(1); out = cp.empty(A.shape[0], dtype=cp.float32)
        step = max(1, min(400_000, int(2.0e8 // (4 * nt * (2 if how == "median" else 1)))))
        for i in range(0, A.shape[0], step):
            gpu_guard.wait_cool()
            a = A[i:i + step] - centre
            if how == "manhattan":
                d = cp.zeros((a.shape[0], nt), dtype=cp.float32)
                for j in range(a.shape[1]): d += cp.abs(a[:, j:j + 1] - Tg[None, :, j])
            else:
                d = (a * a).sum(1)[:, None] + t2[None, :] - 2.0 * (a @ Tg.T); cp.maximum(d, 0.0, out=d); cp.sqrt(d, out=d)
            out[i:i + step] = d.min(1) if how == "nearest" else cp.median(d, axis=1) if how == "median" else d.mean(1)
            del a, d
        return out

    # ---------------------------------------------------------------- one run
    def run(self, cfg):
        n = self.n; tE, ref, m, s, A, keep = self.calibrate(cfg); mg, sg, Ag = cp.asarray(m, dtype=cp.float32), cp.asarray(s, dtype=cp.float32), cp.asarray(A, dtype=cp.float32)
        VE = (((tE - mg) / sg) @ Ag)[:, keep]; del tE
        kc = {"x1": 0, "x2": 1, "x4": 2}[cfg["grid"]]
        if kc:
            _, inv = cp.unique(self.epix_g >> (2 * kc), return_inverse=True); cnt = cp.bincount(inv).astype(cp.float32)
            VE = cp.stack([cp.bincount(inv, weights=VE[:, j]).astype(cp.float32) / cnt for j in range(VE.shape[1])], axis=1)
        sh = np.zeros(self.D); jt = self.dims.index("temp_level")
        if cfg["input"].startswith("level_"): sh[jt] = (-5.0 if "minus" in cfg["input"] else 5.0) / (self.hi[jt] - self.lo[jt])
        Tset = self.T.get(cfg["input"], self.T["main"]); how = cfg["distance"]; per = {}; RS = np.empty((len(Tset), self.sc.size), dtype=np.float32)
        for k, (t, (X, pix)) in enumerate(Tset.items()):
            V = cp.asnumpy(((self.tf(cp.asarray(X + sh, dtype=cp.float32), cfg["transform"], ref) - mg) / sg) @ Ag)[:, keep].astype(np.float64)
            if kc:
                _, ti = np.unique(pix >> (2 * kc), return_inverse=True); V = np.column_stack([np.bincount(ti, weights=V[:, j]) / np.bincount(ti) for j in range(V.shape[1])])
            VT = np.unique(np.round(V.astype(np.float32), 6), axis=0)
            gpu_guard.wait_cool()
            di = self.dist(VE, VT, how)
            if kc: di = di[inv]
            r = cp.searchsorted(cp.sort(di), di, side="left").astype(cp.float32)          # rank: cells with a smaller distance
            top = cp.argpartition(di, self.k1)[:self.k1]; best = int(cp.argmin(di)); RS[k] = cp.asnumpy(r[self.gsc]) * (100.0 / n)
            if self.main is None or cfg is self.main_cfg:
                tm = cp.zeros(n, dtype=cp.bool_); tm[top] = True; self._new_main[t] = dict(r=r, top=tm, best=best, rm=float(r.astype(cp.float64).mean()), rs=float(r.astype(cp.float64).std()))
                per[t] = (1.0, 1.0, 0.0); continue
            M = self.main[t]; r64 = r.astype(cp.float64); rc = float((((r64 - r64.mean()) * (M["r"].astype(cp.float64) - M["rm"])).mean()) / (r64.std() * M["rs"])) if float(r64.std()) > 0 else 0.0
            inter = int(M["top"][top].sum()); G = self.G
            per[t] = (rc, inter / (2 * self.k1 - inter), gc_km(dict(lat=G.lat[best], lon=G.lon[best]), dict(lat=G.lat[M["best"]], lon=G.lon[M["best"]])))
            del di, r, top
        v = np.array(list(per.values()))
        out = dict(rank_correlation=round(float(np.median(v[:, 0])), 4), rank_correlation_min=round(float(v[:, 0].min()), 4), jaccard_best_1=round(float(np.median(v[:, 1])), 4),
                   best_cell_moved_km=round(float(np.median(v[:, 2])), 1), same_best_cell=int((v[:, 2] == 0).sum()), targets=len(per))
        for ek in self.stages["evaluation"]: out[f"places_{ek}"] = self.places(RS, ek)
        out["known_places"] = out[f"places_{cfg['evaluation']}"]
        del VE; cp.get_default_memory_pool().free_all_blocks(); return out

    def places(self, RS, ek):
        radius = {"radius_25": 25.0, "radius_50": 50.0, "radius_100": 100.0}.get(ek); recs = []
        for i, s in enumerate(self.sites):
            cc = self.nb[radius or R_KM.get(s["extent"], 25.0)][i]
            if cc.size < MIN_CELLS: continue
            x = RS[:, cc]; recs.append(dict(s, score=float(np.median(x.min(1) if ek == "best_cell" else x.mean(1) if ek == "mean" else np.median(x, axis=1)))))
        cs = np.array([np.mean([recs[i]["score"] for i in g]) for g in clusters(recs)]); return round(float(cs.mean()), 2)

    def set_main(self):
        self.main_cfg = {k: next(iter(v)) for k, v in self.stages.items()}; self._new_main = {}; out = self.run(self.main_cfg); self.main = self._new_main; return out


def main(body, single, n_random, seed=0):
    try:   # below-normal priority, so the desktop stays responsive while this runs
        import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
    except Exception: pass
    rest = float(os.environ.get("PIPE_REST", 0.5))   # after every run the card rests for this share of the run's time
    t0 = time.time(); pipe = Pipe(body); path = os.path.join(HERE, "results", f"pipeline_{body}.json")
    print(body, "loaded", round(time.time() - t0), "s", {k: len(v) for k, v in pipe.stages.items()}, flush=True)
    doc = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else dict(body=body, stages=pipe.stages, runs=[])
    doc["stages"] = pipe.stages; key = lambda c: "|".join(c[k] for k in pipe.stages); done = {key(r["config"]) for r in doc["runs"]}
    m = pipe.set_main(); doc["main"] = dict(config=pipe.main_cfg, **m); print(body, "our model: known places", m["known_places"], flush=True)
    todo = []
    if single:
        for st, opts in pipe.stages.items():
            for o in list(opts)[1:]: todo.append(("single", dict(pipe.main_cfg, **{st: o})))
    rng = np.random.default_rng(seed)
    for _ in range(n_random): todo.append(("random", {st: str(rng.choice(list(opts))) for st, opts in pipe.stages.items()}))
    for i, (kind, cfg) in enumerate(todo):
        if key(cfg) in done: continue
        if os.path.exists(STOP):   # clean stop between two runs: create the file cube/_work/PIPELINE_STOP
            print(body, "stop file found: saving and leaving", flush=True); break
        if os.environ.get("PIPE_DEBUG"): print("start", cfg, flush=True)
        gpu_guard.wait_memory(); gpu_guard.wait_cool(force=True); t1 = time.time()
        try: res = pipe.run(cfg)
        except cp.cuda.memory.OutOfMemoryError:   # the card's memory cap was reached: empty the pool and try once more
            cp.get_default_memory_pool().free_all_blocks(); print(body, "card memory full: retrying", flush=True); res = pipe.run(cfg)
        done.add(key(cfg)); doc["runs"].append(dict(kind=kind, config=cfg, seconds=round(time.time() - t1, 1), **res))
        ch = [f"{k}={v}" for k, v in cfg.items() if v != pipe.main_cfg[k]]
        print(f"{body} {i+1}/{len(todo)} {kind} r {res['rank_correlation']:.3f} J {res['jaccard_best_1']:.2f} moved {res['best_cell_moved_km']:.0f} places {res['known_places']}  {time.time()-t1:.0f}s  {'; '.join(ch)[:150]}", flush=True)
        time.sleep(max(0.3, rest * (time.time() - t1)))
        if i % 10 == 0 or i == len(todo) - 1: json.dump(doc, open(path, "w", encoding="utf-8"), indent=0, ensure_ascii=False)
    print(body, "GPU guard:", gpu_guard.stats, flush=True)
    doc["seconds_last_call"] = round(time.time() - t0, 1); json.dump(doc, open(path, "w", encoding="utf-8"), indent=0, ensure_ascii=False)


if __name__ == "__main__":
    a = sys.argv[1:]; nr = int(a[a.index("--random") + 1]) if "--random" in a else 0
    for b in ([x for x in a if x in ("moon", "mars")] or ["moon", "mars"]): main(b, "--single" in a, nr)
