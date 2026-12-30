"""Usage: python paper/sigma_dissimilarity.py <repo root> paper/results/sigma_dissimilarity.json

Literature entry 15 check (Fitzpatrick & Dunn 2019; Mahony et al. 2017), 14 Dec 2026.
Mahony/Fitzpatrick 'sigma dissimilarity' for our targets.
Target spread (its own cells) plays the role of interannual variability:
sigma of an Earth cell = how unusual it would be as one more cell of the target."""
import os, sys, json, numpy as np
from scipy.stats import chi, norm
from scipy.special import ndtri_exp
ROOT = sys.argv[1]; sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
from astropy_healpix import HEALPix; import astropy.units as u
hp = HEALPix(nside=1024, order="nested")

def sigma_of(X, mu, Sinv, D):
    d = X - mu
    md = np.sqrt(np.einsum("ij,jk,ik->i", d, Sinv, d))
    ls = chi.logsf(md, D)                     # log P(chi_D > md), no underflow
    return -ndtri_exp(ls - np.log(2.0)), md   # sigma with the same two-sided tail        # Mahony 2017: sigma = chi_1^-1( chi_D(md) )

def stats(VT, VE, D, ridge=1e-3):
    mu = VT.mean(0); S = np.cov(VT.T)
    lam = np.linalg.eigvalsh(S)
    S = S + ridge * np.trace(S) / D * np.eye(D)
    Sinv = np.linalg.inv(S)
    sT, _ = sigma_of(VT, mu, Sinv, D)
    best = np.inf; n2 = 0; n4 = 0; arg = -1
    for i in range(0, VE.shape[0], 500_000):
        s, _ = sigma_of(VE[i:i+500_000].astype(np.float64), mu, Sinv, D)
        j = int(np.argmin(s));
        if s[j] < best: best, arg = float(s[j]), i + j
        n2 += int((s <= 2).sum()); n4 += int((s <= 4).sum())
    return dict(n_cells=len(VT), own_median=float(np.median(sT)), best=best, arg=arg, n2=n2, n4=n4, cond=float(lam.max()/max(lam.min(),1e-12)))

out = {}
for body in ("mars", "moon"):
    P = Pairing(body)
    for t, tgt in P.targets.items():
        parent = P.ranking(t, tgt["primary_construction"], "all_variables")[1]
        c = P.cal(parent); D = len(c["dims"])
        prow = [P.names.index(d) for d in P.parents[parent]["dimensions"]]
        pix = np.asarray(tgt["healpix_pixels"], dtype=np.int64)
        pix = pix[np.isfinite(P.Bd[prow][:, pix]).all(0)]
        VT, _ = P.body_vectors(c, pix)
        VE = P.earth_vectors(parent)
        if len(VT) < 3 * D:
            print(f"{body:4s} {t:30s} D={D} cells={len(VT):4d}  too few cells to estimate a {D}x{D} spread (need about {3*D})"); out[f"{body}:{t}"] = dict(n_cells=len(VT), dims=D, skipped=True); continue
        r = stats(VT.astype(np.float64), VE, D)
        lo, la = hp.healpix_to_lonlat(P.epix[r["arg"]]); r["best_lat"] = round(float(la.to(u.deg).value), 2); r["best_lon"] = round(float(lo.to(u.deg).wrap_at(180*u.deg).value), 2)
        r["dims"] = D; out[f"{body}:{t}"] = r
        print(f"{body:4s} {t:30s} D={D} cells={r['n_cells']:4d} own-median {r['own_median']:.2f}s  best Earth {r['best']:7.1f}s at {r['best_lat']},{r['best_lon']}  Earth cells <=2s {r['n2']}  <=4s {r['n4']}", flush=True)
    if body == "mars":
        # positive control: an Earth patch (Yungay, 25 km) as the "target", its own 60 km neighbourhood removed from the pool
        parent = P.ranking(list(P.targets)[0], P.targets[list(P.targets)[0]]["primary_construction"], "all_variables")[1]
        VE = P.earth_vectors(parent); D = VE.shape[1]
        lo, la = hp.healpix_to_lonlat(P.epix); la = la.to(u.deg).value; lo = lo.to(u.deg).wrap_at(180*u.deg).value
        def km(a, b):
            p1, l1, p2, l2 = map(np.radians, (a, b, -24.08, -70.0))
            return 6371 * np.arccos(np.clip(np.sin(p1)*np.sin(p2) + np.cos(p1)*np.cos(p2)*np.cos(l1-l2), -1, 1))
        dk = km(la, lo); patch = dk <= 25; keep = dk > 60
        r = stats(VE[patch].astype(np.float64), VE[keep], D)
        print(f"CONTROL Yungay 25 km patch, D={D} cells={r['n_cells']} own-median {r['own_median']:.2f}s  best elsewhere {r['best']:.2f}s  Earth cells <=2s {r['n2']}  <=4s {r['n4']}")
        out["control:yungay"] = r
    del P
json.dump(out, open(sys.argv[2], "w"), indent=1)
