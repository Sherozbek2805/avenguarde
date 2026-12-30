"""Usage: python paper/collinearity_check.py  ->  paper/results/collinearity_check.json

Literature entry 25 check (Dormann et al. 2013), 15 Dec 2026. For the full variable set of each
pairing (earth_moon, earth_mars), on Earth (300,000 random complete cells), on the body (all
complete cells) and after our whitening (Earth): pairs with |r| >= 0.7 (Dormann's rule), the
largest |r|, VIF per variable (diagonal of the inverse correlation matrix; Dormann: >10 is
severe; we used 5 in VARIABLES.md B8) and the condition number (sqrt of largest / smallest
eigenvalue of the correlation matrix; Dormann: >30 severe, trouble from 10). Also: how different
the correlation structure is between Earth and the body (Dormann's warning that collinearity
changes between regions) = number of pairs whose r differs by more than 0.4."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "engine"))
from analog_engine import Pairing
def diag(X, dims):
    X = X[np.isfinite(X).all(1)]; R = np.corrcoef(X.T); ev = np.linalg.eigvalsh(R)
    vif = np.diag(np.linalg.inv(R)); iu = np.triu_indices(len(dims), 1)
    pairs = [(dims[i], dims[j], round(float(R[i, j]), 2)) for i, j in zip(*iu) if abs(R[i, j]) >= 0.7]
    return R, dict(cells=int(len(X)), pairs_r_ge_0p7=pairs, max_abs_r=round(float(np.abs(R[iu]).max()), 2),
                   vif={d: round(float(v), 1) for d, v in zip(dims, vif)}, condition_number=round(float(np.sqrt(ev.max() / ev.min())), 1))
rng = np.random.default_rng(0); res = {}
for body in ("moon", "mars"):
    P = Pairing(body); sid = f"earth_{body}"
    c = P.cal(sid); dims = c["dims"]
    idx = np.sort(rng.choice(P.n, 300_000, replace=False))
    XE = P.E[c["rows"]][:, idx].T.astype(np.float64)
    XB = P.Bd[c["rows"]].T.astype(np.float64)
    RE, dE = diag(XE, dims); RB, dB = diag(XB, dims)
    VW = P.earth_vectors(sid)[idx].astype(np.float64); _, dW = diag(VW, [f"w{i}" for i in range(len(dims))])
    iu = np.triu_indices(len(dims), 1); diff = np.abs(RE - RB)[iu]
    flips = [(dims[i], dims[j], round(float(RE[i, j]), 2), round(float(RB[i, j]), 2)) for i, j in zip(*iu) if abs(RE[i, j] - RB[i, j]) > 0.4]
    res[body] = dict(set=sid, dims=dims, earth=dE, body=dB, earth_after_whitening=dict(max_abs_r=dW["max_abs_r"], condition_number=dW["condition_number"]),
                     structure_change=dict(median_abs_r_difference=round(float(np.median(diff)), 2), pairs_differing_gt_0p4=flips))
    print(body, json.dumps(res[body], indent=1), flush=True)
json.dump(res, open(os.path.join(HERE, "results", "collinearity_check.json"), "w"), indent=1); print("saved")
