"""
B44 -- the Moon's TRUE time-average surface temperature from the Diviner GCP.
    python build/diviner_tbol_mean.py

WHY. The Moon's temp_level was (tbol_max + tbol_min)/2, a MIDPOINT, while
Earth (MODIS, mean of 4 overpasses) and Mars (KRC, mean of 12 local times)
carry an AVERAGE of their samples. Williams et al. 2017 give the true
time-mean: 215.5 K at the equator and 104 K poleward of 85 deg; our midpoint
was 243 K and 129.5 K there (paper/diviner_check.py, literature entry 22).

HOW. The GCP holds tbol in 96 local-time bins (0.25 h) per 0.5-degree cell.
Per cell: bins with fill (-9999 unknown, -9998 invalid) are filled by LINEAR
INTERPOLATION ALONG LOCAL TIME ON A CIRCLE (the day wraps from 23.875 h to
0.125 h), then the 96 values are averaged. Equal bins = equal time, so this is
the time-average of one lunar day. Negative brightness temperatures are valid
data and kept, as in build/diviner_tbol.py.

Also written: the plain mean of the AVAILABLE bins (no interpolation) and the
longest gap per cell, so the effect of filling is visible.

OUTPUT cube/diviner/diviner_tbol_mean_0p5deg.npy (row 0 = north, lon -180..180),
       diviner_tbol_mean_raw_0p5deg.npy, diviner_tbol_maxgap_0p5deg.npy,
       diviner_tbol_mean_summary.json
"""
import io, json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cubelib as C
from diviner_tbol import read_band, BANDS, GCP, OUT, FILL, NLT

def longest_gap(miss):
    """longest run of True along axis 1, on a circle."""
    m2 = np.concatenate([miss, miss], axis=1).astype(np.int8)
    best = np.zeros(miss.shape[0], dtype=np.int16); run = np.zeros(miss.shape[0], dtype=np.int16)
    for k in range(m2.shape[1]):
        run = np.where(m2[:, k] == 1, run + 1, 0); best = np.maximum(best, run)
    return np.minimum(best, miss.shape[1])

def main():
    t0 = time.perf_counter()
    gmean = np.full((360, 720), np.nan); graw = np.full((360, 720), np.nan); ggap = np.full((360, 720), np.nan)
    ltc = 0.125 + 0.25 * np.arange(NLT)
    for i, b in enumerate(BANDS, 1):
        lon, lat, lt, tb = read_band(os.path.join(GCP, f"global_cumul_avg_cyl_{b}_002.tab"))
        v = np.where(np.isin(tb, FILL), np.nan, tb)
        li = np.rint((lat + 90.0 - 0.25) / 0.5).astype(np.int64)
        oi = np.rint((lon + 180.0 - 0.25) / 0.5).astype(np.int64) % 720
        ti = np.rint((lt - 0.125) / 0.25).astype(np.int64)
        assert ti.min() == 0 and ti.max() == NLT - 1
        rows = np.unique(li)
        Y = np.full((rows.size, 720, NLT), np.nan)
        Y[np.searchsorted(rows, li), oi, ti] = v
        Y = Y.reshape(-1, NLT)
        miss = ~np.isfinite(Y)
        raw = np.where(miss.all(1), np.nan, np.nanmean(np.where(miss, np.nan, Y), axis=1))
        filled = Y.copy()
        for r in np.where(miss.any(1) & ~miss.all(1))[0]:
            ok = ~miss[r]
            filled[r, ~ok] = np.interp(ltc[~ok], ltc[ok], Y[r, ok], period=24.0)
        mean = np.where(miss.all(1), np.nan, filled.mean(1))
        gap = longest_gap(miss).astype(float)
        for arr, g in ((mean, gmean), (raw, graw), (gap, ggap)):
            g[rows[:, None], np.arange(720)[None, :]] = arr.reshape(rows.size, 720)
        print(f"  [{i:2d}/18] {b}  {time.perf_counter()-t0:6.1f} s", flush=True)
    gmean, graw, ggap = gmean[::-1], graw[::-1], ggap[::-1]      # row 0 = north
    tmax = np.load(os.path.join(OUT, "diviner_tbol_max_0p5deg.npy")).astype(float)
    tmin = np.load(os.path.join(OUT, "diviner_tbol_min_0p5deg.npy")).astype(float)
    mid = (tmax + tmin) / 2
    lat = 89.75 - 0.5 * np.arange(360); W = np.cos(np.radians(lat))[:, None] * np.ones((1, 720)); L = lat[:, None] * np.ones((1, 720))
    def zone(a, sel): return round(float((a[sel] * W[sel]).sum() / W[sel].sum()), 1)
    chk = {}
    for nm, sel, paper in (("equator_5deg", np.abs(L) <= 5, 215.5), ("poleward_85", np.abs(L) >= 85, 104.0)):
        chk[nm] = dict(williams2017=paper, true_mean=zone(gmean, sel), mean_of_available_bins=zone(graw, sel), midpoint_old=zone(mid, sel))
    v = np.isfinite(gmean)
    summ = dict(grid="360 x 720, 0.5 deg, row 0 = north, lon -180..180", unit="K",
                valid_fraction=round(float(v.mean()), 6),
                tbol_mean=dict(min=float(np.nanmin(gmean)), p50=float(np.nanmedian(gmean)), max=float(np.nanmax(gmean))),
                mean_inside_min_max=bool(np.all((gmean[v] >= tmin[v] - 1e-3) & (gmean[v] <= tmax[v] + 1e-3))),
                longest_gap_bins=dict(p50=float(np.nanmedian(ggap)), p99=float(np.nanpercentile(ggap, 99)), max=float(np.nanmax(ggap))),
                filled_minus_raw_K=dict(p50=float(np.nanmedian(gmean - graw)), p1=float(np.nanpercentile(gmean - graw, 1)), p99=float(np.nanpercentile(gmean - graw, 99))),
                midpoint_minus_mean_K=dict(p50=float(np.nanmedian(mid - gmean)), min=float(np.nanmin(mid - gmean)), max=float(np.nanmax(mid - gmean))),
                check_vs_williams2017=chk, method="96 local-time bins; gaps filled by circular linear interpolation; plain mean",
                elapsed_s=round(time.perf_counter() - t0, 1))
    print(json.dumps(summ, indent=1))
    for nm, arr in (("mean", gmean), ("mean_raw", graw), ("maxgap", ggap)):
        C.atomic_save(os.path.join(OUT, f"diviner_tbol_{nm}_0p5deg.npy"), arr.astype(np.float32))
    io.open(os.path.join(OUT, "diviner_tbol_mean_summary.json"), "w", encoding="utf-8", newline="\n").write(json.dumps(summ, indent=1))
    return 0

if __name__ == "__main__":
    sys.exit(main())
