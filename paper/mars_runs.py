"""The targets of the paper's Section 3.1 scripts and figures (30 Dec 2026).

The Moon: the nine preset regions, real engine runs in runs/. Mars: all 47 proposed Exploration Zones, searched on the fast path
(paper/mars_all_zones.py), which gives the engine's own best cells, sites and DI (checked against nine real engine runs).
    from mars_runs import moon_dirs, zones, zone_maps
"""
import glob, json, os
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def moon_dirs():
    return [d.replace(os.sep, "/") for d in sorted(glob.glob(os.path.join(ROOT, "runs", "moon_*__all_variables")))]


def zones():
    """the 47 zones in the order of the rank maps, with 'no' = their number from west to east (the number used in the paper)"""
    z = [r for r in json.load(open(os.path.join(ROOT, "paper", "results", "mars_all_zones.json"), encoding="utf-8"))["zones"] if r["usable"]]
    for r in z: r["lon180"] = (r["lon"] + 180.0) % 360.0 - 180.0
    for i, k in enumerate(sorted(range(len(z)), key=lambda k: (z[k]["lon180"], z[k]["lat"]))): z[k]["no"] = i + 1
    return z


def zone_maps():
    """yields (zone, rank map of the whole Earth grid as a fraction 0-1, NaN where a cell is not ranked), one zone at a time"""
    R = np.load(os.path.join(ROOT, "cube", "_work", "mars_all_zones", "standing32.npy"), mmap_mode="r"); px = np.load(os.path.join(ROOT, "cube", "_work", "mars_all_zones", "standing.npz"), allow_pickle=True)["epix"]
    Z = zones(); assert R.shape[0] == len(Z)
    for i, z in enumerate(Z):
        full = np.full(12 * 1024 ** 2, np.nan, dtype=np.float32); full[px] = np.asarray(R[i]) * np.float32(0.01); yield z, full
