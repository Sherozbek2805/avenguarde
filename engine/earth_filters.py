"""
EARTH-ONLY FILTERS -- a screen applied AFTER ranking (VARIABLES.md B41, 14 Dec 2026).

A filter never changes a DI, a rank, a patch or the order of the sites. It only says, for an
Earth cell, pass / fail / unknown, and lets a reader hide sites that fail a filter they chose.
Missing data is UNKNOWN, never fail. The saline filter is positive-only: pass or unknown.

    import earth_filters as EF
    EF.states([pix1, pix2])                     # {pixel: {filter: {value, support, state}}}
    EF.screen(doc["sites"], {"aridity": "pass", "permafrost": "not_fail"})

The layers are built by build/filters_earth.py; the rules are read from the cube manifest,
so this file holds no threshold of its own (only SUPPORT_MIN, as in the builder).
"""
import io
import json
import os
import re

import numpy as np

ROOT = os.environ.get("ANALOG_ROOT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HP = os.path.join(ROOT, "cube", "healpix")

# short name -> manifest key. Order is the order shown.
FILTERS = {"permafrost": "earth_filter_permafrost",
           "aridity": "earth_filter_aridity_index",
           "bare_ground": "earth_filter_bare_fraction",
           "saline": "earth_filter_saline_fraction",
           "uv": "earth_filter_uvb_dose"}          # added 14 Dec 2026 (B42)
SUPPORT_MIN = 0.5                     # as in build/filters_earth.py
REQUIRE = ("pass", "not_fail")        # what a reader may ask of a site for one filter

_cache = {}


def _man():
    if "man" not in _cache:
        _cache["man"] = json.load(io.open(os.path.join(ROOT, "cube", "cube_manifest.json"), encoding="utf-8"))["layers"]
    return _cache["man"]


def available():
    """the filters whose layer is on disk (a copy of the repository may lack the arrays)"""
    man = _man()
    return [n for n, k in FILTERS.items() if k in man and os.path.exists(os.path.join(ROOT, man[k]["file"]))]


def _arrays(name):
    if name not in _cache:
        e = _man()[FILTERS[name]]
        ld = lambda key: np.load(os.path.join(ROOT, e[key]), mmap_mode="r") if e.get(key) else None
        _cache[name] = dict(value=ld("file"), support=ld("support_file"), evidence=ld("evidence_file"))
    return _cache[name]


def _rule(name):
    """(op, threshold) parsed from the manifest's filter_rule.pass_if, e.g. "value >= 0.5" """
    key = "rule_" + name
    if key not in _cache:
        m = re.fullmatch(r"\s*value\s*(>=|<=|<|>)\s*([0-9.eE+-]+)\s*", _man()[FILTERS[name]]["filter_rule"]["pass_if"])
        if not m:
            raise ValueError(f"cannot read the pass rule of {name}")
        _cache[key] = (m.group(1), float(m.group(2)))
    return _cache[key]


_OPS = {">=": np.greater_equal, "<=": np.less_equal, ">": np.greater, "<": np.less}


def _states_vec(name, px):
    """state of each pixel in px: an array of 'pass' / 'fail' / 'unknown'"""
    A = _arrays(name)
    if name == "saline":                                   # positive-only: any evidence is pass, else unknown
        return np.where(np.asarray(A["evidence"][px]) > 0, "pass", "unknown")
    v = np.asarray(A["value"][px], dtype=np.float64)
    s = np.ones_like(v) if A["support"] is None else np.asarray(A["support"][px], dtype=np.float64)
    ok = np.isfinite(v) & np.isfinite(s) & (s >= SUPPORT_MIN)
    op, thr = _rule(name)
    with np.errstate(invalid="ignore"):
        good = _OPS[op](v, thr)
    return np.where(~ok, "unknown", np.where(good, "pass", "fail"))


def at(pixel):
    """{filter: {value, support, state}} for one Earth HEALPix pixel (nside 1024, nested)."""
    out = {}
    px = np.array([int(pixel)], dtype=np.int64)
    for n in available():
        A = _arrays(n)
        v = float(A["value"][px[0]])
        s = None if A["support"] is None else float(A["support"][px[0]])
        out[n] = dict(value=round(v, 4) if np.isfinite(v) else None,
                      support=round(s, 3) if s is not None and np.isfinite(s) else None,
                      state=str(_states_vec(n, px)[0]))
        if n == "saline":
            out[n]["evidence"] = {0: None, 1: "salinity_map", 2: "glim_evaporite", 3: "both"}[int(A["evidence"][px[0]])]
    return out


def states(pixels):
    return {int(p): at(int(p)) for p in pixels}


def definitions():
    """what each filter means, read from the manifest; goes into run.earth_filters"""
    man = _man()
    out = []
    for n in available():
        e = man[FILTERS[n]]
        out.append(dict(name=n, layer=FILTERS[n], rule=e.get("filter_rule"), units=e.get("units"),
                        positive_only=n == "saline", coverage=e.get("coverage_note"),
                        sources=[s.get("citation") or s.get("name") for s in e.get("sources", [])] if isinstance(e.get("sources"), list) else e.get("sources")))
    return out


def run_block(cells_pixels=None):
    """run-level block: definitions + the share of each state among the given cells (e.g. the best 1%)"""
    blk = dict(applied="after ranking; never changes a DI, a rank, a patch or the order of the sites",
               unknown_rule="missing data is unknown, never fail; saline is positive-only (pass or unknown)",
               support_min=SUPPORT_MIN, filters=definitions())
    if cells_pixels is not None and len(cells_pixels):
        px = np.asarray(cells_pixels, dtype=np.int64)
        share = {}
        for n in available():
            st = _states_vec(n, px)
            share[n] = {k: round(float(np.mean(st == k)), 4) for k in ("pass", "fail", "unknown")}
        blk["best_share_cells"] = int(px.size)
        blk["best_share_states"] = share
    return blk


def screen(sites, require):
    """
    The sites a reader keeps under the filters they chose, IN THE ORIGINAL ORDER AND WITH THE ORIGINAL RANK NUMBERS.
    require: {filter: "pass" | "not_fail"}. "not_fail" keeps pass and unknown; "pass" keeps pass only.
    Works on any output.json, old or new: states are read from each site's healpix_pixel.
    """
    bad = [n for n in require if n not in FILTERS]
    if bad:
        raise ValueError(f"unknown filter(s) {bad}; known: {list(FILTERS)}")
    bad = [r for r in require.values() if r not in REQUIRE]
    if bad:
        raise ValueError(f"require must be one of {REQUIRE}")
    kept, dropped = [], []
    for s in sites:
        f = s.get("earth_filters") or at(int(s["healpix_pixel"]))
        st = {n: (f.get(n) or {}).get("state", "unknown") for n in require}      # a filter not on disk counts as unknown
        ok = all((st[n] == "pass") if r == "pass" else (st[n] != "fail") for n, r in require.items())
        (kept if ok else dropped).append(s)
    return kept, dropped
