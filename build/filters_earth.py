"""
EARTH FILTER LAYERS -- permafrost, aridity, bare ground, salinity. Earth only.
DECIDED by Sherozbek, 13 Dec 2026 ("Yes, build them"), from the variable
catalogue (Literature/reports/Analogue variable catalogue.md).
ADDED 14 Dec 2026 (Sherozbek, "let's do them"): air humidity (CHELSA),
UV-B dose (glUV) and topsoil organic carbon (SoilGrids), after reading
Azua-Bustos et al. 2022 (literature entry 8).

    python build/filters_earth.py LAYER [--test]
        LAYER = permafrost | aridity | bare | saline | humidity | uv | soc | all

COARSE SOURCES ARE SAMPLED, NOT BINNED
    glUV is 0.25 deg (about 28 km), coarser than the 6.37 km pixel. Binning
    block centres would leave most pixels empty, so such a source is SAMPLED:
    each pixel takes the value of the source cell under its centre, support 1,
    provenance COPIED. Neighbouring pixels then share one value; that is
    stated in the manifest entry.

WHAT A FILTER IS, AND WHAT IT IS NOT
    A FILTER is an Earth-only screen applied AFTER ranking. It hides or flags
    Earth cells; it never changes the order of the cells it keeps, and it is
    never a dimension. Every layer here is written with role="filter" and
    matching_eligible=False, so cube_validate.pairings() can never put it in
    a ranking set. The Moon and Mars have no counterpart for any of them.

THREE STATES, NEVER TWO
    Each layer stores a VALUE per pixel. The filter state is derived at query
    time from the rule recorded in the manifest entry (filter_rule):
        pass    value meets the rule
        fail    value does not
        unknown value is NaN, or support < 0.5 (less than half the pixel was
                measured). Missing data must never count as "fail": several
                sources stop at 60 S, exactly where the Dry Valleys sit.

BINNING
    Every source is finer than the 6.37 km pixel, so every valued pixel is
    BINNED. Sources are first block-summed by an integer factor (sum and valid
    count kept separately, so a block's weight is its valid share), then the
    block centres are binned to HEALPix NESTED with cos(lat) weights on
    geographic grids and unit weights on the polar-stereographic grids
    (area distortion within one 6 km pixel is negligible; recorded).

GATES, STATED BEFORE THE RUN (per layer, see LAYERS)
    range     every stored value inside the stated bounds
    coverage  global, by latitude band, and within the reference population
    support   valid share of the pixel
    spot      named places whose state is known in advance (SPOT below)
"""

import argparse
import hashlib
import io
import json
import os
import sys
import time
import zipfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cubelib as C
from phase1_dems import peak_rss_gib

NSIDE = C.NSIDE["earth"]
OUT = os.path.join(C.ROOT, "cube", "healpix")
SRC = os.path.join(C.ROOT, "sources")
REF_MASK = os.path.join(OUT, f"earth_reference_mask_nside{NSIDE}.npy")
ABSENT, BINNED, COPIED, NO_VALID = 0, 1, 2, 3
SUPPORT_MIN = 0.5

# Places whose answer is known before the run. (lat, lon, expected state)
SPOT = {
    "permafrost": [("Yakutsk, Siberia", 62.03, 129.73, "pass"),
                   ("McMurdo Dry Valleys", -77.55, 161.60, "pass"),
                   ("Madrid, Spain (inside the NH map, no permafrost)", 40.42, -3.70, "fail"),
                   ("Amazon (Manaus), outside both maps", -3.1, -60.0, "unknown")],
    "aridity": [("Atacama, Yungay", -24.08, -69.92, "pass"),
                ("Sahara (Hoggar foreland)", 23.0, 10.0, "pass"),
                ("Amazon (Manaus)", -3.1, -60.0, "fail"),
                ("McMurdo Dry Valleys", -77.55, 161.60, "unknown")],
    "bare": [("Atacama, Yungay", -24.08, -69.92, "pass"),
             ("Sahara (Hoggar foreland)", 23.0, 10.0, "pass"),
             ("Amazon (Manaus)", -3.1, -60.0, "fail"),
             ("McMurdo Dry Valleys", -77.55, 161.60, "unknown")],
    "saline": [("Salar de Uyuni (via GLiM evaporite)", -20.20, -67.50, "pass"),
               ("Salar de Atacama (via GLiM evaporite)", -23.50, -68.25, "pass"),
               ("Lake Eyre (missed by both sources)", -28.40, 137.30, "unknown"),
               ("Amazon (Manaus): never fail", -3.1, -60.0, "unknown")],
    # uv: rule fixed 14 Dec 2026 BEFORE the build at the reference population's
    # 90th percentile (5,700.3 J m-2 day-1, measured by sampling); expected
    # states from the raw 0.25 deg values read beforehand.
    "uv": [("Altiplano, 18.13 S 69.21 W (raw 7,715)", -18.13, -69.21, "pass"),
           ("Madrid, Spain (raw 2,826)", 40.42, -3.70, "fail"),
           ("Amazon (Manaus) (raw 5,397)", -3.1, -60.0, "fail"),
           ("McMurdo Dry Valleys (raw 1,462)", -77.55, 161.60, "fail")],
}


def rel(p):
    return os.path.relpath(p, C.ROOT).replace(os.sep, "/")


def sha1(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def extract(zpath, member_suffix):
    """Extract ONE expected member (by suffix) next to the zip; never the rest."""
    d = os.path.dirname(zpath)
    with zipfile.ZipFile(zpath) as z:
        names = [n for n in z.namelist() if n.endswith(member_suffix)
                 and not n.startswith("__MACOSX")]
        if len(names) != 1:
            raise SystemExit(f"STOP: {zpath} has {names} for *{member_suffix}")
        out = os.path.join(d, os.path.basename(names[0]))
        if not os.path.exists(out):
            with z.open(names[0]) as s, open(out + ".part", "wb") as t:
                for b in iter(lambda: s.read(1 << 22), b""):
                    t.write(b)
            os.replace(out + ".part", out)
    return out


class Acc:
    def __init__(self):
        from astropy_healpix import HEALPix
        self.hp = HEALPix(nside=NSIDE, order="nested")
        self.npix = int(self.hp.npix)
        self.num = np.zeros(self.npix)
        self.den = np.zeros(self.npix)
        self.ref = np.zeros(self.npix)

    def add(self, lon, lat, s, n, ntot, w):
        from astropy import units as u
        ok = np.isfinite(lon) & np.isfinite(lat)
        lon, lat, s, n, w = lon[ok], lat[ok], s[ok], n[ok], w[ok]
        ntot = ntot[ok] if np.ndim(ntot) else np.full(lon.size, ntot, float)
        idx = self.hp.lonlat_to_healpix(lon * u.deg, lat * u.deg).astype(np.int64)
        self.num += np.bincount(idx, weights=w * s, minlength=self.npix)
        self.den += np.bincount(idx, weights=w * n, minlength=self.npix)
        self.ref += np.bincount(idx, weights=w * ntot, minlength=self.npix)

    def finish(self):
        with np.errstate(invalid="ignore", divide="ignore"):
            val = np.where(self.den > 0, self.num / self.den, np.nan)
            sup = np.where(self.ref > 0, self.den / self.ref, np.nan)
        prov = np.full(self.npix, NO_VALID, np.uint8)
        prov[self.den > 0] = BINNED
        prov[self.ref <= 0] = ABSENT
        return val.astype(np.float32), sup.astype(np.float32), prov


def bin_raster(acc, path, f, valid_fn, value_fn, test=False, col_chunk=None,
               mask_path=None, mask_valid=None):
    """Block-sum by factor f, then bin block centres. Works for geographic
    (EPSG:4326) and projected rasters; the CRS is read from the file."""
    import rasterio
    from pyproj import Transformer
    m = rasterio.open(mask_path) if mask_path else None
    if m is not None:
        with rasterio.open(path) as s0:
            if (m.width, m.height, m.transform) != (s0.width, s0.height, s0.transform):
                raise SystemExit(f"STOP: mask grid {mask_path} differs from {path}")
    with rasterio.open(path) as s:
        H, W, t, crs = s.height, s.width, s.transform, s.crs
        geo = crs.is_geographic
        tr = None if geo else Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
        Hf, Wf = (H // f) * f, (W // f) * f
        rows_per = max(f, (8_000_000 // max(W, 1)) // f * f)
        cc = col_chunk or Wf
        cc = max(f, cc // f * f)
        bands = list(range(0, Hf, rows_per))
        if test:
            bands = bands[len(bands) // 3: len(bands) // 3 + 2]
        print(f"    {os.path.basename(path)}: {H}x{W}, {crs}, block {f}x{f}, "
              f"{len(bands)} bands{' (TEST)' if test else ''}", flush=True)
        t0 = time.perf_counter()
        for bi, r0 in enumerate(bands):
            r1 = min(Hf, r0 + rows_per)
            for c0 in range(0, Wf, cc):
                c1 = min(Wf, c0 + cc)
                raw = s.read(1, window=((r0, r1), (c0, c1)))
                v = valid_fn(raw)
                if m is not None:
                    v &= mask_valid(m.read(1, window=((r0, r1), (c0, c1))))
                x = np.where(v, value_fn(raw), 0.0).astype(np.float64)
                nb, mb = (r1 - r0) // f, (c1 - c0) // f
                ssum = x.reshape(nb, f, mb, f).sum(axis=(1, 3)).ravel()
                cnt = v.reshape(nb, f, mb, f).sum(axis=(1, 3)).ravel().astype(float)
                del raw, v, x
                rc = r0 + (np.arange(nb) + 0.5) * f
                ccn = c0 + (np.arange(mb) + 0.5) * f
                X = t.c + ccn * t.a
                Y = t.f + rc * t.e
                XX = np.tile(X, nb); YY = np.repeat(Y, mb)
                if geo:
                    lon, lat = XX, YY
                    w = np.cos(np.radians(lat))
                else:
                    lon, lat = tr.transform(XX, YY)
                    w = np.ones(lon.size)
                lon = np.where(lon > 180, lon - 360, lon)
                acc.add(lon, lat, ssum, cnt, float(f * f), w)
            if (bi + 1) % 20 == 0 or bi == len(bands) - 1:
                print(f"      band {bi+1}/{len(bands)}  "
                      f"{(time.perf_counter()-t0)/60:.1f} min", flush=True)


def sample_raster(acc, path, valid_fn, value_fn):
    """Coarse geographic source: each HEALPix pixel takes the source cell under
    its centre. Returns (val, sup, prov) directly; acc only supplies the grid."""
    import rasterio
    from astropy import units as u
    with rasterio.open(path) as s:
        a = s.read(1)
        t = s.transform
        print(f"    {os.path.basename(path)}: {s.height}x{s.width}, SAMPLED at pixel centres", flush=True)
    lon, lat = acc.hp.healpix_to_lonlat(np.arange(acc.npix))
    lon = ((lon.to(u.deg).value + 180.0) % 360.0) - 180.0
    lat = lat.to(u.deg).value
    c = np.clip(((lon - t.c) / t.a).astype(np.int64), 0, a.shape[1] - 1)
    r = np.clip(((lat - t.f) / t.e).astype(np.int64), 0, a.shape[0] - 1)
    raw = a[r, c]
    ok = valid_fn(raw)
    val = np.where(ok, value_fn(raw), np.nan).astype(np.float32)
    sup = np.where(ok, 1.0, np.nan).astype(np.float32)
    prov = np.where(ok, COPIED, NO_VALID).astype(np.uint8)
    return val, sup, prov


# ------------------------------------------------------------------ LAYERS

def src_permafrost():
    d = os.path.join(SRC, "obu_permafrost")
    nh = extract(os.path.join(d, "UiO_PEX_PERPROB_5.0_20181128_2000_2016_NH.zip"), ".tif")
    an = extract(os.path.join(d, "UiO_PEX_PERPROB_5.0_20181205_2000_2017_ANT.zip"), ".tif")
    return [
        dict(path=nh, f=3, valid=lambda r: (r >= 0) & (r <= 1.0001),
             value=lambda r: np.clip(r, 0, 1),
             zip="UiO_PEX_PERPROB_5.0_20181128_2000_2016_NH.zip",
             url="https://store.pangaea.de/Publications/ObuJ-etal_2018/UiO_PEX_PERPROB_5.0_20181128_2000_2016_NH.zip",
             citation=("Obu, J. et al. (2019). Northern Hemisphere permafrost map "
                       "based on TTOP modelling for 2000-2016 at 1 km2 scale. "
                       "Earth-Science Reviews 193, 299-316. Data: "
                       "doi:10.1594/PANGAEA.888600"), licence="CC BY 3.0"),
        dict(path=an, f=2, valid=lambda r: (r >= 0) & (r <= 1.0001),
             value=lambda r: np.clip(r, 0, 1),
             zip="UiO_PEX_PERPROB_5.0_20181205_2000_2017_ANT.zip",
             url="https://store.pangaea.de/Publications/ObuJ-etal_2019/UiO_PEX_PERPROB_5.0_20181205_2000_2017_ANT.zip",
             citation=("Obu, J. et al. (2020). Pan-Antarctic map of "
                       "near-surface permafrost temperatures at 1 km2 scale. "
                       "The Cryosphere 14, 497-519. Data: "
                       "doi:10.1594/PANGAEA.902576 (title to verify)"),
             licence="CC BY 4.0"),
    ]


def src_aridity():
    d = os.path.join(SRC, "aridity_v31")
    tif = extract(os.path.join(d, "Global-AI_ET0__annual_v3_1.zip"), "ai_v31_yr.tif")
    et0 = extract(os.path.join(d, "Global-AI_ET0__annual_v3_1.zip"), "et0_v31_yr.tif")
    # AI has no nodata tag and stores 0 BOTH at sea and on hyper-arid land
    # (Yungay: AI 0, ET0 1830 mm). Land is where ET0 != 65535 (its nodata).
    return [dict(path=tif, f=2, valid=lambda r: r < 65535,
                 mask_path=et0, mask_valid=lambda e: e != 65535,
                 value=lambda r: r.astype(np.float64) / 10000.0,
                 zip="Global-AI_ET0__annual_v3_1.zip",
                 url="https://ndownloader.figshare.com/files/56300327",
                 citation=("Zomer, R. J., Xu, J. & Trabucco, A. (2022). Version 3 "
                           "of the Global Aridity Index and Potential "
                           "Evapotranspiration Database. Scientific Data 9, 409. "
                           "Data v3.1 (2025): doi:10.6084/m9.figshare.7504448"),
                 licence="non-commercial use (figshare description)")]


def src_bare():
    p = os.path.join(SRC, "cgls_bare",
                     "PROBAV_LC100_global_v3.0.1_2019-nrt_Bare-CoverFraction-layer_EPSG-4326.tif")
    return [dict(path=p, f=12, col_chunk=362880 // 8,
                 valid=lambda r: r <= 100, value=lambda r: r.astype(np.float64),
                 zip=None,
                 url="https://zenodo.org/api/records/3939050/files/PROBAV_LC100_global_v3.0.1_2019-nrt_Bare-CoverFraction-layer_EPSG-4326.tif/content",
                 citation=("Buchhorn, M. et al. (2020). Copernicus Global Land "
                           "Service: Land Cover 100m: collection 3: epoch 2019: "
                           "Globe (V3.0.1). Zenodo, doi:10.5281/zenodo.3939050"),
                 licence="CC BY 4.0")]


SALINE_MIN_CODE = 1         # MEASURED 14 Dec 2026: codes 0..4; codes >= 1 cover 11.74 M km2,
                            # matching the authors' 'around 1 billion hectares' of salt-affected land.
                            # Code 0 = non-saline AND sea AND unmapped (no nodata tag): salt pans such as
                            # Uyuni (99.2 % code 0), Lake Eyre (99.7 %) and the Aral floor (99.4 %) are 0.


def src_saline():
    p = os.path.join(SRC, "ivushkin_salinity", "salmap2016.vrt")
    if SALINE_MIN_CODE is None:
        raise SystemExit("STOP: the salinity class coding is not confirmed; "
                         "measure the codes and set SALINE_MIN_CODE first")
    return [dict(path=p, f=6, col_chunk=160302 // 3 // 6 * 6,
                 valid=lambda r: (r >= SALINE_VALID[0]) & (r <= SALINE_VALID[1]),
                 value=lambda r: (r >= SALINE_MIN_CODE).astype(np.float64),
                 zip=None,
                 url="https://files.isric.org/public/global_soil_salinity/salmap2016.vrt",
                 citation=("Ivushkin, K. et al. (2019). Global mapping of soil "
                           "salinity change. Remote Sensing of Environment 231, "
                           "111260. Data: ISRIC, year 2016"),
                 licence="CC BY 4.0")]


SALINE_VALID = (0, 4)


def src_humidity():
    p = os.path.join(SRC, "chelsa_hurs", "CHELSA_hurs_mean_1981-2010_V.2.1.tif")
    sc, off = HURS_SCALE
    return [dict(path=p, f=4, valid=lambda r: r != HURS_NODATA,
                 value=lambda r: r.astype(np.float64) * sc + off,
                 zip=None,
                 url="https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/CHELSA_hurs_mean_1981-2010_V.2.1.tif",
                 citation=("Karger, D. N. et al. (2017). Climatologies at high resolution "
                           "for the earth's land surface areas. Scientific Data 4, 170122. "
                           "Data: CHELSA V2.1, hurs mean 1981-2010"),
                 licence="CC0 1.0 (chelsa-climate.org/datasets/chelsa_climatologies)")]


def src_uv():
    p = os.path.join(SRC, "gluv_uv", "56459_UVB1_Annual_Mean_UV-B.asc")
    return [dict(path=p, sample=True, f=1, valid=lambda r: r > -999,
                 value=lambda r: r.astype(np.float64),
                 zip=None,
                 url="https://www.ufz.de/export/data/443/56459_UVB1_Annual_Mean_UV-B.asc",
                 citation=("Beckmann, M. et al. (2014). glUV: a global UV-B radiation "
                           "dataset for macroecological studies. Methods in Ecology and "
                           "Evolution 5, 372-383. doi:10.1111/2041-210X.12168"),
                 licence="no licence stated; the site asks for citation (check before redistribution)")]


def src_soc():
    p = os.path.join(SRC, "soilgrids_soc", "soc_0-5cm_mean_1000.tif")
    return [dict(path=p, f=2, valid=lambda r: (r >= 0) & (r != SOC_NODATA),
                 value=lambda r: r.astype(np.float64) / 10.0,
                 zip=None,
                 url="https://files.isric.org/soilgrids/latest/data_aggregated/1000m/soc/soc_0-5cm_mean_1000.tif",
                 citation=("Poggio, L. et al. (2021). SoilGrids 2.0: producing soil "
                           "information for the globe with quantified spatial uncertainty. "
                           "SOIL 7, 217-240. doi:10.5194/soil-7-217-2021"),
                 licence="CC BY 4.0")]

LAYERS = {
    "permafrost": dict(
        key="earth_filter_permafrost", sources=src_permafrost,
        units="permafrost probability, 0-1 (mean of the 1 km PERPROB)",
        gate=[0.0, 1.0],
        rule=dict(pass_if="value >= 0.5",
                  meaning=("discontinuous or continuous permafrost zone "
                           "(Obu et al. zonation: continuous >= 0.9, "
                           "discontinuous 0.5-0.9, sporadic 0.1-0.5, isolated "
                           "< 0.1)"),
                  default_threshold_note="0.5 is this build's default; the user may choose 0.1 (any sporadic permafrost) or 0.9"),
        coverage_note=("Northern Hemisphere north of ~25 N plus Antarctic "
                       "ice-free ground. The Andes, other southern mountains "
                       "and the tropics are NOT covered: unknown there, never "
                       "fail."),
        purpose="frozen-ground screen for Erebus Montes, Deuteronilus Mensae and lunar cold-trap targets"),
    "aridity": dict(
        key="earth_filter_aridity_index", sources=src_aridity,
        units="aridity index P/PET, dimensionless (mean of 30 arc-second AI)",
        gate=[0.0, 6.5534],
        rule=dict(pass_if="value < 0.03",
                  meaning=("hyper-arid, by the dataset's own Readme (v3.1, Table 2, "
                           "after UNEP 1997): hyper-arid < 0.03, arid 0.03-0.2, "
                           "semi-arid 0.2-0.5, dry sub-humid 0.5-0.65, humid > 0.65"),
                  default_threshold_note="0.03 = hyper-arid; 0.2 includes arid"),
        coverage_note="90 N to 60 S. Antarctica has no value: unknown, never fail.",
        purpose="dryness screen; dryness is the controlling factor in the Atacama (Navarro-Gonzalez et al. 2003)"),
    "bare": dict(
        key="earth_filter_bare_fraction", sources=src_bare,
        units="bare / sparse-vegetation cover, percent of the pixel (mean of 100 m cover fraction)",
        gate=[0.0, 100.0],
        rule=dict(pass_if="value >= 50",
                  meaning="mostly bare ground",
                  default_threshold_note="50 % is this build's default"),
        coverage_note="80 N to 60 S. Antarctica has no value: unknown, never fail.",
        purpose="bare-ground screen: vegetation has no Moon or Mars counterpart"),
    "saline": dict(
        key="earth_filter_saline_fraction", sources=src_saline,
        units="share of the pixel's 250 m cells in a salt-affected class (codes 1-4 of Ivushkin 2016), 0-1",
        gate=[0.0, 1.0],
        positive_only=True,
        rule=dict(pass_if="value >= 0.5",
                  or_pass_if="GLiM level-1 class of the pixel is 'ev' (evaporites), from earth_lithology_l1",
                  meaning=("KNOWN saline or evaporite ground. POSITIVE-ONLY: the state is "
                           "pass or unknown, NEVER fail, because both sources miss well-known "
                           "salt flats (Lake Eyre, Aral floor, Qaidam and Danakil salt plains)."),
                  class_bounds_note=("the ECe bounds of codes 1-4 are not stated in the file or the "
                                     "ISRIC record; codes >= 1 are taken as salt-affected because their "
                                     "area matches the paper's total (unverified against the paper's table)"),
                  default_threshold_note="0.5 is this build's default; user decision 14 Dec 2026: positive-only"),
        coverage_note=("positive evidence only. 'unknown' covers both 'not saline' and 'not mapped': "
                       "the source cannot tell them apart."),
        purpose="saline/evaporite screen for chloride and sulphate targets"),
    "uv": dict(
        key="earth_filter_uvb_dose", sources=src_uv,
        units="annual mean erythemal UV-B daily dose, J m-2 day-1 (glUV UVB1, 2004-2013)",
        gate=[0.0, 10000.0],
        rule=dict(pass_if="value >= 5700",
                  meaning=("strong sunlight: the top 10 % of Earth's land "
                           "(90th percentile of the reference population, 5,700.3, "
                           "measured 14 Dec 2026 before the build)"),
                  default_threshold_note="5700 = top 10 % of land; Yungay (5,667) sits just below it"),
        coverage_note=("global including the oceans and Antarctica; 0.25 deg source, so "
                       "neighbouring pixels share a value. Earth's ozone removes UV-C, "
                       "which the Moon and Mars receive: no Earth value approaches theirs."),
        purpose="strong-sunlight screen for material, instrument and microbial UV tests (Atacama literature, entry 8)",
        decision="Sherozbek, 14 Dec 2026 (\"let's do then\"), after literature entry 8"),
}


def state(val, sup, rule_thr, op):
    st = np.full(val.shape, "unknown", dtype=object)
    known = np.isfinite(val) & np.isfinite(sup) & (sup >= SUPPORT_MIN)
    if op == ">=":
        p = known & (val >= rule_thr)
    else:
        p = known & (val < rule_thr)
    st[known] = "fail"
    st[p] = "pass"
    return st


def parse_rule(r):
    tok = r["pass_if"].split()
    return tok[1], float(tok[2])


def build(name, test=False):
    L = LAYERS[name]
    print("=" * 78)
    print(f"EARTH FILTER -- {name}  ({L['key']})")
    print("=" * 78)
    print(f"RANGE GATE, stated BEFORE the run: {L['gate']}  |  rule: "
          f"{L['rule']['pass_if']}  |  unknown: NaN or support < {SUPPORT_MIN}")
    C.require_disk(2.0, C.ROOT)
    t0 = time.perf_counter()
    srcs = L["sources"]()
    acc = Acc()
    if any(s.get("sample") for s in srcs):
        if len(srcs) != 1:
            raise SystemExit("STOP: a sampled layer must have exactly one source")
        s = srcs[0]
        val, sup, prov = sample_raster(acc, s["path"], s["valid"], s["value"])
    else:
        for s in srcs:
            bin_raster(acc, s["path"], s["f"], s["valid"], s["value"], test,
                       s.get("col_chunk"), s.get("mask_path"), s.get("mask_valid"))
        val, sup, prov = acc.finish()
    v = np.isfinite(val)
    lo, hi = L["gate"]
    out_of = int(np.sum(v & ((val < lo - 1e-6) | (val > hi + 1e-6))))
    hlat = C.healpix_lat(NSIDE)
    bands = {"global": np.ones(val.size, bool),
             "lat_gt_60N": hlat > 60, "lat_60S_to_60N": np.abs(hlat) <= 60,
             "lat_lt_60S": hlat < -60}
    ref = None
    if os.path.exists(REF_MASK):
        rf = np.load(REF_MASK)
        ref = np.isfinite(rf) & (rf > 0.5)
        bands["reference_population"] = ref
    op, thr = parse_rule(L["rule"])
    st = state(val, sup, thr, op)
    evid = None
    if L.get("positive_only"):
        man = json.load(io.open(C.MANIFEST, encoding="utf-8"))["layers"]
        l1 = np.load(os.path.join(C.ROOT, man["earth_lithology_l1"]["file"]))
        voc = json.load(io.open(os.path.join(OUT, "lithology_summary.json"), encoding="utf-8"))["l1vocab"]
        ev = l1 == voc.index("ev")
        mapped = st == "pass"
        evid = (mapped.astype(np.uint8) + 2 * ev.astype(np.uint8))   # 0 none, 1 salinity map, 2 GLiM ev, 3 both
        st = np.where(mapped | ev, "pass", "unknown").astype(object)
        print(f"  positive-only: pass from salinity map {int(mapped.sum()):,} pixels, from GLiM ev "
              f"{int(ev.sum()):,}, both {int((mapped & ev).sum()):,}; everything else unknown")
    cov = {}
    for b, m in bands.items():
        n = int(m.sum())
        cov[b] = dict(pixels=n,
                      pct_valued=round(100 * int((v & m).sum()) / max(n, 1), 3),
                      pct_pass=round(100 * int(((st == "pass") & m).sum()) / max(n, 1), 3),
                      pct_fail=round(100 * int(((st == "fail") & m).sum()) / max(n, 1), 3),
                      pct_unknown=round(100 * int(((st == "unknown") & m).sum()) / max(n, 1), 3))
    sv = sup[v].astype(np.float64)
    sup_gate = dict(p5=float(np.percentile(sv, 5)) if sv.size else None,
                    p50=float(np.median(sv)) if sv.size else None,
                    pixels_below_min=int((sv < SUPPORT_MIN).sum()))
    # spot checks
    from astropy import units as u
    spots, spot_fail = [], 0
    for nm_, la, lo_, exp in SPOT.get(name, []):
        i = int(acc.hp.lonlat_to_healpix(lo_ * u.deg, la * u.deg))
        got = st[i]
        ok = (got == exp)
        spot_fail += (not ok)
        spots.append(dict(place=nm_, lat=la, lon=lo_, value=None if not np.isfinite(val[i]) else round(float(val[i]), 4),
                          support=None if not np.isfinite(sup[i]) else round(float(sup[i]), 3),
                          expected=exp, got=got, ok=bool(ok)))
    print(f"  range gate {L['gate']}: {'PASS' if out_of == 0 else f'FAIL {out_of:,}'}")
    for b, c in cov.items():
        print(f"  {b:22s} valued {c['pct_valued']:7.3f}%  pass {c['pct_pass']:7.3f}%  "
              f"fail {c['pct_fail']:7.3f}%  unknown {c['pct_unknown']:7.3f}%")
    print(f"  support p5 {sup_gate['p5']} p50 {sup_gate['p50']}")
    for sp in spots:
        print(f"  spot {sp['place']:28s} value {sp['value']}  support {sp['support']}  "
              f"expected {sp['expected']:7s} got {sp['got']:7s} {'ok' if sp['ok'] else 'MISMATCH'}")
    if test:
        print("\nTEST -- nothing written")
        return 0
    stem = L["key"]
    fv = os.path.join(OUT, f"{stem}_nside{NSIDE}.npy")
    fs = os.path.join(OUT, f"{stem}_support_nside{NSIDE}.npy")
    fp = os.path.join(OUT, f"{stem}_provenance_nside{NSIDE}.npy")
    C.atomic_save(fv, val); C.atomic_save(fs, sup); C.atomic_save(fp, prov)
    fe = None
    if evid is not None:
        fe = os.path.join(OUT, f"{stem}_evidence_nside{NSIDE}.npy")
        C.atomic_save(fe, evid)
    src_rec = []
    for s in srcs:
        zp = os.path.join(os.path.dirname(s["path"]), s["zip"]) if s["zip"] else s["path"]
        src_rec.append(dict(file=rel(zp), extracted=rel(s["path"]) if s["zip"] else None,
                            bytes=os.path.getsize(zp),
                            sha1=sha1(zp) if os.path.getsize(zp) < 2 ** 31 else "not computed (> 2 GB)",
                            url=s["url"], citation=s["citation"], licence=s["licence"],
                            block_factor=s["f"]))
    validation = dict(
        name=stem, units=L["units"], n_pixels=int(val.size), dtype="float32",
        n_valid=int(v.sum()), range_gate_stated_in_advance=L["gate"],
        pixels_outside_stated_gate=out_of, range_gate_pass=bool(out_of == 0),
        coverage_gate=cov, support_gate=sup_gate, spot_checks=spots,
        spot_checks_pass=bool(spot_fail == 0), matching_eligible=False)
    C.manifest_write(stem, dict(
        phase="F", body="earth", variable=stem.replace("earth_", ""),
        role="filter", units=L["units"], nside=NSIDE, order="nested",
        file=rel(fv), support_file=rel(fs), provenance_file=rel(fp),
        provenance_encoding="cube/provenance_encoding.json",
        provenance_encoding_name="cube_provenance_v1",
        evidence_file=(rel(fe) if fe else None),
        evidence_codes=("0 none, 1 salinity map (value >= 0.5, support >= 0.5), 2 GLiM evaporite, 3 both; state = pass if evidence > 0 else unknown" if fe else None),
        sources=src_rec, source_resolves=all(os.path.exists(s["path"]) for s in srcs),
        filter_rule=dict(L["rule"], unknown_if=(f"value is NaN or support < {SUPPORT_MIN}" if not L.get("positive_only") else "no positive evidence"),
                         three_states=("pass / fail / unknown; unknown is never treated as fail" if not L.get("positive_only") else "POSITIVE-ONLY: pass / unknown, never fail")),
        coverage_note=L["coverage_note"], purpose=L["purpose"],
        binning=(("SAMPLED: each pixel takes the 0.25 deg source cell under its centre "
                  "(source coarser than the pixel); neighbouring pixels share a value; "
                  "every valued pixel is COPIED.") if any(s.get("sample") for s in srcs) else
                 ("block-sum by an integer factor (sum and valid count kept "
                  "apart), then bin block centres to HEALPix NESTED; cos(lat) "
                  "weights on geographic grids, unit weights on polar "
                  "stereographic grids. Every valued pixel is BINNED.")),
        matching_eligible=False,
        matching_eligible_reason=("PERMANENT. A FILTER is Earth-only and is "
                                  "applied after ranking; the Moon and Mars "
                                  "have no counterpart. Never a dimension."),
        decision=L.get("decision", "Sherozbek, 13 Dec 2026, from the variable catalogue (Literature/reports/Analogue variable catalogue.md)"),
        validation=validation, elapsed_s=round(time.perf_counter() - t0, 1),
        peak_rss_gib=peak_rss_gib(),
        build_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())))
    io.open(os.path.join(OUT, f"{stem}_summary.json"), "w", encoding="utf-8").write(
        json.dumps(validation, indent=1, default=str))
    print(f"\nwrote {rel(fv)} (+ support, provenance)  {(time.perf_counter()-t0)/60:.1f} min")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("layer", choices=list(LAYERS) + ["all"])
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    names = list(LAYERS) if a.layer == "all" else [a.layer]
    for n in names:
        build(n, a.test)
    return 0


if __name__ == "__main__":
    sys.exit(main())
