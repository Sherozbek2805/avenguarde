"""Numbers of Sections 3.1 and 3.3 for Mars with ALL proposed Exploration Zones as the targets (30 Dec 2026).

    python paper/section31_all_zones.py          -> paper/results/section31_all_zones.json, cube/_work/results_mean_rank_mars.npy, results_sd_rank_mars.npy
    python paper/section31_all_zones.py check    the same code on the six preset zones only; prints its numbers beside the stored six-zone numbers; writes nothing

Reads the rank map of every zone (cube/_work/mars_all_zones/standing32.npy, one row per zone, percent) and paper/results/mars_all_zones.json
(paper/mars_all_zones.py: the fast path, which gives the engine's own best cells, sites and DI). The definitions are the ones of
results_tables.py, results_section31_extras.py and results_section32_extras.py, which made the six-zone tables.
"""
import json, os, sys, glob, collections
import numpy as np
from astropy_healpix import HEALPix
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); os.chdir(ROOT); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "engine"))
CHECK = "check" in sys.argv; HPD = "cube/healpix/"
KOP = "Af Am Aw BWh BWk BSh BSk Csa Csb Csc Cwa Cwb Cwc Cfa Cfb Cfc Dsa Dsb Dsc Dsd Dwa Dwb Dwc Dwd Dfa Dfb Dfc Dfd ET EF".split()
REG = [("Central Andes (Atacama, Altiplano, Puna)", -35, -5, -80, -60), ("Tibetan Plateau, Qaidam, Pamir", 27, 42, 68, 105), ("Hawaii", 18, 23, -161, -154),
       ("Antarctica (ice-free rock)", -90, -60, -180, 180), ("Mongolia and Gobi", 42, 52, 88, 120), ("Iran and Afghanistan", 29, 40, 48, 68),
       ("Sahara and Arabia", 12, 35, -18, 60), ("Western North America", 30, 50, -125, -104), ("Australia", -40, -10, 112, 155), ("Southern Africa", -35, -17, 11, 36),
       ("Patagonia", -56, -35, -76, -62), ("Arctic (north of 60°N)", 60, 90, -180, 180), ("Southern Siberia and Kazakhstan", 42, 60, 48, 140), ("Europe", 36, 60, -10, 48),
       ("Eastern North America", 25, 60, -104, -52), ("Amazon basin", -15, 5, -75, -48), ("Congo basin", -8, 6, 10, 30), ("Maritime Southeast Asia", -11, 8, 95, 155),
       ("India and mainland Southeast Asia", 8, 27, 68, 110), ("Eastern China", 20, 42, 105, 125)]
RN = [r[0] for r in REG] + ["Elsewhere"]; TB, AN = RN[1], RN[0]
VARS = ["temp_level", "temp_range_diurnal", "temp_range_seasonal", "roughness_42km", "tpi_21km", "tpi_7km", "svf_30km", "SiO2", "FeO"]
r1 = lambda x: round(float(x), 1)


def box(la, lo):
    for nm, a, b, c, d in REG:
        if a <= la < b and c <= lo < d: return nm
    return "Elsewhere"


def km(a, b):
    p, q = np.radians(a), np.radians(b); h = np.sin((q[0] - p[0]) / 2) ** 2 + np.cos(p[0]) * np.cos(q[0]) * np.sin((q[1] - p[1]) / 2) ** 2; return float(2 * 6371.0088 * np.arcsin(np.sqrt(h)))


def gram(A, B=None, step=200000):
    """sum over cells of a_i * b_j, in pieces (float64)"""
    B = A if B is None else B; out = np.zeros((A.shape[0], B.shape[0]))
    for s in range(0, A.shape[1], step): out += np.asarray(A[:, s:s + step], dtype=np.float32) @ np.asarray(B[:, s:s + step], dtype=np.float32).T
    return out


def agree(A, B=None):
    """rank correlation and overlap (Jaccard) of the best 1% and of the worst 1% for every pair of maps (rows, fractions 0-1)"""
    same = B is None; B = A if same else B; n = A.shape[1]
    ma, mb = A.mean(1, dtype=np.float64), B.mean(1, dtype=np.float64); sa = np.sqrt((np.asarray(A, dtype=np.float64) ** 2).mean(1) - ma ** 2) if A.shape[0] < 12 else np.array([np.std(a, dtype=np.float64) for a in A]); sb = sa if same else np.array([np.std(b, dtype=np.float64) for b in B])
    C = (gram(A, None if same else B) / n - ma[:, None] * mb[None, :]) / (sa[:, None] * sb[None, :])
    def jac(fa, fb):
        Ta = np.array([fa(a) for a in A], dtype=np.float32); Tb = Ta if same else np.array([fb(b) for b in B], dtype=np.float32); I = gram(Ta, None if same else Tb); ka, kb = Ta.sum(1), Tb.sum(1); return I / (ka[:, None] + kb[None, :] - I)
    J1 = jac(lambda a: a < .01, lambda b: b < .01); J99 = jac(lambda a: a >= .99, lambda b: b >= .99)
    ix = np.triu_indices(A.shape[0], 1) if same else (np.repeat(np.arange(A.shape[0]), B.shape[0]), np.tile(np.arange(B.shape[0]), A.shape[0]))
    q = lambda M: [round(float(np.median(M[ix])), 2), round(float(np.min(M[ix])), 2)]
    return dict(pairs=int(len(ix[0])), r_median_lowest=q(C), best1_overlap_median_lowest=q(J1), worst1_overlap_median_lowest=q(J99)), C


def main():
    D = json.load(open("paper/results/mars_all_zones.json", encoding="utf-8")); Z = [z for z in D["zones"] if z["usable"]]
    R = np.load("cube/_work/mars_all_zones/standing32.npy", mmap_mode="r"); assert R.shape[0] == len(Z)
    sel = [i for i, z in enumerate(Z) if z["example"]] if CHECK else list(range(len(Z))); Z = [Z[i] for i in sel]
    R = np.ascontiguousarray(R[sel]) * np.float32(0.01); nz, n = R.shape           # fractions 0-1, as the engine's rank maps
    px = np.load("cube/_work/mars_all_zones/standing.npz", allow_pickle=True)["epix"]; hp = HEALPix(nside=1024, order="nested")
    lon, lat = hp.healpix_to_lonlat(px); lat = lat.to_value(u.deg); lon = (lon.to_value(u.deg) + 180) % 360 - 180
    reg = np.full(n, len(REG))
    for i, (nm, a, b, c, d) in reversed(list(enumerate(REG))): reg[(lat >= a) & (lat < b) & (lon >= c) & (lon < d)] = i
    kop = np.load(HPD + "earth_koppen_class_nside1024.npy")[px]; kop = np.where(np.isfinite(kop), kop, 0).astype(int)
    V = {k: np.load(HPD + f"earth_{k}_nside1024.npy")[px] for k in VARS}; V["aridity_index"] = np.load(HPD + "earth_filter_aridity_index_nside1024.npy")[px].astype(float)
    mean = R.mean(0, dtype=np.float64); sd = np.sqrt(np.maximum((np.asarray(R, dtype=np.float64) ** 2).mean(0) - mean ** 2, 0)) if nz < 12 else np.sqrt(np.maximum(sum((R[i].astype(np.float64) - mean) ** 2 for i in range(nz)) / nz, 0))
    pc = np.argsort(np.argsort(mean)) / n * 100                                   # rank of the mean map itself, 0-100
    band = {"best 1%": pc < 1, "best 5%": pc < 5, "best 10%": pc < 10, "all land": np.ones(n, bool), "worst 10%": pc >= 90, "worst 1%": pc >= 99}
    J = dict(what="Mars numbers of Sections 3.1 and 3.3 with all proposed Exploration Zones as targets" + (" (CHECK: the six preset zones only)" if CHECK else ""), zones=nz, cells=int(n))
    share = lambda k: {RN[i]: r1(100 * ((reg == i) & k).sum() / k.sum()) for i in range(len(RN))}
    J["land_share"] = {RN[i]: r1(100 * (reg == i).mean()) for i in range(len(RN))}
    J["share_by_region"] = {b: share(k) for b, k in band.items() if b != "all land"}
    J["band_medians"] = {b: {v: round(float(np.nanmedian(V[v][k])), 3) for v in V} for b, k in band.items()}
    J["koppen_land_share"] = {KOP[i - 1]: r1(100 * (kop == i).mean()) for i in range(1, 31) if (kop == i).mean() > 0.005}
    J["koppen_bands"] = {b: {KOP[i - 1]: r1(100 * (kop[k] == i).mean()) for i in range(1, 31) if (kop[k] == i).mean() >= 0.001} for b, k in band.items() if b != "all land"}
    J["region_mean_rank"] = {RN[i]: r1(100 * mean[reg == i].mean()) for i in range(len(RN)) if (reg == i).sum() >= 200}
    J["region_in_best10"] = {RN[i]: r1(100 * band["best 10%"][reg == i].mean()) for i in range(len(RN)) if (reg == i).sum() >= 200}; J["region_in_worst10"] = {RN[i]: r1(100 * band["worst 10%"][reg == i].mean()) for i in range(len(RN)) if (reg == i).sum() >= 200}
    man = json.load(open("cube/cube_manifest.json", encoding="utf-8"))["layers"]["earth_lithology_l1"]; l1 = np.load(HPD + "earth_lithology_l1_nside1024.npy")[px]; LN = {int(k): man["l1_meaning"].get(v, v) for k, v in man["vocabulary"].items()}
    J["rock_bands"] = {b: {nm: r1(100 * (l1[k] == c).mean()) for c, nm in LN.items() if (l1 == c).mean() >= 0.005} for b, k in band.items()}
    # ---- each zone
    top = R < 0.01; cnt = top.sum(0); mc = mean - mean.mean(); ms = float(mean.std()); rows = []
    for i, z in enumerate(Z):
        sh = share(top[i]); ri = R[i].astype(np.float64)
        rows.append(dict(name=z["name"], first_author=z["first_author"], abstract=z["abstract"], center=z["verified"], lat=z["lat"], lon=z["lon"], example=z["example"], n_cells=z["n_cells"], n_used=z["n_used"],
                         di_best=z["di_best"], di_median=z["di_median"], di_worst=z["di_worst"], closer_pct=round(100 * (1 - z["di_best"] / z["di_median"])), best=[z["best_lat"], z["best_lon"]], best_climate=z["best_climate"], best_rock=z["best_rock"],
                         worst=[z["worst_lat"], z["worst_lon"]], worst_climate=z["worst_climate"], tibet=sh[TB], andes=sh[AN], antarctica=sh["Antarctica (ice-free rock)"], other=abs(max(0.0, round(100 - sh[TB] - sh[AN] - sh["Antarctica (ice-free rock)"], 1))),
                         best1_regions={k: v for k, v in sh.items() if v > 0}, known_places=z["known_places_mean_score"], r_with_mean=round(float(((ri - ri.mean()) * mc).mean() / (ri.std() * ms)), 3), second_site=[z["sites"][1]["lat"], z["sites"][1]["lon"]],
                         target_median=z["target_median"]))
    q = lambda v: [round(float(x), 3) for x in (np.min(v), np.median(v), np.max(v))]; J["zone_rows"] = rows; q = lambda v: [round(float(x), 3) for x in (np.min(v), np.median(v), np.max(v))]
    J["summary"] = dict(di_best=q([r["di_best"] for r in rows]), di_median=q([r["di_median"] for r in rows]), di_worst=q([r["di_worst"] for r in rows]), closer_pct=q([r["closer_pct"] for r in rows]),
                        tibet=q([r["tibet"] for r in rows]), andes=q([r["andes"] for r in rows]), antarctica=q([r["antarctica"] for r in rows]), other=q([r["other"] for r in rows]),
                        two_plateaus=q([r["tibet"] + r["andes"] for r in rows]), r_with_mean=q([r["r_with_mean"] for r in rows]), known_places=q([r["known_places"] for r in rows]),
                        lat=[min(r["lat"] for r in rows), max(r["lat"] for r in rows)])
    # ---- best cells, second sites, worst cells, the 20 best sites of each zone
    bc = collections.Counter(tuple(r["best"]) for r in rows); main_cell = bc.most_common(1)[0][0]
    J["best_cells"] = [dict(lat=c[0], lon=c[1], zones=k, km_from_most_common=round(km(c, main_cell), 1), climate=next(r["best_climate"] for r in rows if tuple(r["best"]) == c), rock=next(r["best_rock"] for r in rows if tuple(r["best"]) == c),
                            names=[r["name"] for r in rows if tuple(r["best"]) == c] if k <= 8 else None) for c, k in bc.most_common()]
    J["second_site_on_western_tibet"] = sum(34.5 <= r["second_site"][0] <= 36.5 and 78 <= r["second_site"][1] <= 82 for r in rows)
    J["site20_minus_site1"] = q([z["sites"][19]["di"] - z["sites"][0]["di"] for z in Z if len(z["sites"]) >= 20]) if True else None
    ss = np.array([r["second_site"] for r in rows]); J["second_sites"] = dict(lat=[float(ss[:, 0].min()), float(ss[:, 0].max())], lon=[float(ss[:, 1].min()), float(ss[:, 1].max())], regions=dict(collections.Counter(box(a, b) for a, b in ss)))
    J["worst_cells"] = [dict(lat=c[0], lon=c[1], zones=k) for c, k in collections.Counter(tuple(r["worst"]) for r in rows).most_common()]
    def site_region(a, b):
        g = box(a, b)
        if g == AN and a > -16.0: return "Western Andes of Peru"
        if g == "Elsewhere" and -5 <= a < 2 and -81 <= b < -77: return "Andes of Ecuador"
        if g == "Elsewhere" and 3 <= a < 15 and 33 <= b < 48: return "Ethiopian highlands"
        return {"Antarctica (ice-free rock)": "Antarctica"}.get(g, g)
    sr = collections.Counter(site_region(s["lat"], s["lon"]) for z in Z for s in z["sites"]); J["sites_by_region"] = dict(sr.most_common()); J["sites_total"] = int(sum(sr.values()))
    J["sites_elsewhere"] = sorted({(round(s["lat"], 1), round(s["lon"], 1)) for z in Z for s in z["sites"] if site_region(s["lat"], s["lon"]) == "Elsewhere"})
    J["patches_total"] = q([z["patches_total"] for z in Z])
    # ---- best 1% of at least one zone / of every zone
    anyb = cnt > 0; allb = cnt == nz; out2 = anyb & (reg != 0) & (reg != 1)
    J["best1_any_zone"] = dict(cells=int(anyb.sum()), outside_two_plateaus=int(out2.sum()), outside_by_region={RN[i]: int(((reg == i) & out2).sum()) for i in range(len(RN)) if ((reg == i) & out2).sum()}, regions=share(anyb))
    J["best1_every_zone"] = dict(cells=int(allb.sum()), km2=round(float(allb.sum() * 4 * np.pi * 6371.0088 ** 2 / (12 * 1024 ** 2))), regions=share(allb) if allb.sum() else {})
    # ---- agreement between maps
    J["two_mars_zones"], _ = agree(R)
    MO = np.array([np.load(d + "/rank_combined_nside1024.npy")[px] for d in sorted(glob.glob("runs/moon_*__all_variables"))], dtype=np.float32)
    J["lunar_and_mars"], _ = agree(MO, R); J["two_lunar"], _ = agree(MO); del MO
    J["spread_between_zones_by_region"] = {RN[i]: r1(100 * sd[reg == i].mean()) for i in range(len(RN)) if (reg == i).sum() >= 200}; J["spread_between_zones_all_land"] = r1(100 * sd.mean())
    # ---- Section 3.3: the zones' own values and Earth's reach
    lay = {v: V[v] for v in VARS}; reach = {}
    for v in VARS:
        t = np.array([z["target_median"][v] for z in Z], dtype=float); e = lay[v][np.isfinite(lay[v])]; lo, hi, p1, p99 = float(e.min()), float(e.max()), float(np.percentile(e, 1)), float(np.percentile(e, 99))
        reach[v] = dict(earth_min=round(lo, 3), earth_p1=round(p1, 3), earth_p99=round(p99, 3), earth_max=round(hi, 3), zones_min=round(float(t.min()), 3), zones_median=round(float(np.median(t)), 3), zones_max=round(float(t.max()), 3),
                        outside_minmax=int(((t < lo) | (t > hi)).sum()), outside_1_99=int(((t < p1) | (t > p99)).sum()), below_min_by=[round(float(lo - t.max()), 1), round(float(lo - t.min()), 1)] if (t < lo).all() else None,
                        above_max_by=[round(float(t.min() - hi), 1), round(float(t.max() - hi), 1)] if (t > hi).all() else None, n=len(t))
    J["reach"] = reach
    import all_zones as AZ
    P = AZ.PairingAll("mars"); ci = [P.names.index(d) for d in ("SiO2", "FeO")]; cov = []
    for z in Z:
        nm = AZ.PRESET.get(z["name"], z["name"]); pix = np.asarray(P.targets[nm]["healpix_pixels"], dtype=np.int64); own = int(np.isfinite(P.Bd[ci][:, pix]).all(0).sum()); cov.append(dict(name=z["name"], own=own, cells=int(pix.size), pct=round(100 * own / pix.size)))
    J["composition_coverage"] = cov; J["composition_coverage_summary"] = dict(pct=q([c["pct"] for c in cov]), full=sum(c["own"] == c["cells"] for c in cov), below_half=sum(c["pct"] < 50 for c in cov), lowest=min(cov, key=lambda c: c["pct"]))
    if CHECK: return compare(J)
    full = np.full(hp.npix, np.nan, dtype=np.float32); full[px] = mean; np.save("cube/_work/results_mean_rank_mars.npy", full)
    full[px] = sd; np.save("cube/_work/results_sd_rank_mars.npy", full); full = np.zeros(hp.npix, dtype=np.uint8); full[px] = cnt; np.save("cube/_work/results_best1_count_mars_all_variables.npy", full)
    json.dump(J, open("paper/results/section31_all_zones.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k in ("summary", "share_by_region", "band_medians", "koppen_bands", "best_cells", "second_sites", "worst_cells", "sites_by_region", "second_site_on_western_tibet", "site20_minus_site1", "region_mean_rank", "region_in_worst10", "rock_bands", "best1_any_zone", "best1_every_zone", "two_mars_zones", "lunar_and_mars", "two_lunar", "reach", "composition_coverage_summary"):
        print(k, json.dumps(J[k], ensure_ascii=False)[:1500])


def compare(J):
    """the six preset zones: this script's numbers beside the stored six-zone numbers"""
    six = "paper/results/_six_zones/"; S1 = json.load(open(six + "section31_extras.json", encoding="utf-8")); X = json.load(open(six + "section32_extras.json", encoding="utf-8")); B = json.load(open(six + "best_worst_tables.json", encoding="utf-8")) if os.path.exists(six + "best_worst_tables.json") else json.load(open("paper/results/best_worst_tables.json", encoding="utf-8"))
    bad = 0
    def same(label, a, b, tol=0.051):
        nonlocal bad; ok = abs(float(a) - float(b)) <= tol; bad += not ok; print(("ok   " if ok else "DIFF ") + label, a, b)
    for cut in ("best 1%", "best 5%", "best 10%"):
        for g in RN: same(f"{cut} {g}", J["share_by_region"][cut][g], S1["share_of_best_by_region_moon_mars"][cut][g][1])
    for b in ("best 1%", "best 5%", "best 10%", "worst 10%", "worst 1%", "all land"):
        for v, x in X["band_medians"]["mars " + b].items(): same(f"median {b} {v}", J["band_medians"][b][v], x, 0.0051 if v in ("svf_30km", "aridity_index") else 0.051)
    for b in ("best 1%", "worst 1%"):
        for c, x in X["koppen_bands"]["mars " + b].items(): same(f"climate {b} {c}", J["koppen_bands"][b].get(c, 0), x)
    for r in B["Where the worst 1% of the mean map lies"]["rows"]: same("worst 1% " + r[0], J["share_by_region"]["worst 1%"][r[0]], r[3])
    T = {k: v for k, v in X["target_region_best1"].items() if v["body"] == "mars"}; key = {"Jezero crater watershed": "jezero", "Gale crater": "gale", "Southern Meridiani, Endeavour": "meridiani", "Gusev crater": "gusev", "Erebus Montes": "erebus", "Deuteronilus Mensae": "deuteronilus"}
    for r in J["zone_rows"]:
        e = next(v for k, v in T.items() if key[r["name"]] in k)
        for g in (TB, AN, "Antarctica (ice-free rock)"): same(f"{r['name']} best 1% {g}", r["best1_regions"].get(g, 0), e[g])
    a = next(r for r in B["How much the maps of different targets agree"]["rows"] if r[0] == "Two Mars zones"); m = J["two_mars_zones"]
    for lab, x, y in (("pairs", m["pairs"], a[1]), ("r median", m["r_median_lowest"][0], a[2]), ("r lowest", m["r_median_lowest"][1], a[3]), ("best1 median", m["best1_overlap_median_lowest"][0], a[4]), ("best1 lowest", m["best1_overlap_median_lowest"][1], a[5]), ("worst1 median", m["worst1_overlap_median_lowest"][0], a[6]), ("worst1 lowest", m["worst1_overlap_median_lowest"][1], a[7])): same("two Mars zones " + lab, x, y, 0.0051)
    a = next(r for r in B["How much the maps of different targets agree"]["rows"] if r[0].startswith("A lunar")); m = J["lunar_and_mars"]
    for lab, x, y in (("pairs", m["pairs"], a[1]), ("r median", m["r_median_lowest"][0], a[2]), ("r lowest", m["r_median_lowest"][1], a[3]), ("best1 median", m["best1_overlap_median_lowest"][0], a[4]), ("best1 lowest", m["best1_overlap_median_lowest"][1], a[5])): same("lunar and Mars " + lab, x, y, 0.0051)
    a = next(r for r in B["How much the maps of different targets agree"]["rows"] if r[0].startswith("Two lunar")); m = J["two_lunar"]
    for lab, x, y in (("pairs", m["pairs"], a[1]), ("r median", m["r_median_lowest"][0], a[2]), ("r lowest", m["r_median_lowest"][1], a[3]), ("best1 median", m["best1_overlap_median_lowest"][0], a[4]), ("best1 lowest", m["best1_overlap_median_lowest"][1], a[5])): same("two lunar " + lab, x, y, 0.0051)
    same("best 1% of any zone, cells", J["best1_any_zone"]["cells"], S1["elsewhere_any_target_mars"]["of_any"], 0); same("outside the two plateaus", J["best1_any_zone"]["outside_two_plateaus"], S1["elsewhere_any_target_mars"]["cells"], 0)
    print("sites by region (paper: Tibetan 41, Western Andes of Peru 2, Central Andes 33, Antarctica 44):", J["sites_by_region"]); print("best cells", J["best_cells"]); print("second sites", J["second_sites"]); print("worst cells", J["worst_cells"])
    print("reach", json.dumps(J["reach"])[:900]); print("composition coverage (paper: Meridiani 596 of 681, Jezero 553 of 680, Deuteronilus 271 of ...):", [(c["name"], c["own"], c["cells"], c["pct"]) for c in J["composition_coverage"]])
    print("DIFFERENCES:", bad)


if __name__ == "__main__":
    main()
