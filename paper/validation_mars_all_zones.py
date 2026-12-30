"""The declared main validation test for Mars with ALL proposed Exploration Zones as targets (30 Dec 2026).
    python paper/validation_mars_all_zones.py check   the six preset zones only, one pool seed: must give the stored result of validation_main_mars9.json
    python paper/validation_mars_all_zones.py         all zones -> paper/results/validation_main_mars_all_zones.json
Identical to validation_main.py / validation_mars9.py (5 pool seeds, 200,000 draws, 100 km merging, +-5 deg latitude band). The only
change is the list of targets: a known place's score is the median over all zones instead of over the six. The rank maps are not made
again here; they are read from cube/_work/mars_all_zones/standing32.npy (paper/mars_all_zones.py, our model, 9 variables).
The Moon test is not touched. Holm is recomputed over this Mars p and the stored Moon p.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path.insert(0, HERE)
import validation_main as V  # noqa: E402

if __name__ == "__main__":
    t0 = time.time(); S = V.load_sites(); check = "check" in sys.argv[1:]
    Z = [z for z in json.load(open(os.path.join(HERE, "results", "mars_all_zones.json"), encoding="utf-8"))["zones"] if z["usable"]]
    RP = np.load(os.path.join(ROOT, "cube", "_work", "mars_all_zones", "standing32.npy"), mmap_mode="r"); assert RP.shape[0] == len(Z)
    old = json.load(open(os.path.join(HERE, "results", "validation_main_mars9.json")))
    if check:
        V.SEEDS = V.SEEDS[:1]; six = [i for i, z in enumerate(Z) if z["example"]]; assert len(six) == 6
        r = V.body_run("mars", {"mars_sites": S["mars_sites"]}, RP_given=np.ascontiguousarray(RP[six]))["mars_sites"]; o = old["mars"]["mars_sites"]
        d = max(abs(a["score"] - b["score"]) for a, b in zip(r["clusters"], o["clusters"]))
        print("CHECK six zones: mean", r["mean_percentile_clusters"], "stored", o["mean_percentile_clusters"], "| largest difference of a place's score", round(d, 3),
              "| p (one seed)", r["p_latitude_matched"]["median"], "stored range", o["p_latitude_matched"]["min"], o["p_latitude_matched"]["max"], "|", round(time.time() - t0), "s")
        sys.exit(0)
    keep = {}
    res = dict(note="Mars, 9 variables, all proposed Exploration Zones with a stated centre as targets; otherwise the declared main test", targets=[z["name"] for z in Z],
               mars=V.body_run("mars", {"mars_sites": S["mars_sites"]}, RP_given=np.ascontiguousarray(RP), keep=keep))
    np.savez(os.path.join(ROOT, "cube", "_work", "validation_pool_mars_all_zones.npz"), **keep["mars_sites"])     # for the small-sample test
    pm = json.load(open(os.path.join(HERE, "results", "validation_main.json")))["moon"]["moon_sites"]["p_latitude_matched"]; pr = res["mars"]["mars_sites"]["p_latitude_matched"]
    h = V.holm(np.array([pm["median"], pr["median"]])); hw = V.holm(np.array([pm["max"], pr["max"]]))
    res["primary_holm"] = dict(moon=dict(p=pm["median"], p_holm=float(h[0]), p_holm_worst_seed=float(hw[0])), mars=dict(p=pr["median"], p_holm=float(h[1]), p_holm_worst_seed=float(hw[1])))
    res["seconds"] = round(time.time() - t0, 1)
    json.dump(res, open(os.path.join(HERE, "results", "validation_main_mars_all_zones.json"), "w"), indent=1)
    print(json.dumps(res["primary_holm"], indent=1)); print("saved")
