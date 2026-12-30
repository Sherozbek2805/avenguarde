"""The declared main validation test, for the Mars model WITH composition (9 variables). 23 Dec 2026.
    python paper/validation_mars9.py  ->  paper/results/validation_main_mars9.json
Identical to validation_main.py (5 pool seeds, 200,000 draws, 100 km merging, +-5 deg latitude band), with one change:
each Mars zone is ranked with its 'all_dimensions' construction (the cells that have composition) instead of 'without_composition'.
The Moon test is not touched. Holm is recomputed over this Mars p and the stored Moon p.
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import validation_main as V
class Pairing9(V.Pairing):
    def __init__(self, body):
        super().__init__(body)
        for t in self.targets.values(): t["primary_construction"] = "all_dimensions"
V.Pairing = Pairing9
if __name__ == "__main__":
    t0 = time.time(); S = V.load_sites()
    res = dict(note="Mars, 9 variables (with composition); otherwise the declared main test", mars=V.body_run("mars", {"mars_sites": S["mars_sites"]}))
    old = json.load(open(os.path.join(HERE, "results", "validation_main.json")))
    pm = old["moon"]["moon_sites"]["p_latitude_matched"]; pr = res["mars"]["mars_sites"]["p_latitude_matched"]
    h = V.holm(np.array([pm["median"], pr["median"]])); hw = V.holm(np.array([pm["max"], pr["max"]]))
    res["primary_holm"] = dict(moon=dict(p=pm["median"], p_holm=float(h[0]), p_holm_worst_seed=float(hw[0])), mars=dict(p=pr["median"], p_holm=float(h[1]), p_holm_worst_seed=float(hw[1])))
    res["seconds"] = round(time.time()-t0, 1)
    json.dump(res, open(os.path.join(HERE, "results", "validation_main_mars9.json"), "w"), indent=1)
    print(json.dumps(res["primary_holm"], indent=1)); print("saved")
