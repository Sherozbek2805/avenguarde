"""The small-sample test (validation_subsample.py) on the main Mars model with composition, 9 variables. 24 Dec 2026.
    python paper/validation_subsample_mars9.py -> paper/results/validation_subsample_mars9.json   (the 7-variable result file is left as it is)
"""
import os, sys, shutil, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import validation_subsample as S
class Pairing9(S.V.Pairing):
    def __init__(self, body):
        super().__init__(body)
        for t in self.targets.values(): t["primary_construction"] = "all_dimensions"
S.Pairing = Pairing9; S.NPZ = os.path.join(S.V.ROOT, "cube", "_work", "validation_pool_mars9.npz")
R = os.path.join(HERE, "results"); old = os.path.join(R, "validation_subsample.json"); keep = os.path.join(R, "_validation_subsample_keep.json")
shutil.copy(old, keep)
try:
    S.main(); r = json.load(open(old)); r["note"] = "Mars places, 9 variables (with composition), main test, one pool seed"; r.pop("recovery", None)
    json.dump(r, open(os.path.join(R, "validation_subsample_mars9.json"), "w"), indent=1)
finally:
    shutil.move(keep, old)
