"""Usage: python paper/b44_diff_results.py [name ...]
Old (cube/_work/before_B44/paper_results) vs new (paper/results) JSON, number by number.
Prints every number that moved by more than 1% (relative) or 0.01 (absolute), per file."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
OLD = os.path.join(ROOT, "cube", "_work", "before_B44", "paper_results"); NEW = os.path.join(HERE, "results")
def flat(d, p=""):
    if isinstance(d, dict):
        for k, v in d.items(): yield from flat(v, f"{p}/{k}")
    elif isinstance(d, list):
        for i, v in enumerate(d): yield from flat(v, f"{p}[{i}]")
    else: yield p, d
names = sys.argv[1:] or sorted(f[:-5] for f in os.listdir(NEW) if f.endswith(".json"))
for n in names:
    po, pn = os.path.join(OLD, n + ".json"), os.path.join(NEW, n + ".json")
    if not os.path.exists(po) or not os.path.exists(pn): continue
    a, b = dict(flat(json.load(open(po, encoding="utf-8")))), dict(flat(json.load(open(pn, encoding="utf-8"))))
    moved = []
    for k in a:
        x, y = a[k], b.get(k)
        if isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool):
            if abs(x - y) > 0.01 and abs(x - y) > 0.01 * max(abs(x), abs(y)): moved.append((k, x, y))
        elif x != y and not isinstance(x, (int, float)): moved.append((k, x, y))
    print(f"== {n}: {len(a)} values, {len(moved)} moved, {len(set(a) ^ set(b))} keys added/removed")
    for k, x, y in moved[:int(os.environ.get('NSHOW', 12))]: print(f"   {k}: {x} -> {y}")
