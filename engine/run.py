"""
Run one preset target under BOTH ranking systems and check the output.

    python engine/run.py moon Haworth
    python engine/run.py mars "Jezero crater" --construction without_composition

Writes  runs/<body>_<target>__<system>/output.json   (contract 2.5, validated here)
        ... /di_*.png, rank_combined_*.png, *_nside1024.npy, run_detail.json
The main run of a Mars target uses composition (Pairing.main_construction); the run without it carries its name in the folder.
Both systems are always run and both are printed.
"""
import argparse
import io
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analog_engine as AE

SYSTEMS = ("all_variables", "earth_reachable_only")      # the main result first


def slug(s):
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")


def run_id(P, name, construction, system):
    """the folder of a preset run: the main construction has no suffix."""
    return f"{P.body}_{slug(name)}" + ("" if construction == P.main_construction(name) else "_" + slug(construction)) + f"__{system}"


def summary_row(doc, det, construction, out_dir):
    run, s1 = doc["run"], (doc["sites"][0] if doc["sites"] else None)
    return dict(target=run["target"]["name"], construction=construction, system=run["ranking"]["system"], variables=run["dims_used"],
                cells=run["target"]["cells"], cells_distinct=run["target"]["cells_distinct"], target_spread=run["target"]["spread"],
                best_di=round(det["full_map_min"], 3), patches_total=run["patches_total"],
                best_site=None if s1 is None else dict(lat=s1["lat"], lon=s1["lon"], koppen=(s1["koppen"] or {}).get("symbol"),
                                                       catalogue=s1["catalogue"]["name"] or s1["catalogue"]["status"]),
                run_utc=run["run_utc"], out_dir=out_dir.replace(os.sep, "/"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("body", choices=["moon", "mars"])
    ap.add_argument("target")
    ap.add_argument("--construction", default=None)
    ap.add_argument("--no-rasters", action="store_true")
    a = ap.parse_args()
    import jsonschema
    schema = AE.jl(AE.CONTRACT, "output_schema.json")
    P = AE.Pairing(a.body)
    tgt = P.targets[a.target]
    cons = a.construction or P.main_construction(a.target)
    print(f"{a.target} ({a.body}), construction {cons}: {tgt['cells']} cells")
    for system in SYSTEMS:
        out_dir = os.path.join("runs", run_id(P, a.target, cons, system))
        doc, det, _ = P.run_preset(a.target, system, construction=cons, out_dir=out_dir, write_rasters=not a.no_rasters)
        jsonschema.Draft202012Validator(schema, format_checker=jsonschema.FormatChecker()).validate(doc)
        run = doc["run"]
        print(f"\n=== {system}: {run['dims_used']} variables, set {run['ranking']['ranking_set']}   ({det['seconds']} s, output validates)")
        print(f"  target: {run['target']['cells']} cells, {run['target']['cells_distinct']} distinct; spread {det['target_spread']}")
        print(f"  best cell on Earth: DI {det['full_map_min']:.3f}; group DI at it {dict((k, None if v is None else round(v, 2)) for k, v in det['best_cells_group_di'].items())}")
        print(f"  places in the best 1%: {run['patches_total']}; listed {len(doc['sites'])}")
        for s in doc["sites"][:8]:
            print(f"   {s['rank']:2d}. {s['lat']:7.2f} {s['lon']:8.2f}  DI {s['di_combined']:.3f}  {s['patch_cells']:4d} cells  "
                  f"{(s['koppen'] or {}).get('symbol', '-'):3s} {((s['lithology'] or {}).get('description', '-'))[:26]:26s} "
                  f"{s['catalogue']['status'] + (': ' + s['catalogue']['name'] if s['catalogue']['name'] else '')}"[:150])
    return 0


if __name__ == "__main__":
    sys.exit(main())
