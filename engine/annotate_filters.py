"""
Add the Earth-only filters (VARIABLES.md B41) to run files that were written before the filters existed.

    python engine/annotate_filters.py            # every runs/*/output.json
    python engine/annotate_filters.py --check    # report only, write nothing

It adds sites[].earth_filters (read from each site's healpix_pixel, exactly as the engine does) and
run.earth_filters (definitions only: the best-1% shares need the run's rank array, which is not kept
in this copy of the repository). NOTHING ELSE in a file changes: the script re-reads the file it
wrote and checks that, with the added fields removed, it is identical to the original.
A filter is a screen after ranking: no DI, rank, patch or order is touched.
"""
import argparse
import glob
import io
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import earth_filters as EF
import jsonschema

ROOT = EF.ROOT


def strip(d):
    d = json.loads(json.dumps(d))
    d["run"].pop("earth_filters", None)
    for s in d["sites"]:
        s.pop("earth_filters", None)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    schema = json.load(io.open(os.path.join(ROOT, "contract", "output_schema.json"), encoding="utf-8"))
    V = jsonschema.Draft202012Validator(schema, format_checker=jsonschema.FormatChecker())
    files = sorted(glob.glob(os.path.join(ROOT, "runs", "*", "output.json")))
    n_done = 0
    for f in files:
        raw = io.open(f, encoding="utf-8").read()
        doc = json.loads(raw)
        if json.dumps(doc, indent=1, ensure_ascii=False) != raw:
            print(f"SKIP {os.path.relpath(f, ROOT)}: not in the engine's own format, left untouched")
            continue
        orig = strip(doc)
        for s in doc["sites"]:
            s["earth_filters"] = EF.at(int(s["healpix_pixel"]))
        doc["run"]["earth_filters"] = EF.run_block(None)
        V.validate(doc)
        out = json.dumps(doc, indent=1, ensure_ascii=False)
        if strip(json.loads(out)) != orig:
            raise SystemExit(f"STOP {f}: something other than the filter fields changed")
        passes = {k: sum(s["earth_filters"][k]["state"] == "pass" for s in doc["sites"]) for k in EF.available()}
        print(f"{'ok  ' if not a.check else 'would'} {os.path.relpath(f, ROOT):70s} sites {len(doc['sites']):2d}  pass {passes}")
        if not a.check:
            eol = "\r\n" if b"\r\n" in open(f, "rb").read(4096) else "\n"     # keep the file's own line endings
            io.open(f, "w", encoding="utf-8", newline=eol).write(out)
        n_done += 1
    print(f"{n_done} of {len(files)} files {'checked' if a.check else 'written'}")


if __name__ == "__main__":
    main()
