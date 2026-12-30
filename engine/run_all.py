"""
Run EVERY preset target of a body under BOTH ranking systems (and, on Mars, also without composition).

    python engine/run_all.py moon
    python engine/run_all.py mars

The pairing is loaded once. A run that already has an output.json from the same code version is skipped,
so the batch can be stopped and started again. Writes runs/<body>_summary.json: one line per run.
"""
import io
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analog_engine as AE
from run import SYSTEMS, run_id, summary_row


def main():
    body = sys.argv[1]
    import jsonschema
    schema = AE.jl(AE.CONTRACT, "output_schema.json")
    P = AE.Pairing(body)
    cv = AE.code_version()
    rows, t0 = [], time.perf_counter()
    for name in P.targets:
        for cons in P.constructions(name):
            for system in SYSTEMS:
                out_dir = os.path.join("runs", run_id(P, name, cons, system))
                path = os.path.join(AE.ROOT, out_dir, "output.json")
                t1 = time.perf_counter()
                old = AE.jl(path) if os.path.exists(path) else None
                if old and old.get("contract_version") == "2.5" and old["run"]["code_version"] == cv:
                    doc, det, note = old, AE.jl(AE.ROOT, out_dir, "run_detail.json"), "kept"
                else:
                    doc, det, _ = P.run_preset(name, system, construction=cons, out_dir=out_dir)
                    jsonschema.Draft202012Validator(schema, format_checker=jsonschema.FormatChecker()).validate(doc)
                    note = f"{time.perf_counter() - t1:.0f} s"
                rows.append(summary_row(doc, det, cons, out_dir))
                r = rows[-1]
                print(f"{name[:26]:26s} {cons[:19]:19s} {system[:20]:20s} {r['variables']} variables, {r['cells']:4d} cells, best DI {r['best_di']:6.3f}, "
                      f"best place {r['best_site']['lat']:7.2f} {r['best_site']['lon']:8.2f}, {r['patches_total']} places [{note}]", flush=True)
                io.open(os.path.join(AE.ROOT, "runs", f"{body}_summary.json"), "w", encoding="utf-8").write(json.dumps(rows, indent=1, ensure_ascii=False))
    print(f"done: {len(rows)} runs in {(time.perf_counter() - t0) / 60:.1f} min")
    return 0


if __name__ == "__main__":
    sys.exit(main())
