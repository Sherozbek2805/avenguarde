"""
A small web API on top of the engine, for the website and the backend.

    python -m uvicorn api:app --app-dir engine --host 127.0.0.1 --port 8000
    open http://127.0.0.1:8000/docs          (every endpoint, with a "Try it out" button)

    GET  /health                             is it up, which code version
    GET  /presets?body=moon                  the preset targets (name, centre, shape, cells)
    GET  /runs                               finished runs on disk, newest first
    GET  /runs/{run_id}                      one run: the contract's output JSON
    GET  /runs/{run_id}/files/{name}         a map of that run (PNG or .npy)
    POST /search                             start a search; returns a job id at once
    GET  /jobs/{job_id}                      queued | running | done | failed (+ run_id when done)
    GET  /point?run_id=..&lat=..&lon=..      any Earth cell against that run's target
    GET  /runs/{run_id}/screen?aridity=pass  the run's sites under Earth-only filters (B41): ranks and order unchanged

A search takes from a few seconds (a small region) to about a minute (several hundred cells), so /search
does not wait: poll /jobs/{id} every few seconds, then fetch /runs/{run_id}. One search runs at a time.

Nothing here computes anything the engine does not: it only calls analog_engine.
"""
import io
import json
import os
import re
import sys
import threading
import time
import uuid
from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from typing import Literal, Optional

from fastapi import FastAPI, HTTPException, Query
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from pydantic import BaseModel, Field

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analog_engine as AE
import earth_filters as EF
from run import run_id as preset_run_id

RUNS = os.path.join(AE.ROOT, "runs")
MAX_TARGET_CELLS = 1500          # a larger target would hold the one worker for several minutes
MAX_STATES = 4                   # finished runs kept in memory for /point (each is about 80 MB)
RUN_ID = re.compile(r"^[a-z0-9_]{1,120}$")
FILE_NAME = re.compile(r"^[A-Za-z0-9_.-]{1,80}\.(png|npy|json)$")

app = FastAPI(title="Terrestrial Analog Finder", version="2.5",
              description="Earth analogs of a place on the Moon or Mars. Output follows contract 2.5 (contract/output_schema.json).")
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["GET", "POST"], allow_headers=["*"])

_pairings, _states, _jobs = {}, OrderedDict(), {}
_lock = threading.Lock()                       # the engine keeps caches; one request at a time touches it
_worker = ThreadPoolExecutor(max_workers=1)


def pairing(body):
    if body not in ("moon", "mars"):
        raise HTTPException(422, "body must be moon or mars")
    if body not in _pairings:
        _pairings[body] = AE.Pairing(body)
    return _pairings[body]


def run_dir(run_id):
    if not RUN_ID.match(run_id) or not os.path.exists(os.path.join(RUNS, run_id, "output.json")):
        raise HTTPException(404, f"no finished run called {run_id}")
    return os.path.join("runs", run_id)


class Preset(BaseModel):
    name: str = Field(..., description="exactly as /presets lists it, e.g. Haworth")
    construction: Optional[str] = Field(None, description="Mars only: all_dimensions (with composition, the main run) or without_composition; default is the main one")


class Selection(BaseModel):
    method: Literal["circle", "rectangle", "pixel_list"]
    params: dict = Field(..., description="circle: {lat, lon, radius_km}. rectangle: {lat_min, lat_max, lon_min, lon_max}. pixel_list: {nside, pixels[]}")


class SearchRequest(BaseModel):
    body: Literal["moon", "mars"]
    system: Literal["all_variables", "earth_reachable_only"] = Field(..., description="the ranking system; run both and show both")
    preset: Optional[Preset] = None
    selection: Optional[Selection] = None
    name: Optional[str] = Field(None, max_length=80, description="a label for a custom target")


@app.get("/health")
def health():
    return dict(status="ok", contract_version="2.5", code_version=AE.code_version(), bodies_loaded=sorted(_pairings),
                jobs={k: v["status"] for k, v in list(_jobs.items())[-10:]})


@app.get("/presets")
def presets(body: Literal["moon", "mars"]):
    P = pairing(body)
    T = AE.jl(AE.CONTRACT, f"targets_{body}.json")["targets"]
    return [dict(name=t["name"], body=body, center_lat=t["center_lat"], center_lon=t["center_lon"], geometry=t["geometry"],
                 cells=t["cells"], main_construction=P.main_construction(t["name"]), constructions=P.constructions(t["name"]),
                 source=t["geometry_source"]) for t in T]


@app.get("/runs")
def runs():
    out = []
    if os.path.isdir(RUNS):
        for d in os.listdir(RUNS):
            f = os.path.join(RUNS, d, "output.json")
            if RUN_ID.match(d) and os.path.exists(f):
                doc = json.load(io.open(f, encoding="utf-8"))
                r = doc["run"]
                out.append(dict(run_id=d, body=r["target"]["body"], target=r["target"]["name"], method=r["target"]["selection"]["method"],
                                system=r["ranking"]["system"], variables=r["dims_used"], cells=r["target"]["cells"], contract_version=doc.get("contract_version"),
                                sites=len(doc["sites"]), run_utc=r["run_utc"]))
    return sorted(out, key=lambda q: q["run_utc"], reverse=True)


@app.get("/runs/{run_id}")
def run_output(run_id: str):
    return json.load(io.open(os.path.join(AE.ROOT, run_dir(run_id), "output.json"), encoding="utf-8"))


FilterReq = Optional[Literal["pass", "not_fail"]]


@app.get("/runs/{run_id}/screen")
def run_screen(run_id: str, permafrost: FilterReq = None, aridity: FilterReq = None,
               bare_ground: FilterReq = None, saline: FilterReq = None, uv: FilterReq = None):
    """The run's sites under the Earth-only filters chosen (VARIABLES.md B41). A screen AFTER ranking: it hides sites,
    never re-ranks; every kept site keeps its rank number. 'pass' keeps pass only; 'not_fail' keeps pass and unknown
    (missing data is unknown, never fail). Saline is positive-only, so saline=not_fail keeps everything."""
    doc = run_output(run_id)
    require = {k: v for k, v in dict(permafrost=permafrost, aridity=aridity, bare_ground=bare_ground, saline=saline, uv=uv).items() if v}
    kept, dropped = EF.screen(doc["sites"], require)
    with_f = lambda s: dict(s, earth_filters=s.get("earth_filters") or EF.at(int(s["healpix_pixel"])))
    return dict(run_id=run_id, require=require, applied="after ranking; ranks and order unchanged",
                filters=EF.definitions(), sites_total=len(doc["sites"]), sites_kept=len(kept),
                kept=[with_f(s) for s in kept], dropped=[dict(rank=s["rank"], healpix_pixel=s["healpix_pixel"],
                                                             earth_filters=with_f(s)["earth_filters"]) for s in dropped])


@app.get("/runs/{run_id}/files/{name}")
def run_file(run_id: str, name: str):
    d = run_dir(run_id)
    path = os.path.join(AE.ROOT, d, name)
    if not FILE_NAME.match(name) or not os.path.isfile(path):
        raise HTTPException(404, "no such file in this run")
    return FileResponse(path)


def _search(job_id, req: SearchRequest):
    job = _jobs[job_id]
    job.update(status="running", started=time.time())
    try:
        with _lock:
            P = pairing(req.body)
            if req.preset:
                if req.preset.name not in P.targets:
                    raise ValueError(f"no preset called {req.preset.name!r}; see /presets")
                cons = req.preset.construction or P.main_construction(req.preset.name)
                if cons not in P.constructions(req.preset.name):
                    raise ValueError(f"{req.preset.name} has no construction called {cons!r}")
                run_id = preset_run_id(P, req.preset.name, cons, req.system)
                doc, det, state = P.run_preset(req.preset.name, req.system, construction=cons, out_dir=os.path.join("runs", run_id))
            else:
                sel = req.selection
                n = P.select_pixels(sel.method, sel.params).size
                if n == 0:
                    raise ValueError("the shape contains no cell centre; make it larger (one cell is 6 to 7 km across)")
                if n > MAX_TARGET_CELLS:
                    raise ValueError(f"the shape holds {n} cells; the limit is {MAX_TARGET_CELLS}. Make it smaller.")
                run_id = f"custom_{req.body}_{job_id[:8]}__{req.system}"
                doc, det, state = P.run_custom(sel.method, sel.params, req.system, name=req.name or f"custom {sel.method}",
                                               out_dir=os.path.join("runs", run_id))
            _states[run_id] = (req.body, state)
            while len(_states) > MAX_STATES:
                _states.popitem(last=False)
        job.update(status="done", run_id=run_id, seconds=round(time.time() - job["started"], 1), sites=len(doc["sites"]))
    except Exception as e:                       # the message goes back to the caller; the server stays up
        job.update(status="failed", error=f"{type(e).__name__}: {e}", seconds=round(time.time() - job.get("started", time.time()), 1))


@app.post("/search", status_code=202)
def search(req: SearchRequest):
    if (req.preset is None) == (req.selection is None):
        raise HTTPException(422, "give exactly one of preset or selection")
    job_id = uuid.uuid4().hex
    _jobs[job_id] = dict(status="queued", queued=time.time(), body=req.body, system=req.system)
    _worker.submit(_search, job_id, req)
    return dict(job_id=job_id, status="queued", poll=f"/jobs/{job_id}")


@app.get("/jobs/{job_id}")
def job(job_id: str):
    if job_id not in _jobs:
        raise HTTPException(404, "no such job (jobs are forgotten when the server restarts; finished runs stay under /runs)")
    j = dict(_jobs[job_id])
    if j["status"] == "running":
        j["running_seconds"] = round(time.time() - j["started"], 1)
    return j


@app.get("/point")
def point(run_id: str, lat: float = Query(..., ge=-90, le=90), lon: float = Query(..., ge=-180, le=360)):
    d = run_dir(run_id)
    with _lock:
        if run_id not in _states:
            body = json.load(io.open(os.path.join(AE.ROOT, d, "output.json"), encoding="utf-8"))["run"]["target"]["body"]
            _states[run_id] = (body, pairing(body).state_from_disk(d))
            while len(_states) > MAX_STATES:
                _states.popitem(last=False)
        _states.move_to_end(run_id)
        body, state = _states[run_id]
        return pairing(body).point(state, lat, lon)
