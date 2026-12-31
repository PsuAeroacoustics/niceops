"""The NICEOPS assistant UI: a local web server around the agent loop and the NICEOPS MCP server.

    mcp/.venv/bin/python -m niceops_ui.app [--port 8765] [--provider anthropic|claude-code|demo] [--knowledge expert]

then open http://127.0.0.1:8765. It listens on localhost only. Sessions are logged to
mcp/ui_sessions/<id>.jsonl.
"""

from __future__ import annotations

import argparse
import asyncio
import json
import os
import subprocess
from contextlib import asynccontextmanager
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from sse_starlette.sse import EventSourceResponse

from niceops_mcp import config, jobs, runs, results

from . import geo, panels
from .agent import AgentSession
from .bridge import NiceopsBridge
from .claude_code import ClaudeCodeSession
from .providers import ScriptedProvider, make_provider

HERE = Path(__file__).resolve().parent
LOG_DIR = Path(os.environ.get("NICEOPS_UI_LOGS", config.MCP_DIR / "ui_sessions"))
SETTINGS = {"provider": os.environ.get("NICEOPS_UI_PROVIDER", "anthropic"),
            "knowledge": os.environ.get("NICEOPS_MCP_KNOWLEDGE", "expert")}
STATE: dict = {"bridge": None, "sessions": {}}

DEMO_SCRIPT = [
    {"call": "list_data"},
    {"call": "create_procedure", "args": {
        "name": "demo_approach",
        "procedure": {"start": {"lat": 40.99, "lon": -72.33, "alt_ft": 1500, "speed_kt": 100, "course_deg": 111,
                                "ground_alt_ft": 55},
                      "segments": [{"type": "level", "duration_s": 20},
                                   {"type": "descent", "angle_deg": 6, "until_alt_ft": 1350},
                                   {"type": "speed", "to_speed_kt": 40, "rate_kt_per_s": 1.0, "angle_deg": -6},
                                   {"type": "descent", "angle_deg": 6, "until_alt_ft": 400}]},
        "check_database": "databases/B407_fixed_load_factor.nod", "vehicle": "databases/B407.json",
        "end_at": {"lat": 40.959417, "lon": -72.251667}}},
    {"call": "run_analysis", "args": {
        "name": "demo_approach", "database": "databases/B407_fixed_load_factor.nod",
        "vehicle": "databases/B407.json", "tracks": ["$track"],
        "options": {"temperature": 295.85, "humidity": 73, "pressure": 101.325, "origin": [40.959417, -72.251667],
                    "ground_elevation": 54.9, "grid": [-25000, 6000, -10000, 14000], "gridstep": 400,
                    "cmin": 55, "cmax": 85, "cstep": 5},
        "outputs": ["contours"]}},
    {"say": "Demo mode (no language model): I flew a 6 deg B407 approach to East Hampton and ran it. "
            "The footprint and the flight profile are on the right. Edit the procedure there and rerun it, "
            "or select two runs to compare."},
]


class DemoProvider(ScriptedProvider):
    """The scripted provider with the demo's track path filled in from create_procedure's result."""
    name = "demo"

    def add_tool_results(self, results):
        super().add_tool_results(results)
        for r in results:
            try:
                data = json.loads(r.text)
            except (json.JSONDecodeError, TypeError):
                continue
            if isinstance(data, dict) and data.get("track"):
                for entry in self.script:
                    if entry.get("args", {}).get("tracks") == ["$track"]:
                        entry["args"]["tracks"] = [data["track"]]


@asynccontextmanager
async def lifespan(app: FastAPI):
    async with NiceopsBridge(knowledge=SETTINGS["knowledge"]) as bridge:
        STATE["bridge"] = bridge
        yield


app = FastAPI(title="NICEOPS assistant", lifespan=lifespan)
app.mount("/static", StaticFiles(directory=HERE / "static"), name="static")


def _session(sid: str) -> AgentSession:
    s = STATE["sessions"].get(sid)
    if s is None:
        raise HTTPException(404, f"no session {sid}")
    return s


def _guard(fn, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except (geo.NoFrame, ValueError, runs.RunRequestError, FileNotFoundError) as e:
        raise HTTPException(422, str(e))


@app.get("/")
async def index():
    return FileResponse(HERE / "static" / "index.html")


class NewSession(BaseModel):
    provider: str | None = None


@app.post("/api/sessions")
async def new_session(body: NewSession):
    kind = body.provider or SETTINGS["provider"]
    if kind == "claude-code":  # the local CLI and its sign-in (a subscription), not the API
        s = ClaudeCodeSession(STATE["bridge"], LOG_DIR, SETTINGS["knowledge"])
    else:
        try:
            provider = DemoProvider(json.loads(json.dumps(DEMO_SCRIPT))) if kind == "demo" else make_provider(kind)
        except Exception as e:  # e.g. no credentials
            raise HTTPException(400, f"could not start provider {kind!r}: {e}")
        s = AgentSession(provider, STATE["bridge"], LOG_DIR)
    STATE["sessions"][s.id] = s
    return {"session_id": s.id, "provider": s.provider.name, "model": getattr(s.provider, "model", None),
            "knowledge": SETTINGS["knowledge"]}


class Message(BaseModel):
    text: str


@app.post("/api/sessions/{sid}/messages", status_code=202)
async def post_message(sid: str, body: Message):
    s = _session(sid)
    asyncio.create_task(s.send(body.text))
    return {"accepted": True}


@app.get("/api/sessions/{sid}/events")
async def events(sid: str):
    s = _session(sid)

    async def stream():
        while True:
            event = await s.queue.get()
            yield {"data": json.dumps(event, default=str)}

    return EventSourceResponse(stream())


@app.get("/api/runs")
async def list_runs():
    return {"runs": runs.list_runs()}


@app.get("/api/runs/{rid}")
async def run_record(rid: str):
    r = _guard(runs.load_run, rid)
    return {k: r[k] for k in ("run_id", "name", "status", "physics", "warnings", "errors", "summary", "frame",
                              "outputs", "wall_time_s", "source_envelope", "observers", "request", "places",
                              "server_notes") if k in r}


@app.get("/api/runs/{rid}/overview")
async def run_overview(rid: str):
    """What the results panel shows for one run: areas by level per metric, levels at the places,
    the flight's conditions, and what to watch (source envelope, warnings)."""
    r = _guard(runs.load_run, rid)
    levels = {}
    try:
        lv = results.get_results(rid, ["levels"]).get("levels") or {}
        for m, v in lv.items():
            if isinstance(v, dict):
                levels[m] = {"max_db": v.get("max_db"), "areas_km2": v.get("area_at_or_above_km2_by_cell_count"),
                             "grid": "grid" in v, "edge_db": v.get("max_level_on_grid_edge_db")}
    except Exception as e:  # a run with no level file still has a record
        levels = {"error": str(e)}
    tracks = r["request"].get("tracks") or []
    flight = None
    if len(tracks) == 1:
        try:
            t = runs.resolve_input(tracks[0])
            if runs._first_position(t) is not None:
                flight = runs.summarize_wgs84_track(t, "ft").get("flight_conditions")
        except Exception:
            flight = None
    return {"run_id": rid, "name": r["name"], "status": r["status"], "levels": levels,
            "places": (r.get("places") or {}).get("levels"), "places_error": (r.get("places") or {}).get("error"), "flight": flight,
            "source_envelope": r.get("source_envelope"), "warnings": r.get("warnings", [])[:8],
            "server_notes": r.get("server_notes", []), "physics": r.get("physics"),
            "database": r["request"].get("database"), "options": r["request"].get("options")}


@app.get("/api/jobs")
async def list_jobs():
    """The background jobs, from their folders: a page opened anew finds the searches an earlier one started."""
    return {"jobs": await asyncio.to_thread(jobs.jobs)}


@app.post("/api/jobs/{job_id}/cancel")
async def cancel_job(job_id: str):
    return await asyncio.to_thread(_guard, jobs.cancel, job_id)


@app.post("/api/sessions/{sid}/jobs/{job_id}/ended")
async def job_ended(sid: str, job_id: str):
    """The page saw a background job end: the agent hears of it with the next message."""
    s = _session(sid)
    j = await asyncio.to_thread(_guard, jobs.state, job_id)
    if j["status"] != "running" and job_id not in s.jobs_told:
        s.jobs_told.add(job_id)
        s.note_ui_action(f"the background job {job_id} ({j.get('name')}) ended: {j.get('outcome') or j.get('error') or j['status']}; "
                         "job_status gives its result")
    return j


@app.get("/api/compare")
async def compare_view(base: str, alt: str):
    return _guard(results.compare_runs, base, alt)


class View(BaseModel):
    mode: str
    runs: list[str]
    metric: str = "sel"


@app.post("/api/sessions/{sid}/view")
async def view_changed(sid: str, body: View):
    """The planner changed what the map shows: the agent hears it with the next message (the latest view only)."""
    s = _session(sid)
    what = (f"the map shows the {body.metric.upper()} footprint of {body.runs[0]}" if body.mode == "single" and body.runs
            else f"the map shows the {body.metric.upper()} difference {body.runs[1]} minus {body.runs[0]}" if len(body.runs) == 2
            else "the map shows no run")
    s.pending_notes = [n for n in s.pending_notes if not n.startswith("the map shows")] + [what]
    s._log({"type": "ui_view", "text": what})
    return {"ok": True}


@app.get("/api/runs/{rid}/footprint")
async def run_footprint(rid: str, metric: str = "sel"):
    return _guard(geo.footprint, rid, metric)


@app.get("/api/runs/{rid}/track")
async def run_track(rid: str):
    return _guard(geo.track, rid)


@app.get("/api/runs/{rid}/profile")
async def run_profile(rid: str):
    return _guard(geo.profile, rid)


@app.get("/api/runs/{rid}/procedure")
async def run_procedure(rid: str):
    p = _guard(geo.procedure_of, rid)
    if p is None:
        raise HTTPException(404, "this run's track was not flown from a procedure")
    return p


@app.get("/api/runs/{rid}/weather")
async def run_weather(rid: str, scenario: str | None = None):
    return _guard(panels.weather, rid, scenario)


@app.get("/api/runs/{rid}/limits")
async def run_limits(rid: str):
    return await asyncio.to_thread(_guard, panels.limits, rid)


@app.get("/api/routes/{rid}")
async def route_search(rid: str):
    return _guard(geo.route_search, rid)


@app.get("/api/runs/{rid}/fixes")
async def run_fixes(rid: str):
    return _guard(panels.fixes, rid)


@app.get("/api/runs/{rid}/terrain")
async def run_terrain(rid: str):
    return await asyncio.to_thread(_guard, panels.terrain_image, rid)


@app.get("/api/layers")
async def gis_layers(scenario: str | None = None, run: str | None = None):
    return _guard(panels.layers, scenario, run)


@app.get("/api/scenarios/{name}/population")
async def scenario_population(name: str):
    return _guard(panels.population, name)


class Check(BaseModel):
    procedure: dict
    vehicle: str | None = None
    database: str | None = None
    wind: str | None = None


@app.post("/api/procedure/check")
async def procedure_check(body: Check):
    """Fly a procedure and check it (flight check, the database's envelope, the wind report) without a run.
    Not through the create_procedure tool, which writes the procedure's files: a check leaves none."""
    try:
        data = await asyncio.to_thread(runs.create_procedure, "ui_check", body.procedure, publish=False,
                                       vehicle=body.vehicle or None, check_database=body.database or None,
                                       wind=body.wind or None)
    except (ValueError, KeyError, OSError, subprocess.TimeoutExpired) as e:
        return {"refused": True, "output": [str(e).strip("'\"")]}
    return {"refused": bool(data.get("refused")) or data["exit_status"] != 0,
            "output": data["output"], "summary": data.get("track_summary")}


@app.get("/api/difference")
async def difference(base: str, alt: str, metric: str = "sel", floor: float = 55.0):
    return _guard(geo.difference, base, alt, metric, floor)


@app.get("/api/scenarios/{name}/places")
async def scenario_places(name: str):
    return geo.places(name)


@app.get("/api/scenarios")
async def scenarios():
    d = config.DATA_DIRS["scenarios"]
    return {"scenarios": sorted(p.name for p in d.iterdir() if p.is_dir()) if d.exists() else []}


class Compare(BaseModel):
    base: str
    alternative: str


@app.post("/api/sessions/{sid}/actions/compare")
async def action_compare(sid: str, body: Compare):
    s = _session(sid)
    outcome = await STATE["bridge"].call("compare_runs", {"base_run_id": body.base, "alternative_run_id": body.alternative})
    if outcome.is_error:
        raise HTTPException(422, outcome.text)
    data = outcome.data() or {}
    # One SEL level file, or one per track (sel:<track>_LAE).
    changes = {m: (v.get("energy_mean_db") or {}).get("change") for m, v in (data.get("metrics") or {}).items()
               if m.split(":")[0] == "sel" and isinstance(v, dict)}
    revised = {p["base"]: p["alternative"] for p in data.get("paired") or []}
    track = lambda m: m[4:].removesuffix("_LAE")  # noqa: E731
    change = ", ".join(f"{c} dB" + (f" ({track(m)}{f' to {track(revised[m])}' if m in revised else ''})" if m != "sel" else "") for m, c in changes.items()) or "None dB"
    s.note_ui_action(f"compared {body.base} (base) with {body.alternative}: energy-mean SEL change {change} "
                     "over the region where either is at least 55 dB")
    await s.emit({"type": "ui_action", "text": f"Compared {body.base} with {body.alternative}"})
    return data


class Rerun(BaseModel):
    run_id: str
    procedure: dict
    name: str | None = None
    wind: str | None = None  # the flight check's and the report's; the run keeps its own air


def _only(v) -> str | None:
    """A file given by itself or as a list of one (a run of one track may name its database either way)."""
    if isinstance(v, list) and len(v) == 1:
        v = v[0]
    return v if isinstance(v, str) else None


@app.post("/api/sessions/{sid}/actions/rerun")
async def action_rerun(sid: str, body: Rerun):
    s = _session(sid)
    src = _guard(geo.procedure_of, body.run_id)
    if src is None:
        raise HTTPException(422, "this run's track was not flown from a procedure")
    req = src["request"]
    old_track = runs.resolve_input(req["tracks"][0])
    end_lat, end_lon = runs._last_position(old_track)
    name = body.name or f"{src['name']}_edit"
    # The checks take one database and one vehicle, and the track is written in the run's unit.
    database, vehicle = _only(req.get("database")), _only(req.get("vehicle"))
    options = dict(req.get("options") or {})
    units = next((v for k, v in options.items() if runs._normalize_key(k) == "units"), "ft")
    # Without an --origin the run's frame starts at its track's first position, which the edit may move:
    # the rerun is given that origin, so that the two runs stay in one frame.
    origin = runs.load_run(body.run_id)["frame"].get("origin")
    if origin and not any(runs._normalize_key(k) == "origin" for k in options):
        options["origin"] = origin
    # A procedure with fixes is flown where its fixes are; one without is shifted to end where the original did.
    has_fix = any(sg.get("type") in ("direct_to", "track_to") for sg in body.procedure.get("segments", []))
    proc = await STATE["bridge"].call("create_procedure", {
        "name": name, "procedure": body.procedure, "units": units, **({} if has_fix else {"end_at": {"lat": end_lat, "lon": end_lon}}),
        **({"wind": body.wind} if body.wind else {}),
        **({"check_database": database} if database else {}), **({"vehicle": vehicle} if vehicle else {})})
    pdata = proc.data() or {}
    if proc.is_error or pdata.get("exit_status") != 0:
        msg = proc.text if proc.is_error else "; ".join(pdata.get("output", [])[-3:])
        s.note_ui_action(f"tried to rerun {body.run_id} with an edited procedure, which was refused: {msg}")
        raise HTTPException(422, f"the edited procedure was refused: {msg}")
    args = {"name": name, "database": req["database"], "tracks": [pdata["track"]], "vehicle": req.get("vehicle"),
            "observers": req.get("observers"), "places": req.get("places"), "options": options,
            "outputs": [o for o in (req.get("outputs") or []) if o not in ("sel", "summary", "state")]}
    run = await STATE["bridge"].call("run_analysis", {k: v for k, v in args.items() if v is not None})
    rdata = run.data() or {}
    if run.is_error:
        raise HTTPException(422, run.text)
    if rdata.get("status") == "running" and rdata.get("job_id"):  # a long run: the page follows its job
        s.note_ui_action(f"edited the procedure of {body.run_id} and is running it again in the background "
                         f"(job {rdata['job_id']})")
        await s.emit({"type": "job", "job_id": rdata["job_id"], "by": "ui"})
        return rdata
    if not rdata.get("run_id"):  # its job was stopped while this waited for it
        s.note_ui_action(f"the rerun of {body.run_id} with an edited procedure was stopped before it finished")
        raise HTTPException(409, "The rerun was stopped.")
    s.note_ui_action(f"edited the procedure of {body.run_id} and reran it as {rdata.get('run_id')} "
                     f"({rdata.get('status')}); the procedure is in get_run_record({rdata.get('run_id')})")
    s.runs.append(rdata.get("run_id"))
    await s.emit({"type": "run", "run_id": rdata.get("run_id"), "status": rdata.get("status"), "by": "ui"})
    return rdata


def main() -> None:
    import uvicorn

    ap = argparse.ArgumentParser(description="NICEOPS assistant UI (local)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--provider", default=SETTINGS["provider"], help="anthropic (API key, default), claude-code (the local CLI's sign-in) or demo (no model)")
    ap.add_argument("--knowledge", default=SETTINGS["knowledge"], choices=config.TIERS)
    args = ap.parse_args()
    SETTINGS.update(provider=args.provider, knowledge=args.knowledge)
    uvicorn.run(app, host="127.0.0.1", port=args.port, log_level="info")


if __name__ == "__main__":
    main()
