"""NICEOPS as an MCP server (stdio).

The tools wrap the niceops and niceops_procedure executables and read their output files. The
physics is NICEOPS's; this layer validates paths, owns output locations, and summarizes results.
"""

from __future__ import annotations

import functools
import logging
from typing import Annotated, Any

import anyio
import anyio.from_thread
import anyio.to_thread
from mcp.server import MCPServer
from mcp.server.mcpserver import Context, Image
from mcp.server.mcpserver.exceptions import ToolError
from pydantic import Field

from . import (catalog, config, jobs, knowledge, options, plots, population, results, route_plan, route_setup, runs,
               sensitivity as sens)

log = logging.getLogger("niceops_mcp")

_BASE_INSTRUCTIONS = """\
NICEOPS predicts the noise of a rotorcraft operation on the ground: from a flight trajectory and a
measured noise database of that aircraft (a .nod file of noise "spheres" by flight condition), it
computes each observer's sound exposure level (SEL) and, on request, other metrics (DNL, LAmax, ...).
These tools run the NICEOPS executables on files in this repository and a run workspace, and read
back their outputs.

- list_data: the databases, vehicle files, tracks, atmospheres and observer arrays available.
- create_procedure flies a procedure (segments) into a track and reports its flight conditions;
  run_analysis runs niceops, on a grid and, with places, at named places by latitude and longitude
  in the same call; get_results, compare_runs and plot read what runs wrote.
- population_exposure counts people at or above levels (Census blocks or points); sensitivity reruns
  runs with varied options to test whether a change holds; run_analysis estimate_only gives a run's
  time before it runs, and grid_fit sizes the grid until a contour closes.
- In the assistant UI the planner sees a map: show_on_map puts a run's footprint, or the difference
  of two runs, on it. Interface notes at the start of a message say what the planner is looking at.
  Beside the results the planner can open, for the run shown: Weather (the run's air, wind profile and
  the site's climatology), Aircraft limits (the vehicle file, the database's stored conditions against
  the run's states, and the flight check of its track), and Site data (population, shaded relief and
  land-cover layers, and the procedure's fixes). The planner can edit a procedure in a form, pick fixes
  on the map, and check it in a wind before running it.
- For "find a quieter route": draft_route_search turns the planner's choices (route, aircraft, places to
  protect, limits) into a search and says in plain words what it will do; show the planner that
  summary and get a yes, then pass its plan_route arguments to plan_route, which searches under the
  operator's limits and the flight checks (niceops_route). It scores the site's whole community and
  holds the protected places; route_history gives its convergence.
- Long work runs in the background: a result with status "running" and a job_id goes on by itself.
  Say so to the planner; job_status waits for it or gives its result, cancel_job stops it. The planner's
  page shows its progress and says when it ends.
- Lengths in files and options are feet unless the run gives units = "m".
- niceops refuses inputs it cannot serve and says why; those messages come back verbatim.
"""

_KNOWLEDGE_INSTRUCTIONS = {
    1: "\nlist_knowledge, read_knowledge and search_knowledge serve the NICEOPS documentation "
       "(README, MANUAL, THEORY, FIDELITY, HISTORY).\n",
    2: "\nlist_knowledge, read_knowledge and search_knowledge serve the NICEOPS documentation and an "
       "analyst's guide (documents named guide/...): read guide/analyst-guide first.\n",
    3: "\nlist_knowledge, read_knowledge and search_knowledge serve the NICEOPS documentation, an "
       "analyst's guide (guide/...) and guidance from a NICEOPS developer (expert/...): read "
       "guide/analyst-guide and the expert/ documents before planning an analysis.\n",
}

mcp = MCPServer("niceops", instructions=_BASE_INSTRUCTIONS + _KNOWLEDGE_INSTRUCTIONS.get(config.TIER, ""))


def _tool_errors(fn):
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except (runs.RunRequestError, KeyError, FileNotFoundError, ValueError) as e:
            raise ToolError(str(e).strip("'\"")) from e
    return wrapper


def _async_tool_errors(fn):
    @functools.wraps(fn)
    async def wrapper(*args, **kwargs):
        try:
            return await fn(*args, **kwargs)
        except (runs.RunRequestError, KeyError, FileNotFoundError, ValueError) as e:
            raise ToolError(str(e).strip("'\"")) from e
    return wrapper


async def _in_thread_with_progress(ctx: Context | None, fn, *args, **kwargs):
    """Run a blocking call in a worker thread, relaying its progress(fraction, message) calls to the
    client as MCP progress notifications (clients that sent no progress token see nothing)."""
    def progress(fraction: float, message: str) -> None:
        if ctx is not None:
            anyio.from_thread.run(ctx.report_progress, round(float(fraction), 3), 1.0, message)
    return await anyio.to_thread.run_sync(functools.partial(fn, *args, progress=progress, **kwargs))


@mcp.tool()
@_tool_errors
def list_data() -> dict:
    """List the noise databases (with their flight-condition ranges), vehicle files, flight tracks,
    atmosphere profiles, observer arrays and scenarios available to runs."""
    return catalog.list_data()


@mcp.tool()
@_tool_errors
def get_scenario(name: Annotated[str, Field(description="a scenario folder, as list_data names it, e.g. east-hampton")]) -> dict:
    """A planning scenario's files: its site sheet, its named places (with coordinates) and its
    briefs, as text; and its data files (population, basemap) by path, size and source note,
    without their contents."""
    d = config.DATA_DIRS["scenarios"] / name
    if not d.is_dir() or d.parent != config.DATA_DIRS["scenarios"]:
        raise ToolError(f"No scenario {name!r}; list_data names them")
    import json
    out = {"name": name, "files": {}}
    for p in sorted(d.iterdir()):
        if p.suffix == ".md":
            out["files"][p.name] = p.read_text()
        elif p.suffix == ".json":
            out["files"][p.name] = json.loads(p.read_text())
        elif p.suffix in (".geojson", ".csv"):
            note = None
            if p.suffix == ".geojson":
                d = json.loads(p.read_text())
                note = d.get("note")
            out.setdefault("data_files", {})[catalog.rel(p)] = {"size_kb": round(p.stat().st_size / 1024), "note": note}
    if "data_files" in out:
        out["data_files_note"] = ("data files are listed, not returned: pass a population file's path to "
                                  "population_exposure; basemap.geojson is drawn by plot")
    return out


@mcp.tool()
@_tool_errors
def describe_database(database: Annotated[str, Field(description="path of a .nod database, e.g. databases/B407_fixed_load_factor.nod")]) -> dict:
    """Describe one noise database: whether it has spectra, its frequency bands, its build
    attributes, the vehicle it records, and every stored flight condition (advance ratio, flight path
    angle, thrust coefficient, approximate speed, and whether the database records it as measured,
    extended or synthesized)."""
    return catalog.database_summary(runs.resolve_input(database), with_conditions=True)


@mcp.tool()
@_tool_errors
def list_options(search: Annotated[str | None, Field(description="text to find in option names or descriptions")] = None,
                 names: Annotated[list[str] | None, Field(description="options to give in full, by long name")] = None) -> dict:
    """The niceops command-line options, from niceops --help. Without arguments, every option's
    name and first sentence; with names, the full descriptions; with search, the options whose
    name or description contains the text."""
    return options.list_options(search, names)


@mcp.tool()
@_tool_errors
def write_input_file(kind: Annotated[str, Field(description="operations | observers | atmosphere | track | vehicle | population")],
                     name: Annotated[str, Field(description="a short name; the file is written in the run workspace")],
                     content: Annotated[str, Field(description="the file's text (CSV), as the NICEOPS manual describes it; for population, CSV or GeoJSON")]) -> dict:
    """Write an input file for runs: an operations file (--operations), an observer file (-b), an
    atmosphere profile (--atmosphere), a track, or a vehicle file (-v, JSON as databases/*.json). Returns its path, to pass to run_analysis:
    a file is never replaced, so a name already used with other contents gets a number.
    A population file (for population_exposure) is CSV with a header naming name, lat, lon and
    population (decimal degrees WGS84, people), or GeoJSON whose Polygon/MultiPolygon or Point
    features carry a 'population' property; it is checked as it is written.
    File columns of an operations file (track, database, vehicle, atmosphere) may name files
    relative to the repository; they are resolved to absolute paths. An output column is refused:
    the server chooses where a run writes."""
    return runs.write_input_file(kind, name, content)


@mcp.tool()
@_tool_errors
def create_procedure(name: Annotated[str, Field(description="a short name for the procedure and its track")],
                     procedure: Annotated[dict[str, Any], Field(description="the procedure: {start: {...}, segments: [...], limits?: {...}, step_s?}, as niceops_procedure reads it")],
                     check_database: Annotated[str | None, Field(description="a .nod database: report the states it would clamp or hold")] = None,
                     vehicle: Annotated[str | None, Field(description="vehicle file for the checks; with one, the flight check runs unless flight_check is false")] = None,
                     units: Annotated[str, Field(description="ft or m: the unit of the written track")] = "ft",
                     check_options: Annotated[dict[str, Any] | None, Field(description="other niceops_procedure options, e.g. max_load_factor")] = None,
                     end_at: Annotated[dict[str, float] | None, Field(description="{lat, lon}: move the start so that the flight ends here (a horizontal translation)")] = None,
                     flight_check: Annotated[bool | None, Field(description="check the vortex ring state, engine power and rotor overspeed (default: on when a vehicle is given)")] = None,
                     check_tailwind: Annotated[str | None, Field(description="tailwind on the final course for the flight check, e.g. '10kt' (the default) or '0kt'")] = None,
                     check_winds: Annotated[list[str] | None, Field(description="other winds for the flight check, each 'SPEED,DIRECTION' (e.g. '15kt,270', the bearing it blows from)")] = None,
                     wind: Annotated[str | None, Field(description="'SPEED,DIRECTION' (e.g. '15kt,270'): report each segment's airspeed, ground speed, tailwind or headwind and crosswind, warn of a descent with a tailwind, and add it to the flight check. The track is still flown over the ground")] = None) -> dict:
    """Fly a procedure into a WGS84 track with niceops_procedure, and optionally check it against
    a database. Returns the tool's output verbatim, the track's path and a summary of it. A
    procedure's files are never replaced: a name already used gets a number, so pass on the
    returned track, not one made from the name. A refused procedure writes nothing.

    The procedure is JSON; every length, speed, rate, angle and time names its unit in its key
    (_ft or _m; _kt, _mps or _fps; _kt_per_s or _mps2; _deg; _s), and a bare number is refused:

      {"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1000, "speed_kt": 100, "course_deg": 210,
                 "ground_alt_ft": 0},
       "segments": [
         {"type": "level", "duration_s": 20},                  # or "distance_ft"/"distance_m"
         {"type": "descent", "angle_deg": 6, "until_alt_ft": 700},   # or "duration_s"
         {"type": "climb", "angle_deg": 8, "until_alt_ft": 2500},
         {"type": "speed", "to_speed_kt": 40, "rate_kt_per_s": 1.5, "angle_deg": -3},
         {"type": "turn", "bank_deg": -15, "turn_deg": 30},     # bank signed, positive right
         {"type": "turn", "bank_deg": 20, "turn_deg": 90, "angle_deg": -6},  # a descending turn
         {"type": "direct_to", "lat": 40.96, "lon": -72.23, "alt_ft": 800},  # turn to a fix, fly at it
         {"type": "track_to", "lat": 40.94, "lon": -72.21, "bank_deg": 25},  # the leg from the last fix
         {"type": "hover", "duration_s": 15}],                  # must start at rest
       "limits": {"pull_g": 0.1, "roll_rate_deg_per_s": 10, "acceleration_mps2": 0.5},
       "step_s": 0.2}

    start.alt is on the track's datum (what niceops takes --ground_elevation off); ground_alt is
    the ground on that datum (default 0), below which a segment is refused. Speeds are ground
    speeds in calm air and course is a compass bearing. Fix legs overfly their fix; alt (optional)
    is the altitude at the fix, bank (default 20) the most they bank. A fix inside the turn circle,
    a track leg too short to capture, or an altitude too steep to reach is refused.

    With a vehicle, the flight check runs in calm air and in a 10 kt tailwind on the final course:
    a procedure that enters the vortex ring state is refused ("refused": true, no track). Report
    its warnings with the result: near the vortex ring state, power near zero or near takeoff
    power, and a WARNING that negative power would overspeed the rotor (not refused, because the
    power estimate reads low in descents at moderate speed; treat it as a sign the descent or
    deceleration is aggressive).
    """
    return runs.create_procedure(name, procedure, check_database, vehicle, units, check_options, end_at,
                                 flight_check, check_tailwind, check_winds, wind)


@mcp.tool()
@_async_tool_errors
async def run_analysis(name: Annotated[str, Field(description="a short name for the run")],
                       database: Annotated[str | list[str] | None, Field(description="the .nod database, or one per track")],
                       tracks: Annotated[list[str] | None, Field(description="trajectory files (AC or WGS84 tracks, or static operations)")] = None,
                       operations: Annotated[str | None, Field(description="an operations file instead of tracks")] = None,
                       vehicle: Annotated[str | list[str] | None, Field(description="vehicle file(s), required (without one niceops would use the demo S-76D.json)")] = None,
                       observers: Annotated[str | None, Field(description="an observer file (-b) instead of the grid")] = None,
                       options: Annotated[dict[str, Any] | None, Field(description="other niceops options by long name, e.g. {\"humidity\": 70, \"grid\": [-3000, 3000, -2000, 20000], \"gridstep\": 100, \"origin\": [40.8, -77.85], \"no-ground_effect\": true}. true gives a flag, false its --no- form, a list several values")] = None,
                       outputs: Annotated[list[str] | None, Field(description="extra outputs by name: " + ", ".join(sorted(runs.OUTPUTS)))] = None,
                       threads: Annotated[int | None, Field(description="worker threads, capped by the server")] = None,
                       places: Annotated[str | list[dict[str, Any]] | None, Field(description="named places evaluated beside the grid in the same call: a scenario name (its places.json) or [{name, lat, lon, height?}]. Needs a geographic frame (--origin or a WGS84 track). Use this rather than a separate observer-file run")] = None,
                       grid_fit: Annotated[dict[str, Any] | None, Field(description="size the grid instead of options.grid: {contour_db (required: the lowest level whose contour must close inside the grid, dB), metric? (level file to check, default sel), margin_ft? or margin_m? (around the track's ground extent, default 1 km), max_observers? (default 250000, at most 1000000), max_rounds? (default 4, at most 8)}. Keeps options.gridstep (default 25 m) unless the cap forces a coarser one")] = None,
                       estimate_only: Annotated[bool, Field(description="return the run-time estimate (observers, states, seconds) without running")] = False,
                       ctx: Context | None = None) -> dict:
    """Run niceops. SEL per observer, the run summary and the state file are always written; ask
    for others by name in outputs (their options, such as contour levels or DNL's clock, go in
    options). With places, the same run is also evaluated at each named place, projected exactly
    as niceops projects, and the levels come back by name; with several trajectories, SEL and C-SEL
    come per track (by_track), as niceops writes them. Returns the exit status, niceops's
    physics line, warnings and errors verbatim, the summary, the place levels, the frame, the files
    written, server notes (settings the server made, such as the time step LAmax needs), the wall
    time, the estimate made before it started, and its cost (observers, states, threads).

    Run time: every run is estimated first (observers x trajectory states / threads, at a cost per
    evaluation calibrated on this workspace's earlier runs of the same physics; a factor of 3 either
    way). estimate_only = true returns that estimate without running: use it before a large grid,
    a fine gridstep or refraction. A run that takes longer than about 45 s comes back as
    {"status": "running", "job_id"}: it goes on in the background, and job_status gives its result. While
    niceops runs, progress goes to the client as MCP progress notifications and to
    <run>/progress.json.

    grid_fit sizes the grid to the track's ground extent plus a margin (found by a probe run on a
    2 x 2 grid), then grows each side the contour_db level still touches by half the grid's width
    (or the margin, if larger) and reruns, until it closes or max_rounds or max_observers stops it.
    Superseded rounds are deleted; the result's grid_fit says whether it closed, each round's grid
    and the sides that touched. Each round costs a full run."""
    kwargs = {"name": name, "database": database, "tracks": tracks, "operations": operations, "vehicle": vehicle,
              "observers": observers, "options": options, "outputs": outputs, "threads": threads, "places": places,
              "grid_fit": grid_fit}
    if estimate_only:
        return await _in_thread_with_progress(ctx, runs.run_analysis, **kwargs, estimate_only=True)
    # A short run is made here; one that may outlast the wait (the estimate is good to a factor of 3, and a
    # fitted grid takes several rounds) runs as a job. No estimate (an operations file, or a first run among
    # buildings) counts as long.
    fitted = grid_fit is not None
    seconds = None
    if not fitted:
        estimated = await anyio.to_thread.run_sync(functools.partial(runs.run_analysis, **kwargs, estimate_only=True))
        seconds = estimated["estimate"].get("seconds")
    if seconds is not None and 3.0 * seconds < config.JOB_WAIT_S:
        return await _in_thread_with_progress(ctx, runs.run_analysis, **kwargs)
    return await _in_thread_with_progress(ctx, jobs.run, "run_analysis", name, kwargs, config.JOB_WAIT_S)


@mcp.tool()
@_tool_errors
def show_on_map(run_ids: Annotated[list[str], Field(description="one run for its footprint, or two (base, alternative) for their difference")],
                metric: Annotated[str, Field(description="sel (default), lamax or another level the runs wrote")] = "sel") -> dict:
    """Put runs on the planner's map in the assistant UI: one run shows its footprint, two show the
    alternative minus the base. Use it when you refer the planner to a result. Runs evaluated only at
    scattered observers have no footprint to draw; their place levels are listed instead."""
    if not 1 <= len(run_ids) <= 2:
        raise runs.RunRequestError("give one run (footprint) or two (base, alternative)")
    info = []
    for rid in run_ids:
        r = runs.load_run(rid)
        grid = r["request"].get("observers") is None
        info.append({"run_id": rid, "has_footprint": grid, "has_places": runs.has_place_levels(r)})
    return {"shown": run_ids, "metric": metric, "runs": info,
            "note": "the UI draws this when it receives the call; outside the UI nothing is drawn"}


@mcp.tool()
@_tool_errors
def get_results(run_id: str,
                items: Annotated[list[str], Field(description="any of: record, levels, contours, points, state, provenance, coverage, observers")],
                levels_db: Annotated[list[float] | None, Field(description="levels for areas at or above, dB (default 55..85 by 5)")] = None,
                points: Annotated[list[dict[str, Any]] | None, Field(description="named places: [{name, lat, lon}] or [{name, x, y}] in the run's units")] = None,
                floor_db: Annotated[float | None, Field(description="provenance: include observers at or above this level (default max - 20 dB)")] = None) -> dict:
    """Read a run's results: level statistics and areas per metric file, contour areas, levels at
    named places, a summary of the flight states, the provenance of the exposure (clamped
    conditions, top spheres), and the unmeasured share."""
    return results.get_results(run_id, items, levels_db, points, floor_db)


@mcp.tool()
@_tool_errors
def compare_runs(base_run_id: str, alternative_run_id: str,
                 levels_db: Annotated[list[float] | None, Field(description="levels for area comparisons, dB")] = None,
                 points: Annotated[list[dict[str, Any]] | None, Field(description="named places: [{name, lat, lon}] or [{name, x, y}]")] = None,
                 floor_db: Annotated[float | None, Field(description="statistics over observers where either run is at or above this level (default the lowest of levels_db)")] = None,
                 metrics: Annotated[list[str] | None, Field(description="which level files to compare (default every one both runs have)")] = None) -> dict:
    """Compare two runs on the same observers: change in energy-mean level, share of the area
    quieter or louder by 1 dB or more, largest decrease and increase and where, areas at or above
    each level, levels at named places, and contour areas when both runs wrote them. A track
    revised under its own name (lo, then lo-2) is compared with the one it revises, as paired says;
    not_compared lists the level files, places and tracks only one run has."""
    return results.compare_runs(base_run_id, alternative_run_id, levels_db, points, floor_db, metrics)


@mcp.tool()
@_tool_errors
def plot(kind: Annotated[str, Field(description="footprint (one run), difference (two runs on one grid) or profile (flight states of one or more runs)")],
         run_ids: Annotated[list[str], Field(description="footprint: [run]; difference: [base, alternative]; profile: [runs...]")],
         metric: Annotated[str, Field(description="level file to draw: sel, dnl, lamax, ...")] = "sel",
         levels_db: Annotated[list[float] | None, Field(description="contour lines, dB")] = None,
         points: Annotated[list[dict[str, Any]] | None, Field(description="named places to mark")] = None,
         floor_db: Annotated[float, Field(description="difference: blank where both runs are below this level")] = 55,
         basemap: Annotated[str, Field(description="auto (default: map tiles if available, else the scenario's coastline, roads and places), tiles, data (offline scenario data only) or none")] = "auto") -> Image:
    """Draw a run's footprint with its ground track, the difference between two runs, or the flight
    profile (height, speed, flight path angle, load factor against time). Returns a PNG.

    Runs with a geographic frame (--origin or a WGS84 track) are drawn on latitude/longitude axes
    with a km scale bar over a basemap: map tiles when the optional contextily package is installed
    and online, otherwise the coastline, main roads and named places stored with the scenarios
    (East Hampton is covered), drawn offline; the attribution line in the corner says which. Runs
    without a frame are drawn in local x/y in the run's units. Levels are colored with a cropped
    inferno map (dark purple quiet, yellow loud), blanked below max - 40 dB so the basemap shows;
    differences with a blue (quieter) to red (louder) map."""
    if kind == "footprint":
        data = plots.footprint(run_ids[0], metric, levels_db, points, basemap=basemap)
    elif kind == "difference":
        if len(run_ids) != 2:
            raise ToolError("difference needs two runs: [base, alternative]")
        data = plots.difference(run_ids[0], run_ids[1], metric, floor_db, points, basemap=basemap)
    elif kind == "profile":
        data = plots.profile(run_ids)
    else:
        raise ToolError("kind is footprint, difference or profile")
    return Image(data=data, format="png")


@mcp.tool()
@_tool_errors
def population_exposure(run_id: Annotated[str, Field(description="a grid run with a geographic frame (--origin or a WGS84 track)")],
                        population_file: Annotated[str, Field(description="a population file: e.g. mcp/scenarios/east-hampton/population_2020_blocks.geojson (2020 Census blocks), or one written with write_input_file(kind='population')")],
                        levels_db: Annotated[list[float] | None, Field(description="levels, dB: people at or above each (default 55, 60, 65, 70, 75)")] = None,
                        metric: Annotated[str, Field(description="the level file to read: sel (default), dnl, lamax, laeq, ... as the run wrote it")] = "sel",
                        compare_run_id: Annotated[str | None, Field(description="a second run (the alternative): also count people quieter and louder by each threshold")] = None,
                        change_thresholds_db: Annotated[list[float] | None, Field(description="with compare_run_id: thresholds, dB (default 1, 3, 5)")] = None,
                        floor_db: Annotated[float | None, Field(description="with compare_run_id: count changes only where either run is at or above this level at the person's position (default the lowest of levels_db)")] = None,
                        population_field: Annotated[str | None, Field(description="the property or column holding people, when it is not named population (also read: pop, POP100, P1_001N)")] = None) -> dict:
    """Count the people exposed at or above each level in a run, from a population file of points
    (CSV name, lat, lon, population; GeoJSON Points) or polygons (GeoJSON Census blocks).

    Points are read at their own position. Polygons are area-weighted: each block's people are
    spread uniformly over its area, sampled every half grid step (at most 2000 samples a block),
    and blocks smaller than that are read at their internal point; the method line says how many.
    Each sample's level is interpolated in energy from the run's grid at the person's latitude and
    longitude, projected as niceops projects. Returns: population in the file, on the grid and
    outside it (not counted at any level), people at or above each level, the five most exposed
    blocks or points, and a warning when a level reaches the grid's edge (then its counts are lower
    bounds: widen the grid). With compare_run_id: people at or above each level in the alternative,
    and people quieter and louder by at least each threshold (alternative minus this run) where
    either run is at or above floor_db. People are counted where they live, outdoors at the run's
    receiver height; counts are rounded to whole people."""
    return population.population_exposure(run_id, population_file, levels_db, metric, compare_run_id,
                                          change_thresholds_db, floor_db, population_field)


@mcp.tool()
@_async_tool_errors
async def sensitivity(run_ids: Annotated[list[str], Field(description="grid runs: [base, alternative, ...] to test whether the change between them holds, or one run to see how much it moves")],
                      variations: Annotated[list[dict[str, Any]], Field(description="cases, each a set of niceops options by long name laid over every run's options; null removes an option. E.g. [{\"flow_resistance\": 650}, {\"flow_resistance\": 75}, {\"wind\": \"6kt,207\", \"refraction\": \"stratified\"}]")],
                      points: Annotated[str | list[dict[str, Any]] | None, Field(description="named places: a scenario name (its places.json) or [{name, lat, lon}]")] = None,
                      levels_db: Annotated[list[float] | None, Field(description="levels for areas at or above, dB (default 55, 60, 65, 70)")] = None,
                      metric: Annotated[str, Field(description="level file to compare: sel (default), lamax, dnl, ... (the runs must have written it)")] = "sel",
                      ctx: Context | None = None) -> dict:
    """Rerun each run with each variation of its options (same flight, database, vehicle, grid and
    outputs) and report, per named place (dB) and per area at or above each level (km2, counted
    from grid cells), the change between the runs in every case, including the runs as they were.
    With two or more runs the change is each alternative minus the first run; sign_holds is true
    when the change has the same sign in every case (changes under 0.1 dB, or under 1.5 grid cells
    of area, count as no change), and verdict says it in words. With one run, the change is each
    case minus the run as it was. Costs runs x variations reruns (at most 24), each as long as the
    original run (expected_wall_time_s_from_originals); a variation niceops refuses is reported
    with its errors and leaves that case out of the verdict. Places are read from each run's grid,
    interpolated in energy. Every rerun is a run of its own (run_ids per case), for maps and
    get_results. A study longer than about 45 s comes back as {"status": "running", "job_id"}: see
    job_status."""
    kwargs = {"run_ids": run_ids, "variations": variations, "points": points, "levels_db": levels_db, "metric": metric}
    return await _in_thread_with_progress(ctx, jobs.run, "sensitivity", "sensitivity", kwargs, config.JOB_WAIT_S)


@mcp.tool()
@_tool_errors
def get_run_record(run_id: Annotated[str | None, Field(description="a run; omit to list every run")] = None) -> dict:
    """A run's full record (its request, command line, log, outputs) and niceops's manifest (the
    build, every input and output with its SHA-256), for reproducing it; or, without a run, the
    list of runs."""
    if run_id is None:
        return {"runs": runs.list_runs()}
    record = runs.load_run(run_id)
    man = config.RUNS / run_id / "manifest.json"
    import json
    record["manifest"] = json.loads(man.read_text()) if man.exists() else None
    return record


@mcp.tool()
@_async_tool_errors
async def plan_route(name: Annotated[str, Field(description="a short name for the search")],
                     problem: Annotated[dict[str, Any], Field(description="the route problem niceops_route reads: start, landing, fixes, ranges, limits, check_winds, metric, observers, baseline?, search?, weather?")],
                     database: Annotated[str, Field(description="the .nod database")],
                     vehicle: Annotated[str, Field(description="the vehicle file (the flight checks need it)")],
                     options: Annotated[dict[str, Any] | None, Field(description="other niceops options for scoring, by long name, e.g. {\"humidity\": 73, \"wind\": \"6kt,207\"}; not tracks, observers, outputs or threads, which are refused here and in the weather days' lists")] = None,
                     threads: Annotated[int | None, Field(description="threads, capped by the server")] = None,
                     scenario: Annotated[str | None, Field(description="the site: its whole community is scored (every populated block, by people) and its named places are reported")] = None,
                     protect: Annotated[list[str | dict[str, Any]] | None, Field(description="places the route may not make louder than a limit over the baseline: a scenario place's name (or part of it), or {name, lat?, lon?, max_increase_db? (default 1; negative asks for that much quieter), ignore_below_db?}")] = None,
                     depth: Annotated[str | None, Field(description="quick (two searches, for a first look) or full (three, with what each limit costs); values in problem.search win")] = None,
                     wait_s: Annotated[float | None, Field(description="seconds to wait before answering that the search is running (default 45)")] = None,
                     ctx: Context | None = None) -> dict:
    """Search for a quieter arrival route with niceops_route. At a site with a guided setup, get these
    arguments from draft_route_search rather than writing the problem yourself.

    Give scenario and leave the problem's observers out: the search sees only the points it scores, so
    scoring just the places a planner complains about finds routes that move the noise onto someone else.
    To favor a place, protect it with a negative max_increase_db. Every candidate is flown, checked against
    the operator's limits and the flight checks (vortex ring state, power, rotor overspeed in calm air and
    in the problem's winds), and scored by a full niceops run at the problem's observer points.

    The problem is JSON, every quantity naming its unit in its key:

      {"start": {"lat": .., "lon": .., "alt_ft": 2500, "speed_kt": 120, "course_deg": 90},
       "ground_alt_ft": 0,
       "landing": {"lat": .., "lon": .., "alt_ft": 30, "course_deg": 103, "hover_height_ft": 50, "hover_s": 10,
                   "curved_final": "right"},               # optional: an RF arc onto the final course
       "fixes": {"count": 1, "corridor_nm": 2, "allowed": [{"name": "N2", "lat": .., "lon": ..}],
                 "intercept": "on_final"},          # or "allowed": the last fix is the intercept
       "ranges": {"alt_ft": [1000, 3500], "speed_kt": [70, 120], "approach_speed_kt": [50, 80],
                  "approach_angle_deg": [3, 12], "final_nm": [1, 3], "intercept_nm": [1, 2.5],
                  "deceleration_kt_per_s": [0.5, 1.5], "final_radius_nm": [0.5, 1.5]},
       "limits": {"bank_deg": 20, "min_height_ft": 1000, "max_path_angle_deg": 12, "max_descent_fpm": 1000,
                  "max_added_time_s": 90, "late_descent": true, "overspeed_margin": 0,
                  "areas": [{"name": "village", "polygon": [[lat, lon], ...], "min_alt_ft": 2000,
                             "max_alt_ft": 3000, "no_overflight": false}]},
       "check_winds": ["10kt,210"],
       "metric": {"kind": "energy_mean", "level": "sel"},     # or energy_sum, max, above (with threshold_db)
       "observers": "a CSV of name,lat,lon,weight",          # only where there is no scenario
       "baseline": "a procedure JSON to compare with",
       "search": {"method": "mads", "evaluations": 960, "seeds": 3, "cluster_points": 200, "finalists": 4,
                  "polish": 100, "sensitivity": 100, "pareto_added_time_s": [30, 60, 90]},
       "weather": {"robust": "mean", "days": [{"name": "calm", "weight": 0.3, "niceops": ["--temperature", "296"]},
                                              {"name": "SW 9 kt", "weight": 0.7,
                                               "niceops": ["--wind", "9kt,215", "--refraction", "stratified"]}]}}

    Returns the finalists, each one flight throughout, the published (rounded, re-checked) one where it
    holds (see its version): design, score, change from the baseline, time, the level and change at every
    named place, the people quieter and louder (community), its track and the limits that bind it; for the best,
    what easing each would gain (search_around_it.relaxations); the baseline and its track; the Pareto front of
    noise against added time where asked; and confidence, how far the independent searches agree. outcome says
    how the search ended. Where no route holds every limit there are no finalists: candidates.rejected_by counts
    what ruled routes out, and closest, where there is one, is the flyable route nearest to a protected place's
    limit. A search longer than wait_s comes back as
    {"status": "running", "job_id"} and goes on by itself, for minutes to hours (weather days multiply it)."""
    kwargs = {"name": name, "problem": problem, "database": database, "vehicle": vehicle, "options": options,
              "threads": threads, "scenario": scenario, "protect": protect, "depth": depth}
    return await _in_thread_with_progress(ctx, jobs.run, "plan_route", name, kwargs,
                                          config.JOB_WAIT_S if wait_s is None else min(max(wait_s, 0.0), 600.0))


@mcp.tool()
@_tool_errors
def draft_route_search(scenario: Annotated[str, Field(description="a scenario with a guided setup, e.g. east-hampton")],
                       route: Annotated[str | None, Field(description="a route's id; omit route and aircraft to list the site's choices")] = None,
                       aircraft: Annotated[str | None, Field(description="an aircraft's id")] = None,
                       protect: Annotated[list[str | dict[str, Any]] | None, Field(description="places not to make louder: names, or {name, lat?, lon?, max_increase_db?, ignore_below_db?}")] = None,
                       max_increase_db: Annotated[float | None, Field(description="the most any protected place may gain, dB (default 1; negative asks for that much quieter)")] = None,
                       limits: Annotated[dict[str, Any] | None, Field(description="changes to the site's limits, e.g. {\"max_added_time_s\": 60, \"max_path_angle_deg\": 9}; null drops one")] = None,
                       weather: Annotated[str | None, Field(description="a weather's id (default by depth: the choices list it)")] = None,
                       depth: Annotated[str, Field(description="quick or full")] = "quick") -> dict:
    """Turn a planner's choices into a route search, without running it. With only scenario: the routes,
    aircraft, places, weather and limits the site offers. With route and aircraft: summary, plain sentences
    to show the planner for a yes, and plan_route, the arguments to pass to plan_route unchanged."""
    if route is None and aircraft is None:
        return route_setup.choices(scenario)
    if route is None or aircraft is None:
        raise ToolError("give both route and aircraft; with neither, the site's choices are listed")
    return route_setup.draft(scenario, route, aircraft, protect, limits, weather, depth, max_increase_db)


@mcp.tool()
@_async_tool_errors
async def job_status(job_id: Annotated[str | None, Field(description="a background job; omit to list the jobs")] = None,
                     wait_s: Annotated[float, Field(description="seconds to wait for it to end (at most 600)")] = 0,
                     ctx: Context | None = None) -> dict:
    """A background job's progress, or its result once it has ended (the same result the call that
    started it would have given). Without a job_id, the recent jobs."""
    if job_id is None:
        return {"jobs": await anyio.to_thread.run_sync(jobs.jobs)}
    return await _in_thread_with_progress(ctx, jobs.wait, job_id, min(max(wait_s, 0.0), 600.0))


@mcp.tool()
@_tool_errors
def cancel_job(job_id: str) -> dict:
    """Stop a background job. Its result is lost (of a route search, the convergence so far stays readable with
    route_history), so ask the planner first unless they asked for it."""
    return jobs.cancel(job_id)


@mcp.tool()
@_tool_errors
def route_history(run_id: Annotated[str, Field(description="a plan_route run")]) -> dict:
    """A route search's convergence: the best feasible objective against evaluations and seconds. It
    can be read while the search runs, and after one the server stopped at its timeout (see status)."""
    return route_plan.route_history(run_id)


if config.TIER >= 1:
    @mcp.tool()
    @_tool_errors
    def list_knowledge(doc: Annotated[str | None, Field(description="a document; omit to list them all")] = None,
                       depth: Annotated[int, Field(description="heading depth of a document's outline")] = 2) -> dict:
        """List the technical documents with their outlines, or one document's outline."""
        return knowledge.list_knowledge(doc, depth)

    @mcp.tool()
    @_tool_errors
    def read_knowledge(doc: str,
                       section: Annotated[str | None, Field(description="a heading (exact or a part of it); omit for the whole document")] = None,
                       offset: Annotated[int, Field(description="character offset, to continue a long section")] = 0) -> dict:
        """Read a document, or one section of it with its subsections."""
        return knowledge.read_knowledge(doc, section, offset)

    @mcp.tool()
    @_tool_errors
    def search_knowledge(query: Annotated[str, Field(description="text or a regular expression, case-insensitive")],
                         doc: Annotated[str | None, Field(description="limit the search to one document")] = None) -> dict:
        """Find lines in the documents, with the section each is in."""
        return knowledge.search_knowledge(query, doc)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    log.info("NICEOPS MCP server: repo %s, build %s, runs %s, knowledge tier %s",
             config.REPO, config.BUILD, config.RUNS, config.KNOWLEDGE)
    mcp.run()


if __name__ == "__main__":
    main()
