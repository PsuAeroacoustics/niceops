"""Running niceops and niceops_procedure: a thin layer that owns output paths and nothing else.

Options pass through to niceops by their long names, and niceops validates them. This module
adds only what the server must own: where outputs go, which files a run may read, a thread cap,
a timeout, and a record of each run (its request, command line, log, frame and wall time).
"""

from __future__ import annotations

import csv
import io
import json
import re
import subprocess
import time
from pathlib import Path

from . import catalog, config


class RunRequestError(ValueError):
    """A request the server refuses before niceops sees it; the message names the cause."""


# Outputs the agent may ask for, by name: (option, file name or prefix). The server chooses the
# paths, so runs cannot overwrite each other or anything else.
OUTPUTS = {
    "sel": ("--output", "sel.csv"),
    "summary": ("--metricfile", "summary.csv"),
    "state": ("--state", "state.csv"),
    "contours": ("--contour_file", "contours.geojson"),
    "raster": ("--raster_file", "levels.nc"),
    "dnl": ("--dnlfile", "dnl.csv"),
    "lden": ("--lden_file", "lden.csv"),
    "cnel": ("--cnel_file", "cnel.csv"),
    "lday": ("--lday_file", "lday.csv"),
    "levening": ("--levening_file", "levening.csv"),
    "lnight": ("--lnight_file", "lnight.csv"),
    "laeq": ("--laeq_file", "laeq.csv"),
    "lamax": ("--lamax_file", "lamax.csv"),
    "nax": ("--nax_file", "nax.csv"),
    "ta": ("--ta_file", "ta.csv"),
    "csel": ("--csel_file", "csel.csv"),
    "epnl": ("--epnl_file", "epnl.csv"),
    "provenance": ("--provenance_file", "provenance.csv"),
    "provenance_spheres": ("--provenance_spheres", "provenance_spheres.nc"),
    "coverage": ("--coverage_file", "coverage.csv"),
    "history": ("--history", "history/obs"),
    "band_history": ("--band_history", "band_history/obs"),
    "band_frames": ("--band_frames", "band_frames.nc"),
    "screen_database": ("--screen_database", "screen_database.csv"),
    "write_atmosphere": ("--write_atmosphere", "atmosphere.csv"),
    "figure": ("--figfile", "footprint_niceops.png"),
    "state_figure": ("--statefigfile", "state_niceops.png"),
}
ALWAYS = ("sel", "summary", "state")
# Gridded or per-observer level files that results and comparisons read.
LEVEL_OUTPUTS = ("sel", "dnl", "lden", "cnel", "lday", "levening", "lnight", "laeq", "lamax", "nax", "ta", "csel")

# Long names of every option that writes a file, or that the server sets itself.
_SERVER_OWNED = {OUTPUTS[k][0].lstrip("-") for k in OUTPUTS} | {
    "logfile", "manifest", "config", "threads", "help", "version", "plotting",
    "export_sphere", "export_aam", "powerfile", "latlon",
}
_SHORT = {"o": "output", "m": "metricfile", "S": "state", "D": "dnlfile", "i": "history", "f": "figfile",
          "F": "statefigfile", "l": "logfile", "j": "threads", "p": "plotting", "t": "trajectoryfile",
          "d": "database", "v": "vehicle", "b": "observer", "L": "loglevel", "a": "ambient", "s": "step",
          "q": "qsam", "h": "help"}
# Options whose values are files the run reads.
PATH_OPTIONS = {"trajectoryfile", "operations", "database", "vehicle", "observer", "atmosphere", "terrain",
                "buildings", "roofs", "ground_classes", "plate_table", "propagation_table", "urban_table",
                "facade_relief", "rotor_history", "facade_scattering_spectrum"}

_TIMESTAMP = re.compile(r"^\d{4}-\d\d-\d\dT[\d:.]+ ")


def _slug(text: str) -> str:
    s = re.sub(r"[^A-Za-z0-9_-]+", "-", text.strip()).strip("-")
    return s[:48] or "run"


def resolve_input(value: str) -> Path:
    """A file a run may read: absolute, or relative to the repo or to the run workspace, inside
    the shipped data directories, the workspace or NICEOPS_MCP_DATA_ROOTS."""
    p = Path(value).expanduser()
    candidates = [p] if p.is_absolute() else [config.REPO / p, config.RUNS / p]
    for c in candidates:
        c = c.resolve()
        if c.exists():
            if not any(c == r or r in c.parents for r in config.readable_roots()):
                raise RunRequestError(
                    f"{value} is outside the directories runs may read ({', '.join(catalog.rel(r) for r in config.readable_roots())})")
            return c
    raise RunRequestError(f"{value} does not exist (looked in the repository and the run workspace)")


def _normalize_key(key: str) -> str:
    k = key.strip().lstrip("-")
    return _SHORT.get(k, k)


def _argv_for(key: str, value) -> list[str]:
    if isinstance(value, bool):
        return [f"--{key}"] if value else [f"--no-{key}"]
    if isinstance(value, (list, tuple)):
        return [f"--{key}", *[_fmt(v) for v in value]]
    return [f"--{key}", _fmt(value)]


def _fmt(v) -> str:
    if isinstance(v, float):
        return repr(v)
    return str(v)


def _first_position(track: Path) -> tuple[float, float] | None:
    """The first lat/lon of a WGS84 track, which niceops takes as the origin when none is given."""
    try:
        with track.open() as f:
            reader = csv.reader(f)
            header = next(reader)
            if len(header) == 27:  # niceops reads 27 columns as the positional AC format: no frame
                return None
            names =[re.sub(r"\(.*?\)|\[.*?\]|[^a-z]", "", h.lower()) for h in header]
            if "lat" in names or "latitude" in names:
                ilat = names.index("lat") if "lat" in names else names.index("latitude")
                ilon = names.index("lon") if "lon" in names else names.index("longitude")
                row = next(reader)
                return float(row[ilat]), float(row[ilon])
    except (OSError, StopIteration, ValueError, IndexError):
        pass
    return None


def _new_run_dir(name: str) -> tuple[str, Path]:
    config.RUNS.mkdir(parents=True, exist_ok=True)
    base = _slug(name)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    run_id = f"{base}-{stamp}"
    n = 1
    while (config.RUNS / run_id).exists():
        n += 1
        run_id = f"{base}-{stamp}-{n}"
    d = config.RUNS / run_id
    d.mkdir(parents=True)
    return run_id, d


def _parse_log(text: str) -> dict:
    physics, warnings, errors = [], [], []
    for raw in text.splitlines():
        line = _TIMESTAMP.sub("", raw.rstrip())
        if not line:
            continue
        if line.startswith("Physics:"):
            physics.append(line)
        elif line.startswith("[warn]"):
            warnings.append(line[len("[warn] "):])
        elif line.startswith("[error]") or line.startswith("[fatal]"):
            errors.append(line.split("] ", 1)[1])
    return {"physics": physics, "warnings": _dedupe(warnings), "errors": _dedupe(errors)}


def _dedupe(lines: list[str]) -> list[str]:
    seen, out = set(), []
    for l in lines:
        if l not in seen:
            seen.add(l)
            out.append(l)
    return out


EXIT_MEANING = {0: "completed", 1: "completed, but at least one trajectory was skipped (see errors)",
                2: "stopped: the run was refused (see errors)",
                **{c: "the command line was rejected before the run (see errors; list_options gives the option names)"
                   for c in range(100, 128)}}


def run_analysis(name: str, database: str | list[str] | None, tracks: list[str] | None = None,
                 operations: str | None = None, vehicle: str | list[str] | None = None,
                 observers: str | None = None, options: dict | None = None,
                 outputs: list[str] | None = None, threads: int | None = None,
                 places: str | list[dict] | None = None) -> dict:
    options = dict(options or {})
    server_notes: list[str] = []
    outputs = list(dict.fromkeys([*ALWAYS, *(outputs or [])]))
    unknown = [o for o in outputs if o not in OUTPUTS]
    if unknown:
        raise RunRequestError(f"Unknown outputs {unknown}; choose from {sorted(OUTPUTS)}")
    if not tracks and not operations:
        raise RunRequestError("Give tracks or an operations file: without either niceops would run its built-in demo track.")
    if tracks and operations:
        raise RunRequestError("Give tracks or an operations file, not both.")

    args: dict[str, object] = {}
    for key, value in options.items():
        k = _normalize_key(key)
        if k in _SERVER_OWNED:
            raise RunRequestError(
                f"Option {key!r} is set by the server: ask for outputs by name ({', '.join(sorted(OUTPUTS))}) "
                "and the server picks their paths; threads are capped by the server.")
        if k in ("trajectoryfile", "operations", "database", "vehicle", "observer"):
            raise RunRequestError(f"Give {k} through its own argument, not in options.")
        args[k] = value
    weighted = [o for o in outputs if o in ("lamax", "nax", "ta")]
    if weighted and "step" not in args:
        weighting = str(args.get("lamax_weighting", "fast"))
        need = {"fast": 0.0625, "slow": 0.5, "leq0.5": 0.25}.get(weighting)
        if need:
            args["step"] = need
            server_notes.append(f"{'/'.join(weighted)} with {weighting} time weighting needs a trajectory sampled at "
                                f"{need} s or finer: the server set --step {need} (WGS84 tracks are resampled; "
                                "an AC track coarser than that is still refused)")
    if database is None and not operations:
        raise RunRequestError("Give the database: without one niceops would run the demo case's S-76D database.")
    if vehicle is None and not operations:
        raise RunRequestError(
            "Give a vehicle file: without one niceops takes the demo case's databases/S-76D.json, not the vehicle "
            "the database records. Shipped vehicle files: " + ", ".join(sorted(p.name for p in config.DATA_DIRS["databases"].glob("*.json")))
            + ". For another aircraft write one with write_input_file(kind='vehicle') from describe_database's "
            "vehicle_recorded values; niceops refuses one that disagrees with the database by more than 2 percent and says which value.")

    def files(v):
        return [str(resolve_input(x)) for x in ([v] if isinstance(v, str) else v)]

    if places is not None and observers is not None:
        raise RunRequestError("Give places or an observer file, not both: places are evaluated in a second pass beside the grid.")
    place_list = _resolve_places(places) if places is not None else None
    if tracks:
        args["trajectoryfile"] = files(tracks)
    if operations:
        args["operations"] = files(operations)[0]
    if database is not None:
        args["database"] = files(database)
    if vehicle is not None:
        args["vehicle"] = files(vehicle)
    if observers is not None:
        args["observer"] = files(observers)[0]
    for k in [k for k in args if k in PATH_OPTIONS]:
        if k in ("trajectoryfile", "operations", "database", "vehicle", "observer"):
            continue
        args[k] = files(args[k]) if isinstance(args[k], list) else files(args[k])[0]

    run_id, run_dir = _new_run_dir(name)
    out_paths = {}
    for o in outputs:
        opt, fname = OUTPUTS[o]
        p = run_dir / fname
        p.parent.mkdir(parents=True, exist_ok=True)
        out_paths[o] = p
        args[opt.lstrip("-")] = str(p)

    units = str(args.get("units", "ft"))
    origin = args.get("origin")
    first = None
    if tracks:
        first = _first_position(Path(args["trajectoryfile"][0]))
    has_frame = origin is not None or first is not None
    if has_frame:
        args["latlon"] = True
    n_threads = max(1, min(int(threads or config.MAX_THREADS), config.MAX_THREADS))
    args["threads"] = n_threads
    args["logfile"] = str(run_dir / "niceops.log")
    args["manifest"] = str(run_dir / "manifest.json")

    argv = [str(config.niceops_binary())]
    for k, v in args.items():
        argv += _argv_for(k, v)

    t0 = time.time()
    try:
        proc = subprocess.run(argv, cwd=config.REPO, capture_output=True, text=True, timeout=config.TIMEOUT_S)
        code, out = proc.returncode, proc.stdout + proc.stderr
    except subprocess.TimeoutExpired as e:
        def _s(b):
            return b.decode(errors="replace") if isinstance(b, bytes) else (b or "")
        code, out = None, _s(e.stdout) + _s(e.stderr)
    wall = round(time.time() - t0, 2)
    (run_dir / "console.txt").write_text(out)
    parsed = _parse_log(out)
    if code not in (0, 1, 2) and not parsed["errors"]:
        # The command line itself was rejected (CLI11 exits 100+) or the run died: pass on what it said.
        tail = [_TIMESTAMP.sub("", l) for l in out.splitlines() if l.strip()][-8:]
        parsed["errors"] = tail or [f"niceops exited with status {code} and printed nothing"]

    frame = {
        "units": units,
        "origin": list(origin) if origin is not None else (list(first) if first else None),
        "origin_source": "--origin" if origin is not None else ("first position of the first track" if first else "none (local x/y only)"),
        "frame_bearing_deg": args.get("frame_bearing", "none: +x east, +y north" if has_frame else "none"),
    }
    written = {o: catalog.rel(p) for o, p in out_paths.items() if p.exists() or any(p.parent.glob(p.name + "*"))}
    # Several trajectories with one output name write one file per track.
    extra = sorted(catalog.rel(p) for p in run_dir.rglob("*") if p.is_file() and p.name not in
                   {"console.txt", "run.json", "niceops.log", "manifest.json"} and catalog.rel(p) not in written.values())
    # What an analyst must not miss, lifted out of the log: flight conditions outside the database,
    # extrapolated spheres, and how many observers were evaluated against what the file holds.
    log_text = (run_dir / "niceops.log").read_text() if (run_dir / "niceops.log").exists() else out
    attention = [w for w in parsed["warnings"]
                 if "exceed the source database" in w or "measured spheres" in w or "clamped" in w]
    m = re.findall(r"Evaluating (\d+) observers", log_text)
    observers_info = None
    if m:
        observers_info = {"evaluated": int(m[-1])}
        if "observer" in args:
            rows = [l for l in Path(args["observer"]).read_text().splitlines() if l.strip()]
            observers_info["rows_in_observer_file"] = len(rows)
            observers_info["note"] = ("niceops always discards an observer file's first line as its header, "
                                      "even when it holds numbers")
            if len(rows) - 1 != int(m[-1]):
                observers_info["note"] += f"; {len(rows)} rows gave {m[-1]} observers"
            try:
                [float(v) for v in rows[0].split(",") if v.strip()]
                observers_info["warning"] = (f"the observer file's first line holds numbers ({rows[0].strip()[:80]}): "
                                             "niceops discarded it as a header, so that observer was not evaluated. "
                                             "Add a header line to evaluate it.")
            except ValueError:
                pass
    place_levels = None
    if place_list:
        if not has_frame:
            place_levels = {"error": "places need a geographic frame: give --origin or a WGS84 track"}
        elif code in (0, 1):
            place_levels = _run_places(args, run_dir, place_list, units, outputs,
                                       tuple(frame["origin"]), args.get("frame_bearing"))
        else:
            place_levels = {"error": "the grid run did not complete, so the places were not run"}
    record = {
        "run_id": run_id,
        "name": name,
        "exit_status": code,
        "status": EXIT_MEANING.get(code, f"timed out after {config.TIMEOUT_S} s" if code is None else f"exit {code}"),
        "source_envelope": attention or "no clamp or extrapolation warning",
        "observers": observers_info,
        "places": place_levels,
        "server_notes": server_notes,
        "wall_time_s": wall,
        "threads": n_threads,
        **parsed,
        "frame": frame,
        "outputs": written,
        "other_files": extra,
        "summary": _read_summary(out_paths["summary"], units),
        "request": {"database": database, "tracks": tracks, "operations": operations, "vehicle": vehicle,
                    "observers": observers, "places": places, "options": options, "outputs": outputs},
        "argv": [catalog.rel(Path(a)) if a.startswith(str(config.REPO)) else a for a in argv],
    }
    (run_dir / "run.json").write_text(json.dumps(record, indent=2))
    return record


def _resolve_places(places) -> list[dict]:
    """A scenario's places.json (by scenario name or path) or a list of {name, lat, lon[, height]}."""
    if isinstance(places, str):
        p = config.DATA_DIRS["scenarios"] / places / "places.json"
        p = p if p.exists() else resolve_input(places)
        data = json.loads(p.read_text())
        items = list(data.get("places", []))
        arp = data.get("airport_reference_point")
        if arp:
            items.insert(0, {"name": arp.get("name", "airport reference point"), "lat": arp["lat"], "lon": arp["lon"]})
    else:
        items = list(places)
    out = []
    for i, q in enumerate(items):
        try:
            out.append({"name": str(q.get("name") or f"place {i + 1}"), "lat": float(q["lat"]), "lon": float(q["lon"]),
                        **({"height": float(q["height"])} if q.get("height") is not None else {})})
        except (KeyError, TypeError, ValueError):
            raise RunRequestError(f"place {i + 1} needs name, lat and lon (decimal degrees): {q}")
    if not out:
        raise RunRequestError("no places given")
    return out


# Outputs that make sense at scattered observers.
_PLACE_DROP = {"contour_file", "raster_file", "figfile", "statefigfile", "state", "provenance_spheres", "band_frames",
               "history", "band_history", "screen_database", "write_atmosphere", "coverage_file", "provenance_file"}


def _run_places(args: dict, run_dir: Path, places: list[dict], units: str, outputs: list[str],
                origin: tuple[float, float], bearing) -> dict:
    """The run again at the named places (the same flight, air and options; observers instead of the
    grid), so every grid run carries its levels at the places by name."""
    from . import frame
    d = run_dir / "places"
    d.mkdir()
    bearing = float(bearing) if bearing is not None else None
    rows = ["id,x,y,z,height"] if any("height" in q for q in places) else ["id,x,y,z"]
    for i, q in enumerate(places):
        x, y = frame.to_local(q["lat"], q["lon"], origin, bearing, units)
        q["x"], q["y"] = round(x, 2), round(y, 2)
        row = f"{i + 1},{x:.3f},{y:.3f},0"
        if len(rows[0].split(",")) == 5:  # a place without a height takes the default receiver's 1.2 m
            row += f",{q.get('height', 3.937 if units == 'ft' else 1.2)}"
        rows.append(row)
    obs = d / "places_observers.csv"
    obs.write_text("\n".join(rows) + "\n")
    a = {k: v for k, v in args.items() if k not in _PLACE_DROP and k not in ("grid", "gridstep")}
    a["observer"] = str(obs)
    level_files = {}
    for o in outputs:
        if o in LEVEL_OUTPUTS:
            opt, fname = OUTPUTS[o]
            a[opt.lstrip("-")] = str(d / fname)
            level_files[o] = d / fname
    a["metricfile"] = str(d / "summary.csv")
    a["logfile"] = str(d / "niceops.log")
    a["manifest"] = str(d / "manifest.json")
    argv = [str(config.niceops_binary())]
    for k, v in a.items():
        argv += _argv_for(k, v)
    t0 = time.time()
    try:
        proc = subprocess.run(argv, cwd=config.REPO, capture_output=True, text=True, timeout=config.TIMEOUT_S)
        code, out = proc.returncode, proc.stdout + proc.stderr
    except subprocess.TimeoutExpired:
        return {"error": f"the places pass timed out after {config.TIMEOUT_S} s"}
    (d / "console.txt").write_text(out)
    if code not in (0, 1):
        return {"error": f"the places pass failed (exit {code})", "errors": _parse_log(out)["errors"][:5]}
    table = [{"name": q["name"], "lat": q["lat"], "lon": q["lon"]} for q in places]
    for o, f in level_files.items():
        if not f.exists():
            continue
        vals = []
        for line in f.read_text().splitlines()[1:]:
            parts = line.split(",")
            if len(parts) >= 3:
                vals.append(round(float(parts[-1]), 1))
        for q, v in zip(table, vals):
            q[f"{o}_db"] = v
    (d / "places.json").write_text(json.dumps(table, indent=1))
    return {"levels": table, "wall_time_s": round(time.time() - t0, 2),
            "note": "each place evaluated at its own position, on the ground, in a second pass of the same run"}


def _read_summary(path: Path, units: str) -> list[dict] | None:
    if not path.exists():
        return None
    rows = []
    for line in path.read_text().splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) < 5:
            continue
        try:
            area = float(parts[4])
        except ValueError:
            area = float("nan")
        to_m2 = 0.3048 ** 2 if units == "ft" else 1.0
        rows.append({
            "case": parts[0],
            "energy_mean_level_db": round(float(parts[1]), 2),
            "max_level_db": round(float(parts[2]), 2),
            "fraction_of_observers_at_or_above_65_db": round(float(parts[3]), 4),
            "area_at_or_above_65_db_km2": round(area * to_m2 / 1e6, 4) if area == area else None,
            "note": "energy mean and maximum over the observers of this run (the grid or the observer file); a level file per trajectory",
        })
    return rows


def load_run(run_id: str) -> dict:
    p = config.RUNS / run_id / "run.json"
    if not p.exists():
        raise RunRequestError(f"No run {run_id!r}; list_runs gives the runs there are.")
    return json.loads(p.read_text())


def list_runs() -> list[dict]:
    if not config.RUNS.exists():
        return []
    out = []
    for p in sorted(config.RUNS.glob("*/run.json"), key=lambda q: q.stat().st_mtime):
        r = json.loads(p.read_text())
        out.append({"run_id": r["run_id"], "name": r["name"], "status": r["status"],
                    "exit_status": r.get("exit_status"),
                    "database": r["request"]["database"], "tracks": r["request"]["tracks"],
                    "operations": r["request"]["operations"],
                    "has_grid": r["request"].get("observers") is None and "sel" in (r.get("outputs") or {}),
                    "has_places": bool((r.get("places") or {}).get("levels")),
                    "wind": (r["request"].get("options") or {}).get("wind"),
                    "created": p.stat().st_mtime})
    return out


# --- input files the agent writes ---------------------------------------------------------------

INPUT_KINDS = {
    "operations": ".csv",   # niceops --operations
    "observers": ".csv",    # niceops -b
    "atmosphere": ".csv",   # niceops --atmosphere
    "track": ".csv",        # a WGS84 track or static operation written directly
    "vehicle": ".json",     # niceops -v (JSON, as databases/*.json)
}
_OPS_PATH_COLUMNS = {"track", "database", "vehicle", "atmosphere"}


def write_input_file(kind: str, name: str, content: str) -> dict:
    if kind not in INPUT_KINDS:
        raise RunRequestError(f"kind must be one of {sorted(INPUT_KINDS)} (procedures go through create_procedure)")
    d = config.RUNS / "inputs"
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"{_slug(name)}{INPUT_KINDS[kind]}"
    notes = []
    if kind == "operations":
        content, notes = _resolve_operations_paths(content)
    path.write_text(content if content.endswith("\n") else content + "\n")
    return {"path": catalog.rel(path), "kind": kind, "notes": notes}


def _resolve_operations_paths(content: str) -> tuple[str, list[str]]:
    """Operations files name files relative to themselves; rewrite the file columns as absolute
    paths, each checked as a run's input is."""
    lines = content.splitlines()
    out, header_idx, cols = [], None, []
    for i, line in enumerate(lines):
        stripped = line.strip()
        if header_idx is None:
            if stripped and not stripped.startswith("#"):
                header_idx = i
                cols = [re.sub(r"\(.*?\)|\[.*?\]|[^a-z]", "", c.lower()) for c in stripped.split(",")]
            out.append(line)
            continue
        if not stripped or stripped.startswith("#"):
            out.append(line)
            continue
        fields = [f.strip() for f in line.split(",")]
        for j, c in enumerate(cols):
            if c in _OPS_PATH_COLUMNS and j < len(fields) and fields[j]:
                fields[j] = str(resolve_input(fields[j]))
        out.append(",".join(fields))
    return "\n".join(out), ["file columns (track, database, vehicle, atmosphere) were resolved to absolute paths"]


# --- procedures ---------------------------------------------------------------------------------

def _last_position(track: Path) -> tuple[float, float]:
    with track.open() as f:
        rows = [r for r in csv.reader(f) if r]
    col = {h: i for i, h in enumerate(rows[0])}
    return float(rows[-1][col["lat"]]), float(rows[-1][col["lon"]])


def create_procedure(name: str, procedure: dict, check_database: str | None = None,
                     vehicle: str | None = None, units: str = "ft", check_options: dict | None = None,
                     end_at: dict | None = None, flight_check: bool | None = None,
                     check_tailwind: str | None = None, check_winds: list[str] | None = None) -> dict:
    """With end_at = {lat, lon}, the procedure is flown once, then its start is moved so that the
    track ends there: a horizontal translation of the whole flight, nothing else changed.

    flight_check (default: on whenever a vehicle is given) runs niceops_procedure --flight_check:
    vortex ring state, engine power and rotor overspeed, in calm air and a tailwind on the final
    course (check_tailwind, default 10kt) and each of check_winds ("SPEED,DIRECTION")."""
    import copy
    import math
    if end_at is not None:
        procedure = copy.deepcopy(procedure)
        for _ in range(3):
            trial = create_procedure(name, procedure, units=units)
            if trial["exit_status"] != 0:
                trial["note"] = "the procedure failed before it could be moved to end_at"
                return trial
            lat, lon = _last_position(config.REPO / trial["track"] if not Path(trial["track"]).is_absolute() else Path(trial["track"]))
            dlat, dlon = end_at["lat"] - lat, end_at["lon"] - lon
            if math.hypot(dlat * 111000, dlon * 111000 * math.cos(math.radians(lat))) < 0.5:
                break
            procedure["start"]["lat"] += dlat
            procedure["start"]["lon"] += dlon
    d = config.RUNS / "procedures"
    d.mkdir(parents=True, exist_ok=True)
    slug = _slug(name)
    src = d / f"{slug}.json"
    track = d / f"{slug}.csv"
    src.write_text(json.dumps(procedure, indent=2))
    argv = [str(config.niceops_binary("niceops_procedure")), str(src), "-o", str(track), "--units", units]
    if flight_check is None:
        flight_check = vehicle is not None
    if flight_check and not vehicle:
        raise RunRequestError("flight_check needs a vehicle file: the checks need the rotor, the mass and the air density")
    if (check_tailwind or check_winds) and not flight_check:
        raise RunRequestError("check_tailwind and check_winds shape the flight check, which is off")
    if check_database:
        argv += ["--check", str(resolve_input(check_database))]
        for k, v in (check_options or {}).items():
            argv += _argv_for(_normalize_key(k), v)
    if vehicle and (check_database or flight_check):
        argv += ["--vehicle", str(resolve_input(vehicle))]
    if flight_check:
        argv += ["--flight_check"]
        if check_tailwind is not None:
            argv += ["--check_tailwind", str(check_tailwind)]
        for w in check_winds or []:
            argv += ["--check_wind", str(w)]
    proc = subprocess.run(argv, cwd=config.REPO, capture_output=True, text=True, timeout=120)
    text = proc.stdout + proc.stderr
    lines = [_TIMESTAMP.sub("", l) for l in text.splitlines() if l.strip()]
    result = {
        "exit_status": proc.returncode,
        "output": lines,
        "procedure_file": catalog.rel(src),
    }
    if flight_check and proc.returncode != 0 and any("The procedure is refused" in l for l in lines):
        result["refused"] = True
        result["note"] = ("The flight check refused the procedure and no track was written. Change the segments "
                          "it names (a shallower or faster descent, a gentler deceleration) and try again.")
    if proc.returncode == 0 and track.exists():
        result["track"] = catalog.rel(track)
        result["track_summary"] = summarize_wgs84_track(track, units)
        if end_at is not None:
            result["moved_to_end_at"] = {"start_used": {"lat": procedure["start"]["lat"], "lon": procedure["start"]["lon"]},
                                         "end": dict(zip(("lat", "lon"), _last_position(track)))}
        result["note"] = ("Pass 'track' to run_analysis. niceops takes the first position of the first track as "
                          "the origin unless --origin is given: give every variant the same --origin to compare them.")
    return result


def summarize_wgs84_track(track: Path, units: str) -> dict:
    import numpy as np
    with track.open() as f:
        rows = list(csv.reader(f))
    header = rows[0]
    a = np.array([[float(x) for x in r] for r in rows[1:] if r])
    col = {h: i for i, h in enumerate(header)}
    t = a[:, col["time"]]
    alt_key = next(h for h in header if h.startswith("alt"))
    alt = a[:, col[alt_key]]
    out = {"states": len(t), "duration_s": round(float(t[-1] - t[0]), 1),
           "start": {"lat": float(a[0, col["lat"]]), "lon": float(a[0, col["lon"]]), alt_key: round(float(alt[0]), 1)},
           "end": {"lat": float(a[-1, col["lat"]]), "lon": float(a[-1, col["lon"]]), alt_key: round(float(alt[-1]), 1)},
           f"{alt_key}_range": [round(float(alt.min()), 1), round(float(alt.max()), 1)]}
    if {"vE", "vN", "vUp"} <= set(col):
        to_mps = 0.3048 if units == "ft" else 1.0
        vh = np.hypot(a[:, col["vE"]], a[:, col["vN"]]) * to_mps
        vz = a[:, col["vUp"]] * to_mps
        gamma = np.degrees(np.arctan2(vz, np.maximum(vh, 1e-9)))
        out["ground_speed_kt_range"] = [round(float(vh.min() / catalog.KT), 1), round(float(vh.max() / catalog.KT), 1)]
        moving = vh > 1.0
        if moving.any():
            out["flight_path_angle_deg_range_while_moving"] = [round(float(gamma[moving].min()), 2), round(float(gamma[moving].max()), 2)]
        # horizontal distance flown
        lat0 = np.radians(a[0, col["lat"]])
        dx = np.diff(a[:, col["lon"]]) * np.cos(lat0) * 111320.0
        dy = np.diff(a[:, col["lat"]]) * 110540.0
        out["ground_distance_km"] = round(float(np.hypot(dx, dy).sum() / 1000), 3)
        out["flight_conditions"] = _flight_conditions(t, vh, vz, a[:, col["heading"]] if "heading" in col else None)
    return out


def _flight_conditions(t, vh, vz, heading) -> dict:
    """What a pilot would look at first, from the track itself (still air: ground speed is airspeed)."""
    import numpy as np
    g = 9.80665
    kt = vh / catalog.KT
    sink_fpm = -vz / 0.3048 * 60.0
    dt = np.gradient(t)
    accel = np.gradient(kt) / np.where(dt > 0, dt, np.nan)
    out = {
        "max_sink_rate_fpm": round(float(sink_fpm.max()), 0),
        "max_climb_rate_fpm": round(float(-sink_fpm.min()), 0),
        "max_deceleration_kt_per_s": round(float(max(0.0, -np.nanmin(accel))), 2),
        "max_acceleration_kt_per_s": round(float(max(0.0, np.nanmax(accel))), 2),
    }
    slow = kt < 40
    if slow.any():
        out["max_sink_rate_below_40kt_fpm"] = round(float(sink_fpm[slow].max()), 0)
    if heading is not None:
        rate = np.gradient(np.unwrap(np.radians(heading))) / np.where(dt > 0, dt, np.nan)
        bank = np.degrees(np.arctan(np.abs(vh * rate) / g))
        out["max_bank_deg"] = round(float(np.nanmax(bank)), 1)
        out["max_turn_rate_deg_per_s"] = round(float(np.degrees(np.nanmax(np.abs(rate)))), 2)
    out["note"] = ("from the track in still air (speeds are ground speeds). Judge these against the flight-limits "
                   "guidance: sink rate at low airspeed (vortex ring state), descents steeper than autorotation "
                   "(rotor overspeed, worse with a tailwind), and decelerations and banks a pilot would fly.")
    return out
