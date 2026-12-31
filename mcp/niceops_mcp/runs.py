"""Running niceops and niceops_procedure: a thin layer that owns output paths and nothing else.

Options pass through to niceops by their long names, and niceops validates them. This module
adds only what the server must own: where outputs go, which files a run may read, a thread cap,
a timeout, and a record of each run (its request, command line, log, frame and wall time).
"""

from __future__ import annotations

import copy
import csv
import io
import json
import math
import re
import subprocess
import tempfile
import time
from pathlib import Path

from . import catalog, config, options as option_list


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
PATH_OPTIONS = {"trajectoryfile", "operations", "database", "vehicle", "observer", "attitude", "atmosphere", "terrain",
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


_OPTION_NAME = re.compile(r"[A-Za-z][A-Za-z0-9_-]*")
_NEGATIVE_NUMBER = re.compile(r"-[0-9]")


def _argv_for(key: str, value, program: str = "niceops") -> list[str]:
    """One option's arguments. The key must be a bare name and no value may read as an option: a key
    "output=/x" or a value "-o/x" would otherwise reach the program as an option nobody checked."""
    if not _OPTION_NAME.fullmatch(key):
        raise RunRequestError(f"{key!r} is not an option name: give the long name alone, with its value beside it")
    if value is True or (isinstance(value, (list, tuple)) and not value):
        known = option_list.find(key, program)
        if known and known["type"]:  # without one it would take the next option as its value
            raise RunRequestError(f"Option {key!r} needs a value ({known['type']})")
    if isinstance(value, bool):
        return [f"--{key}"] if value else [f"--no-{key}"]
    if isinstance(value, (list, tuple)):
        return [f"--{key}", *[_fmt(v) for v in value]]
    return [f"--{key}", _fmt(value)]


def _fmt(v) -> str:
    s = repr(v) if isinstance(v, float) else str(v)
    if s.startswith("-") and not _NEGATIVE_NUMBER.match(s):
        raise RunRequestError(f"The value {s!r} would be read as an option: values may not start with '-' "
                              "unless they are numbers")
    return s


def parse_command_line(args: list[str], where: str) -> list[tuple[str, list[str]]]:
    """A list of niceops arguments as (option, values) pairs, read as niceops's parser reads them:
    --name value..., --name=value, -xvalue, and clustered short flags. The options come back by their
    long names, so a check on a name holds for every spelling. An option niceops does not have, a
    value no option takes and an option without its value are refused."""
    out: list[tuple[str, list[str]]] = []
    rest = list(args)
    while rest:
        token = rest.pop(0)
        if not isinstance(token, str):
            raise RunRequestError(f"{where}: {token!r} is not a string; give every argument as one (\"--wind\", \"6kt,207\")")
        if token.startswith("--"):
            name, _, attached = token[2:].partition("=")
            option = option_list.find(name)
        elif len(token) > 1 and token[0] == "-" and not token[1].isdigit():
            option = next((e for e in option_list._parse() if token[:2] in e["aliases"]), None)
            name, attached = (option["name"] if option else ""), token[2:]
        else:
            raise RunRequestError(f"{where}: {token!r} is not an option, and no option before it takes it")
        if option is None:
            raise RunRequestError(f"{where}: niceops has no option {token.partition('=')[0]!r} (list_options names them)")
        if not option["type"]:  # a flag
            if attached and not token.startswith("--"):
                rest.insert(0, "-" + attached)
            elif attached:
                other = option["name"] if name != option["name"] else next(iter(option["negation"]), None)
                if attached not in ("true", "false") or (attached == "false" and other is None):
                    raise RunRequestError(f"{where}: --{name} is a flag: give it alone, or leave it out")
                name = name if attached == "true" else other
            out.append((name, []))
            continue
        values = [attached] if attached else []
        while rest and isinstance(rest[0], str) and (not rest[0].startswith("-") or _NEGATIVE_NUMBER.match(rest[0])):
            values.append(rest.pop(0))
        if not values:
            raise RunRequestError(f"{where}: --{name} needs a value ({option['type']})")
        out.append((name, [_fmt(v) for v in values]))
    return out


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
    while True:
        try:  # mkdir is the claim: two calls in one second must not share a folder
            (config.RUNS / run_id).mkdir()
            return run_id, config.RUNS / run_id
        except FileExistsError:
            n += 1
            run_id = f"{base}-{stamp}-{n}"


def run_folder(run_id: str) -> Path:
    """A run's folder, whose id is a folder name in the workspace and nothing that leads out of it."""
    if not isinstance(run_id, str) or run_id in ("", ".", "..") or Path(run_id).name != run_id:
        raise RunRequestError(f"{run_id!r} is not a run id; list_runs gives the runs there are.")
    return config.RUNS / run_id


def _publish(folder: Path, slug: str, files: dict[str, bytes]) -> dict[str, Path]:
    """Write files ({suffix: contents}) under one name in folder, never over an earlier file: a run
    refers to its inputs by path, so a path must keep its contents. The name is slug, or slug-2, slug-3,
    ... where that is taken; the same contents again give the earlier files."""
    folder.mkdir(parents=True, exist_ok=True)
    n = 1
    while True:
        stem = slug if n == 1 else f"{slug}-{n}"
        paths = {suffix: folder / (stem + suffix) for suffix in files}
        if all(p.is_file() and p.read_bytes() == files[suffix] for suffix, p in paths.items()):
            return paths
        made = []
        try:
            for suffix, p in paths.items():
                with p.open("xb") as f:  # exclusive: two calls at once cannot both take a name
                    made.append(p)
                    f.write(files[suffix])
            return paths
        except FileExistsError:
            for p in made:
                p.unlink()
            n += 1
        except BaseException:
            for p in made:
                p.unlink()
            raise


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
                 places: str | list[dict] | None = None, grid_fit: dict | None = None,
                 estimate_only: bool = False, progress=None) -> dict:
    """progress, when given, is called as progress(fraction, message) while niceops runs."""
    if grid_fit is not None and not estimate_only:
        return _run_with_grid_fit(name, database, tracks, operations, vehicle, observers, options, outputs, threads,
                                  places, grid_fit, progress)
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
        if k not in PATH_OPTIONS:
            _argv_for(k, value)  # refuses a key or a value niceops would read as another option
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
        v = [v] if isinstance(v, str) else v
        if not isinstance(v, (list, tuple)) or not v or not all(isinstance(x, str) for x in v):
            raise RunRequestError(f"{v!r} is not a file's path, or a list of them")
        return [str(resolve_input(x)) for x in v]

    if places is not None and observers is not None:
        raise RunRequestError("Give places or an observer file, not both: places are evaluated in a second pass beside the grid.")
    place_list = _resolve_places(places) if places is not None else None
    if tracks:
        args["trajectoryfile"] = files(tracks)
    if operations:
        args["operations"] = files(operations)[0]
        _check_operations(Path(args["operations"]))
    if database is not None:
        args["database"] = files(database)
    if vehicle is not None:
        args["vehicle"] = files(vehicle)
    if observers is not None:
        args["observer"] = files(observers)[0]
    for k in [k for k in args if k in PATH_OPTIONS]:
        if k in ("trajectoryfile", "operations", "database", "vehicle", "observer"):
            continue
        args[k] = files(args[k]) if isinstance(args[k], (list, tuple)) else files(args[k])[0]

    n_threads = max(1, min(int(threads or config.MAX_THREADS), config.MAX_THREADS))
    estimate = estimate_run_time(args, n_threads, len(place_list) if place_list else 0)
    if estimate_only:
        return {"estimate_only": True, "estimate": estimate, "server_notes": server_notes,
                "note": "nothing was run; call run_analysis again without estimate_only to run it"}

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
    args["threads"] = n_threads
    args["logfile"] = str(run_dir / "niceops.log")
    args["manifest"] = str(run_dir / "manifest.json")

    argv = [str(config.niceops_binary())]
    for k, v in args.items():
        argv += _argv_for(k, v)

    t0 = time.time()
    code, out = _execute(argv, run_dir, estimate, progress)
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
        "estimate": estimate,
        "cost": _cost_from_log(log_text, n_threads, args),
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


# --- run time: estimate, progress ----------------------------------------------------------------

# Seconds per (observer x trajectory state) on one thread, and a fixed start-up, used until the
# workspace has runs of the same kind to calibrate on. Measured on the demo-sized runs of the tests
# (Apple M-series); the windowed peak search makes the true cost depend on the geometry.
_DEFAULT_COST = {"broadband": 9e-8, "spectral": 2.5e-7}
_DEFAULT_STARTUP_S = 0.5


def _physics_kind(args: dict) -> str:
    spectral = not (args.get("spectral") is False or args.get("no-spectral") is True)
    if spectral:
        try:
            dbs = args.get("database") or []
            spectral = any(catalog.database_summary(Path(d))["spectral"] for d in dbs) if dbs else True
        except (OSError, KeyError):
            pass
    kind = "spectral" if spectral else "broadband"
    extras = [k for k in ("refraction", "terrain", "buildings", "propagation_table", "urban_table") if args.get(k)]
    if (args.get("ground_effect") is False or args.get("no-ground_effect") is True) and kind == "spectral":
        extras.append("no_ground")
    return "+".join([kind, *sorted(extras)])


def _count_observers(args: dict) -> int | None:
    if "observer" in args:
        try:
            return max(0, len([l for l in Path(args["observer"]).read_text().splitlines() if l.strip()]) - 1)
        except OSError:
            return None
    units = str(args.get("units", "ft"))
    k = 1 / 0.3048 if units == "ft" else 1.0
    grid = args.get("grid") or [-1500 * k, 1500 * k, -1500 * k, 1500 * k]
    step = float(args.get("gridstep") or 25 * k)
    try:
        nx = max(1, math.ceil((float(grid[1]) - float(grid[0])) / step))
        ny = max(1, math.ceil((float(grid[3]) - float(grid[2])) / step))
    except (TypeError, ValueError, IndexError):
        return None
    return nx * ny


def _count_states(args: dict) -> int | None:
    tracks = args.get("trajectoryfile")
    if not tracks:
        return None
    total = 0
    for t in tracks:
        try:
            with open(t) as f:
                rows = [r for r in csv.reader(f) if r and r[0].strip()]
        except OSError:
            return None
        n = len(rows) - 1
        try:  # a WGS84 track coarser than --step is resampled to it
            col = [re.sub(r"[^a-z]", "", h.lower()) for h in rows[0]].index("time")
            dt = (float(rows[-1][col]) - float(rows[1][col])) / max(1, n - 1)
            step = float(args.get("step", 0) or 0)
            if step and dt > step and len(rows[0]) != 27:
                n = int(n * dt / step)
        except (ValueError, IndexError):
            pass
        total += max(0, n)
    return total


def estimate_run_time(args: dict, threads: int, n_places: int = 0) -> dict:
    """Wall time from observers x states / threads, at a cost per evaluation calibrated on the
    workspace's own finished runs of the same physics (the defaults until there are some)."""
    obs, states = _count_observers(args), _count_states(args)
    kind = _physics_kind(args)
    out = {"observers": obs, "trajectory_states": states, "threads": threads, "physics_kind": kind}
    if obs is None or states is None:
        out["seconds"] = None
        out["note"] = "no estimate: the observers or the trajectory states could not be counted (an operations file?)"
        return out
    samples = []
    if config.RUNS.exists():
        for p in sorted(config.RUNS.glob("*/run.json"), key=lambda q: q.stat().st_mtime)[-200:]:
            try:
                r = json.loads(p.read_text())
            except (OSError, json.JSONDecodeError):
                continue
            c = r.get("cost") or {}
            if r.get("exit_status") == 0 and c.get("physics_kind") == kind and c.get("evaluations_nominal") \
                    and r.get("wall_time_s", 0) > 1.0:
                samples.append((r["wall_time_s"] - _DEFAULT_STARTUP_S) * c["threads"] / c["evaluations_nominal"])
    base = kind.split("+")[0]
    if samples:
        per = float(sorted(samples)[len(samples) // 2])
        basis = f"calibrated on {len(samples)} earlier run(s) of the same physics in this workspace"
    elif "buildings" in kind:
        out["seconds"] = None
        out["note"] = ("no estimate: a run among buildings costs by the district, from seconds to hours, and this workspace has "
                       "no earlier one to go by")
        return out
    else:
        per = _DEFAULT_COST[base] * (4.0 if "refraction" in kind else 1.0)
        basis = "default cost per evaluation (no earlier run of the same physics in this workspace)"
    per = max(per, 1e-9)
    seconds = _DEFAULT_STARTUP_S + per * obs * states / threads + (2.0 if n_places else 0.0)
    out.update({"seconds": round(seconds, 1), "range_s": [round(seconds / 3, 1), round(seconds * 3, 1)],
                "timeout_s": config.JOB_TIMEOUT_S, "basis": basis,
                "note": "a rough guide (factor of 3 either way): the windowed peak search and the propagation options "
                        "change the cost per evaluation"})
    if seconds > config.JOB_TIMEOUT_S:
        out["warning"] = (f"estimated {seconds:.0f} s exceeds the server's {config.JOB_TIMEOUT_S:.0f} s timeout for a background "
                          "run: use a coarser gridstep, a smaller grid, or fewer states")
    elif 3.0 * seconds >= config.JOB_WAIT_S:
        out["background"] = "long enough to run in the background: run_analysis answers with a job_id, and job_status waits for it"
    return out


def _cost_from_log(log_text: str, threads: int, args: dict) -> dict:
    obs = re.findall(r"Evaluating (\d+) observers", log_text)
    states = [int(n) for n in re.findall(r"Parsed (\d+) trajectory states", log_text)]
    out = {"threads": threads, "physics_kind": _physics_kind(args)}
    if obs and states:
        out["observers"] = int(obs[0])
        out["trajectory_states"] = sum(states)
        out["evaluations_nominal"] = int(obs[0]) * sum(states)
    return out


_PHASES = [("Database loaded", 0.05, "database loaded"),
           ("trajectory states", 0.08, "trajectory read"),
           ("Evaluating", 0.10, "evaluating observers"),
           ("Acoustic calculations completed", 0.95, "writing outputs")]


def _execute(argv: list[str], run_dir: Path, estimate: dict, progress=None) -> tuple[int | None, str]:
    """Run niceops, writing run_dir/progress.json (and calling progress(fraction, message)) every
    half second: the phase read from niceops's log, and between the start and the end of the
    evaluation, elapsed time against the estimate (capped at 95 %)."""
    log = run_dir / "niceops.log"
    pfile = run_dir / "progress.json"
    est = estimate.get("seconds") or None
    t0 = time.time()
    proc = subprocess.Popen(argv, cwd=config.REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    last = None
    eval_start = None
    while True:
        try:
            so, se = proc.communicate(timeout=0.5)
            code = proc.returncode
            break
        except subprocess.TimeoutExpired:
            elapsed = time.time() - t0
            if elapsed > config.TIMEOUT_S:
                proc.kill()
                so, se = proc.communicate()
                code = None
                break
            text = log.read_text(errors="replace") if log.exists() else ""
            frac, msg = 0.0, "starting"
            for key, f, m in _PHASES:
                if key in text:
                    frac, msg = f, m
            if msg == "evaluating observers":
                eval_start = eval_start or elapsed
                if est:
                    frac = min(0.95, 0.10 + 0.85 * (elapsed - eval_start) / max(est - eval_start, 0.5))
            message = f"{msg}; {elapsed:.0f} s elapsed" + (f" of about {est:.0f} s estimated" if est else "")
            state = {"fraction": round(frac, 3), "message": message, "elapsed_s": round(elapsed, 1), "estimate_s": est}
            if state != last:
                pfile.write_text(json.dumps(state))
                last = state
                if progress is not None:
                    try:
                        progress(frac, message)
                    except Exception:  # a client gone away must not stop the run
                        progress = None
    pfile.write_text(json.dumps({"fraction": 1.0, "message": "finished", "elapsed_s": round(time.time() - t0, 1),
                                 "estimate_s": est, "exit_status": code}))
    if progress is not None:
        try:
            progress(1.0, "finished")
        except Exception:
            pass
    return code, (so or "") + (se or "")


def run_progress(run_id: str) -> dict:
    p = run_folder(run_id) / "progress.json"
    if not p.exists():
        raise RunRequestError(f"No progress for {run_id!r}")
    return json.loads(p.read_text())


# --- grid sizing ---------------------------------------------------------------------------------

def _track_extent(states_dir: Path, units: str) -> tuple[float, float, float, float]:
    import numpy as np
    files = [states_dir / "state.csv"] if (states_dir / "state.csv").exists() else sorted(states_dir.glob("*_state.csv"))
    if not files:
        raise RunRequestError("grid_fit: the probe run wrote no state file, so the track's extent is unknown")
    k = 1 / 0.3048 if units == "ft" else 1.0
    xs, ys = [], []
    for p in files:
        a = np.genfromtxt(p, delimiter=",", names=True)
        xs.append(np.atleast_1d(a["x"]) * k)
        ys.append(np.atleast_1d(a["y"]) * k)
    x, y = np.concatenate(xs), np.concatenate(ys)
    return float(x.min()), float(x.max()), float(y.min()), float(y.max())


def _touching_sides(record: dict, metric: str, level: float) -> dict[str, float]:
    """Sides of the grid where the metric reaches the level, with the highest level on each."""
    import numpy as np
    from . import results
    files = results.level_files(record)
    chosen = [p for k, p in files.items() if k == metric or k.startswith(metric + ":")]
    if not chosen:
        raise RunRequestError(f"grid_fit: the run wrote no {metric!r} level file (it has {sorted(files)}); "
                              f"add {metric!r} to outputs")
    sides: dict[str, float] = {}
    for p in chosen:
        lv = results.read_levels(p)
        if lv.kind != "grid":
            raise RunRequestError("grid_fit needs the grid, not an observer file")
        for side, row in (("south", lv.z[0]), ("north", lv.z[-1]), ("west", lv.z[:, 0]), ("east", lv.z[:, -1])):
            v = row[np.isfinite(row)]
            if v.size and v.max() >= level:
                sides[side] = round(max(sides.get(side, -1e9), float(v.max())), 1)
    return sides


def _snap(v: float, step: float, up: bool) -> float:
    return (math.ceil(v / step) if up else math.floor(v / step)) * step


def _run_with_grid_fit(name, database, tracks, operations, vehicle, observers, options, outputs, threads, places,
                       grid_fit: dict, progress=None) -> dict:
    import shutil
    if observers is not None:
        raise RunRequestError("grid_fit sizes the grid; it cannot be used with an observer file")
    options = dict(options or {})
    if "grid" in options:
        raise RunRequestError("give grid_fit or options.grid, not both")
    units = str(options.get("units", "ft"))
    k = 1 / 0.3048 if units == "ft" else 1.0
    unknown = set(grid_fit) - {"contour_db", "metric", "margin_ft", "margin_m", "max_observers", "max_rounds"}
    if unknown:
        raise RunRequestError(f"grid_fit keys are contour_db, metric, margin_ft or margin_m, max_observers, max_rounds; "
                              f"not {sorted(unknown)}")
    if "contour_db" not in grid_fit:
        raise RunRequestError("grid_fit needs contour_db: the lowest level whose contour must close inside the grid")
    level = float(grid_fit["contour_db"])
    metric = str(grid_fit.get("metric", "sel"))
    if "margin_ft" in grid_fit:
        margin = float(grid_fit["margin_ft"]) * (1.0 if units == "ft" else 0.3048)
    elif "margin_m" in grid_fit:
        margin = float(grid_fit["margin_m"]) * k
    else:
        margin = 1000 * k  # 1 km
    max_obs = int(grid_fit.get("max_observers", 250_000))
    max_rounds = max(1, min(int(grid_fit.get("max_rounds", 4)), 8))
    if max_obs > 1_000_000:
        raise RunRequestError("grid_fit max_observers is capped at 1,000,000")
    step = float(options.get("gridstep") or 25 * k)
    notes = []

    # 1. Probe: the same flight on a 2 x 2 grid, for the track's extent in the run's own frame.
    probe = run_analysis(f"{name}-gridprobe", database, tracks, operations, vehicle, None,
                         {**options, "grid": [-step, step, -step, step], "gridstep": step}, None, threads, None)
    probe_dir = config.RUNS / probe["run_id"]
    if probe["exit_status"] not in (0, 1):
        probe["grid_fit"] = {"error": "the probe run (2 x 2 grid, to find the track's extent) did not complete; "
                                      "see its errors"}
        return probe
    x0, x1, y0, y1 = _track_extent(probe_dir, units)
    shutil.rmtree(probe_dir, ignore_errors=True)
    grid = [_snap(x0 - margin, step, False), _snap(x1 + margin, step, True),
            _snap(y0 - margin, step, False), _snap(y1 + margin, step, True)]

    def n_obs(g, st):
        return math.ceil((g[1] - g[0]) / st) * math.ceil((g[3] - g[2]) / st)

    if n_obs(grid, step) > max_obs:
        new = step * math.sqrt(n_obs(grid, step) / max_obs) * 1.01
        notes.append(f"the track's extent plus margin needs more than {max_obs} observers at gridstep {step:g} {units}: "
                     f"the step was coarsened to {new:.0f} {units}")
        step = float(math.ceil(new))
        grid = [_snap(grid[0], step, False), _snap(grid[1], step, True), _snap(grid[2], step, False), _snap(grid[3], step, True)]
    want_outputs = list(dict.fromkeys([*(outputs or []), *([metric] if metric in OUTPUTS and metric != "sel" else [])]))
    rounds, record = [], None
    for i in range(max_rounds):
        last_round = i == max_rounds - 1
        record = run_analysis(name, database, tracks, operations, vehicle, None,
                              {**options, "grid": grid, "gridstep": step}, want_outputs, threads, places,
                              progress=progress)
        entry = {"grid": list(grid), "gridstep": step, "observers": n_obs(grid, step), "run_id": record["run_id"],
                 "wall_time_s": record["wall_time_s"]}
        rounds.append(entry)
        if record["exit_status"] not in (0, 1):
            break
        sides = _touching_sides(record, metric, level)
        entry["touching_sides"] = sides
        if not sides:
            break
        wx, wy = grid[1] - grid[0], grid[3] - grid[2]
        g = list(grid)
        if "west" in sides:
            g[0] -= _snap(max(margin, 0.5 * wx), step, True)
        if "east" in sides:
            g[1] += _snap(max(margin, 0.5 * wx), step, True)
        if "south" in sides:
            g[2] -= _snap(max(margin, 0.5 * wy), step, True)
        if "north" in sides:
            g[3] += _snap(max(margin, 0.5 * wy), step, True)
        if n_obs(g, step) > max_obs:
            entry["stopped"] = (f"growing the grid to {g} would need {n_obs(g, step)} observers, over max_observers "
                                f"{max_obs}")
            break
        if last_round:
            break
        shutil.rmtree(config.RUNS / record["run_id"], ignore_errors=True)
        entry["run_id"] += " (removed: superseded by the next round)"
        grid = g
    closed = bool(rounds) and rounds[-1].get("touching_sides") == {}
    record["grid_fit"] = {
        "contour_db": level, "metric": metric, "closed": closed, "grid": rounds[-1]["grid"], "gridstep": step,
        "units": units, "rounds": rounds, "notes": notes,
        "track_extent": [round(x0, 1), round(x1, 1), round(y0, 1), round(y1, 1)],
        "meaning": (f"the {metric} {level:g} dB contour closes inside the grid" if closed else
                    f"the {metric} {level:g} dB contour still reaches the grid's edge on the sides listed in the last round; "
                    "areas and populations at that level are lower bounds"),
    }
    (config.RUNS / record["run_id"] / "run.json").write_text(json.dumps(record, indent=2))
    return record


def _resolve_places(places) -> list[dict]:
    """A scenario's places.json (by scenario name or path) or a list of {name, lat, lon[, height]}."""
    if isinstance(places, str):
        p = config.DATA_DIRS["scenarios"] / places / "places.json"
        p = p if Path(places).name == places and p.exists() else resolve_input(places)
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
    if "epnl_file" in a:  # not a level file read here, but the grid's must not be written over
        a["epnl_file"] = str(d / OUTPUTS["epnl"][1])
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
    names = _track_names(args)
    problems = []

    def place_values(f: Path) -> list[float] | None:
        if not f.exists():
            problems.append(f"niceops wrote no {f.name}")
            return None
        vals = []
        for line in f.read_text().splitlines()[1:]:
            parts = line.split(",")
            if len(parts) >= 3:
                vals.append(round(float(parts[-1]), 1))
        if len(vals) != len(table):
            problems.append(f"{f.name} holds {len(vals)} levels for {len(table)} places")
            return None
        return vals

    for o, f in level_files.items():
        if len(names) > 1 and o in _PER_TRACK:  # one file per track, named after it
            for name in names:
                for q, v in zip(table, place_values(d / (name + _PER_TRACK[o])) or []):
                    q.setdefault("by_track", {}).setdefault(name, {})[f"{o}_db"] = v
        else:
            for q, v in zip(table, place_values(f) or []):
                q[f"{o}_db"] = v
    result = {"levels": table, "wall_time_s": round(time.time() - t0, 2),
              "note": "each place evaluated at its own position, on the ground, in a second pass of the same run"}
    if len(names) > 1:
        result["note"] += ("; by_track gives the levels niceops writes per trajectory (sel, csel), and the others are "
                           "over every trajectory")
    if problems:
        result["error"] = "levels are missing at the places: " + "; ".join(problems)
        result["errors"] = _parse_log(out)["errors"][:5]
        if not has_place_levels({"places": result}):
            del result["levels"]
            return result
    (d / "places.json").write_text(json.dumps(table, indent=1))
    return result


# Level files niceops writes per trajectory; with several, each is <track><suffix> beside the given name.
_PER_TRACK = {"sel": "_LAE.csv", "csel": "_LCE.csv"}


def _track_names(args: dict) -> list[str]:
    """The run's trajectories as niceops names their files: the track's stem, or an operation's name."""
    if "operations" in args:
        return [r.get("name") or Path(r.get("track", "")).stem for _, r in _operations_rows(Path(args["operations"]))]
    return [Path(t).stem for t in args["trajectoryfile"]]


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


def has_place_levels(record: dict) -> bool:
    """Whether a run's places carry a level: one per place, or one per track at each place."""
    return any(k.endswith("_db") or k == "by_track" for q in ((record.get("places") or {}).get("levels") or []) for k in q)


def _wrote_sel(record: dict) -> bool:
    """Whether a run wrote its SEL: one file, or with several tracks one per track beside it."""
    return "sel" in (record.get("outputs") or {}) or any(
        Path(f).name.endswith(_PER_TRACK["sel"]) and Path(f).parent.name == record["run_id"]
        for f in record.get("other_files") or [])


def load_run(run_id: str) -> dict:
    p = run_folder(run_id) / "run.json"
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
                    "has_grid": r["request"].get("observers") is None and _wrote_sel(r),
                    "has_places": has_place_levels(r),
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
    "population": ".csv",   # population_exposure: CSV points, or GeoJSON (.geojson) blocks or points
}
_OPS_PATH_COLUMNS = {"track", "database", "vehicle", "atmosphere"}


def write_input_file(kind: str, name: str, content: str) -> dict:
    if kind not in INPUT_KINDS:
        raise RunRequestError(f"kind must be one of {sorted(INPUT_KINDS)} (procedures go through create_procedure)")
    suffix = INPUT_KINDS[kind]
    if kind == "population" and content.lstrip().startswith("{"):
        suffix = ".geojson"
    notes = []
    if kind == "operations":
        content, notes = _resolve_operations_paths(content)
    data = (content if content.endswith("\n") else content + "\n").encode()
    if kind == "population":
        from . import population
        with tempfile.TemporaryDirectory() as tmp:
            draft = Path(tmp) / f"population{suffix}"
            draft.write_bytes(data)
            try:
                pop = population.read_population(draft)
            except (ValueError, KeyError, TypeError) as e:
                raise RunRequestError(f"the population file was not written: {e}")
        notes.append(f"{len(pop['items'])} {pop['kind']} holding {sum(q['population'] for q in pop['items']):.0f} people")
    slug = _slug(name)
    path = _publish(config.RUNS / "inputs", slug, {suffix: data})[suffix]
    if path.stem != slug:
        notes.append(_RENAMED.format(slug=slug, stem=path.stem))
    return {"path": catalog.rel(path), "kind": kind, "notes": notes}


_RENAMED = "the name {slug} was taken by an earlier file with other contents, which is kept: this one is {stem}"


def _operations_column(cell: str) -> str:
    """A header cell as niceops matches it: letters and digits up to a unit's bracket, in lower case."""
    return "".join(c for c in re.split(r"[(\[]", cell, maxsplit=1)[0] if c.isascii() and c.isalnum()).lower()


def _operations_rows(path: Path) -> list[tuple[int, dict[str, str]]]:
    """An operations file's rows, each its line number and its cells by column."""
    cols, rows = None, []
    for i, line in enumerate(path.read_bytes().decode(errors="surrogateescape").split("\n"), 1):
        line = line.strip(" \t\r\f\v")
        if not line or line.startswith("#"):
            continue
        fields = [f.strip(" \t\r\f\v") for f in line.split(",")]
        if cols is None:
            cols = [_operations_column(c) for c in fields]
        else:
            rows.append((i, dict(zip(cols, fields))))
    return rows


def _refuse_operations_output(row: dict[str, str], line: int) -> None:
    if row.get("output"):
        raise RunRequestError(f"operations line {line} names an output file: the server chooses where a run writes. "
                              "Leave the output column out")


def _check_operations(path: Path) -> None:
    """The files an operations file names, held to what a run may read, and none of them an output."""
    for line, row in _operations_rows(path):
        _refuse_operations_output(row, line)
        for column in _OPS_PATH_COLUMNS:
            if row.get(column):
                # Relative to the file, as niceops takes it; one that does not exist is niceops's to refuse.
                named = path.parent / row[column]
                if named.exists():
                    resolve_input(str(named))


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
                cols = [_operations_column(c) for c in stripped.split(",")]
            out.append(line)
            continue
        if not stripped or stripped.startswith("#"):
            out.append(line)
            continue
        fields = [f.strip() for f in line.split(",")]
        _refuse_operations_output(dict(zip(cols, fields)), i + 1)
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


# niceops_procedure's options that create_procedure sets from its own arguments.
_PROCEDURE_OWNED = {"help", "output", "track", "units", "check", "vehicle", "flight_check", "check_wind",
                    "check_tailwind", "wind"}


def _procedure_check_options(check_options: dict | None) -> list[str]:
    argv = []
    for k, v in (check_options or {}).items():
        key = _normalize_key(k)
        if option_list.find(key, "niceops_procedure") is None:
            raise RunRequestError(f"check_options: niceops_procedure has no option {k!r}")
        if key in _PROCEDURE_OWNED:
            raise RunRequestError(f"check_options: {k!r} is set by the server or has its own argument; leave it out")
        argv += _argv_for(key, v, "niceops_procedure")
    return argv


def create_procedure(name: str, procedure: dict, check_database: str | None = None,
                     vehicle: str | None = None, units: str = "ft", check_options: dict | None = None,
                     end_at: dict | None = None, flight_check: bool | None = None,
                     check_tailwind: str | None = None, check_winds: list[str] | None = None,
                     wind: str | None = None, publish: bool = True) -> dict:
    """With end_at = {lat, lon}, the procedure is flown once, then its start is moved so that the
    track ends there: a horizontal translation of the whole flight, nothing else changed.

    The procedure and its track are written together, once it has flown, as procedures/<name>.json and
    .csv; a name an earlier procedure holds is given a number, since runs refer to that one's files.
    Without publish it is only flown and checked, and nothing is written.

    flight_check (default: on whenever a vehicle is given) runs niceops_procedure --flight_check:
    vortex ring state (refused), engine power and rotor overspeed (warned), in calm air and a tailwind on the final
    course (check_tailwind, default 10kt) and each of check_winds ("SPEED,DIRECTION")."""
    if flight_check is None:
        flight_check = vehicle is not None
    if flight_check and not vehicle:
        raise RunRequestError("flight_check needs a vehicle file: the checks need the rotor, the mass and the air density")
    if (check_tailwind or check_winds) and not flight_check:
        raise RunRequestError("check_tailwind and check_winds shape the flight check, which is off")
    checks = []
    if check_database:
        checks += ["--check", str(resolve_input(check_database)), *_procedure_check_options(check_options)]
    if vehicle and (check_database or flight_check):
        checks += ["--vehicle", str(resolve_input(vehicle))]
    if flight_check:
        checks += ["--flight_check"]
        if check_tailwind is not None:
            checks += ["--check_tailwind", _fmt(check_tailwind)]
        for w in check_winds or []:
            checks += ["--check_wind", _fmt(w)]
    if wind:
        checks += ["--wind", _fmt(wind)]

    slug = _slug(name)
    config.RUNS.mkdir(parents=True, exist_ok=True)
    # Flown in a folder of its own: a refused procedure leaves nothing behind, and calls at once do not meet.
    with tempfile.TemporaryDirectory(prefix=".procedure-", dir=config.RUNS) as tmp:
        src, track = Path(tmp) / f"{slug}.json", Path(tmp) / f"{slug}.csv"

        def fly(proc: dict, extra: list[str]) -> dict:
            src.write_text(json.dumps(proc, indent=2))
            track.unlink(missing_ok=True)
            done = subprocess.run([str(config.niceops_binary("niceops_procedure")), str(src), "-o", str(track),
                                   "--units", _fmt(units), *extra], cwd=config.REPO, capture_output=True, text=True,
                                  timeout=120)
            lines = [_TIMESTAMP.sub("", l) for l in (done.stdout + done.stderr).splitlines() if l.strip()]
            return {"exit_status": done.returncode, "output": lines}

        def without_folder(lines: list[str]) -> list[str]:
            return [l.replace(f"{tmp}/", "") for l in lines]

        if end_at is not None:
            procedure = copy.deepcopy(procedure)
            for _ in range(3):
                trial = fly(procedure, [])
                if trial["exit_status"] != 0:
                    return {**trial, "output": without_folder(trial["output"]),
                            "note": "the procedure failed before it could be moved to end_at; nothing was written"}
                lat, lon = _last_position(track)
                dlat, dlon = end_at["lat"] - lat, end_at["lon"] - lon
                if math.hypot(dlat * 111000, dlon * 111000 * math.cos(math.radians(lat))) < 0.5:
                    break
                procedure["start"]["lat"] += dlat
                procedure["start"]["lon"] += dlon
        result = fly(procedure, checks)
        lines = result["output"]
        if result["exit_status"] != 0 or not track.exists():
            result["output"] = without_folder(lines)
            result["note"] = "No procedure or track was written."
            if flight_check and any("The procedure is refused" in l for l in lines):
                result["refused"] = True
                result["note"] = ("The flight check refused the procedure and no track was written. Change the segments "
                                  "it names (a shallower or faster descent, a gentler deceleration) and try again.")
            return result
        if not publish:
            result["output"] = without_folder(lines)
            result["track_summary"] = summarize_wgs84_track(track, units)
            result["note"] = "Checked only: no procedure or track was written."
            return result
        files = _publish(config.RUNS / "procedures", slug, {".json": src.read_bytes(), ".csv": track.read_bytes()})
    track = files[".csv"]
    # The tool names the files it was given: name them where they are now.
    result["output"] = [l.replace(f"{tmp}/{slug}.", f"{track.parent}/{track.stem}.") for l in lines]
    result["procedure_file"] = catalog.rel(files[".json"])
    result["track"] = catalog.rel(track)
    result["track_summary"] = summarize_wgs84_track(track, units)
    if end_at is not None:
        result["moved_to_end_at"] = {"start_used": {"lat": procedure["start"]["lat"], "lon": procedure["start"]["lon"]},
                                     "end": dict(zip(("lat", "lon"), _last_position(track)))}
    result["note"] = ("Pass 'track' to run_analysis. niceops takes the first position of the first track as "
                      "the origin unless --origin is given: give every variant the same --origin to compare them.")
    if track.stem != slug:
        result["note"] += " Note: " + _RENAMED.format(slug=slug, stem=track.stem) + "."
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
