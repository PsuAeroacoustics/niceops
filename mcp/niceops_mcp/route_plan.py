"""Planning a route with niceops_route: the server writes the problem into a run folder, resolves the
files it names, runs the tool, and summarizes its report.

The search, the flight checks and the noise are niceops_route's; this layer owns the paths, the thread
cap and the timeout, and reads report.json back.
"""

from __future__ import annotations

import copy
import csv
import json
import math
import subprocess
import time
from pathlib import Path

from . import catalog, config
from .runs import (PATH_OPTIONS, RunRequestError, _SERVER_OWNED, _argv_for, _new_run_dir, _normalize_key, _TIMESTAMP,
                   parse_command_line, resolve_input, run_folder)

# niceops options a request may not give: every file niceops writes and what the server sets (as in
# run_analysis), and what niceops_route gives each of its runs or takes from plan_route's arguments.
_REFUSED = _SERVER_OWNED | {"trajectoryfile", "operations", "observer", "origin", "database", "vehicle"}


def _niceops_arguments(args: list[str], where: str) -> list[str]:
    """niceops options for the scoring runs, checked by name in every spelling, their files resolved,
    and written out again by long name: what was checked is what runs."""
    out = []
    try:
        for name, values in parse_command_line(args, where):
            if name in _REFUSED:
                raise RunRequestError(f"--{name}: niceops_route or the server sets this itself (or gives it in the problem); "
                                      "leave it out")
            out += [f"--{name}", *([str(resolve_input(v)) for v in values] if name in PATH_OPTIONS else values)]
    except (RunRequestError, FileNotFoundError) as e:  # says which day's list, whatever refused it
        said = str(e)
        raise RunRequestError(said if said.startswith(where) else f"{where}: {said}") from e
    return out


def _resolve_problem_paths(problem: dict) -> dict:
    """The problem with its files (observers, baseline, and those its weather days' options name) as
    absolute paths a run may read. niceops_route checks the rest of it."""
    p = copy.deepcopy(problem)
    for key in ("observers", "baseline"):
        if key in p:
            if not isinstance(p[key], str):
                raise RunRequestError(f"problem.{key} must be a file's path")
            p[key] = str(resolve_input(p[key]))
    weather = p.get("weather")
    days = weather.get("days") if isinstance(weather, dict) else None
    for i, day in enumerate(days if isinstance(days, list) else [], 1):
        if isinstance(day, dict) and "niceops" in day:
            where = f"problem.weather day {i}"
            if not isinstance(day["niceops"], list):
                raise RunRequestError(f"{where}: niceops must be a list of options (\"--wind\", \"6kt,207\")")
            day["niceops"] = _niceops_arguments(day["niceops"], where)
    return p


# How much searching: a quick look (a minute or so in one weather) or a study. Values the problem gives win.
DEPTHS = {
    "quick": {"method": "mads", "evaluations": 480, "seeds": 2, "cluster_points": 200, "finalists": 3, "polish": 40,
              "sensitivity": 0, "separation_ft": 1500},
    "full": {"method": "mads", "evaluations": 960, "seeds": 3, "cluster_points": 200, "finalists": 4, "polish": 100,
             "sensitivity": 100, "separation_ft": 1500},
}
DEFAULT_MAX_INCREASE_DB = 1.0


def _plain(name: str) -> str:
    return " ".join(str(name).replace(",", ";").replace('"', "'").split())


def scenario_places(scenario: str) -> list[dict]:
    p = config.DATA_DIRS["scenarios"] / scenario / "places.json"
    if Path(scenario).name != scenario or not p.exists():
        raise RunRequestError(f"No scenario {scenario!r} with places; list_data names the scenarios")
    return json.loads(p.read_text()).get("places", [])


def community_points(scenario: str) -> tuple[list[tuple], str]:
    """The whole community as the search's points (name, lat, lon, weight), and what they are: every populated
    Census block at its internal point, weighted by its people, or where the scenario has no population its places."""
    from . import population
    files = sorted((config.DATA_DIRS["scenarios"] / scenario).glob("population*"))
    if files:
        pop = population.read_population(files[0])
        rows = []
        for q in pop["items"]:
            lat, lon = (q["lat"], q["lon"]) if "lat" in q else (q.get("centroid") or population.vertex_mean(q))
            if q["population"] > 0:
                rows.append((_plain(q["name"]), lat, lon, q["population"]))
        what = f"every populated block of the site: {sum(r[3] for r in rows):,.0f} people in {len(rows):,} blocks"
    else:
        rows = [(_plain(q["name"]), q["lat"], q["lon"], 1) for q in scenario_places(scenario)]
        what = (f"the site's {len(rows)} named places, equally weighted: this scenario has no population file, so "
                "people elsewhere are not counted")
    return rows, what


def _number(value, what: str, low: float = -math.inf, high: float = math.inf) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or not low <= value <= high:
        span = "" if low == -math.inf and high == math.inf else f" from {low:g} up" if high == math.inf else f" from {low:g} to {high:g}"
        raise RunRequestError(f"{what} must be a number{span}, not {value!r}")
    return value


def _listed(places, what: str = "protect") -> list:
    if not isinstance(places or [], list):  # a name by itself would be read letter by letter
        raise RunRequestError(f"{what} must be a list of places, not {places!r}")
    return places or []


def _protected(protect: list | None, places: list[dict]) -> list[dict]:
    """limits.protect entries from what the planner named: a place (or part of its name, which takes every
    place holding it), or {name, lat, lon} with max_increase_db and ignore_below_db. A place asked for twice is
    held to the stricter of the two."""
    out = []
    for n, q in enumerate(protect or [], 1):
        if not isinstance(q, (str, dict)):
            raise RunRequestError(f"protect: a place is its name, or {{name, lat, lon}}, not {q!r}")
        q = {"name": q} if isinstance(q, str) else dict(q)
        unknown = set(q) - {"name", "lat", "lon", "max_increase_db", "ignore_below_db"}
        if unknown:
            raise RunRequestError(f"protect: unknown key {sorted(unknown)[0]!r}; give name (or name, lat, lon), "
                                  "max_increase_db and ignore_below_db")
        q.setdefault("max_increase_db", DEFAULT_MAX_INCREASE_DB)
        for k, low, high in (("max_increase_db", -math.inf, math.inf), ("ignore_below_db", -math.inf, math.inf),
                             ("lat", -90, 90), ("lon", -180, 180)):
            if k in q:
                _number(q[k], f"protect: {q.get('name', 'a place')}'s {k}", low, high)
        if "lat" in q and "lon" in q:
            matches = [{**q, "name": q.get("name") or f"protected place {n}"}]
        else:
            wanted = str(q.get("name", "")).casefold().strip()
            exact = [p for p in places if p["name"].casefold() == wanted]
            matches = exact or [p for p in places if wanted and wanted in p["name"].casefold()]
            if not matches:
                raise RunRequestError(f"protect: no place named {q.get('name')!r}; give lat and lon, or one of: "
                                      + "; ".join(p["name"] for p in places))
        for p in matches:
            entry = {**q, "name": _plain(p.get("name", "a protected place")), "lat": p["lat"], "lon": p["lon"]}
            same = next((e for e in out if (e["lat"], e["lon"]) == (entry["lat"], entry["lon"])), None)
            if same is None and any(_same_place(e, entry) for e in out):
                raise RunRequestError(f"protect: two places are named {entry['name']!r}; give each its own name")
            if same is None:
                out.append(entry)
            else:
                same["max_increase_db"] = min(same["max_increase_db"], entry["max_increase_db"])
                floors = [e.get("ignore_below_db") for e in (same, entry)]
                same.pop("ignore_below_db", None)
                if None not in floors:
                    same["ignore_below_db"] = min(floors)
    return out


def _same_place(a: dict, b: dict) -> bool:
    return (a["lat"], a["lon"]) == (b["lat"], b["lon"]) or a["name"].casefold() == b["name"].casefold()


def complete_problem(problem: dict, scenario: str | None, protect: list | None,
                     depth: str | None) -> tuple[dict, dict, list[tuple] | None]:
    """The problem with the protected places as limits and the site's other places reported beside them; what was
    done, for the result; and the community's points, where the problem is to be scored on them. Writes nothing."""
    p = copy.deepcopy(problem)
    if depth is not None:
        if depth not in DEPTHS:
            raise RunRequestError(f"depth is one of {', '.join(DEPTHS)}")
        p["search"] = {**DEPTHS[depth], **(p.get("search") or {})}
    places = scenario_places(scenario) if scenario else []
    about = {"depth": depth, "scenario": scenario}
    community = None
    if p.get("observers"):
        about["scored_on"] = "the points the problem gave"
        about["note"] = ("The search counted only these points: it cannot see what a route does to anyone else. Unless they "
                         "cover the whole community, leave observers out and give scenario and protect.")
    elif scenario:
        community, about["scored_on"] = community_points(scenario)
    else:
        raise RunRequestError("Give scenario, so the route is scored on the site's whole community, or observers in the "
                              "problem (a CSV of name, lat, lon, weight).")
    limits = p.setdefault("limits", {})
    if not isinstance(limits, dict):
        raise RunRequestError("problem.limits must be a JSON object")
    held = _protected([*_listed(limits.get("protect")), *_listed(protect)], places)
    if held and not p.get("baseline"):
        raise RunRequestError("Protected places are held against a baseline: give the problem a baseline procedure, "
                              "how the route is flown today.")
    about["protected"] = [q["name"] for q in held]
    if held:
        limits["protect"] = held
    # Every other named place is reported, and holds the search to nothing.
    others = []
    for n, q in enumerate(_listed(p.get("places"), "problem.places"), 1):
        if not isinstance(q, dict) or "lat" not in q or "lon" not in q:
            raise RunRequestError(f"problem.places: a place is {{name, lat, lon}}, not {q!r}")
        _number(q["lat"], "problem.places: lat", -90, 90)
        _number(q["lon"], "problem.places: lon", -180, 180)
        others.append({**q, "name": _plain(q.get("name") or f"place {n}")})
    for q in places:
        entry = {"name": _plain(q["name"]), "lat": q["lat"], "lon": q["lon"]}
        if not any(_same_place(entry, e) for e in [*held, *others]):
            others.append(entry)
    if others:
        p["places"] = others
    return p, about, community


def _points_levels(path: Path) -> list[tuple[float, float]]:
    """(weight, level) of each weighted point of a points file."""
    with path.open() as f:
        rows = list(csv.DictReader(f))
    key = next((k for k in (rows[0] if rows else {}) if k.endswith("_db")), None)
    return [(float(r["weight"]), float(r[key])) for r in rows if key and float(r["weight"]) > 0]


def community_effect(before: Path, after: Path, floor_db: float = 55.0) -> dict | None:
    """Who gets quieter and who gets louder between two points files of the same points, by weight."""
    if not before.exists() or not after.exists():
        return None
    b, a = _points_levels(before), _points_levels(after)
    if len(b) != len(a) or not b:
        return None
    changes = [(w, y - x) for (w, x), (_, y) in zip(b, a) if max(x, y) >= floor_db]
    return {
        "counted": f"weight (people, for a population) where either flight is at or above {floor_db:g} dB",
        "total": round(sum(w for w, _ in b)), "in_region": round(sum(w for w, _ in changes)),
        "quieter_by_db": {str(t): round(sum(w for w, d in changes if d <= -t)) for t in (1, 3, 5)},
        "louder_by_db": {str(t): round(sum(w for w, d in changes if d >= t)) for t in (1, 3, 5)},
        "at_or_above_db": {str(L): {"baseline": round(sum(w for w, x in b if x >= L)),
                                    "route": round(sum(w for w, x in a if x >= L))} for L in (60, 65, 70, 75)},
    }


def _places_table(rows: list[dict] | None) -> list[dict]:
    """Each place's levels as the report has them; None where there is none (no baseline, no sound, no limit)."""
    def db(q: dict, key: str) -> float | None:
        return None if q.get(key) is None else round(q[key], 1)

    def row(q: dict) -> dict:
        return {"baseline_db": db(q, "baseline_db"), "route_db": db(q, "level_db"), "change_db": db(q, "change_db"),
                "limit_db": db(q, "limit_db")}
    return [{"name": q["name"], "protected": bool(q.get("protected")), **row(q),
             **({"by_day": [{"day": d.get("day"), **row(d)} for d in q["by_day"]]} if q.get("by_day") else {})}
            for q in rows or []]


def _budget(problem: dict) -> int | None:
    """The candidates a search scores, about: its own evaluations, the finalists' polishes, the first
    sensitivity polish and the noise-time front's. One more sensitivity polish follows per binding limit,
    a number known only then: the progress message's phase shows those."""
    s = problem.get("search") or {}
    try:
        seeds = int(s.get("seeds", 1))
        search = int(s["evaluations"]) if "evaluations" in s else \
            int(s.get("restarts", 3)) * int(s.get("generations", 40)) * int(s.get("population", 16))
        polish = int(s.get("polish", 100))
        return (seeds * search + int(s.get("finalists", 4)) * polish + int(s.get("sensitivity", 100))
                + len(s.get("pareto_added_time_s") or []) * max(polish, 60))
    except (AttributeError, TypeError, ValueError):
        return None


def _history_text(path: Path) -> str:
    """history.csv's whole lines: niceops_route appends to it as it searches, so the last may be cut."""
    try:
        text = path.read_text()
    except OSError:
        return ""
    return text[:text.rfind("\n") + 1]


def _history_progress(path: Path) -> tuple[int, str]:
    """The candidates scored so far, and the phase of the last."""
    rows = list(csv.DictReader(_history_text(path).splitlines()))
    return len(rows), (rows[-1].get("phase") or "") if rows else ""


# What the report says of one flight, copied for the flight a result describes.
_FLIGHT = ("score", "change_from_baseline", "time_s", "distance_nm", "speed_changes", "power", "source_coverage", "by_day",
           "warnings", "design")


# Heights above the landing site at which a flight is told as a pilot would brief it, ft.
_GATES_FT = (2000, 1500, 1000, 500, 300, 200)
# Below this an airspeed indicator is no guide to a helicopter's speed, kt.
_LEAST_KIAS = 40.0


def sink_fpm(speed_kt: float, angle_deg: float) -> float:
    """The sink rate of a descent at an airspeed along its path: 12 degrees at 80 kt is about 1,700 ft/min."""
    return speed_kt * 6076.115 / 60.0 * math.sin(math.radians(angle_deg))


def pilot_view(track: Path, run_dir: Path) -> dict | None:
    """A flight as sink rates and indicated airspeeds, which operators brief, in place of path angles: its fastest
    descent and its state at set heights above the landing site. In calm air, where niceops_route flies."""
    try:
        with track.open(newline="") as f:
            rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    except (OSError, ValueError, TypeError):
        return None
    if not rows:
        return None
    def read(path: Path) -> dict:
        try:
            return json.loads(path.read_text())
        except (OSError, ValueError):
            return {}
    feet = 1.0 if "alt_ft" in rows[0] else 1.0 / 0.3048
    alt = "alt_ft" if "alt_ft" in rows[0] else "alt_m"
    problem = read(run_dir.parent / "problem.json")
    landing = problem.get("landing") or {}
    site = landing["alt_ft"] if "alt_ft" in landing else landing["alt_m"] / 0.3048 if "alt_m" in landing else rows[-1][alt] * feet
    kelvin = ((read(run_dir.parent / "route_run.json").get("request") or {}).get("options") or {}).get("temperature")
    if kelvin is None:  # each weather day has its own: the first's
        argv = next(iter((problem.get("weather") or {}).get("days") or []), {}).get("niceops") or []
        kelvin = argv[argv.index("--temperature") + 1] if "--temperature" in argv[:-1] else 288.15

    def state(r: dict) -> dict:
        h, up = r[alt] * feet, r["vUp"] * feet * 60.0
        knots = math.hypot(r["vE"], r["vN"], r["vUp"]) * feet * 3600.0 / 6076.115
        # Indicated from true airspeed: the air's density against the standard sea level's.
        density = (1.0 - 6.8756e-6 * h) ** 5.25588 * 288.15 / float(kelvin)
        kias = knots * math.sqrt(density)
        return {"height_ft": round(h - site), "kias": round(kias) if kias >= _LEAST_KIAS else None,
                "ground_speed_kt": round(math.hypot(r["vE"], r["vN"]) * feet * 3600.0 / 6076.115), "sink_fpm": round(-up, -1) + 0.0}
    gates = []
    for gate in _GATES_FT:
        last = next((r for r in reversed(rows) if r[alt] * feet - site >= gate - 0.5), None)
        if last is not None:
            gates.append({**state(last), "height_ft": gate})
    return {"fastest_descent": state(min(rows, key=lambda r: r["vUp"])), "at_heights": gates,
            "note": f"calm air; heights above the landing site; no indicated airspeed is given below {_LEAST_KIAS:.0f} kt"}


def _flight(f: dict, run_dir: Path, points: str) -> dict:
    """One flight of the report: its numbers, files, places and the people it makes quieter or louder."""
    item = {k: f[k] for k in _FLIGHT if k in f}
    item["binding"] = [m["name"] if isinstance(m, dict) else m for m in f.get("binding") or []]
    for k in ("track", "procedure"):
        if f.get(k):
            item[k] = catalog.rel(run_dir / f[k])
    if f.get("track") and (pilot := pilot_view(run_dir / f["track"], run_dir)):
        item["pilot"] = pilot
    if f.get("places"):
        item["places"] = _places_table(f["places"])
    effect = community_effect(run_dir / "baseline_points.csv", run_dir / points)
    if effect:
        item["community"] = effect
    return item


def _summarize(report: dict, run_dir: Path) -> dict:
    """The report's decisions, without its per-candidate detail (which stays in report.json)."""
    finalists = []
    for f in report.get("finalists", []):
        # One route is described and mapped: the published one where it holds every limit, else the route as
        # searched, which is another flight and says so.
        pub = f.get("published") or {}
        if pub.get("feasible") and pub.get("track"):
            item = _flight(pub, run_dir, f"route_{f['rank']}_published_points.csv")
            item["version"] = "published: rounded to publishable values, flown and checked again"
            # The report keeps every warning with the searched route, and names the flight each is of.
            told = [w for w in f.get("warnings") or [] if w.startswith(f"Route {f['rank']} as published")]
            if told:
                item["warnings"] = told
        else:
            item = _flight(f, run_dir, f"route_{f['rank']}_points.csv")
            item["version"] = ("as searched: rounded to publishable values it breaks a limit, so it is not ready to publish"
                               + (f" ({pub['tightest'][0]['name']})" if pub.get("tightest") else ""))
        item = {"rank": f["rank"], **item, **{k: f[k] for k in ("found_by", "fix_sequence") if k in f}}
        # Of the search around the route, before it was rounded.
        about = {k: f[k] for k in ("at_range_ends", "held_by_route", "relaxations") if f.get(k)}
        if about:
            item["search_around_it"] = about
        finalists.append(item)
    baseline = report.get("baseline") or {}
    out = {
        "metric": report.get("metric"),
        "baseline": {k: v for k, v in baseline.items() if k != "margins"},
        "finalists": finalists,
        "search": report.get("search"),
        "weather": report.get("weather"),
        "seconds": report.get("seconds"),
    }
    for k in ("track", "procedure"):
        if baseline.get(k):
            path = run_dir / baseline[k]  # the baseline's procedure is the caller's file, by its whole path
            out["baseline"][k] = catalog.rel(path)
            if k == "track" and (pilot := pilot_view(path, run_dir)):
                out["baseline"]["pilot"] = pilot
    if report.get("pareto"):
        out["pareto"] = report["pareto"]
    if report.get("fix_sequences"):
        out["fix_sequences"] = report["fix_sequences"]
    failed = [m for m in baseline.get("margins") or [] if m.get("margin", 0) < 0]
    if failed:
        out["baseline"]["failed_limits"] = failed
    if not finalists:
        out["candidates"] = report.get("candidates")
        if report.get("closest"):
            out["closest"] = _flight(report["closest"], run_dir, "closest_points.csv")
            out["closest"]["breaks"] = [m["name"] for m in report["closest"].get("margins", []) if m.get("margin", 0) < 0]
    return out


def _outcome(result: dict, code: int | None) -> str:
    """How the search ended, in a sentence."""
    n = len(result.get("finalists") or [])
    if code is None:
        return "stopped at the server's timeout, without a result"
    if n:
        return f"found {n} route{'s' if n > 1 else ''} that hold{'' if n > 1 else 's'} every limit"
    if result.get("closest"):
        return "no route holds the protected places' limits"
    if result.get("candidates"):
        return "no route holds the limits"
    return "refused, or failed"


def prepare(problem: dict, database: str, vehicle: str, options: dict | None = None, threads: int | None = None,
            scenario: str | None = None, protect: list | None = None, depth: str | None = None) -> tuple:
    """Every check of a request that needs no search, writing nothing: a job makes them before it waits for its
    turn, so that a mistake is refused at once and not when the search before it ends. What plan_route runs on:
    (the problem, the same with its files found, about, the community's rows, niceops's arguments, the program)."""
    if not isinstance(problem, dict):
        raise RunRequestError("problem must be a JSON object: the route problem niceops_route reads")
    for what, value in (("database", database), ("vehicle", vehicle)):
        if not isinstance(value, str):
            raise RunRequestError(f"{what} must be one file's path")
    threads = max(1, min(int(threads or config.MAX_THREADS), config.MAX_THREADS))
    scoring = ["-d", str(resolve_input(database)), "-v", str(resolve_input(vehicle)), "-j", str(threads)]
    for k, v in (options or {}).items():
        scoring += _niceops_arguments(_argv_for(_normalize_key(k), v), "options")
    problem, about, community = complete_problem(problem, scenario, protect, depth)
    resolved = _resolve_problem_paths(problem)
    search = resolved.get("search")
    if isinstance(search, dict) and isinstance(search.get("workers"), int) and search["workers"] > threads:
        search["workers"] = threads  # each works on its own thread at least: more would pass the server's cap
    return problem, resolved, about, community, scoring, config.niceops_binary("niceops_route")


def plan_route(name: str, problem: dict, database: str, vehicle: str, options: dict | None = None,
               threads: int | None = None, progress=None, scenario: str | None = None, protect: list | None = None,
               depth: str | None = None, on_run=None) -> dict:
    """Run niceops_route on a problem: see server.plan_route for the problem's form. on_run is told the run's id
    as soon as there is one."""
    problem, resolved, about, community, scoring, tool = prepare(problem, database, vehicle, options, threads, scenario,
                                                                 protect, depth)
    run_id, run_dir = _new_run_dir(name)  # once nothing is left to refuse
    if on_run is not None:
        on_run(run_id)
    if community is not None:
        points = run_dir / "community_points.csv"
        with points.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["name", "lat", "lon", "weight"])
            w.writerows(community)
        resolved["observers"] = str(points)
    problem_path = run_dir / "problem.json"
    problem_path.write_text(json.dumps(resolved, indent=2))
    argv = [str(tool), str(problem_path), "-o", str(run_dir / "route"),
            "-l", str(run_dir / "route.log"), "--", *scoring]
    budget = _budget(problem)
    record = {"run_id": run_id, "name": name, "kind": "route", "status": "running", "command": argv, "setup": about,
              "request": {"database": database, "vehicle": vehicle, "options": options, "tracks": None,
                          "operations": None, "observers": resolved.get("observers")}}
    (run_dir / "route_run.json").write_text(json.dumps(record, indent=2))
    t0 = time.time()
    proc = subprocess.Popen(argv, cwd=config.REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    history = run_dir / "route" / "history.csv"
    while True:
        try:
            so, se = proc.communicate(timeout=1.0)
            code = proc.returncode
            break
        except subprocess.TimeoutExpired:
            elapsed = time.time() - t0
            if elapsed > config.TIMEOUT_S:
                proc.kill()
                so, se = proc.communicate()
                code = None
                break
            done, phase = _history_progress(history)
            frac = min(0.95, done / budget) if budget else 0.0
            if progress is not None:
                try:
                    progress(frac, f"{done} candidates scored{f' ({phase})' if phase else ''}; {elapsed:.0f} s elapsed")
                except Exception:  # a client gone away must not stop the search
                    progress = None
    lines = [_TIMESTAMP.sub("", l) for l in ((so or "") + (se or "")).splitlines() if l.strip()]
    report_path = run_dir / "route" / "report.json"
    # niceops_route writes its report and exits 1 where no route holds the limits: an answer, not a failure.
    report = json.loads(report_path.read_text()) if code in (0, 1) and report_path.exists() else None
    record.update({"status": "timed out" if code is None else "failed" if report is None else "finished" if code == 0
                   else "no route", "exit_status": code, "wall_s": round(time.time() - t0, 1)})
    (run_dir / "route_run.json").write_text(json.dumps(record, indent=2))
    result = {"run_id": run_id, "exit_status": code, "wall_s": record["wall_s"],
              "problem_file": catalog.rel(problem_path), "setup": about}
    if code is None:
        result["error"] = (f"niceops_route was stopped after the server's timeout of {config.TIMEOUT_S:.0f} s: lower "
                           "search.evaluations, set search.cluster_points, or turn off polish and sensitivity")
        done, _ = _history_progress(history)
        if done:
            result["candidates_scored"] = done
            result["note"] = f"route_history({run_id!r}) gives the search's convergence up to there; there are no finalists"
    if report is not None:
        result.update(_summarize(report, run_dir / "route"))
        if result["finalists"]:
            if _confidence(result):
                result["confidence"] = _confidence(result)
            result["note"] = ("Everything in a finalist but search_around_it is one flight, the one its 'version' names: pass "
                              "its track, and the baseline's, to run_analysis (with the same --origin) for their footprints. "
                              "Report who gets louder as well as who gets quieter. 'binding' lists the limits that hold the "
                              "flight, and search_around_it.relaxations what easing each would gain.")
        else:
            result["note"] = ("No route holds every limit. Say which limit rules them out and offer the planner the choice of "
                              "what to ease; closest, where there is one, is a flyable route that breaks only a protected "
                              "place's limit, to show how far off it is and not to recommend.")
    if report is None or not result["finalists"]:
        result["output"] = [l for l in lines if "rror" in l or "efuse" in l or "WARNING" in l][-40:] or lines[-40:]
    result["outcome"] = _outcome(result, code)
    return result


def _confidence(summary: dict) -> str | None:
    s = summary.get("search") or {}
    if s.get("seed_spread_db") is None:
        if len(s.get("seeds") or []) > 1:
            return (f"only {s.get('seeds_feasible', 1)} of {len(s['seeds'])} independent searches found a route that holds the "
                    "limits: nothing here confirms it is near the best, so search again with more depth before acting on it")
        return "one search only: nothing here says how near the best it is"
    spread = f"{s['seed_spread_db']:.1f} dB"
    if (summary.get("metric") or {}).get("kind") == "above":  # the objective is the weight above the threshold
        spread = f"{s['seed_spread_db']:,.0f} of the points' weight (people, for a population) above the threshold"
    return (f"{s.get('seeds_feasible')} independent searches ended within {spread} of "
            "each other: differences between routes smaller than that are not settled")


def load(run_id: str) -> dict:
    """A finished search as plan_route returned it, from its folder."""
    d = config.RUNS / run_id
    if Path(run_id).name != run_id or not (d / "route" / "report.json").exists():
        raise RunRequestError(f"No finished route search {run_id!r}")
    record = json.loads((d / "route_run.json").read_text())
    out = {"run_id": run_id, "name": record.get("name"), "setup": record.get("setup"), "request": record.get("request"),
           **_summarize(json.loads((d / "route" / "report.json").read_text()), d / "route")}
    if out["finalists"] and _confidence(out):
        out["confidence"] = _confidence(out)
    out["outcome"] = _outcome(out, record.get("exit_status", 0))
    return out


def mark_ended(run_id: str | None, status: str) -> None:
    """Record how a search ended whose process could not (stopped, or killed)."""
    path = config.RUNS / (run_id or "") / "route_run.json"
    if not run_id or not path.exists():
        return
    record = json.loads(path.read_text())
    if record.get("status") == "running":
        path.write_text(json.dumps({**record, "status": status}, indent=2))


def route_history(run_id: str, max_rows: int = 400) -> dict:
    """The search's history: best feasible objective against evaluations (thinned to max_rows)."""
    folder = run_folder(run_id)
    path = folder / "route" / "history.csv"
    try:
        status = json.loads((folder / "route_run.json").read_text()).get("status")
    except (OSError, ValueError):
        status = None
    if status is None and not path.exists():
        raise RunRequestError(f"No route search {run_id!r}" + (": that is a run_analysis run" if (folder / "run.json").exists()
                                                               else ""))
    rows = list(csv.DictReader(_history_text(path).splitlines()))
    if not rows:
        raise RunRequestError(f"The route search {run_id!r} ({status}) has no history: it scored no candidate"
                              + (" yet" if status == "running" else f"; see {catalog.rel(folder / 'route.log')}"))
    step = max(1, len(rows) // max_rows)
    keep = rows[::step] + ([rows[-1]] if rows and (len(rows) - 1) % step else [])
    return {"rows": [{"evaluation": int(r["evaluation"]), "seconds": float(r["seconds"]), "phase": r.get("phase"),
                      "feasible": r["feasible"] in ("1", "true"), "best_objective": r.get("best_objective")}
                     for r in keep],
            "status": status, "file": catalog.rel(path)}
