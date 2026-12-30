"""Planning a route with niceops_route: the server writes the problem into a run folder, resolves the
files it names, runs the tool, and summarizes its report.

The search, the flight checks and the noise are niceops_route's; this layer owns the paths, the thread
cap and the timeout, and reads report.json back.
"""

from __future__ import annotations

import copy
import csv
import json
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
    for name, values in parse_command_line(args, where):
        if name in _REFUSED:
            raise RunRequestError(f"{where}: --{name}: niceops_route or the server sets this itself (or gives it in the "
                                  "problem); leave it out")
        out += [f"--{name}", *([str(resolve_input(v)) for v in values] if name in PATH_OPTIONS else values)]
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


def _summarize(report: dict, run_dir: Path) -> dict:
    """The report's decisions, without its per-candidate detail (which stays in report.json)."""
    def rel(name: str | None) -> str | None:
        return catalog.rel(run_dir / name) if name else None

    finalists = []
    for f in report.get("finalists", []):
        item = {k: f[k] for k in ("rank", "score", "change_from_baseline", "time_s", "distance_nm", "speed_changes",
                                  "found_by", "binding", "at_range_ends", "held_by_route", "power", "source_coverage",
                                  "warnings", "by_day", "fix_sequence")
                if k in f}
        item["design"] = f.get("design")
        item["track"] = rel(f.get("track"))
        item["procedure"] = rel(f.get("procedure"))
        if "published" in f:
            pub = dict(f["published"])
            pub["procedure"] = rel(pub.get("procedure"))
            item["published"] = pub
        if "relaxations" in f:
            item["relaxations"] = f["relaxations"]
        finalists.append(item)
    out = {
        "metric": report.get("metric"),
        "baseline": {k: v for k, v in (report.get("baseline") or {}).items() if k != "margins"},
        "finalists": finalists,
        "search": report.get("search"),
        "weather": report.get("weather"),
        "seconds": report.get("seconds"),
    }
    if report.get("pareto"):
        out["pareto"] = report["pareto"]
    if report.get("fix_sequences"):
        out["fix_sequences"] = report["fix_sequences"]
    base_margins = (report.get("baseline") or {}).get("margins") or []
    failed = [m for m in base_margins if m.get("margin", 0) < 0]
    if failed:
        out["baseline"]["failed_limits"] = failed
    return out


def plan_route(name: str, problem: dict, database: str, vehicle: str, options: dict | None = None,
               threads: int | None = None, progress=None) -> dict:
    """Run niceops_route on a problem: see server.plan_route for the problem's form."""
    if not isinstance(problem, dict):
        raise RunRequestError("problem must be a JSON object: the route problem niceops_route reads")
    for what, value in (("database", database), ("vehicle", vehicle)):
        if not isinstance(value, str):
            raise RunRequestError(f"{what} must be one file's path")
    resolved = _resolve_problem_paths(problem)
    threads = max(1, min(int(threads or config.MAX_THREADS), config.MAX_THREADS))
    scoring = ["-d", str(resolve_input(database)), "-v", str(resolve_input(vehicle)), "-j", str(threads)]
    for k, v in (options or {}).items():
        scoring += _niceops_arguments(_argv_for(_normalize_key(k), v), "options")
    run_id, run_dir = _new_run_dir(name)  # once nothing is left to refuse
    problem_path = run_dir / "problem.json"
    problem_path.write_text(json.dumps(resolved, indent=2))
    argv = [str(config.niceops_binary("niceops_route")), str(problem_path), "-o", str(run_dir / "route"),
            "-l", str(run_dir / "route.log"), "--", *scoring]
    budget = _budget(problem)
    record = {"run_id": run_id, "name": name, "kind": "route", "status": "running", "command": argv,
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
    record.update({"status": "finished" if code == 0 else "timed out" if code is None else "failed", "exit_status": code,
                   "wall_s": round(time.time() - t0, 1)})
    (run_dir / "route_run.json").write_text(json.dumps(record, indent=2))
    result = {"run_id": run_id, "exit_status": code, "wall_s": record["wall_s"],
              "problem_file": catalog.rel(problem_path)}
    if code is None:
        result["error"] = (f"niceops_route was stopped after the server's timeout of {config.TIMEOUT_S:.0f} s: lower "
                           "search.evaluations, set search.cluster_points, or turn off polish and sensitivity")
        done, _ = _history_progress(history)
        if done:
            result["candidates_scored"] = done
            result["note"] = f"route_history({run_id!r}) gives the search's convergence up to there; there are no finalists"
    report_path = run_dir / "route" / "report.json"
    if code == 0 and report_path.exists():
        result.update(_summarize(json.loads(report_path.read_text()), run_dir / "route"))
        result["note"] = ("Each finalist's track is a WGS84 track: pass it to run_analysis (with the same --origin "
                          "for every variant) for its footprint. 'published' is the route rounded to publishable "
                          "values and re-checked; 'binding' lists the limits it is held against, and 'relaxations' "
                          "what easing each would gain.")
    else:
        result["output"] = [l for l in lines if "rror" in l or "efuse" in l or "WARNING" in l][-40:] or lines[-40:]
    return result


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
