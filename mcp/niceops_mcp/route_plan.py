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
from .runs import RunRequestError, _argv_for, _new_run_dir, _normalize_key, _TIMESTAMP, resolve_input

# niceops options the route tool owns or refuses after "--" (it writes its own tracks and outputs).
_REFUSED = {"trajectoryfile", "output", "observer", "origin", "lamax_file", "operations", "manifest", "threads",
            "database", "vehicle"}


def _resolve_problem_paths(problem: dict) -> dict:
    """The problem's files (observers, baseline) as absolute paths a run may read."""
    p = copy.deepcopy(problem)
    if "observers" in p and isinstance(p["observers"], str):
        p["observers"] = str(resolve_input(p["observers"]))
    if "baseline" in p and isinstance(p["baseline"], str):
        p["baseline"] = str(resolve_input(p["baseline"]))
    return p


def _budget(problem: dict) -> int | None:
    s = problem.get("search") or {}
    try:
        seeds = int(s.get("seeds", 1))
        if "evaluations" in s:
            return seeds * int(s["evaluations"])
        return seeds * int(s.get("restarts", 3)) * int(s.get("generations", 40)) * int(s.get("population", 16))
    except (TypeError, ValueError):
        return None


def _history_rows(path: Path) -> int:
    try:
        with path.open() as f:
            return max(sum(1 for _ in f) - 1, 0)
    except OSError:
        return 0


def _summarize(report: dict, run_dir: Path) -> dict:
    """The report's decisions, without its per-candidate detail (which stays in report.json)."""
    def rel(name: str | None) -> str | None:
        return catalog.rel(run_dir / name) if name else None

    finalists = []
    for f in report.get("finalists", []):
        item = {k: f[k] for k in ("rank", "score", "change_from_baseline", "time_s", "distance_nm", "speed_changes",
                                  "found_by", "binding", "at_range_ends", "by_day", "fix_sequence")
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
    run_id, run_dir = _new_run_dir(name)
    resolved = _resolve_problem_paths(problem)
    problem_path = run_dir / "problem.json"
    problem_path.write_text(json.dumps(resolved, indent=2))
    threads = max(1, min(int(threads or config.MAX_THREADS), config.MAX_THREADS))
    argv = [str(config.niceops_binary("niceops_route")), str(problem_path), "-o", str(run_dir / "route"),
            "-l", str(run_dir / "route.log"), "--", "-d", str(resolve_input(database)),
            "-v", str(resolve_input(vehicle)), "-j", str(threads)]
    for k, v in (options or {}).items():
        key = _normalize_key(k)
        if key in _REFUSED:
            raise RunRequestError(f"{k}: niceops_route sets this itself (or gives it in the problem); leave it out")
        if key in ("atmosphere", "terrain", "ground_classes"):
            v = str(resolve_input(str(v)))
        argv += _argv_for(key, v)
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
            done = _history_rows(history)
            frac = min(0.95, done / budget) if budget else 0.0
            if progress is not None:
                try:
                    progress(frac, f"{done} candidates scored; {elapsed:.0f} s elapsed")
                except Exception:  # a client gone away must not stop the search
                    progress = None
    lines = [_TIMESTAMP.sub("", l) for l in ((so or "") + (se or "")).splitlines() if l.strip()]
    record.update({"status": "finished" if code == 0 else "failed", "exit_status": code,
                   "wall_s": round(time.time() - t0, 1)})
    (run_dir / "route_run.json").write_text(json.dumps(record, indent=2))
    result = {"run_id": run_id, "exit_status": code, "wall_s": record["wall_s"],
              "problem_file": catalog.rel(problem_path)}
    if code is None:
        result["error"] = (f"niceops_route was stopped after the server's timeout of {config.TIMEOUT_S:.0f} s: lower "
                           "search.evaluations, set search.cluster_points, or turn off polish and sensitivity")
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
    path = config.RUNS / run_id / "route" / "history.csv"
    if not path.exists():
        raise RunRequestError(f"No route search {run_id!r}")
    with path.open() as f:
        rows = list(csv.DictReader(f))
    step = max(1, len(rows) // max_rows)
    keep = rows[::step] + ([rows[-1]] if rows and (len(rows) - 1) % step else [])
    return {"rows": [{"evaluation": int(r["evaluation"]), "seconds": float(r["seconds"]), "phase": r.get("phase"),
                      "feasible": r["feasible"] in ("1", "true"), "best_objective": r.get("best_objective")}
                     for r in keep],
            "file": catalog.rel(path)}
