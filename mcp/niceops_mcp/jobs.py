"""Long work in the background: a job is one of the server's own functions run in its own process.

A job outlives the call that started it, and the server too: Claude Code starts a server for each
message, and a search takes longer than a message. So everything about a job is in its folder,
<runs>/jobs/<job_id>/: job.json (what it runs, its process), progress.json, and at the end
result.json, written whole. The runner (python -m niceops_mcp.jobs <folder>) leads a process group of
its own, niceops with it, which is what cancel() stops.

Each job takes every thread it is given, so they queue: searches (EXCLUSIVE) run one at a time, and the
others OTHERS at a time.
"""

from __future__ import annotations

import fcntl
import json
import os
import signal
import subprocess
import sys
import time
import traceback
import uuid
from pathlib import Path

from . import config
from .runs import RunRequestError, _slug

EXCLUSIVE = {"plan_route"}
OTHERS = 2
STARTING_S = 15.0  # how long a job may have no process on record before it is taken for dead


def _functions() -> dict:
    from . import route_plan, runs, sensitivity
    return {"run_analysis": runs.run_analysis, "sensitivity": sensitivity.sensitivity, "plan_route": route_plan.plan_route}


def _dir(job_id: str) -> Path:
    d = config.RUNS / "jobs" / job_id
    if not job_id or Path(job_id).name != job_id or not (d / "job.json").exists():
        raise RunRequestError(f"No job {job_id!r}; job_status without a job_id lists them.")
    return d


def _write(path: Path, data: dict) -> None:
    tmp = path.with_name(f"{path.name}.{uuid.uuid4().hex}.tmp")  # two threads may write one file at once
    tmp.write_text(json.dumps(data, default=str))
    os.replace(tmp, path)


def _read(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}


def _started(pid: int) -> str | None:
    """When a process started, as ps gives it: a process id alone may since be another program's."""
    out = subprocess.run(["ps", "-o", "stat=", "-o", "lstart=", "-p", str(pid)], capture_output=True, text=True,
                         env={**os.environ, "LC_ALL": "C", "TZ": "UTC0"}).stdout.split(None, 1)
    # A process that has ended stays listed (Z) until the server that started it asks: it is not running.
    return out[1].strip() if len(out) == 2 and not out[0].startswith("Z") else None


def _alive(job: dict) -> bool:
    if job and "pid" not in job:  # between its folder and its process
        return time.time() - job.get("created", 0) < STARTING_S
    return bool(job.get("pid")) and job.get("pid_started") is not None and _started(job["pid"]) == job["pid_started"]


def start(function: str, name: str, kwargs: dict) -> str:
    if function not in _functions():
        raise RunRequestError(f"{function!r} is not a job")
    job_id = f"{_slug(name)}-{time.strftime('%Y%m%d-%H%M%S')}-{uuid.uuid4().hex[:4]}"
    d = config.RUNS / "jobs" / job_id
    d.mkdir(parents=True)
    job = {"job_id": job_id, "function": function, "name": name, "kwargs": kwargs, "created": time.time()}
    _write(d / "job.json", job)
    with (d / "log.txt").open("w") as log:
        proc = subprocess.Popen([sys.executable, "-m", "niceops_mcp.jobs", str(d)], stdin=subprocess.DEVNULL, stdout=log,
                                stderr=log, start_new_session=True, cwd=CODE_DIR, env=_environment())
    _write(d / "job.json", {**job, "pid": proc.pid, "pid_started": _started(proc.pid)})
    _PROCESSES[job_id] = proc
    return job_id


CODE_DIR = Path(__file__).resolve().parents[1]  # this server's own code, which may be a frozen copy of the repository's


def _environment() -> dict:
    """This server's settings, whole: its paths may be relative to where it was started, and a job is not there."""
    return {**os.environ, "NICEOPS_MCP_TIMEOUT": str(config.JOB_TIMEOUT_S), "NICEOPS_MCP_JOB_TIMEOUT": str(config.JOB_TIMEOUT_S),
            "NICEOPS_MCP_RUNS": str(config.RUNS), "NICEOPS_MCP_REPO": str(config.REPO), "NICEOPS_MCP_BUILD": str(config.BUILD),
            "NICEOPS_MCP_KNOWLEDGE_DIR": str(config.KNOWLEDGE_DIR), "NICEOPS_MCP_THREADS": str(config.MAX_THREADS),
            "NICEOPS_MCP_DATA_ROOTS": os.pathsep.join(map(str, config.EXTRA_ROOTS))}


_PROCESSES: dict[str, subprocess.Popen] = {}  # this server's own jobs, reaped as they are asked about


def state(job_id: str) -> dict:
    """The job's status without its result: running, finished, failed (with the error) or cancelled."""
    d = _dir(job_id)
    if job_id in _PROCESSES:
        _PROCESSES[job_id].poll()
    job, result, prog = _read(d / "job.json"), _read(d / "result.json"), _read(d / "progress.json")
    out = {"job_id": job_id, "function": job.get("function"), "name": job.get("name"),
           "elapsed_s": round((result.get("ended") or time.time()) - job.get("created", time.time()))}
    if result:
        out["status"] = result["status"]
        if result.get("error"):
            out["error"] = result["error"]
        if isinstance(result.get("result"), dict):
            out["run_id"] = result["result"].get("run_id")
            r = result["result"]
            if r.get("outcome"):
                out["outcome"] = r["outcome"]
            elif r.get("exit_status") not in (None, 0) or str(r.get("status", "")).startswith("timed out"):
                # The job is finished; the run it made was refused or cut short.
                out["outcome"] = f"{r.get('status')}" + (f": {r['errors'][0]}" if r.get("errors") else "")
            if job.get("function") == "plan_route":
                out["has_routes"] = "baseline" in r  # a report was read: there is something to draw
    elif _alive(job):
        out.update(status="running", progress=prog.get("fraction", 0.0), message=prog.get("message", "starting"))
    else:
        # The runner writes its result before it ends, so look once more before calling it dead.
        time.sleep(0.05)
        if _read(d / "result.json"):
            return state(job_id)
        tail = (d / "log.txt").read_text()[-500:] if (d / "log.txt").exists() else ""
        if job.get("pid") and _started(job["pid"]) is None:  # niceops may outlive a runner that was killed alone
            _signal(job, signal.SIGKILL)
        out.update(status="failed", error="the job's process ended without a result" + (f": {tail}" if tail else ""))
        _write(d / "result.json", {"status": "failed", "error": out["error"], "ended": time.time()})
        _end_run(d, "failed")
    if not out.get("run_id") and _read(d / "run.json"):
        out["run_id"] = _read(d / "run.json")["run_id"]
    return out


def _end_run(d: Path, status: str) -> None:
    from . import route_plan
    route_plan.mark_ended(_read(d / "run.json").get("run_id"), status)


def jobs(limit: int = 30) -> list[dict]:
    root = config.RUNS / "jobs"
    found = sorted((p.parent for p in root.glob("*/job.json")), key=lambda d: _read(d / "job.json").get("created", 0)) \
        if root.exists() else []
    keep = [d for i, d in enumerate(found) if i >= len(found) - limit or not (d / "result.json").exists()]  # and all that run
    return [state(d.name) for d in keep][::-1]


def wait(job_id: str, seconds: float, progress=None) -> dict:
    """The job's state after at most `seconds`, or as soon as it ends; its result with it where it has one."""
    until = time.time() + max(0.0, seconds)
    last = None
    while True:
        s = state(job_id)
        if s["status"] != "running":
            break
        if progress is not None and (s["progress"], s["message"]) != last:
            last = (s["progress"], s["message"])
            try:
                progress(*last)
            except Exception:  # a client gone away
                progress = None
        if time.time() >= until:
            break
        time.sleep(min(0.5, max(0.05, until - time.time())))
    if s["status"] == "finished":
        s["result"] = _read(_dir(job_id) / "result.json").get("result")
    elif s["status"] == "running":
        s["note"] = ("still running in the background, and it goes on whatever happens to this conversation. Tell the user "
                     "what is running and how far it is. job_status waits for it; cancel_job stops it")
    return s


def run(function: str, name: str, kwargs: dict, wait_s: float, progress=None) -> dict:
    """The function's own result where it ends within wait_s, as if called directly; else the job, running."""
    job_id = start(function, name, kwargs)
    s = wait(job_id, wait_s, progress)
    if s["status"] == "finished":
        return {**s["result"], "job_id": job_id}
    if s["status"] == "failed":
        raise RunRequestError(s["error"])
    return s


def cancel(job_id: str) -> dict:
    d = _dir(job_id)
    s = state(job_id)
    if s["status"] != "running":
        return {**s, "note": "the job had already ended"}
    job = _read(d / "job.json")
    if "pid" not in job:
        raise RunRequestError(f"The job {job_id!r} is just starting; cancel it again in a moment.")
    _signal(job, signal.SIGTERM)  # the runner leads its own group: niceops stops with it
    for _ in range(40):
        if not _alive(job) or (job_id in _PROCESSES and _PROCESSES[job_id].poll() is not None):
            break
        time.sleep(0.05)
    else:
        _signal(job, signal.SIGKILL)
    if not (d / "result.json").exists():
        _write(d / "result.json", {"status": "cancelled", "ended": time.time()})
        _end_run(d, "cancelled")
    return state(job_id)


def _signal(job: dict, sig: int) -> None:
    try:
        os.killpg(job["pid"], sig)
    except (ProcessLookupError, PermissionError):
        pass  # ended meanwhile: macOS answers "not permitted" for a group whose processes have all ended


def _turn(d: Path, function: str, progress):
    """Wait for this job's turn: the lock file it then holds until it ends."""
    exclusive = function in EXCLUSIVE
    names = ["exclusive.lock"] if exclusive else [f"other-{i}.lock" for i in range(1, OTHERS + 1)]
    files = [(d.parent / n).open("w") for n in names]
    told = False
    while True:
        for f in files:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                return f
            except OSError:
                pass
        if not told:
            told = True
            progress(0.0, "waiting for another route search to end" if exclusive else "waiting for other runs to end")
        time.sleep(0.5)


def _run(d: Path) -> None:
    # Its own process on record first: the server that started it may have ended before it could write that.
    job = {**_read(d / "job.json"), "pid": os.getpid(), "pid_started": _started(os.getpid())}
    _write(d / "job.json", job)

    def progress(fraction: float, message: str) -> None:
        _write(d / "progress.json", {"fraction": round(float(fraction), 3), "message": message})

    kwargs = dict(job["kwargs"])
    if job["function"] == "plan_route":  # its id while it runs, for route_history
        kwargs["on_run"] = lambda run_id: _write(d / "run.json", {"run_id": run_id})
    try:
        if job["function"] == "plan_route":  # refused now, not when the search before it ends
            from .route_plan import prepare
            prepare(**{k: v for k, v in job["kwargs"].items() if k != "name"})
        lock = _turn(d, job["function"], progress)  # noqa: F841 - held until the process ends
        result = {"status": "finished", "result": _functions()[job["function"]](**kwargs, progress=progress)}
    except (RunRequestError, KeyError, FileNotFoundError, ValueError) as e:
        result = {"status": "failed", "error": str(e).strip("'\"")}
    except Exception as e:
        traceback.print_exc()
        result = {"status": "failed", "error": f"{type(e).__name__}: {e}"}
    _write(d / "result.json", {**result, "ended": time.time()})


if __name__ == "__main__":
    _run(Path(sys.argv[1]))
