"""The UI backend's edge cases: a conversation cut short stays valid, a rerun keeps the run's whole
request, both agent sessions emit the same events, and nested contour bands keep their own holes."""

import asyncio
import contextlib
import json
import os
import shutil
import signal
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("fastapi")

from niceops_mcp import config, plots, results, runs  # noqa: E402
from niceops_ui import agent, app, claude_code, geo  # noqa: E402
from niceops_ui.agent import AgentSession  # noqa: E402
from niceops_ui.bridge import NiceopsBridge, ToolOutcome  # noqa: E402
from niceops_ui.claude_code import ClaudeCodeSession  # noqa: E402
from niceops_ui.providers import AnthropicProvider, Provider, ToolCall, Turn  # noqa: E402


def _drain(q):
    out = []
    while not q.empty():
        out.append(q.get_nowait())
    return out


# ---------- a conversation cut short ----------
class FakeBridge:
    instructions, tools = "", []

    def __init__(self, outcomes=None):
        self.outcomes = outcomes or {}
        self.called = []

    async def call(self, name, arguments, on_progress=None):
        self.called.append(name)
        out = self.outcomes.get(name, ToolOutcome('{"ok": true}'))
        if isinstance(out, BaseException):
            raise out
        return out


def _text(t):
    return SimpleNamespace(type="text", text=t)


def _use(i, name="list_data"):
    return SimpleNamespace(type="tool_use", id=i, name=name, input={})


def _anthropic(monkeypatch, replies):
    """The real AnthropicProvider over a client that answers with canned (stop_reason, blocks)."""
    pytest.importorskip("anthropic")
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test")
    p = AnthropicProvider()
    replies = iter(replies)

    async def create(**kw):
        _assert_valid(kw["messages"])
        stop, blocks = next(replies)
        return SimpleNamespace(content=blocks, stop_reason=stop, stop_details=None, model="m",
                               usage=SimpleNamespace(input_tokens=1, output_tokens=1))

    p.client = SimpleNamespace(beta=SimpleNamespace(messages=SimpleNamespace(create=create)))
    return p


def _assert_valid(messages):
    """What the Messages API refuses with a 400: a tool_use the next message does not answer, or an empty message."""
    for i, m in enumerate(messages):
        assert m["content"], f"message {i} is empty"
        if m["role"] != "assistant":
            continue
        ids = [b.id for b in m["content"] if b.type == "tool_use"]
        if ids:
            assert i + 1 < len(messages), "the last reply's tool calls are unanswered"
            answers = [b["tool_use_id"] for b in messages[i + 1]["content"]
                       if isinstance(b, dict) and b["type"] == "tool_result"]
            assert answers == ids


def _results(p):
    return {b["tool_use_id"]: b for m in p.messages if m["role"] == "user" and isinstance(m["content"], list)
            for b in m["content"]}


def _send(session, *texts):
    async def go():
        for t in texts:
            await session.send(t)
        return _drain(session.queue)
    return asyncio.run(go())


@pytest.mark.parametrize("stop", ["max_tokens", "refusal"])
def test_calls_of_a_cut_off_reply_are_answered_not_run(monkeypatch, tmp_path, stop):
    p = _anthropic(monkeypatch, [(stop, [_text("Let me"), _use("a"), _use("b")]), ("end_turn", [_text("fine")])])
    bridge = FakeBridge()
    events = _send(AgentSession(p, bridge, tmp_path), "one", "two")
    assert not bridge.called
    assert [e["text"] for e in events if e["type"] == "assistant"] == ["Let me", "fine"]
    assert all(_results(p)[i]["is_error"] for i in "ab")


def test_one_failing_call_keeps_the_results_before_it(monkeypatch, tmp_path):
    p = _anthropic(monkeypatch, [("tool_use", [_use("a"), _use("b", "bad"), _use("c")]), ("end_turn", [_text("fine")])])
    bridge = FakeBridge({"bad": RuntimeError("the server went away")})
    events = _send(AgentSession(p, bridge, tmp_path), "one", "two")
    assert bridge.called == ["list_data", "bad"]
    r = _results(p)
    assert not r["a"]["is_error"] and r["a"]["content"][0]["text"] == '{"ok": true}'
    assert r["b"]["is_error"] and "the server went away" in r["b"]["content"][0]["text"]
    assert r["c"]["is_error"]
    assert "the server went away" in next(e["text"] for e in events if e["type"] == "error")
    assert [e["text"] for e in events if e["type"] == "assistant"] == ["fine"]


def test_a_cancelled_call_is_answered(monkeypatch, tmp_path):
    p = _anthropic(monkeypatch, [("tool_use", [_use("a"), _use("b", "slow")])])
    s = AgentSession(p, FakeBridge({"slow": asyncio.CancelledError()}), tmp_path)
    with pytest.raises(asyncio.CancelledError):
        _send(s, "one")
    _assert_valid(p.messages)
    assert not _results(p)["a"]["is_error"] and _results(p)["b"]["is_error"]
    assert not s.busy


@pytest.mark.parametrize("failures", [1, None])
def test_a_log_that_cannot_be_written_does_not_lock_the_session(monkeypatch, tmp_path, failures):
    """The log fails from the second call on: once, or (a full disk) until the next message."""
    p = _anthropic(monkeypatch, [("tool_use", [_use("a"), _use("b", "full")]), ("end_turn", [_text("fine")])])
    s = AgentSession(p, FakeBridge(), tmp_path)
    log, left = s._log, [0]

    def failing(event):
        if event["type"] == "tool_call" and event["name"] == "full":
            left[0] = failures or 1000
        if left[0]:
            left[0] -= 1
            raise OSError("No space left on device")
        log(event)

    monkeypatch.setattr(s, "_log", failing)

    async def go():
        try:
            await s.send("one")
        except OSError:
            pass
        first, left[0] = _drain(s.queue), 0
        await s.send("two")
        return first, _drain(s.queue)

    first, later = asyncio.run(go())
    # The planner sees the cause and the end of the exchange, and the next message goes through.
    assert "No space left" in next(e["text"] for e in first if e["type"] == "error") and first[-1]["type"] == "done"
    assert [e["text"] for e in later if e["type"] == "assistant"] == ["fine"]
    assert not _results(p)["a"]["is_error"] and _results(p)["b"]["is_error"]


def test_the_round_cap_leaves_a_valid_conversation(monkeypatch, tmp_path):
    monkeypatch.setattr(agent, "MAX_TOOL_TURNS", 2)
    p = _anthropic(monkeypatch, [("tool_use", [_use("a")]), ("tool_use", [_use("b")]), ("end_turn", [_text("fine")])])
    events = _send(AgentSession(p, FakeBridge(), tmp_path), "one", "two")
    assert "Stopped after 2" in next(e["text"] for e in events if e["type"] == "error")
    assert len(_results(p)) == 2 and events[-2]["text"] == "fine"  # each call answered once


def test_a_refusal_before_any_output_adds_no_empty_message(monkeypatch, tmp_path):
    p = _anthropic(monkeypatch, [("refusal", []), ("end_turn", [_text("fine")])])
    events = _send(AgentSession(p, FakeBridge(), tmp_path), "one", "two")
    assert [e["text"] for e in events if e["type"] == "assistant"] == ["fine"]


def test_any_provider_hears_of_calls_that_did_not_run(tmp_path):
    class Recorder(Provider):
        def __init__(self):
            self.results = []

        def add_user(self, text):
            pass

        async def complete(self, system, tools):
            return Turn("", [ToolCall("a", "list_data", {})], stop="max_tokens")

        def add_tool_results(self, results):
            self.results += results

    p = Recorder()
    _send(AgentSession(p, FakeBridge(), tmp_path), "one")
    assert [(r.call_id, r.is_error) for r in p.results] == [("a", True)]


# ---------- the same events from both sessions ----------
ROUTE = {"run_id": "r1", "exit_status": 0, "wall_s": 3,
         "finalists": [{"rank": 1, "change_from_baseline": {"energy_mean_db": -1.0, "time_s": 10}}]}


@pytest.mark.parametrize("name,data,extra", [
    ("plan_route", ROUTE, {"type": "route", "run_id": "r1"}),
    ("plan_route", {**ROUTE, "finalists": []}, None),
    ("plan_route", {**ROUTE, "finalists": [], "closest": {"time_s": 1}}, {"type": "route", "run_id": "r1"}),
    ("run_analysis", {"run_id": "r2", "status": "ok", "wall_time_s": 1}, {"type": "run", "run_id": "r2", "status": "ok"}),
    ("job_status", {"job_id": "j", "function": "plan_route", "status": "finished", "elapsed_s": 90, "result": ROUTE},
     {"type": "route", "run_id": "r1"}),
    ("job_status", {"job_id": "j", "function": "run_analysis", "status": "finished", "elapsed_s": 90,
                    "result": {"run_id": "r2", "status": "ok", "wall_time_s": 80}}, {"type": "run", "run_id": "r2", "status": "ok"}),
    ("plan_route", {"job_id": "j", "status": "running", "elapsed_s": 45, "name": "n", "run_id": "r1"}, {"type": "job", "job_id": "j"}),
    ("list_data", {"x": 1}, None)])
def test_both_sessions_emit_the_same_tool_events(monkeypatch, tmp_path, name, data, extra):
    text = json.dumps(data)
    api = AgentSession(_anthropic(monkeypatch, [("tool_use", [_use("a", name)]), ("end_turn", [_text("done")])]),
                       FakeBridge({name: ToolOutcome(text, [("image/png", "QUJD")])}), tmp_path)
    from_api = _send(api, "go")
    cli = ClaudeCodeSession(FakeBridge(), tmp_path, "docs")

    async def go():
        names = {}
        await cli._handle({"type": "assistant", "message": {"content": [
            {"type": "tool_use", "id": "a", "name": "mcp__niceops__" + name, "input": {}}]}}, names)
        await cli._handle({"type": "user", "message": {"content": [{"type": "tool_result", "tool_use_id": "a", "content": [
            {"type": "text", "text": text},
            {"type": "image", "source": {"media_type": "image/png", "data": "QUJD"}}]}]}}, names)
        return _drain(cli.queue)

    from_cli = asyncio.run(go())
    kinds = ("tool_call", "tool_result", "run", "route", "job")
    assert from_cli == [e for e in from_api if e["type"] in kinds]
    assert (from_cli[2:] or [None]) == [extra]
    assert cli.runs == api.runs


def test_a_background_result_is_summed_up_as_its_tools():
    done = {"job_id": "j", "function": "plan_route", "status": "finished", "elapsed_s": 90, "result": ROUTE}
    said = agent._summarize(*agent._made_by("job_status", done), ToolOutcome(""))
    assert "1 finalists" in said and "-1.0 dB" in said and "None" not in said
    none = agent._summarize("plan_route", {"run_id": "r", "finalists": [], "outcome": "no route holds the limits"}, ToolOutcome(""))
    assert none == "r: no route holds the limits"
    running = {"job_id": "j", "name": "n", "status": "running", "elapsed_s": 45, "progress": 0.12, "message": "3 candidates scored"}
    assert "12 %" in agent._summarize("plan_route", running, ToolOutcome(""))


def test_the_page_follows_jobs_it_did_not_start(monkeypatch, tmp_path):
    d = config.RUNS / "jobs" / "old-search"
    d.mkdir(parents=True, exist_ok=True)
    (d / "job.json").write_text(json.dumps({"job_id": "old-search", "function": "plan_route", "name": "old", "created": 1}))
    (d / "result.json").write_text(json.dumps({"status": "finished", "ended": 2, "result": {"run_id": "r", "outcome": "found 1 route"}}))
    s = AgentSession(SimpleNamespace(name="none"), FakeBridge(), tmp_path)
    monkeypatch.setitem(app.STATE, "sessions", {s.id: s})
    listed = {j["job_id"]: j for j in asyncio.run(app.list_jobs())["jobs"]}
    assert listed["old-search"]["outcome"] == "found 1 route" and listed["old-search"]["run_id"] == "r"
    for _ in range(2):  # told once
        asyncio.run(app.job_ended(s.id, "old-search"))
    assert len(s.pending_notes) == 1 and "found 1 route" in s.pending_notes[0]
    # The assistant asks for the result itself: the note is no news any more.
    given = {"job_id": "old-search", "function": "plan_route", "status": "finished", "elapsed_s": 1, "result": ROUTE}
    asyncio.run(s._emit_result("c", "job_status", ToolOutcome(json.dumps(given))))
    asyncio.run(app.job_ended(s.id, "old-search"))
    assert s.pending_notes == []


# ---------- the CLI of a session cut short ----------
FAKE_CLAUDE = """#!{python}
import os, pathlib, signal, sys, time
if {stubborn}:
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
pathlib.Path({pid!r}).write_text(str(os.getpid()))
print('{{"type": "assistant", "message": {{"content": [{{"type": "text", "text": "hello"}}]}}}}', flush=True)
time.sleep(60)
"""


@pytest.mark.parametrize("how", ["cancelled", "raises", "ignores SIGTERM"])
def test_a_cli_left_running_is_ended_and_reaped(monkeypatch, tmp_path, how):
    pid = tmp_path / "pid"
    claude = tmp_path / "bin" / "claude"
    claude.parent.mkdir()
    claude.write_text(FAKE_CLAUDE.format(python=sys.executable, pid=str(pid), stubborn=how == "ignores SIGTERM"))
    claude.chmod(0o755)
    monkeypatch.setenv("PATH", str(claude.parent) + os.pathsep + os.environ["PATH"])
    monkeypatch.setattr(claude_code, "STOP_GRACE_S", 0.3 if how == "ignores SIGTERM" else 30, raising=False)
    s = ClaudeCodeSession(FakeBridge(), tmp_path, "docs")

    async def go():
        heard = asyncio.Event()

        async def handle(ev, names):
            heard.set()
            if how == "raises":
                raise RuntimeError("bad event")

        monkeypatch.setattr(s, "_handle", handle)
        task = asyncio.create_task(s.send("one"))
        await heard.wait()
        if how != "raises":
            task.cancel()
        await asyncio.gather(task, return_exceptions=True)
        with pytest.raises(ProcessLookupError):  # neither running nor a zombie
            os.kill(int(pid.read_text()), 0)
        return task.cancelled(), _drain(s.queue)

    try:
        cancelled, events = asyncio.run(go())
    finally:
        with contextlib.suppress(ProcessLookupError):
            os.kill(int(pid.read_text()), signal.SIGKILL)
    assert cancelled == (how != "raises") and not s.busy and events[-1]["type"] == "done"
    assert [e["text"] for e in events if e["type"] == "error"] == (["RuntimeError: bad event"] if how == "raises" else [])


# ---------- the procedure check ----------
def test_a_check_leaves_no_file():
    request = {"vehicle": "databases/B407.json", "database": "databases/B407_fixed_load_factor.nod", "wind": "15kt,270"}
    def check(until, **kw):
        proc = {"start": {"lat": ARP[0], "lon": ARP[1], "alt_ft": 1200, "speed_kt": 80, "course_deg": 90},
                "segments": [{"type": "descent", "angle_deg": 4, "until_alt_ft": until}]}
        return asyncio.run(app.procedure_check(app.Check(procedure=proc, **{**request, **kw})))

    files = lambda: sorted(p for p in config.RUNS.rglob("*") if "procedure" in str(p.relative_to(config.RUNS)))  # noqa: E731
    before = files()
    ok = check(900)
    assert not ok["refused"] and ok["summary"]["duration_s"] > 0
    assert any("In a 15 kt wind from 270 deg" in line for line in ok["output"])
    assert not any(".procedure-" in line for line in ok["output"])
    assert check(-5000)["refused"] and "nonesuch" in check(900, vehicle="nonesuch.json")["output"][0]
    assert files() == before


# ---------- edit and rerun ----------
ARP = (40.959417, -72.251667)


def _rerun(monkeypatch, tmp_path, start=None, background=None, **request):
    """Fly and run a procedure, then rerun it as the UI's button does; the source record and the rerun's."""
    units = request["options"].get("units", "ft")
    proc = {"start": {"lat": ARP[0], "lon": ARP[1] - 0.03, "alt_ft": 1200, "speed_kt": 80, "course_deg": 90},
            "segments": [{"type": "level", "duration_s": 20}]}
    track = runs.create_procedure("review-rerun", proc, units=units)
    assert track["exit_status"] == 0, track["output"]
    src = runs.run_analysis("review-rerun", tracks=[track["track"]], **request)
    assert src["exit_status"] == 0, src["errors"]
    calls = []

    async def go():
        async with NiceopsBridge(knowledge="docs", runs_dir=str(config.RUNS)) as bridge:
            real = bridge.call

            async def call(name, arguments, on_progress=None):
                calls.append((name, arguments))
                if name == "run_analysis" and background:
                    return ToolOutcome(json.dumps({"status": background, "job_id": "long-job", "elapsed_s": 45}))
                return await real(name, arguments, on_progress)

            bridge.call = call
            s = AgentSession(SimpleNamespace(name="none"), bridge, tmp_path)
            monkeypatch.setitem(app.STATE, "bridge", bridge)
            monkeypatch.setitem(app.STATE, "sessions", {s.id: s})
            edited = json.loads(json.dumps(proc))
            edited["start"].update(start or {"alt_ft": 1500})
            return await app.action_rerun(s.id, app.Rerun(run_id=src["run_id"], procedure=edited))

    return src, asyncio.run(go()), dict(calls)


def test_a_rerun_keeps_the_places_and_the_rest_of_the_request(monkeypatch, tmp_path):
    places = [{"name": "KJPX", "lat": ARP[0], "lon": ARP[1]}, {"name": "north", "lat": ARP[0] + 0.01, "lon": ARP[1]}]
    src, new, calls = _rerun(monkeypatch, tmp_path, database=["databases/B407_fixed_load_factor.nod"],
                             vehicle=["databases/B407.json"], places=places, outputs=["lamax"],
                             options={"humidity": 70, "origin": list(ARP), "grid": [-6000, 6000, -6000, 6000],
                                      "gridstep": 2000})
    assert new["exit_status"] == 0, new["errors"]
    assert [q["name"] for q in new["places"]["levels"]] == ["KJPX", "north"]
    same = [k for k in src["request"] if k != "tracks"]
    assert {k: new["request"][k] for k in same} == {k: src["request"][k] for k in same}
    # A database and vehicle given as one-element lists still reach the procedure's checks.
    assert calls["create_procedure"]["vehicle"] == "databases/B407.json"
    assert calls["create_procedure"]["check_database"] == "databases/B407_fixed_load_factor.nod"


def test_a_long_rerun_goes_on_in_the_background(monkeypatch, tmp_path):
    _, new, _ = _rerun(monkeypatch, tmp_path, background="running", database="databases/B407_fixed_load_factor.nod",
                       vehicle="databases/B407.json", options={"humidity": 70, "grid": [-6000, 6000, -6000, 6000], "gridstep": 3000})
    s = next(iter(app.STATE["sessions"].values()))
    assert new["job_id"] == "long-job" and s.runs == [] and "in the background" in s.pending_notes[0]
    assert [e["type"] for e in _drain(s.queue)] == ["job"]
    with pytest.raises(app.HTTPException, match="stopped"):  # from the page, while it waited
        _rerun(monkeypatch, tmp_path, background="cancelled", database="databases/B407_fixed_load_factor.nod",
               vehicle="databases/B407.json", options={"humidity": 70, "grid": [-6000, 6000, -6000, 6000], "gridstep": 3000})


def test_a_metric_run_reruns_in_meters(monkeypatch, tmp_path):
    src, new, _ = _rerun(monkeypatch, tmp_path, database="databases/B407_fixed_load_factor.nod",
                         vehicle="databases/B407.json",
                         options={"humidity": 70, "origin": list(ARP), "units": "m",
                                  "grid": [-2000, 2000, -2000, 2000], "gridstep": 1000})
    assert new["exit_status"] == 0, new["errors"]
    assert new["frame"] == src["frame"]


def test_a_rerun_without_an_origin_stays_in_the_runs_frame(monkeypatch, tmp_path):
    # Slower over the same time to the same end: the start, and so the frame's default origin, moves.
    src, new, _ = _rerun(monkeypatch, tmp_path, start={"speed_kt": 60}, database="databases/B407_fixed_load_factor.nod",
                         vehicle="databases/B407.json", options={"humidity": 70, "grid": [-6000, 6000, -6000, 6000], "gridstep": 1000})
    assert new["exit_status"] == 0, new["errors"]
    first = [runs._first_position(runs.resolve_input(r["request"]["tracks"][0])) for r in (src, new)]
    assert abs(first[1][1] - first[0][1]) > 1e-3
    assert src["frame"]["origin_source"] != "--origin" and new["frame"]["origin"] == src["frame"]["origin"]
    pair = src["run_id"], new["run_id"]
    assert results.compare_runs(*pair)["metrics"]["sel"]["energy_mean_db"]["change"] is not None
    assert geo.difference(*pair, floor_db=0)["features"] and plots.difference(*pair, basemap="none")[:4] == b"\x89PNG"


# ---------- places on the page ----------
JSC = "/System/Library/Frameworks/JavaScriptCore.framework/Versions/Current/Helpers/jsc"
JS = shutil.which("node") or (JSC if Path(JSC).exists() else None)

# app.js with a page that answers anything, so that its own functions can be called.
JS_PAGE = """
var stub = new Proxy(function () {}, { get: (t, k) => (k === Symbol.toPrimitive ? () => "" : k === "then" ? undefined
  : k === Symbol.iterator ? [][Symbol.iterator] : stub), apply: () => stub, construct: () => stub, set: () => true });
var document = stub, L = stub, fetch = () => new Promise(() => {}), location = { search: "" }, window = stub;
var URLSearchParams = globalThis.URLSearchParams || class { get() { return null; } };
"""
JS_CALLS = """
;(function () {
  const labels = (values, kind) => {
    const out = [], marker = { bindTooltip: (t) => { out.push(t); return { addTo: () => {} }; } };
    L = { layerGroup: () => ({}), circleMarker: () => marker };
    addLayer = () => {};
    drawPlaces(values, kind);
    L = stub;
    return out;
  };
  const given = GIVEN, key = (k) => `${k}_db`, out = {};
  const put = (p, levels) => ({ [p.name]: { levels, lat: 1, lon: 2 } });
  out.single = singleHtml(given.overview, "sel:lo_LAE");
  out.failed = singleHtml({ places: null, places_error: "the places pass <failed>" }, "sel");
  out.compare = compareHtml(given.compare, "sel:lo_LAE", { name: "A" }, { name: "B" });
  out.compareMax = compareHtml(given.compare, "lamax", { name: "A" }, { name: "B" });
  const p = given.overview.places[0], q = given.compare.places.levels[0];
  out.labels = ["sel:lo_LAE", "lamax", "sel"].map((m) => labels(put(p, placeValues(p, m, key)), "level")[0]);
  out.change = labels(put(q, placeValues(q, "sel:hi_LAE", (k) => k).map(([t, x]) => [t, x.change])), "change")[0];
  (typeof console !== "undefined" && typeof process !== "undefined" ? console.log : print)("OUT" + JSON.stringify(out));
})();
"""


def _page(tmp_path, given):
    src = (Path(app.__file__).parent / "static" / "app.js").read_text()
    f = tmp_path / "page.js"
    f.write_text(JS_PAGE + src + JS_CALLS.replace("GIVEN", json.dumps(given)))
    done = subprocess.run([JS, str(f)], capture_output=True, text=True, timeout=30)
    found = [line for line in done.stdout.splitlines() if line.startswith("OUT")]
    assert found, done.stdout + done.stderr
    return json.loads(found[0][3:])


@pytest.mark.skipif(JS is None, reason="no JavaScript engine")
def test_the_page_shows_places_per_track_and_their_errors(tmp_path):
    at = {"name": "KJPX", "lat": 1, "lon": 2, "lamax_db": 71.0, "by_track": {"lo": {"sel_db": 80.5}, "hi": {"sel_db": 70.25}}}
    change = lambda a, b: {"base": a, "alternative": b, "change": b - a}  # noqa: E731
    page = _page(tmp_path, {
        "overview": {"places": [at, {"name": "bad", "error": "off the <map>"}], "places_error": "some levels are missing"},
        "compare": {"places": {"levels": [{"name": "KJPX", "lamax": change(71, 70),
                                           "by_track": {"lo": {"sel": change(80, 77)}, "hi": {"sel": change(70, 72)}}}],
                               "errors": {"alternative": "the places pass timed out"}},
                    "paired": [{"base": "sel:lo_LAE", "alternative": "sel:lo-2_LAE"}, {"base": "lo", "alternative": "lo-2"}]}})
    one = page["single"]
    assert "<th>LAMAX, dB</th><th>SEL, dB</th>" in one and "some levels are missing" in one
    assert "<tr><td>KJPX</td><td>71.0</td><td>–</td></tr>" in one
    assert "<tr><td>KJPX, lo</td><td>–</td><td>80.5</td></tr>" in one and "<td>KJPX, hi</td>" in one
    assert "off the &lt;map&gt;" in one
    assert "the places pass &lt;failed&gt;" in page["failed"] and "No named places" not in page["failed"]
    assert '<td>KJPX, lo</td><td>80.0</td><td>77.0</td><td class="quieter">−3.0</td>' in page["compare"]
    assert "<td>KJPX, hi</td><td>70.0</td><td>72.0</td>" in page["compare"] and "B: the places pass timed out" in page["compare"]
    assert "<td>KJPX</td><td>71.0</td><td>70.0</td>" in page["compareMax"] and "KJPX, lo" not in page["compareMax"]
    assert "one track and its revision: lo-2 minus lo</div>" in page["compare"]
    track, whole, every = page["labels"]  # the shown track's level, the run's, or every track's by name
    assert "80.5 dB" in track and "70.3" not in track and "71.0 dB" in whole
    assert "lo" in every and "80.5 dB" in every and "hi" in every and "70.3 dB" in every
    assert "+2.0 dB" in page["change"]


def test_the_overview_and_the_comparison_pass_on_a_places_error(monkeypatch, tmp_path):
    options = {"humidity": 70, "origin": list(ARP), "grid": [-6000, 6000, -6000, 6000], "gridstep": 3000}
    src, _, _ = _rerun(monkeypatch, tmp_path, database="databases/B407_fixed_load_factor.nod",
                       vehicle="databases/B407.json", options=options)
    path = config.RUNS / src["run_id"] / "run.json"
    path.write_text(json.dumps({**src, "places": {"error": "the places pass timed out"}}))
    ov = asyncio.run(app.run_overview(src["run_id"]))
    assert ov["places"] is None and ov["places_error"] == "the places pass timed out"
    c = results.compare_runs(src["run_id"], src["run_id"])
    assert c["places"] == {"levels": [], "errors": dict.fromkeys(("base", "alternative"), "the places pass timed out")}


def test_the_compare_action_reports_each_tracks_change(monkeypatch, tmp_path):
    data = {"metrics": {f"sel:{t}_LAE": {"energy_mean_db": {"change": c}} for t, c in (("lo", -3.0), ("hi", 0.5))},
            "paired": [{"base": "sel:lo_LAE", "alternative": "sel:lo-2_LAE"}]}
    s = AgentSession(SimpleNamespace(name="none"), FakeBridge({"compare_runs": ToolOutcome(json.dumps(data))}), tmp_path)
    monkeypatch.setitem(app.STATE, "bridge", s.bridge)
    monkeypatch.setitem(app.STATE, "sessions", {s.id: s})
    asyncio.run(app.action_compare(s.id, app.Compare(base="a", alternative="b")))
    assert "SEL change -3.0 dB (lo to lo-2), 0.5 dB (hi) over" in s.pending_notes[0]


# ---------- contour bands ----------
def _bands(z, x, edges):
    gj = geo._bands_geojson(x, x, z, edges, lambda a, b: (a, b), {})
    return {f["properties"]["low"]: f["geometry"]["coordinates"] for f in gj["features"]}


def _covers(polys, x, y):
    """How many of the polygons fill the point: a renderer fills each polygon less its own holes."""
    from matplotlib.path import Path
    inside = [[Path(r).contains_point((x, y)) for r in p] for p in polys]
    return sum(p[0] and not any(p[1:]) for p in inside)


def _assert_fills_its_own_levels(z, x, edges):
    bands = _bands(z, x, edges)
    for low, high in zip(edges, edges[1:]):
        for j in range(1, len(x) - 1, 5):
            for i in range(1, len(x) - 1, 5):
                v = z[j, i]
                if min(abs(v - e) for e in edges) > 0.5:  # off the contour lines themselves
                    assert _covers(bands.get(low, []), x[i], x[j]) == int(low < v < high), (low, x[i], x[j], v)
    return bands


def test_concentric_rings_keep_their_own_holes():
    x = np.linspace(-50, 50, 201)
    r = np.hypot(*np.meshgrid(x, x))
    z = 62.5 + 5 * np.cos(2 * np.pi * r / 20) * (r < 45) - 5 * (r >= 45)  # a 60-65 dB ring every 10 of radius
    bands = _assert_fills_its_own_levels(z, x, [55, 60, 65, 70])
    assert len(bands[60]) > 3 and all(len(p) == 2 for p in bands[60])


def test_siblings_inside_a_hole_and_side_by_side():
    x = np.linspace(-50, 50, 201)
    X, Y = np.meshgrid(x, x)
    z = np.full(X.shape, 52.0)
    z += 20 * np.exp(-((np.hypot(X, Y) - 40) / 4) ** 2)  # an outer ridge
    for cx in (-15, 15):  # two small ridges inside it, each with its own hollow
        z += 20 * np.exp(-((np.hypot(X - cx, Y) - 8) / 2) ** 2)
    bands = _assert_fills_its_own_levels(z, x, [50, 55, 60, 65, 70, 75])
    assert len(bands[60]) == 6  # each ridge has an outer and an inner slope


def _square(half, cx=0.0, cy=0.0, ccw=True):
    p = np.array([[-half, -half], [half, -half], [half, half], [-half, half], [-half, -half]], float) + [cx, cy]
    return p if ccw else p[::-1]


def test_a_hole_goes_to_the_smallest_ring_around_it():
    big, small, hole = _square(10), _square(4), _square(2, ccw=False)
    for outers in ([big, small], [small, big]):
        polys = geo._nest_rings([*outers, hole])
        assert {len(p[0]) and geo._signed_area(p[0]): len(p) for p in polys} == {400.0: 1, 64.0: 2}


def test_a_hole_in_no_ring_is_dropped():
    polys = geo._nest_rings([_square(1), _square(1, cx=5, ccw=False)])
    assert [len(p) for p in polys] == [1]


def test_a_hole_touching_a_smaller_ring_stays_with_the_ring_around_both():
    # The hole's first vertex lies on the small ring's corner, which decides nothing.
    small = _square(2, cx=-4, cy=-4)
    hole = np.roll(_square(3, cx=0.9, cy=0.9, ccw=False)[:-1], 1, axis=0)
    hole = np.vstack([[-2.0001, -2.0001], hole, [-2.0001, -2.0001]])
    polys = geo._nest_rings([small, _square(10), hole])
    assert {round(geo._signed_area(p[0])): len(p) for p in polys} == {16: 1, 400: 2}
