"""The UI backend: a scripted agent drives the real MCP server through the bridge, the run it makes is
mapped where it belongs, and UI actions reach the agent with the next message."""

import asyncio
import json

import pytest

pytest.importorskip("fastapi")

from niceops_mcp import config  # noqa: E402
from niceops_ui import geo  # noqa: E402
from niceops_ui.agent import AgentSession  # noqa: E402
from niceops_ui.app import DEMO_SCRIPT, DemoProvider  # noqa: E402
from niceops_ui.bridge import NiceopsBridge  # noqa: E402


def _drain(q):
    out = []
    while not q.empty():
        out.append(q.get_nowait())
    return out


def test_scripted_agent_runs_and_maps(tmp_path):
    async def go():
        async with NiceopsBridge(knowledge="docs", runs_dir=str(config.RUNS)) as bridge:
            assert "run_analysis" in {t.name for t in bridge.tools}
            s = AgentSession(DemoProvider(json.loads(json.dumps(DEMO_SCRIPT))), bridge, tmp_path)
            await s.send("Show me a B407 approach")
            events = _drain(s.queue)
            s.note_ui_action("compared two runs")
            s.provider.script.append({"say": "noted"})
            await s.send("What changed?")
            return s, events, _drain(s.queue)

    s, events, later = asyncio.run(go())
    kinds = [e["type"] for e in events]
    assert kinds.count("tool_call") == 3 and "run" in kinds and kinds[-1] == "done"
    assert not [e for e in events if e["type"] == "error"]
    run_id = next(e["run_id"] for e in events if e["type"] == "run")
    # The UI action is prepended to what the model receives, not to what the planner typed.
    user = next(e for e in later if e["type"] == "user")
    assert user["text"] == "What changed?" and "compared two runs" in user["sent_to_model"]
    # Every event is in the session log, in order, except progress, which is only shown live.
    logged = [json.loads(line)["type"] for line in s.log_path.read_text().splitlines()]
    assert logged.count("session_start") == logged.count("ui_action") == 1  # the log's own, not events
    assert ([t for t in logged if t not in ("session_start", "ui_action")]
            == [e["type"] for e in events + later if e["type"] != "progress"])

    fp = geo.footprint(run_id)
    assert fp["features"] and fp["meta"]["edges"][0] <= 55
    tr = geo.track(run_id)
    lon, lat = tr["features"][0]["geometry"]["coordinates"][-1]
    # The demo procedure ends over KJPX's reference point.
    assert abs(lat - 40.959417) < 2e-4 and abs(lon - (-72.251667)) < 2e-4
    prof = geo.profile(run_id)
    assert prof["series"][0]["height_ft"][0] > prof["series"][0]["height_ft"][-1]
    assert geo.procedure_of(run_id)["procedure"]["segments"]
