"""The agent loop, provider-neutral, with an event stream for the UI and a log for research.

Every user message, model turn, tool call, tool result and UI action is appended to
sessions/<id>.jsonl as it happens, so a session can be studied afterward exactly as it unfolded.
"""

from __future__ import annotations

import asyncio
import json
import time
import uuid
from pathlib import Path

from .bridge import NiceopsBridge, ToolOutcome
from .providers import Provider, ToolCall, ToolResult

UI_PREAMBLE = """\
You are an engineering analyst helping an airport or heliport planner study the community noise of
helicopter operations with NICEOPS, through the tools below. The planner sees your messages in a
chat and, beside it, a map and charts of the runs you make; refer to runs by their run_id. The
planner may also act in the interface (choose runs to compare, edit a procedure and rerun it);
those actions reach you as notes at the start of their next message. Results you produce are
computationally evaluated candidates, not approved flight procedures.
"""

MAX_TOOL_TURNS = 60


class AgentSession:
    def __init__(self, provider: Provider, bridge: NiceopsBridge, log_dir: Path):
        self.id = time.strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:6]
        self.provider = provider
        self.bridge = bridge
        self.queue: asyncio.Queue = asyncio.Queue()
        self.pending_notes: list[str] = []
        self.busy = False
        self.runs: list[str] = []
        log_dir.mkdir(parents=True, exist_ok=True)
        self.log_path = log_dir / f"{self.id}.jsonl"
        self.system = UI_PREAMBLE + "\n" + bridge.instructions
        self._log({"type": "session_start", "provider": provider.name,
                   "model": getattr(provider, "model", None), "tools": [t.name for t in bridge.tools]})

    def _log(self, event: dict) -> None:
        event = {"t": round(time.time(), 3), **event}
        with self.log_path.open("a") as f:
            f.write(json.dumps(event, default=str) + "\n")

    async def emit(self, event: dict) -> None:
        try:
            self._log(event)
        finally:  # the interface hears of it, and of the exchange's end, even where the log cannot be written
            await self.queue.put(event)

    def note_ui_action(self, description: str) -> None:
        """A UI action the agent should hear about at the start of the user's next message."""
        self.pending_notes.append(description)
        self._log({"type": "ui_action", "text": description})

    async def send(self, text: str) -> None:
        if self.busy:
            await self.emit({"type": "error", "text": "The assistant is still working on the last message."})
            return
        self.busy = True
        calls, results = [], []  # the last reply's tool calls, until their results are handed back
        why = "the exchange was interrupted"
        try:
            content = text
            if self.pending_notes:
                content = ("[Actions the planner took in the interface since your last turn: "
                           + " | ".join(self.pending_notes) + "]\n\n" + text)
                self.pending_notes = []
            await self.emit({"type": "user", "text": text, "sent_to_model": content})
            self.provider.add_user(content)
            for _ in range(MAX_TOOL_TURNS):
                await self.emit({"type": "status", "text": "thinking"})
                turn = await self.provider.complete(self.system, self.bridge.tools)
                calls, results = turn.tool_calls, []
                if turn.reasoning:
                    await self.emit({"type": "reasoning", "text": turn.reasoning})
                if turn.text:
                    await self.emit({"type": "assistant", "text": turn.text, "usage": turn.usage})
                if turn.stop == "refusal":
                    why = "the model declined"
                    await self.emit({"type": "error", "text": f"The model declined: {turn.detail or 'no detail'}"})
                    break
                if turn.stop == "max_tokens":
                    why = "the reply hit its length limit, so the call may be incomplete"
                    await self.emit({"type": "error", "text": "The model's reply hit its length limit."})
                    break
                if not calls:
                    break
                for call in calls:
                    await self.emit({"type": "tool_call", "id": call.id, "name": call.name, "arguments": call.arguments})
                    async def on_progress(progress, total, message, _name=call.name):
                        # shown live, not logged: the tool result carries the outcome and the wall time
                        await self.queue.put({"type": "progress", "name": _name, "progress": progress,
                                              "total": total, "message": message})
                    outcome = await self.bridge.call(call.name, call.arguments, on_progress)
                    results.append(ToolResult(call.id, outcome.text, outcome.images, outcome.is_error))
                    await self._emit_result(call.id, call.name, outcome)
                self.provider.add_tool_results(results)
                calls = []
            else:
                await self.emit({"type": "error", "text": f"Stopped after {MAX_TOOL_TURNS} tool turns."})
        except Exception as e:  # report, keep the session usable
            why = f"{type(e).__name__}: {e}"
            await self.emit({"type": "error", "text": why})
        finally:
            try:
                self._close_calls(calls, results, why)
            finally:
                self.busy = False
                await self.emit({"type": "done"})

    def _close_calls(self, calls: list[ToolCall], results: list[ToolResult], why: str) -> None:
        """Answer every tool call of a reply the exchange stopped at: with its result where it has one, else
        with an error. A provider refuses a conversation that holds an unanswered call, on every later message."""
        if not calls:
            return
        answered = {r.call_id for r in results}
        missing = [ToolResult(c.id, f"No result: {why}.", is_error=True) for c in calls if c.id not in answered]
        self.provider.add_tool_results(results + missing)  # before the log, whose failure must not leave them open
        self._log({"type": "tool_calls_closed", "ids": [r.call_id for r in missing], "text": why})

    async def _emit_result(self, call_id: str | None, name: str, outcome: ToolOutcome) -> None:
        """The events of one tool result: the result itself, and the run or the route search it made."""
        data = outcome.data()
        run_id = data.get("run_id") if isinstance(data, dict) else None
        await self.emit({"type": "tool_result", "id": call_id, "name": name, "is_error": outcome.is_error,
                         "summary": _summarize(name, data, outcome), "images": [d for _, d in outcome.images],
                         "run_id": run_id})
        if name == "run_analysis" and run_id:
            self.runs.append(run_id)
            await self.emit({"type": "run", "run_id": run_id, "status": data.get("status")})
        if name == "plan_route" and run_id and data.get("finalists"):
            await self.emit({"type": "route", "run_id": run_id})


def _summarize(name: str, data, outcome) -> str:
    """One line for the chat's tool log; the full result is in the session log."""
    if outcome.is_error:
        return outcome.text[:300]
    if not isinstance(data, dict):
        return (outcome.text or ("image" if outcome.images else ""))[:200]
    if name == "run_analysis":
        return f"{data.get('run_id')}: {data.get('status')} in {data.get('wall_time_s')} s"
    if name == "create_procedure":
        s = data.get("track_summary") or {}
        return f"exit {data.get('exit_status')}; {s.get('duration_s', '?')} s, {s.get('ground_distance_km', '?')} km"
    if name == "plan_route":
        f = (data.get("finalists") or [{}])[0]
        ch = (f.get("change_from_baseline") or {})
        if not f:
            return f"{data.get('run_id')}: exit {data.get('exit_status')}, no finalists"
        return (f"{data.get('run_id')}: {len(data.get('finalists'))} finalists in {data.get('wall_s')} s; route 1 "
                f"{ch.get('energy_mean_db', float('nan')):+.1f} dB, {ch.get('time_s', float('nan')):+.0f} s against the baseline")
    keys = list(data)[:6]
    return "returned " + ", ".join(keys)
