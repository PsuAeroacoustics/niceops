"""A session that runs the conversation through the local Claude Code CLI instead of the API.

Claude Code runs its own agent loop and connects to its own copy of the NICEOPS server (same runs
directory and knowledge tier as the UI's), so the map and the run list see its runs as usual. Usage
is charged to whatever the CLI is signed in with, which is a Claude subscription unless
ANTHROPIC_API_KEY is set; this module removes that variable from the CLI's environment so that the
subscription is used.

Each message is one `claude -p` call; the first fixes the session id and later ones resume it.
The CLI's stream is translated into the UI's events (text, thinking, tool calls, tool results with
figures, runs, route searches) and logged like any other session.
"""

from __future__ import annotations

import asyncio
import contextlib
import json
import os
import sys
import uuid
from pathlib import Path

from niceops_mcp import config

from .agent import UI_PREAMBLE, AgentSession
from .providers import DEFAULT_EFFORT, DEFAULT_MODEL
from .bridge import NiceopsBridge, ToolOutcome

PREFIX = "mcp__niceops__"
STOP_GRACE_S = 5.0  # what the CLI gets to end by itself, its copy of the server with it, before it is killed


class _Label:
    name = "claude-code"

    def __init__(self, model: str | None):
        self.model = model


class ClaudeCodeSession(AgentSession):
    def __init__(self, bridge: NiceopsBridge, log_dir: Path, knowledge: str, model: str | None = None):
        model = model or os.environ.get("NICEOPS_UI_MODEL") or DEFAULT_MODEL
        self.effort = os.environ.get("NICEOPS_UI_EFFORT") or DEFAULT_EFFORT
        super().__init__(_Label(model), bridge, log_dir)
        self.model = model
        self.cc_session = str(uuid.uuid4())
        self.started = False
        self.workdir = log_dir / "claude-code" / self.id  # empty: the CLI sees no files, only the server
        self.workdir.mkdir(parents=True, exist_ok=True)
        server_env = {"NICEOPS_MCP_KNOWLEDGE": knowledge, "NICEOPS_MCP_REPO": str(config.REPO),
                      "NICEOPS_MCP_RUNS": str(config.RUNS)}
        mcp = {"mcpServers": {"niceops": {"command": sys.executable, "args": ["-m", "niceops_mcp.server"],
                                          "env": server_env}}}
        self.mcp_config = self.workdir.parent / f"{self.id}.mcp.json"
        self.mcp_config.write_text(json.dumps(mcp, indent=1))

    def _command(self, content: str) -> list[str]:
        cmd = ["claude", "-p", content, "--model", self.model, "--effort", self.effort,
               "--mcp-config", str(self.mcp_config), "--strict-mcp-config",
               "--tools", "", "--allowedTools", "mcp__niceops", "--setting-sources", "",
               "--append-system-prompt", UI_PREAMBLE,
               "--output-format", "stream-json", "--verbose"]
        cmd += ["--resume", self.cc_session] if self.started else ["--session-id", self.cc_session]
        return cmd

    async def send(self, text: str) -> None:
        if self.busy:
            await self.emit({"type": "error", "text": "The assistant is still working on the last message."})
            return
        self.busy = True
        proc = None
        try:
            content = text
            if self.pending_notes:
                content = ("[Actions the planner took in the interface since your last turn: "
                           + " | ".join(self.pending_notes) + "]\n\n" + text)
                self.pending_notes = []
            await self.emit({"type": "user", "text": text, "sent_to_model": content})
            await self.emit({"type": "status", "text": "thinking"})
            env = {k: v for k, v in os.environ.items() if k not in ("ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN")}
            proc = await asyncio.create_subprocess_exec(
                *self._command(content), cwd=self.workdir, env=env, limit=64 * 1024 * 1024,
                stdout=asyncio.subprocess.PIPE, stderr=asyncio.subprocess.PIPE)
            self.started = True
            names: dict[str, str] = {}
            async for raw in proc.stdout:
                try:
                    ev = json.loads(raw)
                except json.JSONDecodeError:
                    continue
                await self._handle(ev, names)
            err = (await proc.stderr.read()).decode(errors="replace").strip()
            if await proc.wait() != 0:
                await self.emit({"type": "error", "text": f"Claude Code exited with status {proc.returncode}: {err[-500:]}"})
        except FileNotFoundError:
            await self.emit({"type": "error", "text": "The claude command was not found on PATH."})
        except Exception as e:  # report, keep the session usable
            await self.emit({"type": "error", "text": f"{type(e).__name__}: {e}"})
        finally:
            try:
                if proc is not None:
                    await self._stop(proc)
            finally:
                self.busy = False
                await self.emit({"type": "done"})

    @staticmethod
    async def _stop(proc: asyncio.subprocess.Process) -> None:
        """End and reap a CLI the exchange left running (cancelled, or its stream could not be read)."""
        if proc.returncode is not None:
            return
        try:
            with contextlib.suppress(ProcessLookupError):
                proc.terminate()
            with contextlib.suppress(asyncio.TimeoutError):
                await asyncio.wait_for(proc.wait(), STOP_GRACE_S)
        finally:
            if proc.returncode is None:
                with contextlib.suppress(ProcessLookupError):
                    proc.kill()
                await proc.wait()

    async def _handle(self, ev: dict, names: dict[str, str]) -> None:
        kind = ev.get("type")
        if kind == "assistant":
            for block in ev.get("message", {}).get("content", []):
                t = block.get("type")
                if t == "text" and block.get("text", "").strip():
                    await self.emit({"type": "assistant", "text": block["text"]})
                elif t == "thinking" and block.get("thinking", "").strip():
                    await self.emit({"type": "reasoning", "text": block["thinking"]})
                elif t == "tool_use":
                    name = block["name"].removeprefix(PREFIX)
                    names[block["id"]] = name
                    await self.emit({"type": "tool_call", "id": block["id"], "name": name,
                                     "arguments": block.get("input", {})})
        elif kind == "user":
            for block in ev.get("message", {}).get("content", []):
                if isinstance(block, dict) and block.get("type") == "tool_result":
                    await self._tool_result(block, names.get(block.get("tool_use_id"), "?"))
        elif kind == "result":
            self._log({"type": "claude_code_result", "is_error": ev.get("is_error"), "num_turns": ev.get("num_turns"),
                       "usage": ev.get("usage"), "cost_usd_equivalent": ev.get("total_cost_usd")})
            if ev.get("is_error"):
                await self.emit({"type": "error", "text": str(ev.get("result") or ev.get("subtype"))})

    async def _tool_result(self, block: dict, name: str) -> None:
        content = block.get("content")
        texts, images = [], []
        if isinstance(content, str):
            texts.append(content)
        for part in content if isinstance(content, list) else []:
            if part.get("type") == "text":
                texts.append(part.get("text", ""))
            elif part.get("type") == "image":
                src = part.get("source", {})
                images.append((src.get("media_type", "image/png"), src.get("data", "")))
        await self._emit_result(block.get("tool_use_id"), name,
                                ToolOutcome("\n".join(texts), images, bool(block.get("is_error"))))
