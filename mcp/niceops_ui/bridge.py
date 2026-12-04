"""One MCP client connection to the NICEOPS server, shared by the agent loop and the UI's own actions.

Everything the UI does to NICEOPS goes through the server's tools, as the agent's calls do, so the
two act on the same runs with the same validation.
"""

from __future__ import annotations

import json
import os
import sys
from contextlib import AsyncExitStack
from dataclasses import dataclass, field

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


@dataclass
class ToolSpec:
    """A tool as every provider needs it: a name, a description and a JSON schema."""
    name: str
    description: str
    input_schema: dict


@dataclass
class ToolOutcome:
    text: str
    images: list[tuple[str, str]] = field(default_factory=list)  # (mime type, base64 data)
    is_error: bool = False

    def data(self):
        """The result as JSON, where it is JSON (most tools return a dict)."""
        try:
            return json.loads(self.text)
        except (json.JSONDecodeError, TypeError):
            return None


class NiceopsBridge:
    def __init__(self, knowledge: str = "expert", runs_dir: str | None = None):
        env = {**os.environ, "NICEOPS_MCP_KNOWLEDGE": knowledge}
        if runs_dir:
            env["NICEOPS_MCP_RUNS"] = runs_dir
        self.params = StdioServerParameters(command=sys.executable, args=["-m", "niceops_mcp.server"], env=env)
        self._stack = AsyncExitStack()
        self.session: ClientSession | None = None
        self.instructions = ""
        self.tools: list[ToolSpec] = []

    async def __aenter__(self):
        read, write = await self._stack.enter_async_context(stdio_client(self.params))
        self.session = await self._stack.enter_async_context(ClientSession(read, write))
        init = await self.session.initialize()
        self.instructions = init.instructions or ""
        listed = await self.session.list_tools()
        self.tools = [ToolSpec(t.name, t.description or "", t.input_schema) for t in listed.tools]
        return self

    async def __aexit__(self, *exc):
        await self._stack.aclose()

    async def call(self, name: str, arguments: dict, on_progress=None) -> ToolOutcome:
        """on_progress, an async (progress, total, message) callable, receives the server's progress
        notifications (run_analysis and sensitivity send them while niceops runs)."""
        result = await self.session.call_tool(name, arguments, progress_callback=on_progress)
        texts, images = [], []
        for block in result.content:
            if block.type == "text":
                texts.append(block.text)
            elif block.type == "image":
                images.append((block.mime_type, block.data))
        return ToolOutcome("\n".join(texts), images, bool(result.is_error))
