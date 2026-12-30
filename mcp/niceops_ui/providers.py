"""LLM providers behind one small interface, so the agent loop does not depend on any vendor.

A provider owns its conversation in its own wire format (an Anthropic conversation must be
appended to unchanged, thinking blocks included) and exposes neutral turns:

    provider.add_user(text)
    turn = await provider.complete(system, tools)        # -> Turn
    provider.add_tool_results([ToolResult, ...])

Every tool call of a turn gets exactly one result, an error where the call did not run (the agent
loop sees to it, also when an exchange is cut short).

Adding a provider means implementing those three methods. Two ship here: Anthropic (the Messages
API through the official SDK) and Scripted (canned turns, for tests and demos without a model).
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field

from .bridge import ToolSpec

# The planner's model.  The judgment that must be right (route search, flight limits, scoring) is
# deterministic code behind the tools; the model chooses tools, reads their results and explains them
# to a planner, which Sonnet does well at a fraction of Opus's cost.  Opus (NICEOPS_UI_MODEL=
# claude-opus-5-5) for sessions that review or critique results; the evals keep their own model.
DEFAULT_MODEL = "claude-sonnet-5-5"
DEFAULT_EFFORT = "medium"


@dataclass
class ToolCall:
    id: str
    name: str
    arguments: dict


@dataclass
class Turn:
    text: str                                        # what the model said to the user
    tool_calls: list[ToolCall] = field(default_factory=list)
    reasoning: str = ""                              # a reasoning summary, where the provider gives one
    stop: str = "end"                                # end | tools | max_tokens | refusal | paused
    detail: str = ""                                 # e.g. a refusal's category
    usage: dict = field(default_factory=dict)


@dataclass
class ToolResult:
    call_id: str
    text: str
    images: list[tuple[str, str]] = field(default_factory=list)
    is_error: bool = False


class Provider:
    name = "base"

    def add_user(self, text: str) -> None:
        raise NotImplementedError

    async def complete(self, system: str, tools: list[ToolSpec]) -> Turn:
        raise NotImplementedError

    def add_tool_results(self, results: list[ToolResult]) -> None:
        raise NotImplementedError


class AnthropicProvider(Provider):
    """Claude through the Messages API (manual tool loop over our own tools).

    Defaults: Claude Sonnet 5.5 at medium effort (DEFAULT_MODEL, DEFAULT_EFFORT) with adaptive thinking, summaries of the reasoning
    returned for the UI to show, top-level prompt caching, and server-side refusal fallbacks
    ("default" routing), so a declined request is re-run on Anthropic's recommended fallback model
    inside the same call. Credentials come from the environment (ANTHROPIC_API_KEY, or an
    `ant auth login` profile).
    """

    name = "anthropic"
    FALLBACK_BETA = "server-side-fallback-2026-07-01"

    def __init__(self, model: str | None = None, effort: str | None = None, max_tokens: int = 16000):
        import anthropic

        self.client = anthropic.AsyncAnthropic()
        self.model = model or os.environ.get("NICEOPS_UI_MODEL", DEFAULT_MODEL)
        self.effort = effort or os.environ.get("NICEOPS_UI_EFFORT", DEFAULT_EFFORT)
        self.max_tokens = max_tokens
        self.messages: list[dict] = []

    def add_user(self, text: str) -> None:
        self.messages.append({"role": "user", "content": text})

    async def complete(self, system: str, tools: list[ToolSpec]) -> Turn:
        response = await self.client.beta.messages.create(
            model=self.model,
            max_tokens=self.max_tokens,
            system=system,
            tools=[{"name": t.name, "description": t.description, "input_schema": t.input_schema} for t in tools],
            messages=self.messages,
            thinking={"type": "adaptive", "display": "summarized"},
            output_config={"effort": self.effort},
            cache_control={"type": "ephemeral"},
            betas=[self.FALLBACK_BETA],
            fallbacks="default",
        )
        text, reasoning, calls = [], [], []
        for block in response.content:
            if block.type == "text":
                text.append(block.text)
            elif block.type == "thinking" and getattr(block, "thinking", ""):
                reasoning.append(block.thinking)
            elif block.type == "tool_use":
                calls.append(ToolCall(block.id, block.name, dict(block.input)))
        stop = {"end_turn": "end", "tool_use": "tools", "max_tokens": "max_tokens",
                "refusal": "refusal", "pause_turn": "paused"}.get(response.stop_reason, response.stop_reason or "end")
        detail = ""
        if response.stop_reason == "refusal" and getattr(response, "stop_details", None):
            detail = f"{response.stop_details.category}: {response.stop_details.explanation}"
        usage = {"input_tokens": response.usage.input_tokens, "output_tokens": response.usage.output_tokens,
                 "cache_read_input_tokens": getattr(response.usage, "cache_read_input_tokens", None),
                 "model": response.model}
        # Append the whole response unchanged: thinking blocks must be passed back as they came. Last, so that
        # the caller holds every call the conversation does; a refusal before any output has no content, and
        # the API takes no empty message.
        if response.content:
            self.messages.append({"role": "assistant", "content": response.content})
        return Turn("\n".join(text), calls, "\n".join(reasoning), stop, detail, usage)

    def add_tool_results(self, results: list[ToolResult]) -> None:
        blocks = []
        for r in results:
            content: list[dict] = [{"type": "text", "text": r.text or "(no output)"}]
            for mime, data in r.images:
                content.append({"type": "image", "source": {"type": "base64", "media_type": mime, "data": data}})
            blocks.append({"type": "tool_result", "tool_use_id": r.call_id, "content": content, "is_error": r.is_error})
        # All results of one turn go back in a single user message.
        self.messages.append({"role": "user", "content": blocks})


class ScriptedProvider(Provider):
    """Replays canned turns: for tests, and for showing the UI without a model.

    Each script entry is either {"say": text} (ends the exchange) or {"call": name, "args": {...}},
    one tool call per turn, so a call can use the previous call's result. Arguments may name earlier
    results as "$run_id" (the run_id of the last run_analysis result).
    """

    name = "scripted"

    def __init__(self, script: list[dict]):
        self.script = list(script)
        self.last: dict = {}
        self.seen_user: list[str] = []
        self._n = 0

    def add_user(self, text: str) -> None:
        self.seen_user.append(text)

    async def complete(self, system: str, tools: list[ToolSpec]) -> Turn:
        calls = []
        if self.script and "call" in self.script[0]:
            entry = self.script.pop(0)
            args = {k: (self.last.get("run_id") if v == "$run_id" else v) for k, v in entry.get("args", {}).items()}
            self._n += 1
            calls.append(ToolCall(f"call_{self._n}", entry["call"], args))
        if calls:
            return Turn("", calls, stop="tools")
        say = self.script.pop(0)["say"] if self.script else "(script finished)"
        return Turn(say, stop="end")

    def add_tool_results(self, results: list[ToolResult]) -> None:
        import json
        for r in results:
            try:
                data = json.loads(r.text)
                if isinstance(data, dict) and "run_id" in data:
                    self.last = data
            except (json.JSONDecodeError, TypeError):
                pass


def make_provider(kind: str | None = None, **kwargs) -> Provider:
    kind = kind or os.environ.get("NICEOPS_UI_PROVIDER", "anthropic")
    if kind == "anthropic":
        return AnthropicProvider(**kwargs)
    raise ValueError(f"unknown provider {kind!r}; implement Provider in niceops_ui/providers.py to add one")
