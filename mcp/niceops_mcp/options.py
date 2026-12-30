"""The niceops option list, parsed from `niceops --help` (the CLI11 definitions are the source)."""

from __future__ import annotations

import functools
import re
import subprocess

from . import config

# A flag with a negation prints its default beside it: --qsam,--no-qsam{false}.
_OPT = re.compile(r"^  (?:(-\w),)?(--[\w-]+(?:\{[^}]*\})?(?:,--[\w-]+(?:\{[^}]*\})?)*)(?:\s+(.*))?$")

_TYPE = re.compile(r"(?:TEXT|FLOAT|UINT|INT)\b")  # CLI11's names; a flag has none


@functools.lru_cache(maxsize=4)
def _parse(program: str = "niceops") -> list[dict]:
    text = subprocess.run([str(config.niceops_binary(program)), "--help"], capture_output=True, text=True).stdout
    entries: list[dict] = []
    for line in text.splitlines():
        m = _OPT.match(line)
        if m:
            names = re.sub(r"\{[^}]*\}", "", m.group(2)).split(",")
            rest = (m.group(3) or "").strip()
            # "TYPE  description" or just a description
            parts = re.split(r"\s{2,}", rest, maxsplit=1)
            if not _TYPE.match(rest):
                typ, desc = "", rest
            elif len(parts) == 2:
                typ, desc = parts
            else:
                typ, desc = rest, ""
            entries.append({"name": names[0].lstrip("-"), "aliases": [m.group(1)] if m.group(1) else [],
                            "negation": [n.lstrip("-") for n in names[1:]], "type": typ, "description": desc})
        elif entries and line.startswith("    ") and line.strip():
            entries[-1]["description"] = (entries[-1]["description"] + " " + line.strip()).strip()
    return entries


def find(name: str, program: str = "niceops") -> dict | None:
    """The option with this long name (or --no- form), exactly as the program matches it, or None."""
    return next((e for e in _parse(program) if name == e["name"] or name in e["negation"]), None)


def list_options(search: str | None = None, names: list[str] | None = None) -> dict:
    entries = _parse()
    if names:
        wanted = {n.lstrip("-") for n in names}
        return {"options": [e for e in entries if e["name"] in wanted or set(e["aliases"]) & {f"-{w}" for w in wanted}]}
    if search:
        pat = re.compile(re.escape(search), re.IGNORECASE)
        return {"options": [e for e in entries if pat.search(e["name"]) or pat.search(e["description"])]}
    return {"options": [{"name": e["name"], "type": e["type"],
                         "summary": re.split(r"(?<=[.;:])\s", e["description"], maxsplit=1)[0][:140]} for e in entries],
            "how": "list_options(names=[...]) gives the full text; list_options(search='wind') finds options by text"}
