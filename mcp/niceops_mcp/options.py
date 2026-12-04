"""The niceops option list, parsed from `niceops --help` (the CLI11 definitions are the source)."""

from __future__ import annotations

import functools
import re
import subprocess

from . import config

_OPT = re.compile(r"^  (?:(-\w),)?(--[\w-]+(?:,--[\w-]+)*)(?:\s+(.*))?$")


@functools.lru_cache(maxsize=1)
def _parse() -> list[dict]:
    text = subprocess.run([str(config.niceops_binary()), "--help"], capture_output=True, text=True).stdout
    entries: list[dict] = []
    for line in text.splitlines():
        m = _OPT.match(line)
        if m:
            names = m.group(2).split(",")
            rest = (m.group(3) or "").strip()
            # "TYPE  description" or just a description
            parts = re.split(r"\s{2,}", rest, maxsplit=1)
            if len(parts) == 2 and (parts[0].isupper() or parts[0].startswith(("TEXT", "FLOAT", "UINT", "INT"))
                                    or "{" in parts[0] or parts[0].startswith("[")):
                typ, desc = parts
            elif rest and (rest.split()[0].isupper() or "{" in rest.split()[0] or rest.split()[0].startswith(("TEXT", "FLOAT", "UINT", "INT"))):
                typ, desc = rest, ""
            else:
                typ, desc = "", rest
            entries.append({"name": names[0].lstrip("-"), "aliases": [m.group(1)] if m.group(1) else [],
                            "negation": [n.lstrip("-") for n in names[1:]], "type": typ, "description": desc})
        elif entries and line.startswith("    ") and line.strip():
            entries[-1]["description"] = (entries[-1]["description"] + " " + line.strip()).strip()
    return entries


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
