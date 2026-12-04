"""Technical documents served to the agent, by tier:

docs      the repository's own documentation (README, MANUAL, THEORY, FIDELITY, HISTORY)
guidance  + mcp/knowledge/*.md: provisional analyst guidance drafted from the documentation and code
expert    + mcp/knowledge/expert/*.md: guidance elicited from a NICEOPS developer

Documents are split at their Markdown headings. There is no index beyond that and no embedding:
the agent reads outlines and sections, and searches by text.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from . import config

DOCS = {
    "README": config.REPO / "README.md",
    "MANUAL": config.REPO / "docs" / "MANUAL.md",
    "THEORY": config.REPO / "docs" / "THEORY.md",
    "FIDELITY": config.REPO / "docs" / "FIDELITY.md",
    "HISTORY": config.REPO / "docs" / "HISTORY.md",
}
DOC_PURPOSE = {
    "README": "what NICEOPS is, building, a first run, the units trap",
    "MANUAL": "how to use every option and input: what it does, when to use it, its limits, cost and refusals",
    "THEORY": "the models as equations, with references; section 11 lists what is not modeled",
    "FIDELITY": "every measured and validation result, and the known limitations",
    "HISTORY": "the D original, the port, and every change that moved results",
}


def available() -> dict[str, Path]:
    docs: dict[str, Path] = {}
    if config.TIER >= 1:
        docs.update(DOCS)
    if config.TIER >= 2:
        for p in sorted(config.KNOWLEDGE_DIR.glob("*.md")):
            docs[f"guide/{p.stem}"] = p
    if config.TIER >= 3:
        for p in sorted((config.KNOWLEDGE_DIR / "expert").glob("*.md")):
            docs[f"expert/{p.stem}"] = p
    return docs


@dataclass
class Section:
    level: int
    title: str
    start: int  # line index of the heading
    end: int    # exclusive


_HEADING = re.compile(r"^(#{1,6})\s+(.*?)\s*#*\s*$")


def sections(path: Path) -> tuple[list[str], list[Section]]:
    lines = path.read_text().splitlines()
    heads, fence = [], False
    for i, line in enumerate(lines):
        if line.startswith("```"):
            fence = not fence
        if fence:
            continue
        m = _HEADING.match(line)
        if m:
            heads.append((i, len(m.group(1)), m.group(2)))
    out = []
    for k, (i, lvl, title) in enumerate(heads):
        end = next((j for j, l2, _ in heads[k + 1:] if l2 <= lvl), len(lines))
        out.append(Section(lvl, title, i, end))
    return lines, out


def _first_sentence(path: Path) -> str:
    text = path.read_text()
    body = [l for l in text.splitlines() if l.strip() and not l.startswith("#") and not l.startswith(">")]
    return (body[0][:200] if body else "")


def list_knowledge(doc: str | None = None, depth: int = 2) -> dict:
    docs = available()
    if doc is None:
        return {"documents": [{"doc": name, "purpose": DOC_PURPOSE.get(name, _first_sentence(p)),
                               "lines": len(p.read_text().splitlines()),
                               "outline": [s.title for s in sections(p)[1] if s.level <= 2]}
                              for name, p in docs.items()],
                "how": "read_knowledge(doc, section) reads a section by its heading; search_knowledge finds text"}
    if doc not in docs:
        raise KeyError(f"No document {doc!r}; there are {sorted(docs)}")
    lines, secs = sections(docs[doc])
    return {"doc": doc, "outline": [("  " * (s.level - 1)) + f"{s.title}  ({s.end - s.start} lines)"
                                    for s in secs if s.level <= depth + 1]}


def read_knowledge(doc: str, section: str | None = None, offset: int = 0, max_chars: int = 24000) -> dict:
    docs = available()
    if doc not in docs:
        raise KeyError(f"No document {doc!r}; there are {sorted(docs)}")
    lines, secs = sections(docs[doc])
    if section:
        key = _norm(section)
        match = next((s for s in secs if _norm(s.title) == key), None) or \
            next((s for s in secs if key in _norm(s.title)), None)
        if match is None:
            raise KeyError(f"No section matching {section!r} in {doc}; list_knowledge(doc={doc!r}) gives its outline")
        text = "\n".join(lines[match.start:match.end])
        title = match.title
    else:
        text, title = "\n".join(lines), doc
    chunk = text[offset:offset + max_chars]
    more = offset + max_chars < len(text)
    return {"doc": doc, "section": title, "text": chunk, "offset": offset, "total_chars": len(text),
            "next_offset": offset + max_chars if more else None}


def search_knowledge(query: str, doc: str | None = None, max_results: int = 25) -> dict:
    docs = available()
    targets = {doc: docs[doc]} if doc else docs
    try:
        pattern = re.compile(query, re.IGNORECASE)
    except re.error:
        pattern = re.compile(re.escape(query), re.IGNORECASE)
    hits = []
    for name, path in targets.items():
        lines, secs = sections(path)
        for i, line in enumerate(lines):
            if pattern.search(line):
                sec = next((s for s in reversed(secs) if s.start <= i < s.end), None)
                hits.append({"doc": name, "section": sec.title if sec else "", "line": i + 1,
                             "text": line.strip()[:300]})
                if len(hits) >= max_results:
                    return {"query": query, "results": hits, "truncated": True}
    return {"query": query, "results": hits, "truncated": False}


def _norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()
