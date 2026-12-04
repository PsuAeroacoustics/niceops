#!/usr/bin/env python3
"""Make a tier-blind copy of a batch for grading, and unblind the grades afterward.

    blind.py pack   results/<batch> OUT   # OUT/<code>/{case.txt, answer.md, tool_calls.json, runs/...}; key.json kept beside the batch
    blind.py unpack results/<batch> GRADES.json   # writes results/<batch>/grades.json with case and tier restored

The copy hides the knowledge tier: sessions are renamed to random codes, knowledge-reading tool calls
(list_knowledge, read_knowledge, search_knowledge) are removed from the tool log, and the transcript is
not copied. Answers may still show what a session read; the grader is asked not to guess the tier.
Only run records and small output files (< 2 MB) are copied.
"""

import json
import random
import shutil
import sys
from pathlib import Path

KNOWLEDGE_TOOLS = {"list_knowledge", "read_knowledge", "search_knowledge"}


def pack(batch: Path, out: Path):
    sessions = sorted(p for p in batch.iterdir() if p.is_dir() and "__" in p.name and not p.name.startswith("_")
                      and (p / "meta.json").exists())
    rng = random.Random(20261204)
    codes = rng.sample(range(1000, 10000), len(sessions))
    key = {}
    out.mkdir(parents=True, exist_ok=True)
    for s, n in zip(sessions, codes):
        code = f"S{n}"
        case, tier = s.name.split("__")
        key[code] = {"case": case, "tier": tier}
        d = out / code
        d.mkdir()
        (d / "case.txt").write_text(case + "\n")
        shutil.copy(s / "answer.md", d / "answer.md")
        calls = [c for c in json.loads((s / "tool_calls.json").read_text()) if c["tool"] not in KNOWLEDGE_TOOLS]
        (d / "tool_calls.json").write_text(json.dumps(calls, indent=1))
        for run in sorted((s / "runs").glob("*/run.json")):
            rd = d / "runs" / run.parent.name
            rd.mkdir(parents=True)
            for f in run.parent.iterdir():
                if f.is_file() and f.stat().st_size < 2_000_000:
                    shutil.copy(f, rd / f.name)
        procs = s / "runs" / "procedures"
        if procs.exists():
            shutil.copytree(procs, d / "runs" / "procedures", ignore=lambda _d, names: [x for x in names if x.endswith(".csv")])
        # Run records, logs and answers name the session's directory, whose suffix is the tier: replace it
        # (batch 2's first pack missed this; its graders saw the paths).
        for f in d.rglob("*"):
            if f.is_file() and f.suffix in (".json", ".md", ".txt", ".log", ".csv"):
                try:
                    text = f.read_text()
                except UnicodeDecodeError:
                    continue
                if s.name in text or str(s) in text:
                    f.write_text(text.replace(str(s), f"<session {code}>").replace(s.name, code))
    (batch / "blind_key.json").write_text(json.dumps(key, indent=1))
    print(f"{len(sessions)} sessions -> {out}; key in {batch / 'blind_key.json'}")


def unpack(batch: Path, grades_path: Path):
    key = json.loads((batch / "blind_key.json").read_text())
    grades = json.loads(Path(grades_path).read_text())
    for g in grades:
        g.update(key[g["code"]])
    (batch / "grades.json").write_text(json.dumps(grades, indent=1))
    print(f"{len(grades)} grades unblinded -> {batch / 'grades.json'}")


if __name__ == "__main__":
    {"pack": pack, "unpack": unpack}[sys.argv[1]](Path(sys.argv[2]), Path(sys.argv[3]))
