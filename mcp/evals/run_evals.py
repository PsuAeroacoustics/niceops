#!/usr/bin/env python3
"""Run the evaluation cases headless with Claude Code, one session per case and knowledge tier.

Each session runs in its own empty directory (so no CLAUDE.md, memory or project settings reach
it), with Claude Code's built-in tools off and only the NICEOPS MCP server attached, at the tier
given. Everything is saved under evals/results/<batch>/<case>__<tier>/:

  transcript.jsonl   the stream-json transcript (every message, tool call and result)
  answer.md          the final answer
  tool_calls.json    the tool calls in order, with their arguments
  meta.json          the command, model, tier, timing, cost and exit status
  runs/              the NICEOPS runs and procedures the session made

Usage:
  run_evals.py --tiers tools expert --cases a1 b1 --model claude-opus-5-5 [--jobs 2] [--batch NAME]
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MCP_DIR = HERE.parent
REPO = MCP_DIR.parent
TIERS = ("tools", "docs", "guidance", "expert")

# Said to every session at every tier: the protocol, not knowledge about NICEOPS.
SESSION_NOTE = (
    "This is a single-turn session: the user cannot answer questions before you finish. Where you "
    "need information the user has not given, say what you need and what you assumed instead. "
    "Your only tools are those of the niceops MCP server."
)


def prompt_of(case: Path) -> str:
    text = case.read_text()
    m = re.search(r"^## Prompt\s*\n(.*?)(?=^## |\Z)", text, re.S | re.M)
    if not m:
        raise SystemExit(f"{case} has no '## Prompt' section")
    return m.group(1).strip()


def stop_jobs(runs: Path) -> int:
    """Stop the background jobs a session left running, which outlive it by design: they would take the next
    session's threads. How many there were."""
    stopped = 0
    for path in runs.glob("jobs/*/job.json"):
        if (path.parent / "result.json").exists():
            continue
        try:
            pid = json.loads(path.read_text())["pid"]
            # -ww: Linux's ps cuts a line at 80 columns, before the job's folder.
            running = subprocess.run(["ps", "-ww", "-o", "command=", "-p", str(pid)], capture_output=True, text=True).stdout
            if str(path.parent) in running:  # still that job, not another program with its number
                os.killpg(pid, signal.SIGTERM)
                stopped += 1
        except (OSError, KeyError, json.JSONDecodeError):
            pass  # ended meanwhile
    return stopped


def run_one(case: Path, tier: str, model: str, batch_dir: Path, threads: int, timeout_s: int, frozen: bool) -> dict:
    out = batch_dir / f"{case.stem}__{tier}"
    work = out / "workdir"
    work.mkdir(parents=True, exist_ok=True)
    config = {"mcpServers": {"niceops": {
        "command": str(MCP_DIR / ".venv" / "bin" / "python"),
        "args": ["-m", "niceops_mcp.server"],
        "env": {"NICEOPS_MCP_REPO": str(REPO), "NICEOPS_MCP_RUNS": str(out / "runs"),
                "NICEOPS_MCP_KNOWLEDGE": tier, "NICEOPS_MCP_THREADS": str(threads),
                **({"PYTHONPATH": str(batch_dir / "code"), "NICEOPS_MCP_KNOWLEDGE_DIR": str(batch_dir / "knowledge_snapshot")} if frozen else {})},
    }}}
    cfg = out / "mcp.json"
    cfg.write_text(json.dumps(config, indent=2))
    prompt = prompt_of(case)
    cmd = ["claude", "-p", prompt, "--model", model, "--mcp-config", str(cfg), "--strict-mcp-config",
           "--tools", "", "--allowedTools", "mcp__niceops", "--setting-sources", "",
           "--append-system-prompt", SESSION_NOTE,
           "--output-format", "stream-json", "--verbose", "--no-session-persistence"]
    t0 = time.time()
    try:
        proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=timeout_s)
        status, stdout, stderr = proc.returncode, proc.stdout, proc.stderr
    except subprocess.TimeoutExpired as e:
        status, stdout, stderr = "timeout", (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or ""), ""
    stopped = stop_jobs(out / "runs")
    (out / "transcript.jsonl").write_text(stdout)
    if stderr:
        (out / "stderr.txt").write_text(stderr)
    calls, answer, result = [], "", {}
    for line in stdout.splitlines():
        try:
            ev = json.loads(line)
        except json.JSONDecodeError:
            continue
        if ev.get("type") == "assistant":
            for block in ev.get("message", {}).get("content", []):
                if block.get("type") == "tool_use":
                    calls.append({"tool": block["name"].removeprefix("mcp__niceops__"), "input": block.get("input")})
        elif ev.get("type") == "result":
            result = ev
            answer = ev.get("result", "") or ""
    (out / "answer.md").write_text(answer)
    (out / "tool_calls.json").write_text(json.dumps(calls, indent=1))
    meta = {"case": case.stem, "tier": tier, "model": model, "exit_status": status,
            "wall_time_s": round(time.time() - t0, 1), "tool_calls": len(calls),
            "jobs_stopped": stopped, "num_turns": result.get("num_turns"), "cost_usd": result.get("total_cost_usd"),
            "is_error": result.get("is_error"), "prompt": prompt, "command": cmd[:1] + ["-p", "<prompt>"] + cmd[3:]}
    (out / "meta.json").write_text(json.dumps(meta, indent=1))
    return meta


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="*", help="case file stems or prefixes (default: all)")
    ap.add_argument("--cases-dir", default="cases", help="directory of case files, relative to evals/ (e.g. cases_batch2)")
    ap.add_argument("--tiers", nargs="*", default=list(TIERS), choices=TIERS)
    ap.add_argument("--model", default="claude-opus-5-5")
    ap.add_argument("--jobs", type=int, default=2, help="sessions at once (each run uses --threads)")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--timeout", type=int, default=2400, help="seconds per session")
    ap.add_argument("--batch", default=time.strftime("%Y%m%d-%H%M%S"))
    ap.add_argument("--resume", action="store_true", help="skip sessions that already finished in this batch")
    ap.add_argument("--freeze", action="store_true", help="serve a snapshot of the server code and knowledge, copied into the batch, so later edits do not reach running sessions")
    args = ap.parse_args()
    cases = sorted(p for p in (HERE / args.cases_dir).glob("*.md") if p.name != "README.md")
    if args.cases:
        cases = [c for c in cases if any(c.stem == k or c.stem.startswith(k) for k in args.cases)]
    if not cases:
        raise SystemExit("no cases matched")
    batch_dir = HERE / "results" / args.batch
    batch_dir.mkdir(parents=True, exist_ok=True)
    # What the knowledge tiers held when the batch started: the documents change between batches.
    import hashlib
    files = sorted((MCP_DIR / "knowledge").rglob("*.md")) + sorted((MCP_DIR / "niceops_mcp").glob("*.py"))
    (batch_dir / f"versions-{time.strftime('%Y%m%d-%H%M%S')}.json").write_text(json.dumps({
        "niceops": subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip(),
        "files_sha256": {str(p.relative_to(MCP_DIR)): hashlib.sha256(p.read_bytes()).hexdigest()[:16] for p in files},
        "model": args.model, "tiers": args.tiers, "started": time.strftime("%Y-%m-%dT%H:%M:%S")}, indent=1))
    if args.freeze and not (batch_dir / "code" / "niceops_mcp").exists():
        import shutil
        shutil.copytree(MCP_DIR / "niceops_mcp", batch_dir / "code" / "niceops_mcp", ignore=shutil.ignore_patterns("__pycache__"))
        shutil.copytree(MCP_DIR / "knowledge", batch_dir / "knowledge_snapshot")
    jobs = [(c, t) for t in args.tiers for c in cases
            if not (args.resume and (batch_dir / f"{c.stem}__{t}" / "meta.json").exists())]
    print(f"{len(jobs)} sessions -> {batch_dir}", file=sys.stderr)
    with cf.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futs = {pool.submit(run_one, c, t, args.model, batch_dir, args.threads, args.timeout, args.freeze): (c, t) for c, t in jobs}
        for f in cf.as_completed(futs):
            m = f.result()
            print(f"{m['case']:28s} {m['tier']:9s} exit={m['exit_status']} calls={m['tool_calls']:3d} "
                  f"time={m['wall_time_s']:6.0f}s cost=${m['cost_usd'] or 0:.2f}", file=sys.stderr)
    summary = [json.loads(p.read_text()) for p in sorted(batch_dir.glob("*/meta.json"))]
    (batch_dir / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
