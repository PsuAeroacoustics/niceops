"""Paths and settings of the NICEOPS MCP server, from the environment.

NICEOPS_MCP_REPO       the NICEOPS checkout (default: the parent of mcp/)
NICEOPS_MCP_BUILD      the build directory holding niceops and niceops_procedure (default REPO/build)
NICEOPS_MCP_RUNS       where runs and procedures are written (default REPO/mcp_runs)
NICEOPS_MCP_KNOWLEDGE  tools | docs | guidance | expert (default expert): which knowledge is served
NICEOPS_MCP_THREADS    worker threads a run may use at most (default 8)
NICEOPS_MCP_TIMEOUT    seconds a run may take before it is stopped (default 600)
NICEOPS_MCP_JOB_TIMEOUT the same for a background job: searches, sensitivity studies and long runs (default 4 h)
NICEOPS_MCP_JOB_WAIT   seconds a call waits for its job before it answers that it is running (default 45)
NICEOPS_MCP_KNOWLEDGE_DIR the guidance documents served (default REPO/mcp/knowledge)
NICEOPS_MCP_DATA_ROOTS extra directories, separated by os.pathsep, whose files runs may read
"""

from __future__ import annotations

import os
from pathlib import Path

REPO = Path(os.environ.get("NICEOPS_MCP_REPO", Path(__file__).resolve().parents[2])).resolve()
BUILD = Path(os.environ.get("NICEOPS_MCP_BUILD", REPO / "build")).resolve()
RUNS = Path(os.environ.get("NICEOPS_MCP_RUNS", REPO / "mcp_runs")).resolve()
MCP_DIR = REPO / "mcp"
# The knowledge documents served (a snapshot can be served instead, for a reproducible batch).
KNOWLEDGE_DIR = Path(os.environ.get("NICEOPS_MCP_KNOWLEDGE_DIR", MCP_DIR / "knowledge")).resolve()

TIERS = ("tools", "docs", "guidance", "expert")
KNOWLEDGE = os.environ.get("NICEOPS_MCP_KNOWLEDGE", "expert").strip().lower()
if KNOWLEDGE not in TIERS:
    raise SystemExit(f"NICEOPS_MCP_KNOWLEDGE must be one of {', '.join(TIERS)}, not {KNOWLEDGE!r}")
TIER = TIERS.index(KNOWLEDGE)

MAX_THREADS = int(os.environ.get("NICEOPS_MCP_THREADS", "8"))
TIMEOUT_S = float(os.environ.get("NICEOPS_MCP_TIMEOUT", "600"))
JOB_TIMEOUT_S = float(os.environ.get("NICEOPS_MCP_JOB_TIMEOUT", str(4 * 3600)))
# How long a tool call waits for its background job before it answers "running".
JOB_WAIT_S = float(os.environ.get("NICEOPS_MCP_JOB_WAIT", "45"))

# Directories whose files a run may read. Everything here is in the public repository; the
# server never reaches anything else unless NICEOPS_MCP_DATA_ROOTS names it.
DATA_DIRS = {
    "databases": REPO / "databases",
    "tracks": REPO / "tracks",
    "arrays": REPO / "arrays",
    "atmospheres": REPO / "atmospheres",
    "plates": REPO / "plates",
    "scenarios": MCP_DIR / "scenarios",
}
EXTRA_ROOTS = [Path(p).resolve() for p in os.environ.get("NICEOPS_MCP_DATA_ROOTS", "").split(os.pathsep) if p]


def readable_roots() -> list[Path]:
    return [p.resolve() for p in DATA_DIRS.values()] + [RUNS] + EXTRA_ROOTS


def niceops_binary(name: str = "niceops") -> Path:
    path = BUILD / name
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist: build NICEOPS first (see README.md)")
    return path
