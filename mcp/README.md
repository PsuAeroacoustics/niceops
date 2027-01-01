# NICEOPS MCP server (prototype)

A [Model Context Protocol](https://modelcontextprotocol.io) server that lets an LLM client run
NICEOPS: find the aircraft databases and data, fly procedures, run analyses, read and compare
results, draw figures, and read NICEOPS's documentation and analyst guidance. It is a thin layer
over the `niceops` and `niceops_procedure` executables; the physics, and the validation of inputs,
are NICEOPS's own. This is research software for a feasibility study: its guidance documents are
provisional until reviewed, and nothing it produces is an approved flight procedure.

## Setup

Build NICEOPS first (see the repository's `README.md`); the server runs `build/niceops`,
`build/niceops_procedure` and `build/golden_compare`. Then, from the repository root, with
Python 3.11 or later:

```sh
python3 -m venv mcp/.venv
mcp/.venv/bin/pip install -e "mcp[test]"
mcp/.venv/bin/python -m pytest mcp/tests        # the demo case through the server equals the golden
```

## Connecting a client

The server speaks MCP over stdio. Any MCP client starts it with this command:

```sh
/path/to/NICEOPS/mcp/.venv/bin/python -m niceops_mcp.server
```

**Claude Code:**

```sh
claude mcp add niceops --env NICEOPS_MCP_KNOWLEDGE=expert -- /path/to/NICEOPS/mcp/.venv/bin/python -m niceops_mcp.server
```

**Claude Desktop, and other clients that read the standard JSON configuration**
(`claude_desktop_config.json` on macOS is in `~/Library/Application Support/Claude/`):

```json
{
  "mcpServers": {
    "niceops": {
      "command": "/path/to/NICEOPS/mcp/.venv/bin/python",
      "args": ["-m", "niceops_mcp.server"],
      "env": {"NICEOPS_MCP_KNOWLEDGE": "expert"}
    }
  }
}
```

### Settings (environment variables)

| Variable | Default | Meaning |
| --- | --- | --- |
| `NICEOPS_MCP_KNOWLEDGE` | `expert` | What knowledge is served: `tools` (none), `docs` (README, MANUAL, THEORY, FIDELITY, HISTORY), `guidance` (+ `knowledge/*.md`), `expert` (+ `knowledge/expert/*.md`). |
| `NICEOPS_MCP_RUNS` | `mcp_runs/` | Where runs, procedures and input files are written. |
| `NICEOPS_MCP_THREADS` | 8 | Most threads a run may use. |
| `NICEOPS_MCP_TIMEOUT` | 600 | Seconds before a short run, made while the call waits, is stopped. |
| `NICEOPS_MCP_JOB_TIMEOUT` | 14400 | The same for a background job. |
| `NICEOPS_MCP_JOB_WAIT` | 45 | Seconds a call waits for its job before it answers that the job is running. |
| `NICEOPS_MCP_BUILD` | `build/` | The NICEOPS build directory. |
| `NICEOPS_MCP_DATA_ROOTS` | none | Extra directories runs may read (`:`-separated). |
| `NICEOPS_MCP_KNOWLEDGE_DIR` | `mcp/knowledge` | Serve another copy of the guidance (the evaluation freezes one per batch). |

## What it exposes

| Tool | What it does |
| --- | --- |
| `list_data`, `describe_database`, `get_scenario` | The databases (with their condition ranges and how many spheres were measured), vehicles, tracks, atmospheres, arrays; one database's stored conditions; a planning scenario's site sheet, places and briefs. |
| `list_options` | The `niceops` options, from its own `--help`. |
| `create_procedure` | Flies a procedure with `niceops_procedure` and checks it against a database; `end_at` moves it to end at a given point. A name already used gets a number: files that runs refer to are never replaced. |
| `write_input_file` | Writes an operations file, observer file, atmosphere or track into the run workspace, under a new name where the one given is taken. |
| `run_analysis` | Runs `niceops`; returns its exit status, physics line, warnings and refusals verbatim, the summary and the files written. `estimate_only` gives the run-time estimate without running; `grid_fit` sizes the grid to the track and grows it until a contour closes. |
| `get_results`, `compare_runs`, `plot` | Levels and areas, contour areas, levels at named places, flight-state and provenance summaries; two runs compared on the same observers; footprint, difference and profile figures. |
| `population_exposure` | People at or above each level in a grid run, from Census blocks (GeoJSON polygons, area-weighted) or points (CSV or GeoJSON); with a second run, people quieter or louder by 1, 3 and 5 dB. |
| `sensitivity` | Reruns runs with each variation of their options (ground, wind, refraction, ...) and reports the change between them at places and in areas, case by case, and whether its sign holds in every case. |
| `draft_route_search` | Turns a planner's choices (route, aircraft, places to protect, limits) into a route search and says in plain sentences what it will do. Runs nothing. Needs the scenario's `planner.json`. |
| `plan_route` | Searches for a quieter arrival with `niceops_route`, scored on the scenario's whole community: finalists with their levels at the named places, the people quieter and louder, tracks, and what holds them; or, where no route holds the limits, what rules them out and the nearest route. |
| `route_history` | A route search's convergence, also while it runs. |
| `job_status`, `cancel_job` | Background work: its progress, its result, the list of jobs; stopping one. |
| `get_run_record` | A run's request, command line and NICEOPS manifest (build, every input and output with its SHA-256). |
| `list_knowledge`, `read_knowledge`, `search_knowledge` | The documentation and guidance by section, and text search (not at the `tools` tier). |

Footprint and difference figures of runs with a geographic frame are drawn on latitude and
longitude over a basemap: map tiles when the optional `contextily` package is installed and online,
otherwise the coastline, main roads and places stored with the scenario
(`scenarios/<name>/basemap.geojson`), which need no network. Levels use a cropped inferno map
(dark purple quiet, yellow loud).

Every run is estimated before it starts (observers x trajectory states / threads, at a cost per
evaluation calibrated on the workspace's earlier runs of the same physics), and while niceops runs
the server sends MCP progress notifications and writes `<run>/progress.json`; the UI shows them in
its status line.

Route searches, sensitivity studies and long runs are jobs (`niceops_mcp/jobs.py`): each runs in its
own process and outlives the call, the conversation and the server that started it, with its record in
`<runs>/jobs/<job_id>/`. Route searches run one at a time, other jobs two at a time; the rest wait.

Design rules: options pass through to NICEOPS by their long names and NICEOPS validates them; the
server owns every output path, caps threads, and refuses input files outside the repository's
data directories and its run workspace; refusals come back as NICEOPS wrote them. It reads
`.nod` headers and summary statistics, and never returns sphere data.

## The assistant UI (`niceops_ui`)

A local web page where a planner talks to the agent on the left and sees its runs on the right:
footprints and difference maps on an OpenStreetMap basemap with the scenario's places, flight
profiles (height, speed, path angle, load factor), and the list of runs. The planner can also act
directly: check two runs to compare them and map their difference, or edit a run's procedure and
fly it again (it is flown to end at the same point, with the same database, air, frame, grid,
named places and outputs). Background jobs show above the map with their progress, also after the page
is reloaded; the page says when one ends, draws a route search's finalists, and lists past searches
under "All runs & procedures".
Those actions reach the agent as notes at the start of the planner's next message.

```sh
mcp/.venv/bin/pip install -e "mcp[ui]"
mcp/.venv/bin/python -m niceops_ui.app                    # http://127.0.0.1:8765 (localhost only)
mcp/.venv/bin/python -m niceops_ui.app --provider demo    # a scripted session, no model or key needed
mcp/.venv/bin/python -m niceops_ui.app --provider claude-code   # the local Claude Code CLI's sign-in (a subscription), no API key
```

- **The model.** The agent loop is ours and provider-neutral (`niceops_ui/providers.py`): a
  provider keeps its own conversation and returns neutral turns. The Anthropic provider uses the
  Messages API through the official SDK: Claude Sonnet 5.5 at medium effort (both providers; the
  tools hold the deterministic judgment, so the model mostly picks tools and explains results; set
  `NICEOPS_UI_MODEL=claude-opus-5-5` for review sessions), adaptive thinking with
  summaries shown in the chat, prompt caching, and server-side refusal fallbacks (`fallbacks:
  "default"`). Credentials come from `ANTHROPIC_API_KEY` or an `ant auth login` profile;
  `NICEOPS_UI_MODEL` and `NICEOPS_UI_EFFORT` override the model and effort. With `--provider claude-code` each message is a `claude -p` call (resumed across the
  conversation) with only this server attached, run from an empty directory; it uses the CLI's
  sign-in and removes `ANTHROPIC_API_KEY` from its environment so that a subscription is charged. Another vendor is a new
  `Provider` subclass; the tools come from the MCP server either way.
- **One tool layer.** The agent's calls and the UI's own actions both go through one MCP connection
  to `niceops_mcp`, so they share its validation, outputs and run records.
- **A research instrument.** Every message, model turn (with usage), tool call, tool result and UI
  action is appended to `mcp/ui_sessions/<session>.jsonl` as it happens (`NICEOPS_UI_LOGS` moves it).
- **What leaves the machine.** The model provider receives the conversation and the tools' results
  (summaries, levels, figures; never sphere data). The browser fetches map tiles from OpenStreetMap
  and the page's libraries from cdnjs.
- **View only.** `/?view=1&runs=<run>[,<run>]` shows a footprint, or the difference of two runs,
  without starting a conversation.

## Reproducing the demonstrations

- **The demo case** (Demonstration A's anchor): `pytest mcp/tests -k golden`; or, by hand,
  `mcp/evals/reference/demo_a.sh`, which runs the reference cases with the CLI alone.
- **Planning scenarios**: `mcp/scenarios/east-hampton/` (site sheet with sources, named places,
  three planner briefs, 2020 Census block populations and an OpenStreetMap basemap). Ask a connected client, e.g. "The scenario east-hampton has our site
  sheet, places and brief-1-arrival.md. Please answer brief 1."
- **The evaluation**: `mcp/evals/run_evals.py` runs the cases in `mcp/evals/cases/` headless with
  Claude Code, one session per case and knowledge tier, from an empty directory with only this
  server attached; transcripts, tool calls and runs are kept in `mcp/evals/results/<batch>/`.
- **Studies** behind the guidance: `mcp/evals/studies/`.

## Contents

- `niceops_mcp/`: the server.
- `knowledge/`: analyst guidance drafted from the documentation, provisional except where a file says it was reviewed (tier `guidance`);
  `knowledge/expert/`: guidance elicited from a NICEOPS developer (tier `expert`), with the
  interview records in `knowledge/expert/interviews/`. The developer's open questions are in
  `evals/open-questions.md`, outside the served documents.
- `scenarios/`: planning scenarios at real sites from public data.
- `evals/`: cases, runner, reference runs, studies, observations and results.
