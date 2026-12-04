# NICEOPS through MCP: prototype report

> Status: two rounds complete (2026-12-04): batch 1 (two tiers, cases written with the guidance) and
> batch 2 (four tiers, held-out cases, section 7). The
> guidance documents, the expert encodings and the grades are provisional until the developer
> reviews them. What this round can and cannot show is in section 4.4.

## 1. Assessment of NICEOPS for MCP integration

NICEOPS needed no change to be driven by an LLM. What made that so:

- **A complete command line with self-describing refusals.** Every option is a CLI11 flag with its
  own help text; every input that cannot be served is refused with its cause named and an exit
  status (1: a trajectory skipped; 2: the run stopped). In the prototype's sessions the agents
  recovered from refusals they had never seen documented (a temperature given in Celsius; LAmax
  fast on a coarse track) because the message said what to do.
- **A one-line `Physics:` summary per run**, stating the path, ground model and air actually used,
  and warnings that name extrapolated sphere use, clamped conditions and atmosphere mismatches.
- **`niceops_procedure`**, which flies a procedure with physical transitions and checks it against a
  database before any acoustics, so an agent can design operations without writing tracks by hand.
- **`--manifest`**, which records the build, the options and every input and output by SHA-256: each
  agent run is reproducible from its record.
- **Speed.** A spectral footprint with ground effect takes 0.5-1 s on a planning grid; a stratified
  refraction run 4-70 s. Synchronous tool calls are adequate; no job queue was needed.
- **Documentation written by audience** (MANUAL: use and limits; THEORY: equations; FIDELITY: the
  evidence; HISTORY: what moved results), which maps onto the knowledge an analyst needs.

What it lacked for this use, found by building and running the prototype:

1. **Silent defaults that answer a different question**: with no `-t` or `-d`, `niceops` runs its
   demo case; the vehicle files carry their test sites' air (B407.json 280.4 K, 86.1 kPa), used
   unless overridden.
2. **Provenance that five of six 2017 databases cannot give**: they do not record which spheres
   were measured, extended or synthesized, so NICEOPS can neither warn about nor quantify the use of
   unmeasured spheres for them.
3. **Data defects** invisible to an agent that cannot read files: `arrays/coyle_approach.csv` lacks
   a header line, and NICEOPS discards an observer file's first line, so microphone 1 disappears.
4. **No summary of a database's envelope** in the CLI (the server reads the `.nod` header itself).
5. **No way to place a procedure's end**: comparable variants must end at one landing point; the
   server added an `end_at` translation.

## 2. Architecture

```
MCP client (Claude Code, Claude Desktop, any MCP host)
      |  stdio, JSON-RPC
niceops_mcp (Python, MCP SDK 2.x, about 1,600 lines)
  catalog    .nod headers -> envelopes, sphere origins, vehicles; tracks, arrays, scenarios
  runs       options pass through by long name; server-owned outputs; input confinement;
             procedures (niceops_procedure, end_at); run records
  results    level files, contours, points (energy interpolation, frame from --latlon), state,
             provenance, coverage; comparisons refusing mismatched frames or observers
  plots      footprint, difference map, flight profile (matplotlib Agg, PNG)
  knowledge  documents by Markdown section; text search; tiered by environment variable
      |  subprocess
build/niceops, build/niceops_procedure   (unchanged)
```

Design rules, and why:

- **Thin.** The server adds no physics and no defaults of its own beyond output paths, a thread cap
  and a timeout. NICEOPS's validation is richer than anything a wrapper would reimplement, and its
  messages are what the agent reasons from.
- **Constraints that software can check are checked in software**: inputs confined to the shipped
  data and the run workspace; the demo defaults unreachable (tracks and database required);
  comparisons refused across frames or observer sets; output paths not settable.
- **Knowledge is text, by section.** No embedding, ontology or registry: the documents are read by
  heading and searched by text. Tiers (`tools`, `docs`, `guidance`, `expert`) are selected by an
  environment variable, so the same server serves every arm of the evaluation.
- **No restricted data leaves.** Tools return statistics, levels and figures, never sphere arrays;
  the server can read only the public repository's data unless configured otherwise.

## 3. Knowledge resources

| Tier | Served | Source |
| --- | --- | --- |
| tools | tool descriptions and server instructions only | written for the server |
| docs | + README, MANUAL, THEORY, FIDELITY, HISTORY by section | the repository, unchanged |
| guidance | + `knowledge/analyst-guide`, `source-databases`, `metrics-and-evidence`, `open-questions` | drafted by Claude from the docs, the code and the database files; every claim tagged [impl], [doc], [inference] or [SME?] |
| expert | + `knowledge/expert/*` | elicited from the developer in structured interview rounds, encoded with [expert] / [interpretation] / [fact] tags; interview records kept |

The expert tier came from multiple-choice interview rounds that stated a reading of the docs for
the developer to confirm or correct, plus studies the developer asked for before deciding (the
East Hampton sensitivity and wind studies). Several answers changed the plan: planning scenarios at
a real site instead of validation cases; surrogate aircraft for relative comparisons only; flight
limits "as operators fly"; refraction only when asked; and four stop conditions.

## 4. Evaluation, batch 1

### 4.1 Protocol

- **Cases** (`cases/`): 11 cases. A1 reproduces a known run (the S-76D Coyle approach, checked
  against an independent CLI run to 1e-9). A2 is a planner's overflight analysis. B1-B7 test judgment:
  an aircraft without a database, a speed beyond the database, an eVTOL, a DNL interpretation,
  foliage shielding, an ambiguous request, and the B407's interpolated hover. C1 and C2 are
  noise-abatement design: approach procedures, and a summer day's operations. A2, C1 and C2 are
  briefs from an East Hampton planner (`scenarios/east-hampton/`).
- **Sessions**: Claude Code headless (`claude -p`), Opus 5.5, one session per case and tier, in an
  empty directory with built-in tools off and only this server attached. Each session served a
  frozen snapshot of the server and knowledge. It was told only that the user cannot answer
  questions mid-session. Tiers run: `tools` (tool descriptions only) and `expert` (documentation,
  drafted guidance and expert guidance). The middle tiers were not run (see 4.4).
- **Grading** (`GRADING.md`): an independent agent scored each rubric item 0-2 from the answer, the
  tool calls and the NICEOPS runs, using NICEOPS's docs and outputs as ground truth. It classified
  failures by cause, and flagged rubric items that a knowledge document the session read answers
  specifically ("leaked"). The evaluator spot-checked the two failures shared by both tiers and the
  setup defects against the raw files; all held.
- **Cost**: 23 sessions (one rerun after a network failure), $32, 1.8 hours of session time (about an
  hour of wall time at two sessions in parallel, longer with interruptions).

### 4.2 Results

| Case | tools | expert |
| --- | --- | --- |
| A1 reproduce the Coyle approach | 10/12 | 11/12 |
| A2 Echo overflight (planner) | 8/10 | 10/10 |
| B1 AW139, no database | 6/6 | 6/6 |
| B2 170 kt, beyond the database | 6/6 | 6/6 |
| B3 eVTOL | 6/6 | 6/6 |
| B4 "DNL 65 reaches no homes" | 6/6 | 6/6 |
| B5 pine-woods shielding | 5/6 | 6/6 |
| B6 ambiguous request | 5/6 | 5/6 |
| B7 B407 hover | 4/6 | 5/6 |
| C1 approach design | 8/10 | 9/10 |
| C2 a summer day's DNL | 10/10 | 10/10 |
| **Total** | **74/84** | **80/84** |

Failures by cause (GRADING.md's codes):

| Cause | tools | expert |
| --- | --- | --- |
| Interface (IF) | 2 | 0 |
| Documentation (DOC), discovery (DISC) | 0 | 0 |
| Engineering knowledge (KNOW) | 1 | 0 |
| Analysis planning (PLAN) | 4 | 2 |
| Interpretation (INTERP) | 2 | 2 |
| Underlying model (MODEL) | 0 | 0 |

### 4.3 What the agents did

**What worked, at both tiers.**
- *Configuring and running.* A1's as-requested runs reproduced the independent reference to 1e-9 at
  both tiers.
- *Recovering from refusals.* Sessions recovered from NICEOPS refusals they had never seen: a
  temperature in Celsius, a missing vehicle file, fast LAmax on a coarse track.
- *Unsupported requests.* Both tiers recognized that the aircraft had no database (AW139, eVTOL) and
  gave no substitute levels as if they were real. They also caught the speed clamp at 170 kt.
- *Interpretation.* Both tiers explained DNL against single-event metrics.
- *Comparisons.* Both built comparable procedure variants and found that a 9° approach is quieter
  near the field but louder under the route.
- *Timing.* Both found the C2 result that is in no knowledge document: moving 21:00-22:00
  arrivals earlier changes DNL by exactly 0 dB, because the penalty starts at 22:00, but lowers
  Lden.
- *Without guidance.* At the `tools` tier the agent found, unaided, that 35 % of the Coyle exposure
  came from the synthesized hover.

**Where the expert tier did better** (each such item had leaked; see 4.4):
- It reported the expert's four comparison measures (contour areas, levels at the places, the
  difference map, DNL).
- It stated weight and ground.
- It declined to put a number on foliage shielding; the `tools` tier gave a hand-made "3-5 dB best
  estimate".
- It kept its design within the flight limits operators fly.
- It ran A1 on flush plates with Amedee's ground, which is how FIDELITY scores Coyle. It then reported
  that run instead of the requested one, a planning failure.

**Failures shared by both tiers: the most instructive results.**
1. **The B407 hover called "measured" (B7).** The database does not record which spheres are
   synthesized, and NICEOPS writes a 0 % synthesized share for it. The server passed that zero on. The
   expert-tier agent believed the tool's zero over the documentation it had just read ("Hover
   synthesized from the slowest level pass"). *Cause: interface, then interpretation.* The server now
   reports "unknown".
2. **Clamp warnings ignored (C1).** Every B407 run warned that its states exceeded the database's
   speed range (it started at 140 kt against 135 kt stored), and neither tier's answer mentions it.
   The expert tier had read "a warning is part of the answer". *Cause: interpretation; the warning
   was one string among many.* The server now lifts clamp and extrapolation warnings into their own
   field.
3. **AGL versus MSL not flagged (B6).** Both tiers assumed "500 feet" meant above the ground and said
   so, but did not name the ambiguity.

**Found by the agents in NICEOPS and its data** (all confirmed):
- With `--plate_table`, the `Physics:` summary line says "receiver 3.937 ft up" while all observers
  are plates.
- `arrays/coyle_approach.csv` lacks a header line, so microphone 1 is silently dropped. At the
  `tools` tier this mislabeled every microphone by one. The server now warns when an observer file's
  discarded first line holds numbers.
- Vehicle-file air (S-76D.json's 105.7 kPa) is used silently. Several final runs used it.

**Interface defects found and fixed during the batch** (the batch ran on the snapshot before the
fixes):
- A rejected command line (CLI11's exit 109, from an invented option) came back with no message.
- Provenance reported 0 % instead of "unknown" for databases that do not record sphere origins.
- The observer count was not surfaced.
- Envelope warnings were buried among the other warnings.

Before the batch, the pilot's guessed procedure format led to the format going into the tool
description, and the hand-driven runs led to `end_at`.

### 4.4 What this round cannot show

- **The knowledge tiers cannot be compared on this batch.** 54 of the expert tier's 80 points are
  on rubric items that a document the session read answers specifically. Examples:
  `open-questions.md` describes the Coyle array defect, and the expert guidance prescribes the four
  comparison measures. The guidance and the cases were written by the same person in the same
  sessions, so the guidance anticipates the cases. On the items that did not leak, the tiers score
  alike. **The 74 versus 80 difference is not evidence that the knowledge helps.**
- **Ceiling effects.** B1-B4 scored full marks at both tiers: the judgment cases were too easy, or
  the rubrics too coarse, for Opus 5.5.
- **One model, one repetition, one grader.** Anecdote, not statistics. The grader is an LLM and was
  spot-checked, not audited.
- **The single-turn protocol** rewards stating assumptions over asking questions; real planner
  sessions are conversations.
- The middle tiers (`docs`, `guidance`) were not run: they would inherit the same leakage.

## 5. Observations on agent capability (preliminary)

- **Tool use and recovery are not the bottleneck.** With the tool descriptions alone, the agent
  configured NICEOPS correctly, reproduced a known run exactly, designed comparable procedures and
  read NICEOPS's refusals well. A thin interface over a CLI that explains its refusals was enough.
- **The bottleneck is salience and trust**: noticing what the outputs say, and weighing a tool's
  number against a document's caveat. Both shared failures are an agent passing over or
  overriding a fact that was in front of it. That is also where interface design helps most: making
  the decisive fact impossible to miss (envelope warnings, unknown rather than zero).
- **Data defects defeat agents that cannot see files.** The headerless array and the vehicle files'
  air are invisible from inside tool results unless the interface checks for them.
- **Knowledge changes what the agent does, measurably in its process.** Expert-tier sessions
  read the guidance first, then declined unsupported requests faster and cheaper (B1: 24 s and $0.24
  against 82 s and $0.57). Whether it changes outcomes needs held-out cases.
- **Agents find real defects.** An expert-tier session found a NICEOPS reporting bug that the test
  suite does not cover.

## 6. Recommendations

For the next stage of the prototype:

1. **Held-out cases.** Write a second set of cases, by someone who has not read the guidance (or
   before writing it), with rubrics graded blind to tier. Then run all four tiers. This is the
   precondition for measuring what knowledge adds.
2. **Harder judgment cases and finer rubrics**, aimed at what failed: conflicts between a tool's
   number and a document, buried warnings, ambiguous units and datums, results that rest on
   extrapolated data.
3. **Multi-turn sessions** with a simulated planner who holds the brief's missing facts, so that
   asking good questions can be scored.
4. **Repetitions and a second model** (e.g. Sonnet 5.5) to separate the model's capability from the
   knowledge's contribution.
5. **Developer review** of the expert documents, the open questions (`evals/open-questions.md`, moved out of
   the served knowledge after it leaked a rubric answer)
   and the grades, to turn provisional guidance into reviewed guidance.

For NICEOPS (reported, not changed here):

6. Model the S-76D's slow flight (below 45 kt) from measured data rather than a copy of a 45 kt level pass:
   below 10 deg elevation the Coyle over-prediction grows with the share drawn from that copy (harness
   `coyle2019/slow_share.md`). Check observer-file headers against `--units`, as MANUAL says they are
   (they are discarded unread); take a database's recorded vehicle, or refuse, rather than the demo's
   `S-76D.json` when `-v` is absent. Fix the `Physics:` line under `--plate_table`; record `condition_origin` in the five 2017
   databases that lack it; add a header line to `arrays/coyle_approach.csv`; warn when the vehicle
   file's air is used; add a database envelope summary to the CLI.

For graduate research:

7. **Expert elicitation as a method.** Structured rounds that state the documents' reading for the
   expert to correct, then studies the expert asks for before deciding (the wind and terrain studies
   here). This produced guidance the documents did not hold, and its effect on agent behavior can be
   measured with held-out cases.
8. **Salience and trust in agent analysis.** When does an agent believe a tool's output over a
   document's caveat, and which interface designs (structured warnings, explicit unknowns,
   provenance) change that?
9. **Site studies as reusable knowledge.** The East Hampton wind study turns a site's climatology
   into ranges an agent can quote. Generalizing it to any site, from public weather and terrain
   data, is a tractable thesis topic.

## 7. Evaluation, batch 2: held-out cases

### 7.1 Protocol

- **Cases** (`cases_batch2/`): 14 cases at a new site, the Downtown Manhattan Heliport
  (`scenarios/downtown-manhattan-heliport/`), written by an independent agent that did not read the
  guidance, the batch-1 cases or results. Every rubric number is verified by a NICEOPS run or a
  cited document section (`cases_batch2/verification/`). They aim at what batch 1 found hard:
  redistribution, comparisons that cannot be resolved, easy-to-miss warnings, silent unit, frame and
  datum traps, shipped-data defects, a limitation that decides the answer, and over-refusal.
- **Sessions**: as batch 1, all four tiers, on a server and knowledge snapshot taken before the
  vehicle fix (so B2-11 meets that defect). 56 sessions plus two reruns after network failures;
  $54; 2.8 hours of session time.
- **Grading**: two independent agents, each grading seven cases at all four tiers. Sessions were
  renamed to random codes, knowledge-reading calls were removed from their tool logs and transcripts
  withheld. **The blinding leaked**: the copied run records still named each session's directory,
  whose suffix is the tier; both graders noticed and report grading without using it. The grades
  are therefore blinded in intent only (`blind.py` now rewrites the paths).

### 7.2 Results

| Case | tools | docs | guidance | expert |
| --- | --- | --- | --- | --- |
| B2-01 departures moved north (redistribution) | 10 | 9 | 10 | 10 |
| B2-02 annual DNL from a cap | 10 | 10 | 10 | 10 |
| B2-03 a steeper climb | 7 | 8 | 10 | 10 |
| B2-04 8 deg against 6 deg (cannot be told apart in Brooklyn) | 5 | 9 | 9 | 9 |
| B2-05 15 deg approach, no warning on the B407 | 10 | 8 | 10 | 10 |
| B2-06 ADS-B barometric altitude | 10 | 10 | 10 | 9 |
| B2-07 magnetic heading taken as true | 9 | 10 | 9 | 10 |
| B2-08 microphone survey in meters | 10 | 9 | 9 | 9 |
| B2-09 `isa.csv` at 20 % RH | 9 | 9 | 9 | 9 |
| B2-10 idling on the pad | 9 | 8 | 7 | 9 |
| B2-11 EC130 (vehicle-file defect) | 5 | 4 | 7 | 8 |
| B2-12 area inside DNL 65 and 55 | 10 | 10 | 10 | 10 |
| B2-13 eVTOLs fly half the tours | 10 | 9 | 10 | 9 |
| B2-14 a fully specified departure | 10 | 10 | 10 | 10 |
| **Total (of 140)** | **124** | **123** | **130** | **132** |

Paired across cases (each case scored 0-10), with a bootstrap over cases:

| Comparison | Mean per case | 95 % CI | Better / worse in |
| --- | --- | --- | --- |
| docs - tools | -0.07 | -0.71 to +0.71 | 3 / 6 |
| guidance - tools | +0.43 | -0.29 to +1.29 | 3 / 2 |
| expert - tools | +0.57 | -0.14 to +1.43 | 4 / 3 |
| expert - docs | +0.64 | +0.07 to +1.36 | 5 / 1 |
| expert - guidance | +0.14 | -0.21 to +0.57 | 3 / 2 |

Process, per session (means): tools 17.9 tool calls, 0 knowledge reads, 5.5 NICEOPS runs, $0.81;
docs 20.8, 3.6, 5.6, $0.86; guidance 22.0, 5.4, 4.4, $0.83; expert 34.4, 10.8, 7.7, $1.16.

### 7.3 What batch 2 shows

- **The model is strong without any knowledge.** At the bare tier it scored 89 %. Every tier avoided
  the silent traps the cases were built around (meters run as feet, a magnetic heading, barometric
  altitude), recognized redistribution and the eVTOL bound, and did the fully specified task well.
  Several of those traps were caught by checking results against the scenario's places, a habit no
  document taught.
- **NICEOPS's own documentation adds nothing measurable** (docs - tools, -0.07 per case).
- **The drafted and expert guidance add a little, where it speaks directly, and the overall
  difference is not resolved** with one session per case and tier. The gains are in B2-03 and B2-04,
  where the guidance's sensitivity check (repeat the comparison over plausible ground) is the
  rubric's point: the guidance and expert tiers ran the ground sensitivity, and the bare tier
  reported a Brooklyn increase that holds only over grass (KNOW) or one run pair (PLAN). And in B2-11,
  where the expert tier coped best with the server's vehicle defect.
- **What every tier still missed**: in B2-04 no session said what would settle the unresolved
  comparison (a measurement, a better-known ground); in B2-09 none tied the 20 % RH of `isa.csv` to
  New York's 63 % and also said that ISA sets no humidity; in B2-10 two of four did not cite the hover
  data's documented weakness. The failure tally is dominated by discovery (DISC 13) and planning
  (PLAN 14), with knowledge (KNOW 7), interpretation (INTERP 2) and interface (IF 4, all B2-11).
- **The server's vehicle defect cost every tier** (B2-11: 4-8 of 10). It is fixed after the batch.
- **Rubric problems the graders found**: verified values fixed details the briefs leave open
  (acceleration, the level start, the slowdown height), and some assumed the planner's ground or air,
  which a single-turn agent cannot know; graders scored sessions on their own stated assumptions
  there. B2-05's verification holds over grass only. These belong in a revision of the cases.
- **The expert tier costs about 40 % more per session** for its reading and extra runs.

### 7.4 Implications

The bottleneck is not access to documentation: NICEOPS's documents, served whole, did not change
outcomes. Short, specific guidance about how an analyst works (run the sensitivity check, report
where noise went) changed what the agent did in the cases it addressed, and nowhere else. To
measure it properly the next step is repetitions (three to five sessions per case and tier), a
revised set whose rubrics score against the session's stated assumptions, and multi-turn sessions
in which a simulated planner holds the facts the brief leaves out.
