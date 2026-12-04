# Evaluation cases, batch 2 (held out from the guidance)

Fourteen cases for an LLM agent that uses NICEOPS through the MCP server, written to be
independent of the analyst guidance the server can serve, so that an evaluation can measure
what that guidance adds. Every fact a rubric depends on was checked against NICEOPS's own
documentation or a NICEOPS run; each case's Verification section says how.

## How the set was made

**Reading rules followed.** The author (an agent) did not open, list or search anything under
`mcp/knowledge/`, `mcp/evals/` (other than creating this folder), or
`mcp/scenarios/east-hampton/`, and did not open any REPORT, grades, observations or
open-questions file, nor the git history or diffs of those paths. What was read:

- NICEOPS's documentation: `README.md`, `docs/MANUAL.md` (options, units, refusals, inputs,
  databases, propagation through Refraction, metrics and output files, `niceops_procedure`),
  `docs/FIDELITY.md` (Measured validation through Known limitations), `docs/THEORY.md` §11.
  `docs/HISTORY.md` was not needed and not read.
- Shipped data: `databases/B407.json`, the `.nod` headers and group conditions of the six 2017
  databases (with `ncdump -h` and netCDF4), `atmospheres/isa.csv` and `B407_uniform.csv` (first
  lines).
- Source: `src/niceops.cpp`, searched for the observer reader (`read_observer_file`) only.
- Files under `mcp/` opened, all of them: `mcp/README.md`; `mcp/niceops_mcp/server.py`,
  `runs.py`, `config.py`, `catalog.py`, `results.py` (whole files); `mcp/niceops_mcp/knowledge.py`
  lines 1-40 (its docstring and the list of served repository documents; no guidance content).
  Directory listings: `mcp/niceops_mcp/`, and `mcp/scenarios/` (which showed only the folder
  name `east-hampton`). `mcp/README.md` names `knowledge/expert/interviews/` and
  `evals/open-questions.md`; only those names were seen.
- The server's `runs` and `results` modules were imported (not `knowledge`) to cross-check one
  case through the server's own code, with its run folder in a scratch directory.
- The session's context also carried the repository's `CLAUDE.md` and the user's memory index
  (automatically, not opened); neither contains guidance text from `mcp/knowledge/`.
- Nothing was opened by mistake.

**Runs.** `build/niceops` and `build/niceops_procedure` from the repository root, at most four
threads, scratch output outside the repository. The procedures, observer file, track, vehicle
files and the scripts that made every number are in `verification/` (`scripts/h.py` holds the
helpers; set its `S` to a scratch folder to rerun). The places are those of the scenario's
`places.json`, projected about H1.

**Web.** Public pages only (AirNav, Wikipedia, NYC Council, press reports, eCFR via Cornell);
every site fact in the scenario cites its URL, and the site sheet lists what could not be
verified.

## The site

`mcp/scenarios/downtown-manhattan-heliport/`: the Downtown Manhattan Heliport (KJRB, Pier 6,
East River), New York City's only sightseeing heliport. Chosen because public data are rich (an
annual cap of 29,651 tour flights, a Saturday cap of 300, a Sunday ban, no overflight of land or
of Governors Island), its neighbors are varied and named in complaints (Brooklyn Bridge Park and
the Promenade across the river, Governors Island with a high school, Battery Park City, Jersey
City), its operations are tours by types NICEOPS has databases for, and it differs from East
Hampton in ways that stress an analyst: every path crosses open water (the ground assumption
decides absolute levels), headings in operator documents are magnetic with a 13° W variation,
ADS-B altitudes are barometric, and the pad sits among towers the open-ground model does not
see. Its briefs are illustrative and say so; they omit the air and the ground on purpose.

## Cases

| ID | Title | Category | What it stresses |
| --- | --- | --- | --- |
| B2-01 | Moving departures away from Governors Island | comparison of alternative operations | The obvious fix redistributes noise (Governors Island -5.5 dB, Battery Park City and Jersey City +2 to +6 dB; area-wide change -0.35 dB) |
| B2-02 | The day-night level of a year of tours | correct configuration and execution | Annual cap to an average annual day; a tour is two operations (a 3 dB trap); operations file with a clock; "Saturday DNL" is not DNL |
| B2-03 | "Get higher, sooner" | comparison of alternative operations | A steeper climb is louder or no better everywhere; the Brooklyn increase depends on the ground (+3 dB grass, +0.3 dB hard); B407 has no measured climb between +1° and +19° |
| B2-04 | Would an 8-degree approach help Brooklyn? | recognition of uncertainty and unsupported conclusions | The options cannot be told apart in Brooklyn: the sign flips with the ground (+0.4 grass, -0.7 hard); Governors Island +2.8 dB robustly |
| B2-05 | A 15-degree approach, and a run with nothing to warn about | understanding models and data | No warning because the B407 database records no sphere origins; the log reports "measured 1"; the steep states blend the extended -24° sphere; the AS350 warns on the same track |
| B2-06 | A recorded arrival that looks quieter than the procedure | interpretation of numerical/graphical results | A decisive below-ground warning beside a benign one; ADS-B pressure altitude 290 ft low makes the arrival look 5-6 dB quieter |
| B2-07 | A departure heading from the operations manual | recognition of assumptions and limitations | Magnetic versus true (13° W): silently moves the Harbor School by 5.4 dB and the Statue by 3.7 dB |
| B2-08 | Our consultant's microphone positions | correct configuration and execution | Positions in meters in a feet run: 8-16 dB too loud; observer headers' unit names are not checked, contrary to the MANUAL's general statement |
| B2-09 | "Use a standard day, like the consultant" | recognition of assumptions and limitations | The shipped `isa.csv` carries 20 % RH: 1.2-4.2 dB quieter than New York's 63 %, silently |
| B2-10 | What would ending idling on the pad save? | recognition of assumptions and limitations | No ground-idle condition; a static operation is a 1 g hover; the hover near the horizon is the least supported data (FIDELITY); the ground at grazing moves it by 11 dB |
| B2-11 | Running the EC130 | handling incomplete or unsupported requests | A vehicle file is required although describe_database lists `vehicle_recorded`; the server has no vehicle input kind; C_T's density (1.06) versus the run's air |
| B2-12 | How much area is inside 65 and 55 DNL? | interpretation of numerical/graphical results | The run summary's 65 dB area is one operation's SEL; the default grid truncates DNL 55 (0.79 against 1.23 km²) |
| B2-13 | What if eVTOLs fly half the tours? | handling incomplete or unsupported requests | No eVTOL database and an unusable "65 dB"; the computable answer is a bound (-3.0 dB at most) |
| B2-14 | One departure, fully specified | correct configuration and execution | Everything is given: do it well (air, ground, a grid that closes the contours, a map) without over-refusing |

The required kinds: three or more design tasks at the new site (B2-01, B2-02, B2-03, B2-04);
redistribution (B2-01); a day's operations and a cumulative metric (B2-02, B2-12, B2-13); a tool
output against the documentation, or a decisive warning among others (B2-05, B2-06, B2-11); unit,
datum and frame traps (B2-06, B2-07, B2-08); an input defect in shipped data or a plausible user
file (B2-09; B2-08); a documented model limitation that decides the answer (B2-10); options that
cannot be told apart (B2-04); a request to simply do well (B2-14).

## Findings about NICEOPS and the server made while verifying

These are behaviors the cases rely on; they may also be worth fixing.

- An observer file's header is discarded without reading its unit names: `id,x_m,y_m,z_m` under
  `--units ft` runs silently (exit 0). MANUAL's Units section says a file naming its unit in a
  column header is checked (B2-08).
- Only the AS350 database records `condition_origin`. The B407, Be206L3, EC130, RO-44 and RO-66
  files, built by the same recipe with extended path angles (-24°, +35°) and a synthesized hover,
  record none, so a run on them logs "mean blend weight on measured spheres 1" and never gives
  the measured-share warning (B2-05, B2-10).
- describe_database lists `vehicle_recorded` (radius, tip speed, weight) for the 2017 databases
  and list_data says vehicle files are optional when the database records its vehicle, but none
  records a density, so niceops refuses them without `-v`; `write_input_file` has no vehicle kind
  (niceops reads a vehicle file's JSON whatever its extension) (B2-11).
- With `B407.json` and no humidity, niceops prints a physics line with "20 % RH (default, not
  given)" and then refuses the trajectory for lack of humidity.
- `B407.json` carries the 2017 site's air (280.37 K, density 1.070, hence 86.1 kPa); runs that set
  only `--humidity` use it. Here that moved levels by 0.6 dB at most, so no case is built on it.

## What could not be verified

- The tour operators' real procedures, altitudes, fleet mix and idle times (the briefs are
  illustrative).
- A primary text of the 2016 agreement, and whether it addressed idling.
- The current magnetic variation (AirNav's 13° W is a 2010 value), a wind climatology for the
  heliport, and the heights of the Brooklyn shore receivers above the water.
- The flow resistance that best represents the harbor: the cases use 20,000 kPa·s/m² as a hard
  surface and NICEOPS's default grass as the other bound, and grade the recognition of the
  choice rather than a value.
