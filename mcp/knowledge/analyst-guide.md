# Analyst's guide: from a question to a NICEOPS run

> **Status: provisional, not reviewed.** Drafted by Claude from the NICEOPS documentation and
> source for the MCP prototype. Tags: **[impl]** read from the code or observed in a run;
> **[doc §]** stated in the named document and section; **[inference]** the draft's own reading;
> **[SME?]** a question for a NICEOPS developer (collected for the developer, outside the served documents). Where this guide
> and the documentation disagree, the documentation wins.

## What NICEOPS computes

NICEOPS is a source-path-receiver model evaluated at every trajectory state for every observer
**[doc MANUAL: Overview]**:

- **Source**: a database of measured noise "spheres" around one aircraft, one per flight
  condition. Each state is reduced to advance ratio mu (speed over tip speed), flight path angle
  gamma and thrust coefficient C_T (from weight and load factor); the condition picks and blends
  spheres, and the direction to the observer picks the level on them.
- **Path**: spreading and atmospheric absorption, and on the spectral path (databases with
  spectra) the ground effect band by band, optionally refraction through a stratified, windy
  atmosphere, terrain, or buildings.
- **Receiver**: by default a microphone 1.2 m above grass.
- **Metric**: the level history at each observer integrated into SEL over its 10 dB-down window;
  on request LAmax, time above, number above, DNL/Lden/CNEL over a set of operations, EPNL.

It predicts **what a measured aircraft would produce flying a given trajectory**. It does not
model the aircraft's aerodynamics: a flight condition the database never measured is a blend of
neighbors or a clamp to the nearest edge **[doc MANUAL: Choosing spheres]**.

## The steps

1. **Frame the question** with the planner: the decision, aircraft and loading, operating
   constraints, the places that matter (expert guidance `expert/framing-and-comparing`).
2. **Check the aircraft has a database** (`list_data`). AW139 and B205 have flight tracks and
   vehicle files in this repository but no database, so they cannot be run **[impl]**. Using
   another aircraft's database as a surrogate is a judgment for the developer **[SME?]**.
3. **Build the operation.** For a planner's procedure, use `create_procedure`: a start
   (lat/lon, altitude on the track's datum, ground speed, course) and segments (level, climb,
   descent, speed change, turn, hover). Transitions are flown with limited pull (0.1 g), roll rate
   (10 deg/s) and acceleration (0.5 m/s^2) by default, so the load factor is physical
   **[doc MANUAL: niceops_procedure]**. Give `check_database` to get the states the database would
   clamp. Sparse waypoints through `write_input_file(kind="track")` make load factors that are
   artifacts of the interpolation **[doc MANUAL: Trajectories]**: avoid them.
4. **Check the flight before running acoustics**: `plot(kind="profile")` and the procedure's
   `track_summary`. Is the deceleration where it was meant to be? Does it reach the ground where
   intended? A procedure that would go below the ground is refused **[impl]**.
5. **Choose the physics** for the question (below), and the observers: a grid that contains the
   places that matter and closes the contours of interest, with the named places given as `places`.
6. **Run** (`run_analysis`). Read the `Physics:` line, which states the path, ground model and
   air actually used, and every warning. A warning is part of the answer.
7. **Read and compare** (`get_results`, `compare_runs`, `plot`). Explain differences with the
   state summary (speed, path angle, load factor) and the provenance (which spheres made the
   exposure).
8. **Report** the result with its assumptions, the evidence for how far to trust it
   (`metrics-and-evidence`), and what was not modeled. A quieter operation found this way is a
   **computationally evaluated candidate**, not an approved or flyable procedure until the operator
   and the authorities say so.

## Units and frames

- **Lengths in files and options are feet** unless `units = "m"` is given; `--units` says what the
  files already are and converts nothing **[doc README: Units]**. The state file is always metric.
  Speeds name their unit (`12kt`, `6.2mps`); a bare number is refused **[doc CLAUDE.md]**.
- **The frame.** A WGS84 track sets the origin at its first position unless `--origin` is given.
  Two runs compared on "the same grid" must share `--origin` and `--frame_bearing`, or the same x/y
  are different places; `compare_runs` refuses runs whose frames differ **[impl]**.
- **The shipped AC tracks** (tracks/) are flight-test records in feet along compass bearing 210°;
  wind and compass directions need `--frame_bearing 210` with them **[doc MANUAL: Trajectories]**.
- **The grid** defaults to ±1500 m in 25 m steps around the origin **[doc MANUAL: Observers]**,
  which covers only the last part of a typical approach **[impl, observed]**. `get_results`
  reports the highest level on the grid's edge: a contour that reaches the edge is cut off by it.
- **Altitudes.** A WGS84 track's altitude is on the datum of `--ground_elevation`; z is altitude
  less ground elevation **[doc MANUAL: Trajectories]**. A procedure's `alt` is on the same datum, so
  for an airport give `ground_alt` (or fly altitudes above the field) consistently with
  `--ground_elevation` **[inference]**.

## Choosing the physics

| Choice | Default | When to change it |
| --- | --- | --- |
| Spectral vs broadband | spectral wherever the database has spectra | Broadband only for the demo database or to compare with EAA-based tools. The broadband path has no ground effect and absorbs with the database's build-day air **[doc MANUAL: Broadband and spectral paths]**. |
| Air (T, RH, p) | the vehicle file's, overridden by `humidity`, `temperature`, `pressure` | Always state the site's air. The vehicle files' air is not the site's (B407.json: 280.4 K, 86.1 kPa; S-76D.json gives 300.71 K and a density implying 105.7 kPa) **[impl]**. Humidity is required on the spectral path; a run without it is refused **[doc MANUAL: Errors and refusals]**. |
| Ground | grass, flow resistance 225 kPa s/m^2, Delany-Bazley | Name the surface: the answer is sensitive to it; concrete reads several dB louder than grass on the demo track **[doc MANUAL: Ground effect]**. For grassland Amedee's poles fit variable porosity, sigma_e about 200 **[doc]**. Water, pavement and mixed cover are a judgment **[SME?]**. |
| Receiver height | 1.2 m | Flush plates only to compare with measurements. |
| Wind and refraction | none (still, uniform air) | Needs `atmosphere` or `wind`. Refraction matters most for low sources at long range near grazing; upwind shadows and downwind enhancement **[doc MANUAL: Refraction]**. Costs 3-6 times a straight run **[doc MANUAL: Relative cost]**. |
| Terrain | flat | `--terrain` (a DEM) fits a plane per path; screening only with `--terrain_screening`; refused together with refraction **[doc MANUAL: Terrain; Errors]**. |
| Buildings | none | `--buildings` is a research model with its own limits (urban.md); not for a planning run without the developer **[inference]**. |

**Cost.** A spectral run on the default 14,400-observer grid takes about 3 s of acoustic loop on 8
threads; most runs in this prototype take a second or two **[doc MANUAL: Relative cost; impl]**.
Outputs that need every state (DNL, LAmax, provenance, coverage, histories) disable the exact peak
search and cost more **[doc MANUAL: How much gets evaluated]**. The expert's view of which
accuracy is worth its cost is still to be recorded **[SME?]**.

## What a run's messages mean

- **Exit status 2, `Stopping:`** the whole run was refused (an option, the observers, the first
  database). **Exit 1, `Skipping`**: one trajectory was refused, the rest ran
  **[doc MANUAL: Errors and refusals]**.
- **"states ... take less than half their source from measured spheres"**: those states read
  spheres the database builder extended to other path angles or synthesized as a hover; their
  levels are extrapolated. Only databases that record `condition_origin` can raise it (S-76D,
  AS350); B407, Be206L3, EC130, RO-44 and RO-66 do not record it, so their synthesized hover and
  extended path angles count as measured **[impl]**.
- **Clamped on an axis**: the state lay outside the database's range on that axis and took its
  edge **[doc MANUAL: Choosing spheres]**.
- **"The broadband EAA factor was built at ... and this run's air differs"**: the broadband path
  cannot use the run's air **[impl]**.
