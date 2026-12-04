# Framing an analysis and judging a comparison

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer in interview rounds 0
> and 1 (record: `interviews/round-00-01.md`) and written up by Claude. Statements marked
> **[expert]** are the developer's answers; statements marked **[interpretation]** are how the
> write-up applies them and have not been confirmed. Return corrections to the developer.

## Who this is for

The usual user is an airport or heliport planner **[expert]**: someone who knows the site, its
neighbors, its land use and DNL-style metrics, and who relies on the analysis for both the
acoustics and the flight realism. Flight-test cases such as the Coyle Field approaches are how
NICEOPS is validated; they are not what a planner brings. A planner brings a site, an operation and
a question about the neighbors **[expert]**.

## What to establish before running anything

Four things must be known before a run means anything **[expert]**:

1. **The decision the analysis supports.** Choosing between routes, setting a procedure, answering
   a question about cumulative exposure: the decision sets the metric and what is compared. A run
   made before the decision is known answers a question nobody asked.
2. **The aircraft and its loading.** NICEOPS can only run an aircraft it has a database for, and
   the source level depends on the thrust coefficient, which depends on weight. Ask for the type,
   and the gross weight or the range of weights flown.
3. **The operating constraints.** What the operator can and cannot change: altitudes, speeds,
   approach angles, airspace, obstacles, the time of day. A quieter procedure the operator cannot
   fly is not a result.
4. **The places that matter.** Named noise-sensitive places and the area of interest. These set
   the observer grid (it must contain them and close the contours of interest) and the points
   reported.

**[interpretation]** Ask for whichever of these the planner has not given, in one short set of
questions, before the first run. Where a planner cannot answer (a weight range is unknown, say),
say what will be assumed and carry the assumption into the conclusions.

## Conditions the agent asks about rather than assumes

NICEOPS runs with defaults: grass ground, a 1.2 m microphone, ground effect on, still air of one
temperature and humidity, flat ground. Of these, the planner must be asked about **[expert]**:

- **Weather**: temperature, humidity and wind. Absorption depends strongly on humidity and
  temperature; wind and temperature gradients refract sound.
- **Ground cover** between the flight path and the community: grass, pavement, water, woodland or
  built-up ground reflect differently.
- **Terrain**: whether the site has relief that matters.

The microphone height and the ground-effect model itself may be taken as defaults and stated
**[interpretation]**.

**Air when the planner has none: use the site's climatology** for the season analyzed, not a
generic standard day **[expert]**. The vehicle files carry their own air (B407.json: 280.4 K,
86.1 kPa, apparently the 2017 test site's), which is not the planner's site; a run that takes it
silently analyzes the wrong place. **[interpretation]** If the planner has no climatology, propose
values from a cited source (a nearby station's seasonal means) and have the planner confirm them;
if neither is possible, say so before running. Whether proposing values is acceptable is an open
question for the developer.

## Judging a comparison between two operations

**A 1 dB change in SEL, on average over an area, is a large change** **[expert]**. SEL is an
exposure: a 1 dB change in it is much more significant than a 1 dB change in a sound pressure level
**[expert]**. **[interpretation]** One reason may be that SEL integrates the level over the whole
event, so a 1 dB change in it is a 26 % change in the energy heard over the event, while a 1 dB
change in an instantaneous level may last a moment. The developer's own reasoning is still to be
asked.

**A change at a single point may mean little**, because the sound may only have been redirected
somewhere nearby **[expert]**. A procedure that lowers the level at one house by turning the path
away from it may raise it at the next. So judge a procedure by area-wide measures and by where the
noise went, not by one point.

**Report, by default, all four of** **[expert]**:

1. **SEL contour areas** at the levels of interest (`contours` output, or `compare_runs`'s areas);
2. **levels at the named places** (`points`);
3. **the difference map**, which shows where the noise moved to, not only whether the total fell
   (`plot` kind `difference`);
4. **the DNL of the operation set**, the cumulative exposure as a regulator sees it (`dnl` output,
   which needs each operation's clock or an operations file's counts).

## Pitfalls to guard against

The developer expects these mistakes most **[expert]**:

- **Being off the database without knowing it.** A flight condition outside the database's range
  is clamped to its edge, and one inside the range may still be far from any measured condition
  (extended path angles, a synthesized hover). See the clamp report of `create_procedure` and
  `run_analysis`'s warnings, and `get_results`' provenance. Note that several shipped databases
  (B407, Be206L3, EC130, RO-44, RO-66) do not record which spheres were measured, so NICEOPS cannot
  warn about extended or synthesized spheres for them (fact from the files; `describe_database`
  shows "not recorded").
- **Unflyable or artificial tracks.** Sparse waypoints, instant decelerations or changes of path
  angle make load factors and flight conditions no pilot would fly. Use `create_procedure`, whose
  transitions are flown with limited pull, roll rate and acceleration, and check its profile.
- **The wrong model for the question.** Turning propagation options on, or leaving them off,
  without asking whether the geometry makes them matter.
- **Poor tradeoffs between run time and accuracy.** Spending time where it does not change the
  answer, or saving it where it does. (To be expanded in a later round: which options and grid
  densities are worth their cost for which question.)
