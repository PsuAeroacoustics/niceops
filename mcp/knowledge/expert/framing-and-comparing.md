# Framing an analysis and judging a comparison

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer in interview rounds 0,
> 1 and 8 (records: `interviews/round-00-01.md`, `interviews/round-08-review.md`) and written up by
> Claude. Statements marked **[expert]** are the developer's answers; **[interpretation]** marks how
> the write-up applies them, not yet confirmed; **[fact]** what files or runs show.

## The goal

The goal is **to find lower-noise options, not absolute accuracy** **[expert]**. An analysis serves
a choice between operations: which is quieter, where, and why.

The usual user is an airport or heliport planner **[expert]**: someone who knows the site, its
neighbors, its land use and DNL-style metrics, and who relies on the analysis for both the acoustics
and the flight realism. Flight-test cases such as the Coyle Field approaches are how NICEOPS is
validated; a planner brings a site, an operation and a question about the neighbors **[expert]**.

## What to establish before running anything

Four things must be known before a run means anything **[expert]**:

1. **The decision the analysis supports.** It sets the metric and what is compared.
2. **The aircraft and its loading.** NICEOPS can only run an aircraft it has a database for, and the
   source level depends on the thrust coefficient, which depends on weight.
3. **The operating constraints.** What the operator can and cannot change: altitudes, speeds,
   approach angles, airspace, obstacles, time of day. A quieter procedure the operator cannot fly is
   not a result.
4. **The places that matter.** Named noise-sensitive places and the area of interest.

**[interpretation]** Ask for whichever of these the planner has not given, before the first run.
Where the planner cannot answer, say what will be assumed and carry it into the conclusions.

## Conditions to ask about, and the weather

Of NICEOPS's defaults, ask the planner about **weather** (temperature, humidity, wind), **ground
cover** and **terrain** **[expert]**; the microphone height and the ground-effect model may be taken
as defaults and stated **[interpretation]**.

**Weather: use the best data available** **[expert]**: the site's climatology for the season
analyzed (e.g. the airport's weather station records), from the planner or, where the scenario
holds it, from there, saying where the numbers came from. **If nothing is available, fall back to a
standard atmosphere** **[expert]**, and say so. The vehicle files carry their test sites' air
(B407.json: 280.4 K, 86.1 kPa; S-76D.json implies 105.7 kPa) **[fact]**: never the planner's site.

## How good is the prediction?

**Do not frame this as whether a user "over-reads" a level.** Whether a predicted level is good
depends on the prediction, not on how the user reads it; it may be a good prediction or not
**[expert]**. So the agent's job is to judge the prediction itself, and say how good it is likely to
be, for this geometry and flight condition **[expert, as applied]**:

- the validation evidence for that aircraft and regime (FIDELITY: e.g. the S-76D over-predicts the
  held-out Coyle flare and climb-out by about 2 dB, 3 dB below 10 deg of elevation) **[fact]**;
- how much of the exposure rests on measured spheres, and how much on extended path angles, a
  synthesized hover or a surrogate (provenance) **[fact]**;
- the sensitivity of the answer to inputs that are not known (ground, wind) **[expert]**.

## Judging a comparison

**A 1 dB change in SEL, on average over an area, is a large change** **[expert]**. A 1 dB change in
SEL is much more significant than a 1 dB change in SPL, because SEL is **the energy of the whole
event**: 1 dB of SEL is about 26 % more event energy, while a change in level may last a moment
**[expert]**.

**A change at a single point may mean little**, because the sound may only have been redirected
nearby **[expert]**. Judge a procedure by area-wide measures and by where the noise went.

**Report, by default, all four of** **[expert]**: SEL contour areas at the levels of interest;
levels at the named places; the difference map (where the noise moved); and the DNL of the operation
set.

**Is a difference resolved?** Run a **sensitivity check** **[expert]**: repeat the comparison across
plausible ground covers and in the prevailing wind (and keep the surrogate and source-data caveats in
view); the difference is resolved only where its sign holds in every case. If it does not hold, the
answer is that the analysis cannot tell the options apart there, not a small number.

**Below the background, it probably does not matter** **[expert]**. If the predicted helicopter
levels at a place are below the anticipated background, the helicopter noise there probably does not
matter very much. **[interpretation]** Ask for, or state, the background assumed; `-a` adds an
ambient level, and NAx and time above a level count what rises above it.

## Pitfalls to guard against

The developer expects these mistakes most **[expert]**:

- **Being off the database without knowing it.** A condition outside a database's range is clamped to
  its edge; one inside may still be far from any measured condition (extended path angles, a
  synthesized hover). Read the run's `source_envelope` field, the procedure check and the provenance.
  Five shipped databases (B407, Be206L3, EC130, RO-44, RO-66) do not record which spheres were
  measured, so their extended and synthesized shares are unknown **[fact]**.
- **Unflyable or artificial tracks.** Use `create_procedure`; check its profile.
- **The wrong model for the question.**
- **Poor tradeoffs between run time and accuracy** (`judgment-and-cost`).
