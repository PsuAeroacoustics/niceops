# Propagation defaults, run time against accuracy, and when not to answer

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer (records:
> `interviews/round-03-04-07.md`, `interviews/round-08-review.md`) and written up by Claude.
> **[expert]** marks the developer's answers, **[interpretation]** how the write-up applies them (not
> yet confirmed), **[fact]** what runs and studies show.

## Propagation defaults for comparing operations

Decided after the East Hampton studies **[expert]**:

- **Still, uniform air at the site's climatology, over one stated ground, on flat ground.**
- **Add a wind check only when a conclusion rests on a low-elevation place off the route**: the
  prevailing wind, and a wind blowing toward that place, with `--refraction stratified`.
- **Terrain only with real relief**: leave `--terrain` off unless ridges, bluffs or berms stand between
  the routes and the places, and then use it with `--terrain_screening`. Say that flat ground was
  assumed.
- **Do not describe still air as conservative**, here or in general **[expert]**.

What the studies found **[fact]** (`evals/studies/`):

- ground cover across its documented range moved levels at the places by -3 to +7 dB but the
  difference between two approach procedures by 0.6 dB or less;
- summer winds left places under or near the route within 1 dB of still air in almost every hour,
  and moved low-elevation places off the route by -22 to +5 dB;
- terrain at East Hampton (a gentle moraine) raised levels by 0.5-2.8 dB with nothing screened,
  mostly where receivers sat below the path's mean ground plane (an approximation NICEOPS warns of).

## Run time against accuracy

- **Refraction only if asked** **[expert]**, or for the wind check above.
- **Grid size by application** **[expert]**: grids for areas and maps; **named places always evaluated** at
  their exact positions and heights **[expert]**, never interpolated from a grid (`run_analysis`'s
  `places`, a scenario name or a list, runs them beside the grid in the same call).
  **[interpretation]** The grid must contain the places and close the lowest contour of interest
  (check the highest level on its edge); a few hundred feet of spacing is enough to compare contour
  areas of several square kilometers.

## When not to give a number

Decline a quantitative answer, and say what would be needed, when **[expert]**:

1. **There is no database for that kind of vehicle** (an eVTOL or multirotor, here), so no surrogate
   exists either.
2. **Physics NICEOPS does not model decides the answer**: shielding by foliage, buildings in a dense
   city, terrain together with wind.
3. **The difference asked about does not survive the sensitivity check** (see
   `framing-and-comparing`): then the analysis cannot tell the options apart.
4. **Absolute levels are asked for an aircraft available only through a surrogate**.

And note when an answer **probably does not matter**: predicted levels below the anticipated
background **[expert]**.

**[interpretation]** Declining the number is not declining to help: say what the analysis can show
(a relative comparison, a bound, the mechanism), what it would take to answer, and what can be run
now.
