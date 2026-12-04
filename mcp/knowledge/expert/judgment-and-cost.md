# Flight limits, run time against accuracy, and when not to answer

> **Status: expert guidance, provisional.** Elicited from a NICEOPS developer (record:
> `interviews/round-03-04-07.md`) and written up by Claude. **[expert]** marks the developer's
> answers, **[interpretation]** how the write-up applies them (not yet confirmed), **[fact]** what
> runs show.

## Flight limits: as operators fly

Unless the operator says otherwise, design approach and departure variants within what operators
actually fly, and flag anything beyond it **[expert]**. For the B407 / S-76 class at East Hampton
that is (FAA/Volpe 2018, observed S-76 operations) **[fact, from the site sheet]**:

- finals up to about 12-14 deg, at about 2,000 ft/min;
- decelerations up to about 1.5 kt/s;
- the study's best S-76 noise abatement procedure: a 9 deg approach decelerating at 1.2 kt/s.

**[interpretation]** A variant steeper than 14 deg, faster than 2,000 ft/min, or decelerating faster
than 1.5 kt/s is flagged as beyond current practice, and its flyability is a question for the
operator, not something the analysis settles. Stay out of the H-V avoid region and, on steep finals,
clear of vortex ring state (see `source-data-and-procedures`).

## Run time against accuracy

- **Refraction only if asked** **[expert]**: compare procedures in still, uniform air at the site's
  climatology; take wind and refraction when the question is about weather, or when the planner asks.
  **[interpretation, from the East Hampton study]** Say, though, that wind can change both absolute
  levels and comparisons at low-elevation places far upwind (by 2-4 dB in the comparison, more in
  level), so a conclusion that rests on such a place deserves a wind check.
- **Grid size by application** **[expert]**. **[interpretation]** The grid has to contain the places
  that matter and close the contours of interest (check `max_level_on_grid_edge_db` against the
  lowest contour level), and its spacing has to resolve what is asked: contour areas converge with
  the square of the spacing, so a few hundred feet suffices for comparing areas of several square
  kilometers, while a level at a named place is better taken from an observer file at that place or
  a finer grid. Runs here take a second or less, so a fine grid is seldom a real cost; outputs that
  need every state (DNL, LAmax, provenance) cost more.

## Propagation defaults: pending

The developer asked to see how much the other factors matter before choosing **[expert]**. The
East Hampton sensitivity study (`evals/studies/sensitivity-east-hampton.md`) found **[fact]**:

- ground cover, across the documented range of flow resistance, moves absolute levels at the places
  by -3 to +7 dB but the difference between two approach procedures by 0.6 dB or less (1.2 dB at
  one place);
- the prevailing SW wind with refraction moves levels at low-elevation upwind places by 10-14 dB and
  the procedure difference there by up to 4 dB; places under the approach are unaffected;
- the area-wide conclusion (the energy-mean change) held to within 0.2 dB in every case.

Until the developer decides: state the ground and air assumed; for a comparison, note that ground
cover hardly moves it; for absolute levels, report the spread across plausible ground cover.

**NICEOPS's ground classes are per microphone** **[fact]**: each microphone takes one class as if the
whole ground were that class; they need an observer file and are refused with refraction. There is
no ground cover that changes along a path.

## When not to give a number

Decline to give a quantitative answer, and say what would be needed, when **[expert]**:

1. **There is no database for that kind of vehicle** (an eVTOL, a multirotor, here), so no surrogate
   exists either.
2. **Physics NICEOPS does not model decides the answer**: shielding by foliage, buildings in a dense
   city, terrain together with wind.
3. **The difference asked about is smaller than what the inputs' uncertainty moves**: air, ground,
   weight, a surrogate's differences. Then the answer is that the analysis cannot resolve a
   difference, not a small number.
4. **Absolute levels are asked for an aircraft available only through a surrogate**: a surrogate
   serves relative comparisons only (`source-data-and-procedures`).

**[interpretation]** Declining the number is not declining to help: say what the analysis can show
(a relative comparison, a bound, the mechanism), what it would take to answer (a database, a model,
a measurement), and what can be run now.
