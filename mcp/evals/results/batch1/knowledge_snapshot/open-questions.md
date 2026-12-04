# Open questions for a NICEOPS developer

> Collected while drafting the guidance (`analyst-guide`, `source-databases`, `metrics-and-evidence`)
> and building the MCP prototype. Each is either a question of judgment the documentation does not
> settle, or a defect found on the way. None has been answered yet.

## Judgment

1. **Surrogate aircraft.** May a planner's AW139, S-76B/C or AW109 be run with another aircraft's
   database (S-76D for an S-76B/C; B407 for a single-engine light helicopter)? If so, which pairs,
   and how should the result be qualified?
2. **Blending across regime changes.** Is barycentric blending across a decelerating descent's
   BVI conditions adequate for comparing approach procedures, given the measured conditions each
   database holds?
3. **Extended path angles.** Every database stores -24 to +35 deg; the measured range is narrower.
   How far should a steep approach (9-14 deg, as flown at East Hampton) be trusted on each database?
4. **Weight.** How far should a database be trusted at a gross weight unlike the test aircraft's
   (the load-factor law at 1 g; C_T scaling of the level)?
5. **Ground cover.** What flow resistance and impedance model for water, pavement, woodland and
   mixed suburban ground at a planning site?
6. **Relative trust.** Does a comparison between two procedures share the database's error when
   one leans more on extended or synthesized spheres?
7. **Climatology.** When the planner has no site climatology, may the agent propose cited values
   for the planner to confirm?

## Defects or surprises found

1. `arrays/coyle_approach.csv` has no header line, and NICEOPS always discards an observer file's
   first line, so microphone 1 is silently dropped in any run with that array.
2. `B407.json` carries 280.37 K and 86.1 kPa (apparently the test site's air); `S-76D.json`
   carries 1.225 kg/m^3 at 300.71 K, which implies 105.7 kPa. A run that does not override the air
   uses them silently (the `Physics:` line states them).
3. Five of the six 2017 databases (B407, Be206L3, EC130, RO-44, RO-66) do not record
   `condition_origin`, so NICEOPS counts their extended and synthesized spheres as measured and
   cannot warn about them; `--provenance_file`'s extended/synthesized shares read zero for them.
4. `niceops_procedure --check` reports clamps but not reliance on extended or synthesized spheres.
5. Without `-t` and `-d`, niceops silently runs the demo track and database (the MCP layer now
   requires both).
