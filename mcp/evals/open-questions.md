# Open questions for a NICEOPS developer

> Kept outside the documents the server serves, so agents do not read it. Collected while drafting the guidance (`analyst-guide`, `source-databases`, `metrics-and-evidence`)
> and building the MCP prototype. Each is either a question of judgment the documentation does not
> settle, or a defect found on the way. Answers from the interview rounds are marked in italics.

## Judgment

1. **Surrogate aircraft.** *Answered (rounds 2, 8): similar class, relative comparisons only; S-76D for
   S-76B/C is acceptable.* May a planner's AW139, S-76B/C or AW109 be run with another aircraft's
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
7. **Climatology.** *Answered (round 8): use the best data available; if none, a standard atmosphere.*

8. **Terrain at a gentle site.** At East Hampton (moraine, 0-86 m), `--terrain` raised SEL at
   every place by 0.5-2.8 dB with nothing screened, while warning that most observers had paths
   with a receiver below the mean ground plane, "taken onto it". Is the raise physical, or the
   mean-plane approximation? *Partly answered (round 8): use terrain only with real relief; whether
   the raise is physical is still open.* (`evals/studies/terrain-east-hampton.md`)
9. **Winds.** The summer wind study (`evals/studies/winds-east-hampton.md`) finds still air
   conservative by 0-4.5 dB in the climatological mean, with 10-22 dB shadows at low-elevation
   upwind places. *Answered in part (round 8): do not call still air conservative; wind checks only
   where a conclusion rests on a low-elevation place off the route.*
10. **The S-76D below 45 kt.** Its hover spheres copy a 45 kt level pass, so the deceleration,
   flare and hover are modeled as 45 kt level flight; near a pad that regime dominates exposure.
   *Investigated: on the Coyle approaches below 10 deg elevation, the over-prediction grows with
   the hover spheres' share (+7.9 dB per unit share, CI +5.5 to +10.4). Decided (round 8): the agent
   does not mention it; to be addressed later by a modeling improvement.* (`evals/studies/hover-east-hampton.md`)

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
6. With `--plate_table`, the `Physics:` line still says "receiver 3.937008 ft up" while the log
   says "Receivers: 32 flush on plates" (batch 1, a1 at the expert tier, run
   `coyle-197421-plates`). The summary line an agent reads first misstates the receiver. Found by
   the agent, confirmed from the log.
7. Observer files' headers are never checked for units: `read_observer_file` discards the first
   line unread (`skip_first_record=true`), so `id,x_m,y_m,z_m` runs under `--units ft` silently,
   although MANUAL "Units" says a header naming its unit is checked. (Found writing held-out case
   B2-08; confirmed in src/niceops.cpp.)
8. Without `-v`, niceops takes the demo case's `S-76D.json`, not the vehicle a database records;
   only the vehicle-mismatch check stops an EC130 run. The MCP server's `list_data` note ("vehicle
   files are optional when the database records its own") is therefore wrong, and the server, which
   closes the demo defaults for tracks and databases, does not close this one; `write_input_file`
   has no vehicle kind. (Found writing held-out case B2-11; confirmed.)
9. With B407.json and no humidity, the `Physics:` line says "20 % RH (default, not given)" just
   before the run is refused for having no humidity.
