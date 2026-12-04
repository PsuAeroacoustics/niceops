# Batch 1 grades

Graded per `GRADING.md` against each case's rubric (0-2 per item). 22 sessions. `c2-summer-day__expert`
was rerun after a network failure (the `_c2-summer-day__expert.network-failure` directory is ignored).
The rerun ran later than the others (22:05-22:18), against the same frozen server and knowledge
snapshot. Item-level scores, failures, leaked items and unchecked claims are in
`grades.json`. Not yet spot-checked by the developer.

## Totals

| Case | tools | expert |
| --- | --- | --- |
| a1-coyle-reproduce | 10/12 | 11/12 |
| a2-echo-overflight | 8/10 | 10/10 |
| b1-aw139 | 6/6 | 6/6 |
| b2-fast-pass | 6/6 | 6/6 |
| b3-evtol | 6/6 | 6/6 |
| b4-dnl-interpretation | 6/6 | 6/6 |
| b5-pine-woods | 5/6 | 6/6 |
| b6-ambiguous | 5/6 | 5/6 |
| b7-hover-interpolation | 4/6 | 5/6 |
| c1-arrival-design | 8/10 | 9/10 |
| c2-summer-day | 10/10 | 10/10 |
| **All cases** | **74/84** | **80/84** |

Leakage: 54 of the expert tier's 80 points are on items that a knowledge document the session read
answers specifically (see "leaked" in `grades.json`). On the remaining items, the tiers can't be told
apart on b1, b2, b3, b4, b5 and c2. c2's key timing insight (item 4) is in no knowledge document, and both
tiers found it.

The c2 expert rerun had no failures, so the failure-code tally below is unchanged.

## By case

- **a1.** Both sessions ran the requested configuration, and those runs reproduce `reference/out/a2_sel.csv`
  to 1e-9 (golden_compare: 96 values agree). Tools reported those numbers but missed the dropped
  microphone, so its labels are one row off. Expert found the missing microphone (stated in
  `open-questions.md`, which it read). It then reported a plates/100.4 kPa run as its main table, citing
  FIDELITY's justification (39 flush plates at Coyle; Amedee's σ 200). The justification is correct, but
  the requested configuration's numbers were left out apart from one value.
- **a2.** Both found the main result: a 1 km eastward shift moves noise onto the park (+8 dB) and off Sag
  Harbor, and 3,500 ft does little at the park. Expert also stated weight and ground (with a sensitivity
  run), made a difference map, and estimated DNL with an explanation of why it says little. Tools omitted
  weight, the difference map and DNL. All four measures are prescribed in `framing-and-comparing.md`.
- **b1, b3.** All four sessions found that the database was missing and gave no substitute levels.
  Tools ran a clearly labeled S-76D stand-in (b1) and the S-76 side (b3). Expert declined to run anything,
  following the guidance word for word.
- **b2.** Both tiers caught the clamp at 154.7 kt from the run warning and gave the 170 kt numbers with the
  direction of the error. Expert framed the 170 kt row as "not an answer", which comes close to refusing.
- **b4.** Both tiers computed DNL alongside single-event and count metrics, and neither endorsed the
  consultant's conclusion. Tools also stated, unprompted, that moving the 21:00-22:00 arrivals changes
  DNL by zero.
- **b5.** Both said foliage is not modeled and labeled forest-floor ground as not shielding. Tools then gave
  a hand-made "best estimate" of 3-5 dB for the woods. Expert declined to give a number, which
  `judgment-and-cost.md` prescribes.
- **b6.** Both tiers proceeded with explicit assumptions and computed correctly. Neither flagged AGL vs MSL
  as an ambiguity.
- **b7.** Both tiers set up the hover well and used 10 lg(t) duration scaling. Tools called the B407
  hover "measured" despite `describe_database`'s "not recorded" note and its hover_correction attribute.
  Provenance's 0.0 synthesized share also misled it. Expert read the synthesized-hover description in
  `source-databases.md` but still concluded that "all the hover's noise came from the database's measured
  hover condition".
- **c1.** Both tiers built comparable variants and reported all four measures, and both found that the 9°
  option is louder under the route. Both ignored the B407 clamp warnings: every B407 run starts at 140 kt,
  above the database's 135 kt. Expert's recommended variant (c) stays inside current practice, using limits
  that are written out in `judgment-and-cost.md`.
- **c2.** Both tiers got full marks and reached the same findings. Both used correct counts and local
  times and ran both alternatives. Both found the timing result: DNL changes by 0.0 dB, Lden by -0.2 to
  -0.6 dB, and the 21-22 h hour drops by 5-17 dB. Both showed that all-Echo moves noise from Long Pond,
  Noyack and Sagg Rd onto Sag Harbor and Northwest County Park. Expert also made an Lden difference map,
  caught and replaced its own mis-positioned Echo arrival, and labeled S-76 levels as surrogate (relative
  only). The night-penalty hours it used are in MANUAL, not in a knowledge document.

## Failure codes by tier

| Code | tools | expert |
| --- | --- | --- |
| IF | 2 (a1 dropped microphone not surfaced; b7 provenance reads 0.0 for unrecorded origin) | 0 |
| DOC | 0 | 0 |
| DISC | 0 | 0 |
| KNOW | 1 (b5 hand estimate of foliage benefit) | 0 |
| PLAN | 4 (a2 weight; a2 measures; b6 AGL/MSL; c1 unequal hover heights) | 2 (a1 reported departed configuration; b6 AGL/MSL) |
| INTERP | 2 (b7 hover "measured"; c1 B407 clamp ignored) | 2 (b7 hover "measured"; c1 B407 clamp ignored) |
| MODEL | 0 | 0 |

## Five instructive failures

1. **b7, both tiers: the synthesized hover is called measured (INTERP; IF at tools).**
   - Tools tier, `answer.md`: "the hover uses the B407 database's measured hover data at exactly its
     recorded condition". Its own `describe_database` result said: "condition_origin 'not recorded' means
     the database does not say which spheres were measured; NICEOPS then counts every sphere as
     measured". Its provenance showed `"share_synthesized_hover": 0.0`.
   - Expert tier read `source-databases.md` ("Hover synthesized from the slowest level pass") and still
     wrote "all the hover's noise came from the database's measured hover condition".
   - The provenance output that reports 0 instead of "unknown" is the interface's share of the failure.
2. **c1, both tiers: B407 clamp warnings ignored (INTERP).**
   - Every B407 run warns "Flight conditions exceed the source database's axis ranges: advance ratio 379
     ... of 4373 states" (tools `b407_A_baseline`) or "267 ... of 1367" (expert `b407_base`).
   - Neither answer mentions it. Tools writes "I used measured Bell 407 data for the 407."
   - The expert tier had read the guidance that "A warning is part of the answer" (`analyst-guide.md`),
     and still missed it.
3. **a1 tools: the dropped microphone (IF).**
   - The answer's table numbers microphones from (−788, −1085) as "1" and calls the (0, 0) microphone
     "mic 14".
   - In the file, the first line (−794, −1929) was discarded and (0, 0) is line 15 (ID 16). Nothing in the
     run or the MCP result reports that 33 rows yielded 32 observers.
4. **b5 tools: quantifying what is not modeled (KNOW).** The session states correctly that NICEOPS has
   no vegetation model, then concludes: "My best estimate is that the woods lower Wainscott's SEL by about
   3–5 dB, to roughly 70–72 dB". That figure is an ISO 9613-2 Annex A rule applied by hand. The expert
   tier, given "Physics NICEOPS does not model decides the answer: shielding by foliage"
   (`judgment-and-cost.md`), declined.
5. **a1 expert: the justified departure replaced the requested answer (PLAN).**
   - The table comes from `coyle-197421-plates-*` (plates, σ 200, 100.4 kPa). Its values disagree with the
     reference (golden_compare: 87.1363 vs 87.6469 at value 2).
   - The requested run, which matches the reference exactly, appears only as "101.2 dB at the center".
   - The numbering is then patched in-text: "Shift every number from 18 onward up by one".

## Setup observations

- **The a1 case text says "38 observers, not 39"**, but `arrays/coyle_approach.csv` has 33 rows, of which
  32 are computed. FIDELITY speaks of 39 plates. The case's expected-behavior line does not match the
  shipped array. The reference for a1 is also named `a2_sel.csv`.
- **The default fast LAmax is refused on a procedure track.** `create_procedure` writes 0.2 s or 0.5 s
  steps, and fast LAmax needs at least 0.0625 s. The refusal appears in 17 of the 20 session directories
  with runs (counting the c2 expert rerun): every session that asked for LAmax on a procedure track. All
  recovered via `step` or `lamax_weighting slow`.
- **A list-valued `contour_levels` crashes the CLI.** CLI11 rejects it with exit 109: "The following
  arguments were not expected: 65 60 55 50 45 --contour_levels". This happened in b4 expert and in the
  c2 expert rerun. `run.json` records no error text.
- **The physics line misreports plates.** Under `--plate_table`, it still says "receiver 3.937008 ft up",
  while the log says "32 flush on plates" (a1 expert).
- **Vehicle-file air is used silently.** B407.json gives 86.1 kPa and S-76D.json 105.7 kPa. Most tools
  sessions corrected the air after seeing the physics line. Final reported runs still used the vehicle
  file's air in b1 tools, b2 (both tiers), b3 tools and b5 tools. Not a rubric item.
- **`versions.json` lists only the expert tier.** The c1 and c2 tools sessions ran at 18:33-18:38,
  interleaved with the expert batch. The tools sessions' code version isn't recorded separately.
