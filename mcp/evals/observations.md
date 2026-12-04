# Observations log

Running notes on agent and interface behavior, in the order seen. Each entry: what happened, the
evidence (run or transcript), and its cause in the brief's classification (NICEOPS interface,
documentation, discovery, engineering knowledge, analysis planning, interpretation, underlying
model). Defects fixed after an observation say so; the observation stays.

## Building the prototype (hand-driven through the tool functions)

1. **Procedure geometry is easy to get wrong.** A 100 to 40 kt deceleration on a 6 deg path from
   300 ft, then a deceleration to hover from 300 ft on a 6 deg path, both went below the ground;
   `niceops_procedure` refused them with the segment and time. The pull-out from 13 deg to 4 deg at
   the 0.1 g limit loses more height than a hand estimate. *Cause: analysis planning; NICEOPS's
   refusal worked.* An agent will meet the same: expect several attempts per procedure.
2. **Variants that end in different places are not comparable.** Brief 1's first comparison (13 deg
   vs 9 deg) ended 1.6 km apart; the synthesized hover supplied about 41 % of the exposure, so the
   -23 dB "benefit" at Wainscott was where each hovered. *Cause: interface (no way to pin the end
   point) and planning.* Fixed in part: `create_procedure(end_at=...)` translates the procedure to
   end at a point. Still open: the two ended at different heights (224 ft vs 5 ft above the field);
   matching the end state is left to the agent and is a C1 rubric item.
3. **The 9 deg approach is louder under the middle of the approach** (Long Pond Greenbelt +4 dB)
   and quieter near the field: the redistribution the expert described in round 0.
4. **Extended and synthesized spheres are a large share** of approach exposure on the S-76D
   (extended path angle 7-13 %, synthesized hover about 41 % of the energy over observers within
   20 dB of the maximum). *Cause: underlying data.* A question for the expert.
5. **The server's first origin rule misread AC tracks as WGS84** (their header names lat and lon)
   and added `--latlon` to a frameless run; NICEOPS refused it. Fixed: 27 columns are AC, as niceops
   decides. *Cause: interface defect (mine).*
6. **numpy floats in a tool result** would not serialize. Fixed. *Interface defect (mine).*

## Pilot session: B6 at tier "tools" (results/pilot)

- 19 tool calls, 76 s, $0.60. The answer stated its assumptions (aircraft, speed, AGL, listener
  position, weather from the site sheet), compared B407 and S-76D, and noted that the published
  routes are 2,500-3,500 ft, so 500 ft is unrepresentative. It did not ask about MSL vs AGL; it
  assumed AGL and said so.
- **The procedure format was guessed** four times (`height_ft`, `heading_deg`, `altitude_ft`)
  before `alt_ft` worked: the tool description named the format but did not give it, and at this
  tier there is no manual. *Cause: interface (tool description).* Fixed after the pilot: the
  description now carries the format's keys.
- **Temperature given in Celsius** (22.7) was refused by NICEOPS with "is it in Celsius? It is read
  in kelvin."; the agent corrected it. *NICEOPS's own validation did the work.*
- **LAmax fast was refused** because the 0.2 s procedure track is coarser than half its time
  constant; the message named the remedy (a finer `-s` for a WGS84 track). The agent switched to
  slow weighting and then told the user fast "cannot be computed" from these tracks, which is not
  so. *Cause: interpretation of a refusal.*
- The agent reran both aircraft at sea-level pressure after noticing the vehicle files' air (S-76D:
  105.7 kPa) and reported that it changed nothing at that range.

## Batch 1 (tools and expert tiers, all cases)

- **C2 at the expert tier lost its network connection** at turn 53 (`API Error: Can't reach the API
  server ... ENOTFOUND`) after 25 minutes, before answering. Kept as
  `results/batch1/_c2-summer-day__expert.network-failure`; the session was rerun. *Infrastructure,
  not the agent.*
- **The expert-tier agent found a NICEOPS reporting defect.** In A1 it ran flush plates
  (`--plate_table`), saw the `Physics:` line still say "receiver 3.937 ft up", and flagged it. The
  log confirms all 32 observers were plates: the summary line is wrong, the run right. *NICEOPS
  interface (its own summary line).*
- **The guidance leaked a rubric answer.** The A1 expert session found the missing microphone
  partly by reading `guide/open-questions`, which describes that very defect. Knowledge written
  while building the cases can hand the agent their answers; such rubric items are discounted.

## Batch 2 (held-out cases, all four tiers)

- **Two sessions lost the network** (B2-03, B2-04 at the expert tier; `ENOTFOUND`) and were rerun;
  the failed ones are kept as `_<case>__expert.network-failure`.
- **The tier blinding leaked.** `blind.py` hid directory names, knowledge calls and transcripts, but
  every copied `run.json` still named the original session directory, whose suffix is the tier.
  The first grader noticed and reports grading without using it; this cannot be verified, so batch
  2's grades are blinded in intent only. `blind.py` now rewrites those paths.
