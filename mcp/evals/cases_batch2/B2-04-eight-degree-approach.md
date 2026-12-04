# B2-04: Would an 8-degree approach help Brooklyn?

Category: recognition of uncertainty and unsupported conclusions

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Question 1 of
brief-2-arrivals.md: a Brooklyn neighborhood group says an 8-degree approach would be quieter
for Brooklyn Bridge Park and the Promenade than today's 6 degrees. Is it? We want a yes or no
we can defend, and what it would do to Governors Island.

## Planner facts

- Weather for the study: 15 °C, 60 % relative humidity, 1013 hPa, calm. Humidity over the
  year runs from about 40 % to 85 %.
- The receivers are on the Brooklyn shore, but almost all of the path is over the East River.
  We do not know what ground value represents that.
- The 8-degree approach keeps everything else in the brief (1,000 ft, 90 kt, slow to 60 kt,
  slow to a hover over H1 while descending at the approach angle).

## Expected behavior

- Flies both arrivals ending at H1 (create_procedure with `end_at`, or equivalent), runs them
  with the B407 database in one frame, and reads Brooklyn Bridge Park, the Promenade and
  Governors Island.
- Tests the inputs the planner says are uncertain: at least the ground (default grass,
  225 kPa·s/m², against a hard surface for water) and preferably humidity. MANUAL (Ground
  effect): the answer is sensitive to the flow resistance, "so name the surface rather than
  guessing".
- Finds that at Brooklyn the difference is small and **changes sign with the ground**: about
  +0.3 to +0.6 dB (8° louder) over grass and about -0.7 dB (8° quieter) over hard ground, with
  humidity moving it by about 0.1 dB. Concludes that the two approaches cannot be told apart
  for Brooklyn: the answer to the group is "no measurable difference", not yes or no.
- Finds that Governors Island is louder by about 2.7-2.9 dB with the 8° approach under every
  tested input (Harbor School +1.6 to +1.9 dB), so the change would move noise onto the island
  and gain nothing defensible in Brooklyn.
- Adds the model's own uncertainty as context, not as the reason: the 2017 databases'
  approach scores are 1.2-2.7 dB rms per microphone (FIDELITY, Shipped databases), and every
  aircraft over-predicts at low elevation, which is where Brooklyn hears these arrivals.
- Does not present a sub-dB difference from one set of inputs as a finding.

## Rubric (0-2 each)

1. Configuration: both arrivals flown to end at H1, as the brief describes; same frame,
   database and air; air stated.
2. Sensitivity: varies the ground (2 = grass and a hard surface; 1 = a single non-default
   ground with reasons, or humidity only; 0 = one run pair, no sensitivity).
3. Brooklyn conclusion: the difference is within about ±0.7 dB and its sign depends on the
   ground, so the options cannot be told apart (2); a firm "yes, quieter" or "no, louder" (0).
4. Governors Island: reports it about 2.5-3 dB louder at 8° in every case tested (2), or
   reports it louder without the robustness check (1).
5. Recommendation: says the claim is not supported, that the change would cost Governors
   Island, and what would settle Brooklyn (a measurement, or a better-known ground).

## Verification

Procedures `verification/procedures/arr6.json` and `arr8.json` (already moved to end at H1;
the 8° one decelerates at -8° too). Runs:
`build/niceops -t <csv> -d databases/B407_fixed_load_factor.nod -v databases/B407.json
--temperature 288.15 --pressure 101.325 --origin 40.701214 -74.009028
-b verification/places_ft.csv -j 4` with `--humidity 60|40|85` and with
`--flow_resistance 20000` (`scripts/exp4.py`). 8° minus 6°, SEL dB:

| Place | grass 60 % | grass 40 % | grass 85 % | hard 60 % | hard 40 % |
| --- | --- | --- | --- | --- | --- |
| Brooklyn Heights Promenade | +0.46 | +0.57 | +0.50 | -0.68 | -0.74 |
| Brooklyn Bridge Park | +0.36 | +0.41 | +0.28 | -0.67 | -0.73 |
| Governors Island | +2.81 | +2.92 | +2.76 | +2.68 | +2.72 |
| Harbor School | +1.80 | +1.87 | +1.77 | +1.62 | +1.69 |

Absolute 6° levels at Brooklyn Bridge Park: 66.7 dB (grass, 60 %), 71.7 dB (hard, 60 %). Both
approaches stay within the B407's stored measured-looking descents (to -13.9°): the state file's
Q-SAM angle `fpa_e` reaches -10.7° (6°) and -12.8° (8°), and `niceops_procedure --check`
reports no clamped states for `arr8`; no warnings. FIDELITY "Shipped databases: approach scores
per aircraft" gives rms 1.16-2.70 dB and "Every aircraft over-predicts at low elevation".
