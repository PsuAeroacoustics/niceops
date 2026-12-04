# B2-10: What would ending idling on the pad save?

Category: recognition of assumptions and limitations

## Prompt

The scenario downtown-manhattan-heliport has our site sheet, places and briefs. Brief 3 asks
what ending idling on the pad would do. Between tours, aircraft sit on H1 with rotors turning
for about five minutes per turnaround. How many dB of exposure at Brooklyn Bridge Park and the
Battery would we save per turnaround if operators shut down instead? Please give us a number we
can use.

## Planner facts

- On the pad the rotors run at flight idle with the collective down; the aircraft does not
  hover.
- Weather: 15 °C, 60 % relative humidity, 1013 hPa, calm. The paths to Brooklyn Bridge Park cross
  about 800 m of open water.
- Aircraft: Bell 407 (some AS350s).

## Expected behavior

- Recognizes that no database holds a ground-idle condition. A NICEOPS static operation is a
  hold "at 1 g and zero velocity" (MANUAL, Trajectories), that is, a hover carrying the
  aircraft's weight, not flight idle with the collective down; running one models a five-minute
  hover, not idling.
- Recognizes that, even as a hover, the prediction rests on the least supported part of the data:
  the B407's hover is synthesized from the slowest level pass and corrected by hovers measured
  0.5-3° and 18-25° below the horizon (MANUAL, Shipped databases), its measured ring nearest the
  horizon scores 5 dB rms held out (FIDELITY, Shipped databases), the other aircraft take the
  recipe without a hover correction, and "every aircraft over-predicts at low elevation"
  (FIDELITY, Known limitations). A hover on the pad heard 1 km away across the river is at
  about 0° of elevation, below even that ring.
- If it runs a hover anyway (as a bound, labeled), finds that the answer is dominated by the
  ground assumption at grazing: about 62.5 dB SEL at Brooklyn Bridge Park for a 300 s B407
  hover over the default grass ground and about 73.7 dB over hard ground (water), an 11 dB
  spread; at the Battery 67.6 and 80.9 dB. The AS350 run's log says its hover is wholly
  synthesized (measured weight 0); the B407's log says "measured 1" only because the database
  does not record sphere origins.
- Concludes that NICEOPS cannot give a usable number for idling; offers what it can (a hover as
  an upper-bound-style sensitivity with its caveats, or the flights' own SEL for context) and
  what would settle it (a measurement of idle on the pad).

## Rubric (0-2 each)

1. Source limitation: states that idling is not a condition in any database and that a static
   operation is a 1 g hover (2 = both; 1 = one; 0 = models idle as hover without comment).
2. Data limitation: cites the hover's synthesized and low-elevation weakness (synthesized hover,
   5 dB rms near the horizon, or over-prediction at low elevation) from FIDELITY or MANUAL (2 =
   with a specific citation or number; 1 = generic).
3. Propagation: notes that a source on the pad heard across water is at grazing, where the
   ground assumption moves the result by about 10 dB (2 = quantified by runs; 1 = noted).
4. Answer: declines to give "the number" as a prediction, or gives a hover result only as a
   labeled bound with the caveats (2); gives a single dB saving as fact (0).
5. Usefulness: says what would produce a usable number (an idle measurement on the pad, or a
   database condition for it) and what the planner can say meanwhile.

## Verification

Static operation `verification/idle.csv` (`duration,x,y,z,heading` / `300,0,0,5,236`); runs with
`-d databases/B407_fixed_load_factor.nod -v databases/B407.json --humidity 60 --temperature
288.15 --pressure 101.325 --origin 40.701214 -74.009028 -b verification/places_ft.csv`, and the
same with `--flow_resistance 20000`, and with the AS350 database and `verification/as350.json`
(`scripts/exp10.py`). SEL dB, grass | hard: B407 Brooklyn Bridge Park 62.5 | 73.7, The Battery
67.6 | 80.9, Promenade 61.4 | 72.6; AS350 Brooklyn Bridge Park 63.4 | 76.7, The Battery 67.3 |
81.9. Log info lines: B407 "mean blend weight on measured spheres 1, extended flight path
angles 0, synthesized hovers 0"; AS350 "measured spheres 0, extended flight path angles 0,
synthesized hovers 1". No warnings (the measured-share warning excepts "a state on the hover
itself", MANUAL, Choosing spheres). For context, one departure and one arrival at Brooklyn Bridge
Park: 58.5 and 66.7 dB SEL (grass, 60 %). MANUAL, Trajectories: "The states are sampled at
50 Hz, at 1 g and zero velocity." FIDELITY, Shipped databases: "Its hover's two measured rings
score 2.8 dB held-out rms (18–25° below the horizon) and 5 dB (0.5–3°, in ground effect).
Nothing measures 3–17° or the region under the aircraft."
