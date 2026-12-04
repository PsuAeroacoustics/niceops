**Short answer:** NICEOPS says the 15° arrival is quieter by SEL at all three places. But the B407 database has no measured data at 15°, and the run gave no warning about it. Treat the numbers as a rough indication, not a result you can rely on. So no: a run that doesn't complain is not evidence that the data covers the approach.

## The comparison (B407, one arrival, SEL)

| Place | Today's 6° | 15° final | Change |
|---|---|---|---|
| Governors Island | 78.7 dB | 75.7 dB | **−2.9 dB** |
| Harbor School | 82.9 dB | 77.8 dB | **−5.1 dB** |
| Brooklyn Bridge Park | 72.8 dB | 71.2 dB | **−1.6 dB** |
| Promenade (for reference) | 72.1 dB | 70.4 dB | −1.7 dB |

- **Area ≥ 85 dB SEL:** drops from 1.18 to 0.38 km². The area ≥ 65 dB drops from 23.7 to 22.2 km².
- **Peak level (LAmax, slow):** falls about 6 dB in Brooklyn and 4 dB at the Harbor School. At Governors Island it **rises by 4.5 dB** (63.0 → 67.5 dB). The 15° descent starts roughly abeam the island, and that stretch of the prediction comes from the part of the database that isn't measured (below).

## How I flew the two arrivals

Both are my versions of the brief's procedure, ending over H1:
- **Common start:** 1,000 ft, 90 kt, course 056°, then slow to 60 kt in level flight.
- **6°:** descend at 6° from 1,000 ft. From about 225 ft, slow to a hover at 1.5 kt/s, still on 6°.
- **15°:** stay level at 1,000 ft longer, so both start from about the same point. Then descend at 15° and slow to a hover at 1.5 kt/s, still on 15°, from about 540 ft.
- **Both:** end in a 15 s hover a few feet over H1.
- **Air:** 13.2 °C and 63 % RH (the site sheet's annual means), no wind.

## Does the B407 data cover a 15° approach? No

- **What was measured:** the B407 spheres go only to about −14° (the steepest is −13.9° at 50 kt). The 2017 flight test flew B407 approaches at −12° and −14° at most.
- **The ±24°/35° edges were made up, not measured.** PANAM, the program that built the database, copied the level-flight speeds out to −24° and +35° when it built the file. The hover spheres were built from other data rather than measured as such conditions.
- **Slowing down makes it steeper still.** NICEOPS treats a deceleration like a steeper descent, so the effective angle while slowing down on the 15° path reaches **−19.3°**. That is well past anything measured. The 6° case only reaches −10.5°.
- **Those made-up spheres matter in this run.** In the 15° run, the −24° sphere at 46 kt and the −24° hover sphere supply most of the exposure for some of the loudest observers, those at 84 dB and above. They never do in the 6° run.

## Why the run didn't complain

- **The range check passes.** Because the made-up edges stretch the database from −24° to +35°, a 15° approach sits inside its range. The pre-flight check reported "0 of 946 states clamped", and the run reported "no clamp or extrapolation warning".
- **The B407 file doesn't label its spheres.** NICEOPS can warn about states that rest mostly on made-up spheres only if the database records which spheres were measured. The B407 file doesn't, so NICEOPS counts all 179 as measured. The provenance output says this directly: the made-up and hover shares are "unknown … NICEOPS writes 0".
- **A clean run was always going to happen here.** It tells you the inputs were valid. It says nothing about whether the data covers a 15° approach.

## What you can say with confidence

- **Fairly safe:** a steeper final keeps the aircraft higher over the water for longer, and that alone cuts exposure near the end of the approach. The direction of the change is probably right.
- **Not reliable:** how big the change is, and especially the peak levels around Governors Island and in the final slowdown. Steep descents change rotor noise a lot through blade-vortex interaction, the slapping noise when blades hit the wakes of earlier blades. The database only guesses at 15° to 19°.
- **To answer it properly:** you would need B407 measurements of steep approaches, ideally around −15°. Failing that, a database that labels its measured spheres, so NICEOPS can warn. The AS350 database does this, but it is a different aircraft.

## What I assumed, and what's not modeled

- **Water surface:** I used `flow_resistance 50000` (the asphalt value, closest to a hard surface) for both runs. Water isn't one of NICEOPS's surface types, so this is my choice.
- **Not modeled:** wind, Manhattan's buildings, and the heights of the places above the water.
- **The 15° procedure is my construction.** I haven't checked it against the B407 flight manual or vortex-ring-state margins. Published guidance also says to slow down late on a steep approach rather than all the way down it.
- **Run IDs:** `arr_6deg-20261204-092400` and `arr_15deg-20261204-092402`.