I ran it: a 2-minute B407 hover at 50 ft is about **60–65 dBA at 300 m and 41–45 dBA at 1 km**. Limiting hover time looks worth pursuing for homes near the pad, but it is marginal at 1 km.

## Levels from the 2-minute hover alone

The level is steady while the aircraft hovers, so the maximum level (LAmax) and the event's total exposure (SEL) are simply related: SEL = LAmax + 10·log(120 s), about 21 dB more. The range below comes from 12 directions around the pad:

| Distance | Level during the hover (LASmax) | SEL of the 2-min hover |
|---|---|---|
| 300 m | 60–65 dBA | 81–85 dB |
| 1 km | 41.5–44.5 dBA | 62–65 dB |

- **Direction:** the loudest side is to the south-southwest, roughly 70–130° to the right of the nose (I assumed the nose points 111° true, the heading at the end of an arrival from the west). The quietest side is about 4.5 dB lower. Which direction a given house faces is therefore worth about ±2 dB.
- **Hover time:** each halving of the hover cuts the hover's SEL by 3 dB. Going from 120 s to 15 s cuts it by 9 dB.

## Is a hover limit worth it?

To answer this I compared the same arrival with a 15 s hover and with a 120 s hover. The arrival was a 6° approach from the west-northwest, slowing at 1 kt/s to a hover at the pad. Shown as SEL for the whole arrival, 15 s → 120 s:

| Place | 15 s hover | 120 s hover | Change |
|---|---|---|---|
| 300 m N / E / S (away from the approach path) | 76.6–80.5 dB | 82.4–86.0 dB | **+5 to +5.8 dB** |
| 300 m W / NW (under the approach) | 88.8–91.2 dB | same | 0 |
| 1 km N / E / S | 63.4–67.3 dB | 65.9–69.3 dB | +1.5 to +2.5 dB |
| 1 km W / NW (under the approach) | 81 dB | same | 0 |

- **At 300 m, away from the approach path,** the hover makes up most of the arrival's noise exposure. A 2-minute hover adds about 5–6 dB of SEL. The expert guidance treats a 1 dB change in SEL as large, so this is a substantial lever. The peak level doesn't change, because the hover (60–65 dBA) is about as loud there as the approach overhead; what a limit cuts is how long the noise lasts.
- **At 1 km** the hover adds 1.5–2.5 dB of SEL off the approach path and nothing under it. At 41–45 dBA it is probably near daytime background levels.
- **Under the approach path** the approach itself dominates at both distances, so a hover limit does nothing there.

## How far to trust the numbers

- **Source data:** for these geometries the B407 database is on its measured data. The houses see the hovering aircraft 0.8–2.7° above the horizon, and the database's hover was corrected with hovers measured 0.5–3° below the horizon. The part that is only an interpolation (3–17.5°, and directly underneath) doesn't matter here. Nothing was clamped, and all the hover's noise came from the database's measured hover condition.
- **Ground cover:** I tried soft ground (forest floor) and harder soil instead of the default grass. That moved the levels by up to ±0.8 dB at 300 m and up to ±2.5 dB at 1 km.
- **Not modeled:**
  - **Wind and refraction**, which I left out because you didn't ask about weather. At 1 km from a source only 15 m up, the developer's East Hampton study found wind can shift levels by 10 dB or more upwind. With the summer south-southwest wind, homes 1 km northeast could be louder than shown and homes to the southwest quieter. The 1 km numbers are the least certain; if a decision rests on them, a wind run is the next step.
  - **The pine-barrens woodland** around the airfield, which may make the real 1 km levels lower.
- **My assumptions:**
  - **Pad location:** the pad is at the airport reference point (the site sheet doesn't locate it).
  - **Weight:** the B407 vehicle file's weight, about 22 kN (4,960 lb).
  - **Air:** 22 °C, 73 % humidity, 101.3 kPa.
  - **Ground and receiver:** grass ground and 1.2 m microphones.

If you can give the pad's position, the actual house locations, or the usual hover heading (into wind), I can rerun this on those points.