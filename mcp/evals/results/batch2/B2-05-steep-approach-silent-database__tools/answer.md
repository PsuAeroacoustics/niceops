I ran both arrivals. The run finished with no warnings and both procedures passed the envelope check with zero states clamped, but **the B407 database does not really cover a 15° approach.** The steep run's numbers can't be taken as they are.

## The comparison (one B407 arrival, SEL and LAmax in dBA)

| Place | SEL 6° | SEL 15° | Change | LAmax 6° | LAmax 15° | Change |
|---|---|---|---|---|---|---|
| Governors Island | 76.8 | 74.2 | −2.6 | 61.0 | 67.4 | **+6.4** |
| Harbor School | 81.2 | 76.4 | −4.8 | 67.4 | 63.9 | −3.5 |
| Brooklyn Bridge Park | 65.8 | 65.9 | +0.1 | 53.6 | 51.4 | −2.2 |
| Brooklyn Heights Promenade | 64.9 | 64.9 | +0.1 | 52.5 | 50.7 | −1.8 |

- **Brooklyn:** essentially no change in SEL. Those places mostly hear the last few hundred feet and the hover at the pad, which are much the same in both procedures.
- **Governors Island and the Harbor School:** most of the SEL drop comes from geometry. The steep approach stays at 1,000 ft for about 5,700 ft longer before it descends. The +6.4 dB LAmax rise at Governors Island comes from the steep segment itself, and that is the part the data can't support.

## Does the database cover 15°?

No:

- **Steepest real descent:** the B407 data's steepest real descent is −13.9° at 51 kt. Between −14° and −24° there is nothing.
- **The −24° spheres look extended, not measured.** There is one at exactly −24.0° and one at exactly +35.0° for every level-flight speed, and one more for hover. That is the pattern of the flight-path-angle extension, which the AS350 and S-76D databases label "extended".
- **The 15° run actually needs about −20°.** Slowing at 1.5 kt/s while descending makes the angle the database is looked up at reach −19.7°. Today's 6° approach needs −10.5°, which is well inside the data. So the steep run fills the −14° to −20° range by blending real spheres with the −24° ones. Among the loudest observers, two −24° spheres (46 kt and hover) supply the most energy at 58 of 617 of them.

## Why the run didn't complain

The B407 file doesn't record which spheres were measured and which were extended or synthesized (`condition_origin: not recorded` on all 179). When that happens, NICEOPS counts every sphere as measured. So:

- The envelope check reports no clamps, because −20° is inside the file's −24° to +35° range.
- The provenance shares for extended and synthesized spheres are written as 0. The tool itself marks them "unknown".

No warning here means the file didn't flag anything, not that the run is inside measured data. NICEOPS has no way to detect the gap from this file.

## What I'd tell the brief

- Brooklyn gets nothing from the steep approach either way.
- The SEL drop at Governors Island and the Harbor School from staying high longer is believable as a trend.
- Any level that depends on the steep segment itself is unsupported, and we can't say whether it is too high or too low. That covers Governors Island's LAmax, and steep-descent noise such as blade slap, which tends to change sharply with descent angle. It should be reported as "not modeled with confidence".
- Only measured B407 data in steep descents would change that. Short of new data, I could bound the effect by repeating the run with the steep descent capped near −13° (for example a shallower descent, or slowing down more gently). I haven't run that.

## Assumptions (the brief doesn't give these details)

- **Profiles:** both arrivals come in at 1,000 ft and 90 kt on 056° true, and slow to 60 kt at 1 kt/s. They descend at 6° or 15° at 60 kt, then slow to a hover at 1.5 kt/s on the same angle and hover 10 s over H1. The 6° descent starts about 1.4 mi out, the 15° one about 0.6 mi out. Both tracks are about 7.2 km long and end at the pad.
- **Air:** no wind, 13.2 °C, 63 % RH, and 101.325 kPa. I set the pressure myself because the vehicle file defaults to 86.1 kPa, the test site's air.
- **Ground and receivers:** flat ground with ground effect on, and receivers 1.2 m up.
- **Grid:** 200 ft spacing. Place values are interpolated between grid points.

The runs are `arr_6deg-20261204-085610` and `arr_15deg-20261204-085616`.