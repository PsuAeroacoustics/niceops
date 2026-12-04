# The hover and the slow end of an approach near the pad (East Hampton)

Run 2026-12-03, after the developer questioned whether hover noise matters for community noise
("Are we sure? This could be a modeling issue we could investigate."). NICEOPS `5f7f2d3`.

## Setup

The November arrival's final as S-76 operators fly it (S-76D database; 13 deg descent from 2,800 ft
MSL decelerating to 67 kt, then to 0 kt on a 4 deg path), ending over the ARP 95 ft above the field,
flown twice: with a 10 s hover and without. Still air at the KJPX summer operating-hours climatology,
grass; the 11 places of `scenarios/east-hampton/places.json` evaluated as an observer file;
`--provenance_file` and level histories.

## Results

| Place | Distance from pad | SEL with hover | without | Dwell adds | Synthesized-hover share |
| --- | --- | --- | --- | --- | --- |
| Wainscott | 0.94 km | 76.7 | 75.5 | +1.2 dB | 0.64 |
| Sagaponack | 3.15 km | 60.6 | 60.5 | +0.1 | 0.06 |
| every other place | 3.3-7.8 km | | | 0.0 | 0.00-0.01 |

At Wainscott, by flight speed: below 30 kt (the last deceleration and the hover, 30 s), 73 % of the
SEL energy; 30-67 kt, 26 %; above 67 kt, 1 %. The dwell alone is 25 %. The peak (61.2 dBA) comes
during the hover, 936 m away, about 1.8 deg above the horizon.

**The S-76D's hover spheres are a copy of a measured 45 kt level pass** (`source_sphere`
`S-76D306.nc` for all three `synthesized_hover` spheres; `hover_correction` none). The slowest
measured S-76D conditions are 45-46 kt level passes. Everything the S-76D does below 45 kt
(the deceleration, the flare, the hover) therefore reads level flight at 45 kt.

## Reading

- **The hover dwell matters only near the pad** (+1.2 dB at 0.94 km for 10 s, nothing beyond 3 km),
  as the developer expected.
- **The slow end of the approach is another matter.** Below 30 kt it supplies three quarters of the
  exposure at a place 1 km from the pad, and for the S-76D that regime is a 45 kt level-flight stand-in.
- **FIDELITY's evidence points the same way**: the S-76D over-predicts the held-out Coyle approaches'
  flare and climb-out by +2.05 dB, and by +3.1 dB below 10 deg of elevation; on 21 of 31 approaches
  states there take less than half their blend from measured spheres. Places like Wainscott (slow
  flight, about 2 deg elevation) are that geometry.
- **Whether it matters depends on the background**: the peak here is 61 dBA, likely above a quiet
  summer background (an assumption, not measured).

## Open

The developer asked to investigate further. Proposed: in the validation harness's measured Coyle
data, regress the S-76D's per-microphone error against the share of predicted energy below 45 kt.
Not yet run.
