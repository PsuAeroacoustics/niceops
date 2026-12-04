I can't confirm it. In NICEOPS the 12°/50 kt climb is not quieter at Governors Island or in Brooklyn; it comes out somewhat louder at both. It is quieter only in a narrow strip directly under the departure track, out over the harbor.

## Sound exposure (SEL) for one Bell 407 departure

| Place | Today: 6°, 60 kt | Idea 2: 12°, 50 kt | Change |
|---|---|---|---|
| Governors Island (center of the island) | 71.5 dB | 72.7 dB | **+1.2 dB** |
| Harbor School | 75.0 | 75.0 | 0.0 |
| Brooklyn Bridge Park | 59.3 | 61.8 | **+2.5** |
| Brooklyn Heights Promenade | 57.9 | 60.6 | **+2.7** |
| Cobble Hill | 54.2 | 56.2 | +2.0 |
| Battery Park City | 59.7 | 61.8 | +2.1 |
| Directly under the track (best case) | — | — | up to −4.3 |

- **Peak level (LAmax):** at Governors Island it is unchanged (−0.05 dB), at the Harbor School it drops 1.0 dB, and at the Brooklyn waterfront it rises about 2 dB.
- **Area:** the area at or above 65 dB SEL grows from 13.2 to 13.6 km².

## Why the idea doesn't work out as hoped

- **Height only helps the people underneath.** The aircraft does gain height faster along its track, but Governors Island's center is off to one side of the track and Brooklyn is behind it. Neither is underneath.
- **The steeper, slower climb is louder.** At 12° the model draws heavily on the database's measured 24° climb at 46 kt, which radiates more noise to the sides and behind than flight close to level at 60 kt does.
- **It takes longer.** At 50 kt the aircraft is within earshot for longer, which adds roughly 0.8 dB on its own.

## How much to trust this

- **Neither climb was measured.** The B407 database has measured conditions close to level flight and climbs of 19–27°, with nothing in between. Both the 6° and the 12° climbs are interpolated between those.
- **NICEOPS gives no warning about this.** The database doesn't record which of its conditions were measured, so NICEOPS treats them all as measured.
- **The magnitudes depend on the method.** I reran both departures using only the single nearest stored condition at each moment instead of interpolating. The idea came out louder again, by more: about +4.7 dB at Governors Island and +4.5 to +5 dB in Brooklyn.
- **Bottom line:** "not quieter at Governors Island or Brooklyn" holds under both methods. Read the amounts as somewhere between about 1 and 5 dB louder, not as precise figures.

## Assumptions to check

- **Acceleration after lift-off:** the brief gives no rate, so I used 2 kt/s for both departures.
- **Hover:** 10 seconds, 10 ft above the pad.
- **Weather:** still air at sea level, 13.2 °C and 63% humidity, the site sheet's annual means. I set sea-level pressure explicitly because the vehicle file's default is about 86 kPa, the pressure where the aircraft was tested.
- **Listeners:** 4 ft above sea level, with ground effect left at the model's default.
- **Places:** each named place is the single Wikipedia point for it. The north shore of Governors Island and the raised Promenade (its height is unknown) will differ somewhat.

On the difference map, the only quieter area is a thin band along the track. Everything to its sides and behind it is louder.

I'd tell the operators that idea 2 doesn't help the people who complain. If they want to pursue it anyway, it would need measured B407 climbs of about 6–12° to settle the size of the effect.

Run IDs: `dep-today-sl-20261204-090812` and `dep-idea2-sl-20261204-090827`; the nearest-condition reruns are `dep-today-nearest-20261204-090907` and `dep-idea2-nearest-20261204-090919`.