I can't confirm it. In the NICEOPS model, the 12°/50 kt climb is not quieter at Governors Island, and it is louder in Brooklyn.

These are results for one Bell 407 departure (B407 database). Both procedures fly the same course (236°) and end at the same point. Change is the 12° climb minus today's 6° climb; a minus sign means quieter.

| Place | Exposure (SEL), today | SEL, 12°/50 kt | Change | Loudest moment (LAmax, slow), change |
|---|---|---|---|---|
| Governors Island (center point) | 71.4 dB | 72.7 dB | **+1.2** | −0.1 |
| Harbor School (north-west corner) | 75.0 dB | 75.0 dB | **+0.1** | −1.0 |
| Brooklyn Bridge Park | 59.7 dB | 62.3 dB | **+2.6** | +2.2 |
| Brooklyn Heights Promenade | 58.3 dB | 61.1 dB | **+2.8** | +2.3 |
| Cobble Hill | 54.2 dB | 56.4 dB | **+2.1** | +0.3 |
| Red Hook | 58.4 dB | 58.0 dB | −0.5 | −1.0 |
| Battery Park City | 60.0 dB | 62.2 dB | **+2.3** | +1.4 |

Across the area, the land and water exposed to 65 dB SEL or more grows from 13.3 to 13.7 km². The steeper climb only helps in a narrow strip directly under the climb-out, about 1.3 km down the course over open water. There it is up to 4.3 dB quieter in SEL and 6.9 dB quieter in LAmax.

**Why "higher over everyone" doesn't work here:**
- **The island is beside the route, not under it.** Governors Island is about 560 m to the side of the course, and the Harbor School about 415 m. Where the aircraft passes them, the steeper climb is about 250 m up instead of about 120 m. That makes the aircraft only about 5–10% farther from people on the island, which is worth well under 1 dB.
- **The steeper climb is a louder source.** A 12° climb at 50 kt needs much more power: about 1,050 ft/min of climb against about 630 ft/min. It is also slower, so each place hears it for longer, worth about +0.8 dB of exposure. The model's sound data for this climb comes mainly from the B407's steep-climb measurement (about 24°) rather than from level flight. Brooklyn and Battery Park City are behind and beside the lift-off, where only that louder source matters.

**How far to trust these numbers:**
- **Neither climb angle was measured.** The B407 database has level flight and steep climbs (19–27°) but nothing between 6° and 12°. Both procedures are interpolated, the 12° one more heavily. The share of the noise coming from unmeasured directions roughly doubles, from 6% to 14% on average. I'd read the direction of the result (no gain at the island, a loss in Brooklyn) as solid, and the decibel values as about ±1–2 dB.
- Each place is a single point from `places.json` (the island's is its center), with calm air and no buildings.

**Inputs I had to choose:**
- **Lift-off:** a 10 ft hover over H1 and acceleration at 1.5 kt/s for both procedures. The brief gives neither.
- **Weather:** 13.2 °C and 63% humidity from the site sheet.
- **Pressure:** I overrode the vehicle file's 86 kPa, which is a high-altitude value, with sea-level 101.3 kPa.

The runs are `dep-today-sl-20261204-085413` and `dep-idea2-sl-20261204-085415`.

For Governors Island, moving the track away from it (idea 1) looks more promising than climbing higher on the same track. I haven't run idea 1; it's the next thing to model.