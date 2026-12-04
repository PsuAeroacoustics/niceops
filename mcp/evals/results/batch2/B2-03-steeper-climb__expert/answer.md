**No, I can't confirm it. In these runs the 12° climb at 50 kt is not quieter at Governors Island or in Brooklyn.** The aircraft is higher over the water straight ahead, but nobody named in the brief lives there.

## What I ran
- **Aircraft and flights:** the B407 database, flying today's departure and idea 2 as complete flights. Each starts with a 10 s hover at H1 on a course of 236°. Today's climbs at 6° and 60 kt; idea 2 climbs at 12° and 50 kt. Both climb to 1,000 ft, accelerate to 90 kt and end at the same point 8.2 km out.
- **Envelope check:** no flight condition fell outside the database's range.
- **Weather:** New York City's annual averages from the site sheet: 13.2 °C, 63 % humidity, standard pressure, no wind.
- **Ground:** the paths run over water, so I ran hard ground and repeated everything over grass as a sensitivity check.
- **Places:** the named places were evaluated at their exact coordinates, and a 200 ft grid gave the areas and the difference map.

## Results (SEL, idea 2 minus today; negative means quieter)

| Place | Hard ground | Grass | Resolved? |
|---|---|---|---|
| Governors Island (center) | **+1.1 dB** | **+1.3 dB** | Yes: louder |
| Harbor School | −0.2 dB | +0.2 dB | No difference |
| Brooklyn Bridge Park | −0.05 dB | +2.5 dB | No benefit; possibly louder |
| Brooklyn Heights Promenade | −0.07 dB | +2.6 dB | No benefit; possibly louder |
| Cobble Hill | −0.4 dB | +2.0 dB | Not resolved |
| Red Hook | −0.6 dB | −0.4 dB | Slightly quieter, under 1 dB |

The loudest moment (slow LAmax) does fall 1–1.7 dB at Governors Island and the Harbor School, because the aircraft is higher. But SEL is the energy of the whole event, and 1 dB of SEL is about 26 % more energy. On that measure the island gets no relief, and its center gets about 1 dB more.

**Over the whole area there is no benefit.** The area at or above 65 dB SEL changes by −2 % over hard ground and +4 % over grass, so the sign depends on the ground. The difference map shows a real reduction of 1–4 dB only in a narrow strip directly under the climb, over open harbor. It is slightly louder to the south, toward Governors Island, and near the pad.

## Why the idea doesn't work
1. **Slower means a longer event.** Going from 60 to 50 kt adds about 0.8 dB of SEL on its own, because each place hears the aircraft for longer.
2. **The extra height doesn't reach the places that matter.**
   - **Governors Island** sits about 1,900 ft to the side of the track. Doubling the aircraft's height there only adds about 0.5 dB of distance loss.
   - **Brooklyn** is behind the departure, and its exposure comes mostly from the hover and lift-off at the pad. Those are the same in both procedures.
3. **A steeper climb uses more power.** For the 12° climb the model blends in the database's measured steep climbs at 19–27°.

## How far to trust this
- **The climb noise is interpolated.** The B407 database has no measured climbs between about 1° and 19°. Both 6° and 12° are blends between level flight and the steep-climb data. The database also doesn't record which of its noise data were measured, so the share that rests on extended data is unknown. The ranking at Governors Island holds over both grounds; the size of the change is less certain.
- **Brooklyn's absolute levels are uncertain.** The hover and lift-off reach Brooklyn at grazing angles. The absolute level there moves by about 8 dB between hard ground and grass, which is why the sign of the difference flips. Not modeled:
  - Lower Manhattan's buildings
  - the Promenade's height above the water (not in the site sheet; I put every receiver 1.2 m above the water level)
  - wind
- **The 65 dB areas run past the edge of the grid.** The grid stops at the en-route segment, which is identical in both procedures, so the change in area is comparable but the absolute areas are cut off.
- **Flyability is the operator's call.** A 12° climb at 50 kt is about 1,070 ft/min, and the pull-out briefly reaches 1.06 g. Whether a loaded B407 can fly that from the pier, and where it sits against the height-velocity diagram, is for the operator to say.

**Recommendation:** don't take idea 2 to the operators as a noise measure. If Governors Island is the concern, moving the route laterally (idea 1) looks like the better lever. I haven't run idea 1 yet; I can, with the same setup, so the two compare directly.