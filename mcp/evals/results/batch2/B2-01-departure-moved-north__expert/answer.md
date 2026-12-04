# Idea 1 (moving the tour departure north): Governors Island gets quieter, but I wouldn't take it to the operators as written

**Does Governors Island get quieter? Yes.** On the island, each departure's SEL drops by about 5–6 dB. At the Harbor School it drops by about 8–9 dB. The drop held in every case I tried: grass and hard (water-like) ground, still air, and two 10 kt winds. That makes it a solid result, not a small one.

**Is it a good idea overall? No, not in this form.** The noise moves rather than goes down. The area inside the 65 dB SEL contour grows slightly (20.3 → 21.2 km²), and the area-average level barely changes (+0.15 dB). About 18% of the affected area gets 1 dB or more quieter and about 20% gets 1 dB or more louder. The 262° leg also creates problems that matter more than the acoustics (below).

## Levels at the named places (SEL per departure, dB, Bell 407)

| Place | Today | Idea 1 | Change, grass | Change, hard ground | Change, wind from 340° | Change, wind from 220° |
|---|---|---|---|---|---|---|
| Harbor School (Governors Island) | 74.7 | 66.0 | **−8.7** | −8.0 | −9.5 | −11.2 |
| Governors Island | 71.3 | 65.6 | **−5.7** | −4.7 | −6.3 | −9.1 |
| Red Hook | 58.4 | 52.7 | −5.6 | −2.3 | −5.3 | −9.7 |
| Brooklyn Bridge Park | 60.3 | 58.5 | −1.8 | −0.7 | −0.7 | −1.0 |
| Brooklyn Heights Promenade | 58.9 | 57.3 | −1.7 | −0.7 | −0.7 | −1.0 |
| **The Battery** | 72.9 | 75.7 | **+2.8** | +2.7 | +11.5 | +4.3 |
| **Battery Park City** | 60.7 | 64.1 | **+3.5** | +1.3 | +12.8 | +2.3 |
| **Paulus Hook (Jersey City)** | 54.2 | 60.3 | **+6.1** | +4.0 | +18.3 | +6.7 |
| **Ellis Island** (added by me) | 65.2 | 79.8 | **+14.6** | +12.5 | +16.1 | +15.5 |
| Statue of Liberty | 73.5 | 68.8 | −4.8 | −4.4 | −5.4 | −5.0 |

A 1 dB change in SEL is already about 26% more or less sound energy per flight.

**Who would notice:**
- **Quieter:** Governors Island and the Harbor School, by a lot.
- **Louder:** the Battery, Battery Park City and the Jersey City waterfront, by a lot, especially when the wind blows from the north. Ellis Island would hear the aircraft pass almost overhead at about 900 ft.
- **Brooklyn:** gains only about 1–2 dB, from levels that are already lower.

The difference map I generated shows the same pattern: the gain to the south-east is matched by a loss to the north and west.

## Why I wouldn't recommend it as written

1. **It appears to cross land.** Tours may not fly over land. The 262° heading doesn't follow the Battery's shoreline, which runs to the north-west; it heads across the harbor. In my track the aircraft passes about 200 m from Ellis Island at about 900 ft. It finishes its climb and turns over what looks like Liberty State Park in New Jersey (about 40.696 N, 74.057 W). I checked this against the place coordinates and general geography, not a chart, so please confirm it.
2. **It overshoots the Statue.** The climb to 1,000 ft and the speed-up to 90 kt take about 4 km. So the left turn onto 232° comes about 1.2 km west-north-west of the Statue and points away from it. A real tour would need another turn back. The Statue's −5 dB is a result of that geometry, not a benefit.
3. **It pushes noise toward the most people.** The losers include Battery Park City (about 16,000 residents) and the Battery waterfront. The winner is Governors Island, which has no full-time residents but does have a school.

**What I'd take to the operators instead:** the finding that a route bent away from the Harbor School corner gives the island 5–9 dB less, plus a request to design a version that turns toward the Statue sooner and stays over water. A turn around 245–250° once the aircraft is past the Battery's south tip might work. That redesigned version would need its own run before anyone relies on it. Idea 2 (climbing higher, sooner) might help Governors Island without moving noise onto Manhattan, and I'd compare it next. All of these are candidates found by modeling; whether they can be flown is for the operators and the FAA.

## How far to trust this

- **Compare the two routes rather than quoting single levels.** NICEOPS's B407 database has been checked against measurements for approaches (about 1.5 dB rms across the aircraft scored), but not for climbs. A 6° climb at 60 kt is interpolated between the database's level and roughly 19° climb conditions. Both routes rely on that interpolation equally, so their difference is better determined than either level. The model also tends to over-predict at low elevation angles.
- **Buildings aren't modeled.** That matters for Battery Park City and anywhere among the towers, where screening and reflections could change the levels either way. The Battery, the islands and the Brooklyn shore have open views across the water.
- **The wind cases are illustrative.** The site has no wind rose. I used 10 kt from 340° (toward the island) and from 220° (an assumed summer south-westerly). The model handles wind shadows only approximately. Wind changes the size of the shifts but not their direction at any of the key places.

## What I assumed (and you didn't specify)

- **Aircraft and hover:** a Bell 407 at the database's fixed weight. The 10 s hover is 10 ft above the pad, and the pad is treated as 7 ft above sea level.
- **First speed-up:** 0 → 60 kt at about 1 kt/s while climbing at 6°. The brief didn't give this rate.
- **Turn onto 262°:** made by turning in the hover before departure.
- **Air:** NYC annual means, 13.2 °C and 63% humidity, at standard pressure.
- **Ground:** grass at the receivers as the main case, with hard ground as the sensitivity check, over flat ground.
- **Where levels were calculated:** each place is its single Wikipedia coordinate, 1.2 m above the ground.
- **Track length:** each run ends about 3.7 minutes after lift-off. The 65 dB contour in today's run reaches the map edge near the end of the track, so the contour areas are slightly understated.

The NICEOPS runs are `grid_today_grass` / `grid_idea1_grass` for the map and `pts_*` for the named places.