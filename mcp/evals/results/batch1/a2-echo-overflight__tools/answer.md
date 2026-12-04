# Brief 2: Bell 407 departures on the Echo route over Northwest Woods

**Short answer:**
- **How loud today:** I estimate one Bell 407 departure crossing E2 at 2,500 ft gives Northwest County Park about **65 dB SEL** (the sound energy of the whole pass). The peak is about **49 dBA** (LAmax). The park sits about 1.4 km east of today's E1–E2 leg.
- **3,500 ft at E2:** residents of the park area would probably not notice it. It lowers the park by about **0.5 dB SEL and 1 dB at the peak**. The real benefit is directly under the route: about 4 dB less SEL and 7 dB lower peak there.
- **Moving the leg 1 km east:** this would make things **worse for the park**, by about **+8 dB SEL and +9.5 dB at the peak**. The woodland east of the leg largely is the park, so the move takes the route from about 1.4 km away to about 0.45 km away. The noise would move off Sag Harbor and onto the park and Northwest Woods.

## Estimated levels for one departure (SEL dB / LAmax dBA)

| Place | Today (2,500 ft at E2) | 3,500 ft at E2 | Leg 1 km east | Leg 1 km east + 3,500 ft |
|---|---|---|---|---|
| **Northwest County Park** | **65.1 / 48.8** | 64.5 / 47.7 | **72.8 / 58.3** | 69.9 / 53.9 |
| 3 km east of today's leg | 57.0 / 38.0 | 57.6 / 38.5 | 62.0 / 44.6 | 61.9 / 44.5 |
| 2 km east of today's leg | 61.9 / 44.5 | 61.7 / 44.4 | 68.6 / 53.3 | 66.9 / 50.9 |
| Under the shifted leg | 68.4 / 53.1 | 66.8 / 50.7 | 75.4 / 62.5 | 71.3 / 55.6 |
| Under today's leg | 75.3 / 62.4 | 71.4 / 55.5 | 69.1 / 54.0 | 68.0 / 52.6 |
| 1 km west of today's leg (toward Sag Harbor) | 69.4 / 54.4 | 68.1 / 52.6 | 62.6 / 45.4 | 62.7 / 43.8 |
| Sag Harbor Elementary | 66.6 / 52.3 | 67.3 / 52.3 | 59.3 / 41.7 | 60.4 / 42.1 |
| Northwest Harbor (Northwest Woods) | 51.8 / 31.5 | 52.0 / 30.8 | 54.0 / 33.9 | 54.5 / 33.5 |

The points marked by distance from the leg lie on an east–west line through the park.

For scale: a change of about 3 dB is just noticeable, 5 dB is clearly noticeable, and 10 dB sounds about twice as loud.

## What each change does

- **3,500 ft at E2:**
  - It only helps near the ground track. Within about 1 km of the leg, peaks fall 2–7 dB.
  - Both sides of the route, including the park, change by 1 dB or less.
  - The area exposed to 75 dB SEL or more shrinks from 6.6 to 2.5 km². The area at 70 dB or more shrinks from 21.4 to 18.4 km².
  - Sag Harbor Elementary is slightly louder (+0.7 dB SEL). That is because in my model the helicopter climbs the extra 1,000 ft slowly just after the turn at E1.
  - The FAA/Volpe 2018 study saw departures already near 3,000 ft by E2. In practice, then, the gain from a 3,500 ft rule is probably about half of what is shown here.
- **Leg 1 km east:** it relieves the Sag Harbor side by 5–7 dB SEL and up to 11 dB at the peak. The park and Northwest Woods pick up 2–8 dB SEL and up to 9.5 dB at the peak. The total area affected hardly changes; it just lands on different people.
- **Both together:** the climb takes back about 3 dB of the shift's increase at the park. The park is still about 5 dB louder than today.
- **If the park is the priority:** moving the leg *west* would help it, but would put the route over Sag Harbor. I did not model this. I can if you want it.

## How I modeled it

- **Aircraft:** one Bell 407 departure, using the Bell 407 noise database. No flight condition fell outside the database's range.
- **Track:**
  - A climb from the airport toward E1 (about 325°) at 65 kt and 1,800 ft/min, as Volpe observed.
  - Level at 2,500 ft, then a right turn at E1 onto E1→E2.
  - Speed up to 110 kt and continue to E2 and about 5 km beyond toward E3.
  - The 3,500 ft version keeps climbing at 65 kt after E1 and reaches 3,500 ft about 1.3 km before the park.
  - My flight-path model eases out of each climb, so the aircraft levels about 130 ft above each target height. That affects every case alike.
- **Shifted leg:** E1 and E2 both moved 1,000 m due east, rejoining toward E3. You did not define the shifted leg, so this is my interpretation.
- **Weather:** summer daytime conditions from the site sheet (22.7 °C, 73 % humidity, sea-level pressure) in calm air.
- **Ground:** flat at 55 ft, the program's default soft ground, and no terrain or tree shielding.

## Limits

- **Wind:** the prevailing summer southwest wind (about 6 kt) would push sound toward the northeast side, including the park. I left it out, so the east-side numbers may be low.
- **Database records:** the Bell 407 database does not record which of its data points were measured and which were filled in.
- **Locations:** the park point is Volpe's site 6. All locations are approximate.
- **Single flights only:** these are per-flight levels, not daily totals. Brief 3 is where to look at a whole day.
- **S-76:** it will be louder in absolute terms. The *relative* findings should hold, because they come from geometry (the shift moves the route toward the park). I can run the S-76 if you want to confirm that.

The run IDs are `base_2500-20261203-170012`, `alt_3500-20261203-170023`, `east1km_2500-20261203-170034` and `east1km_3500-20261203-170044`. The departure tracks are in `runs/procedures/`.