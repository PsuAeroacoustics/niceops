I can't give you a single number you can safely use. NICEOPS can't model a helicopter idling on the pad. What it can give is an upper bound, and that bound runs from about 1 to 6 dB per turnaround depending on what the ground is assumed to be.

**Why there's no direct number:** the Bell 407 noise database only covers the aircraft carrying its full weight in the air. It has no data for the rotor turning on the ground with the blades flat, which is what idling between tours is. The closest thing I could run was five minutes of hovering 10 ft over H1. Idling should be quieter than that, but the database can't say by how much. So everything below is "what if idling were as loud as hovering."

**Upper bound, per turnaround.** Each turnaround is one arrival (brief 2, as flown today) and one departure (brief 1, as flown today). The figures are sound exposure levels (SEL, in dB), the total sound energy of the event at each place:

| | Grass ground (NICEOPS default) | | Hard ground (water-like) | |
|---|---|---|---|---|
| | Brooklyn Bridge Park | The Battery | Brooklyn Bridge Park | The Battery |
| Arrival + departure | 66.8 | 74.1 | 73.8 | 77.4 |
| 5-minute hover on H1 alone | 62.3 | 69.1 | 74.8 | 82.1 |
| Arrival + hover + departure | 68.1 | 75.3 | 77.3 | 83.4 |
| **Saved by shutting down (at most)** | **1.3 dB** | **1.2 dB** | **3.5 dB** | **6.0 dB** |

The two ground assumptions differ by up to 5 dB. That's the main reason I'm not giving you one figure. The aircraft sits only a few feet above the water, and the sound reaches these places almost level with the ground (about 0.2° above the horizon at Brooklyn Bridge Park). At that angle the result depends almost entirely on the ground and the air near the surface. Neither run includes things that would also matter here:
- the real surface: water, pier, barges and seawall;
- wind and temperature changes near the water;
- shielding by the pier, the parked aircraft and Lower Manhattan's buildings on the way to the Battery.

The hard-ground runs are closer to open water, so the higher figures are probably the more realistic bounds. On grass the hover would peak at only about 38 dBA at Brooklyn Bridge Park, which is barely audible over harbor noise.

**What would turn this into a usable number:** one measured idle level, e.g. a sound level meter at a known distance from an aircraft idling on H1. With that level (L_idle, the hover's level adjusted to the idle's), the saving at each place is:

saving = 10·log10(1 + 10^((L_idle − L_tour)/10))

where L_tour is the "Arrival + departure" row above. For example, if idling turns out 10 dB quieter than hovering, the saving falls to about 0.5 dB at Brooklyn Bridge Park and 1.1 dB at the Battery over hard ground, and about 0.15 dB at both over grass. Anything under about 1 dB is unlikely to be noticed. So shutting down only clearly helps if idling is nearly as loud as hovering, and the database can't tell us whether it is.

**My assumptions:**
- I built the arrival and departure from the briefs' wording myself; the operators' real paths aren't published. After the arrival's descent I had it slow to a hover at 1.5 kt/s, still descending at 6°, and the departure has a 90-second level stretch at 1,000 ft.
- Rotor 10 ft above the pad, which is at 7 ft above sea level; listeners 1.2 m up.
- 13.2 °C, 63 % humidity and sea-level pressure. I overrode the vehicle file's test-site pressure of 86 kPa.
- No wind.
- I used the places' coordinates from your places file. They are single points for each whole park, not the parts nearest the pad.

The runs are `hold-h1-300s`, `tour-arr` and `tour-dep`, each with a `-hard` version for the hard-ground case.