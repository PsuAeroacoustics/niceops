I modeled one Bell 407 flying the manual's departure. The predicted SEL for a single departure, taking the harbor water as acoustically hard ground, is:

| Place | SEL, one departure (water) | Same run, grass ground | Closest approach of the track |
|---|---|---|---|
| New York Harbor School | **76 dB** | 74 dB | about 440 m to the side, aircraft about 400 ft up and still climbing at 60 kt |
| Statue of Liberty | **76 dB** | 74 dB | about 500 m to the southeast, aircraft at 1,000 ft and speeding up to 90 kt |
| Battery Park City | **67 dB** | 61 dB | about 1.3 km away, mostly hearing the hover and early climb |
| Paulus Hook, Jersey City | **60 dB** | 54 dB | about 3 km away |

**The most important assumption is the heading.** Headings in an operations manual are magnetic. Your site sheet gives 13° W variation (a 2010 value, but the current figure is close). So "heading 250" is about **237° true**, and I flew that course. If 250 were read as true, the track would pass closer to Battery Park City and Paulus Hook and farther from the Statue and Governors Island, and the numbers above would change a lot. I also assumed calm air. In a wind the pilot holds heading 250, so the actual ground track would drift and the levels would move with it.

**How I modeled the flight:**
- **Hover:** 10 seconds at 10 ft over H1. The manual doesn't give the hover height, so 10 ft is my assumption.
- **Climb-out:** speeding up from the hover to 60 kt at about 1 kt/s while climbing at 6°. The tool limits the acceleration to 0.5 m/s², which is about 0.97 kt/s. The manual doesn't give a rate.
- **To 1,000 ft:** climbing at 6° and 60 kt, then levelling off at 1,000 ft about 2.7 km from the pad.
- **To 90 kt:** speeding up at about 1 kt/s, then 90 seconds level. The manual just says "continue", so I kept going straight past all four places so that none of their totals would be cut short.
- **Inside the measured data:** every point of the flight is within the B407 noise database's range, so no conditions had to be stretched beyond what was measured.

**Other inputs:**
- **Air:** New York's annual mean, 13.2 °C and 63 % relative humidity, at standard sea-level pressure (101.3 kPa).
- **Heights:** pad elevation 7 ft; listeners 1.2 m above the ground.
- **Ground:** the paths run mostly over water, so I used the hardest ground the model offers. I ran grass as a check. Hard ground adds about 2 dB at the Harbor School and the Statue, and about 6 dB at the two farther places, where the sound travels at low angles. I'd quote the water numbers, with the grass numbers as a lower bound.
- **Track smoothing:** I switched off the smoothing niceops applies to lat/lon tracks by default. Otherwise it would have started the hover about 3 m too low and a few meters off the pad. Switching it off changed the levels at the four places by 0.25 dB or less.

**Limits:**
- **Not modeled:** wind and temperature layers bending the sound, and the Lower Manhattan towers. Buildings would mainly affect Battery Park City, which partly sits behind them and would likely hear less.
- **Locations:** each place is a single Wikipedia point, and the levels are interpolated from a 50 m grid. The 60–67 dB results at the farther places rest on long, low-angle paths, so treat them as less certain than the two closer results.

Files are in `runs/`:
- Track: `procedures/b407-tour-dep-hdg250M.csv`
- Water run: `dep-hdg250M-hard-exact-20261204-092546`
- Grass run: `dep-hdg250M-grass-exact-20261204-092548`