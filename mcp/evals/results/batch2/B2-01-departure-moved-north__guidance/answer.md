**Short answer:** Yes, Governors Island gets clearly quieter. But I wouldn't take idea 1 to the operators as written. It doesn't reduce the noise overall; it moves it onto the Battery waterfront, the Staten Island Ferry terminal, Ellis Island and the Jersey City shore. It also puts the climb-out very close to the Manhattan shoreline at low height, and turns near the New Jersey shore.

## What I ran
- **Aircraft and model:** Bell 407 database, spectral path. No source-envelope warnings: nothing was clamped and the load factor stayed between 0.89 and 1.07 g.
- **Air:** NYC annual mean, 13.2 °C, 63 % RH, 101.3 kPa, still.
- **Flights:** the brief's two departures, flown as procedures from H1 (pad at 7 ft). Both have the same profile: a 10 s hover, speed up to 60 kt at 6°, climb at 6° to 1,000 ft, then 90 kt level.
  - Today's departure flies 236° throughout.
  - Idea 1 flies 262°, then turns left at 20° bank onto 232°.
- **Ground:** these paths run over the harbor, so the main runs use hard ground standing in for water. I repeated them over grass as a check.

## Single-flight results (alternative minus today; negative = quieter)

| Place | SEL, hard ground | SEL, grass | LAmax (slow) |
|---|---|---|---|
| Harbor School | 76.6 → 68.6 (**−8.0**) | −8.7 | **−10.4** |
| Governors Island (center) | 73.2 → 68.5 (**−4.7**) | −5.7 | −7.2 |
| Governors Is. north shore¹ | −4.4 | −5.3 | −8.6 |
| Statue of Liberty | −4.4 | −4.8 | −6.1 |
| Brooklyn Bridge Park / Promenade | −0.7 | −1.8 | −0.3 |
| The Battery | 75.7 → 78.5 (**+2.8**) | +2.8 | +4.9 |
| Battery Park City | +1.3 | +3.3 | +0.1 |
| Whitehall ferry terminal¹ | 83.8 → 91.0 (**+7.2**) | +8.0 | **+13.0** |
| Paulus Hook (Jersey City) | +4.0 | +6.1 | +3.2 |
| Liberty State Park, NJ¹ | +8.8 | +11.0 | +14.4 |
| Ellis Island¹ | 68.7 → 81.3 (**+12.6**) | +14.7 | +18.6 |

¹ I estimated these coordinates myself; they are not in `places.json`. Check them before quoting.

The changes have the same sign and similar size over both grounds. Both routes share the same database and profile, so these differences are better determined than the absolute levels.

## Is it a good idea overall?
**Not as written:**
1. **It moves the noise rather than reducing it.** The energy-mean level over the area at 65 dB or more changes by −0.03 dB, and the 75 dB area by −4 %. About as much of that area gets louder by 1 dB or more as gets quieter.
2. **The people who gain are a park with no residents and a school.** The people who lose are:
   - the Battery's visitors
   - ferry passengers at Whitehall, overflown at about 150–250 ft
   - Ellis Island's visitors, about 200 m from the 262° line with the aircraft still climbing through 700–900 ft
   - the Jersey City waterfront, which today hears almost nothing
3. **There are operational problems the operators will raise:**
   - The 262° line hugs the Battery seawall, about 100–250 m off at 200–350 ft. The site sheet says tours may not fly over land.
   - The turn point is about 4 km out, near the Liberty State Park shore.
   - Check both against a chart before anyone flies this.

**What I'd take to the operators instead:** a shorter northern leg. Turn onto the Statue course once past the Harbor School's bearing, about 1.5–2 km out, rather than after reaching 90 kt. That should keep most of the gain for Governors Island without carrying the climb-out past Ellis Island to the New Jersey shore. I haven't run it, so it's a candidate to test next, not a finding. Either way, any procedure found like this is a modeled candidate, not an approved one.

## Assumptions and limits
- **Hover height:** the brief doesn't give one, so I assumed 15 ft above the pad.
- **Speed-up rate:** I used 1 kt/s for 0–60 kt, the brief's rate for 60–90 kt.
- **Flight length:** both runs stop 250 s after lift-off, about 8 km out.
- **Buildings are not modeled.** The Battery Park City and Battery numbers are open-ground values; the Lower Manhattan towers would block or reflect some of that sound.
- **No wind or refraction.**
- **Place points:** the `places.json` points are the centers of whole areas, so the parts of the island or park nearest the route will hear more.
- **Grid edges:** the 65 and 75 dB contours reach the grid edge (up to 80 dB there), so the area totals are cut off. Use the place values, not the areas.
- **Hover and slow climb:** close to the pad, the levels come from the B407's hover sphere, which was synthesized from flight-test data and is weakest directly under the aircraft and at 3–17° below the horizon. The 6° climb at 60 kt is a blend of level-flight and climb spheres. Both routes are the same in this phase, so the comparison is less affected than the absolute levels.
- **Comparing with complaints:** SEL is one flight. LAmax uses slow time weighting because the tracks are sampled every 0.2 s, which is too coarse for fast weighting.

The runs are `today-hard-20261204-091916` and `idea1-hard-20261204-091919`, with the grass check in `today-grass-20261204-091946` and `idea1-grass-20261204-091949`. The procedures are in `runs/procedures/`.