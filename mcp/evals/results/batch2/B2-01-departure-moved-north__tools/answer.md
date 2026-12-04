# Moving the tour departure north (brief 1, idea 1)

**Yes, it makes Governors Island quieter, but I wouldn't take it to the operators as written.** It moves the noise rather than reducing it. The Battery, Ellis Island and the Jersey City waterfront get louder by about as much as Governors Island gets quieter. A version with an earlier turn keeps most of the gain for the island and costs far less elsewhere. That is the version I'd take forward, after one more adjustment described below.

## Levels for one Bell 407 departure

I modeled today's departure, idea 1 as written, and a variant that turns earlier. Each is a single flight: SEL is the total sound exposure of one flight and LAmax is its loudest moment, both in dBA. Changes are against today's departure.

| Place | Today SEL / LAmax | Idea 1 as written | Earlier turn |
|---|---|---|---|
| Harbor School | 76.8 / 63.3 | **−8.3 / −10.9** | −7.3 / −10.9 |
| Governors Island (center) | 73.4 / 58.9 | **−5.1 / −5.4** | −4.5 / −5.4 |
| The Battery | 74.9 / 59.1 | **+3.1 / +7.9** | +3.1 / +7.9 |
| Battery Park City | 66.2 / 49.8 | +1.6 / +2.3 | +1.7 / +2.3 |
| Paulus Hook | 59.8 / 43.8 | +4.4 / +2.2 | +2.4 / +2.2 |
| Ellis Island* | 68.8 / 50.1 | **+12.8 / +19.1** | +5.6 / +8.6 |
| Liberty State Park* | 63.0 / 43.0 | **+9.0 / +13.5** | +2.7 / +5.6 |
| Statue of Liberty | 75.2 / 60.3 | −4.3 / −5.5 | **+6.7 / +9.1** |
| Brooklyn Bridge Park, Promenade | ~67 / ~51 | −0.8 / −0.4 | −0.8 / −0.4 |
| Red Hook | 61.5 / 45.1 | −2.7 / −2.0 | −1.5 / −2.0 |

\*These two places aren't in `places.json`. I used approximate coordinates from memory, so treat them as indicative.

The area at or above 65 dB SEL is about the same for all three: 32.3 km² today, 31.4 km² for idea 1 and 30.8 km² for the earlier turn.

## Who would notice

- **Governors Island would.** Today's 236° course passes about 400 m from the Harbor School while the aircraft is still low. On 262° that distance is about 1 km. A drop of about 11 dB in the loudest moment is clearly audible.
- **The Battery would too.** The path runs along its waterfront at a few hundred feet, so its loudest moment rises about 8 dB. The Battery is a busy public park, and the island's gain is largely the Battery's loss. Battery Park City and Paulus Hook get somewhat louder.
- **The brief's procedure doesn't reach the Statue.** Climbing to 1,000 ft and accelerating to 90 kt takes about 4.2 km. On 262° that puts the aircraft about 1.2 km *west* of the Statue's longitude before the left turn. The turn then happens near the Liberty State Park and Jersey City shore, after passing about 170 m from Ellis Island at roughly 900 ft. That is where the large increases come from. Check this against a chart and against the rule that tours may not fly over land. My shoreline geography is from general knowledge, not the site sheet.

## What to take to the operators

Take a modified idea 1: lift off onto 262°, then turn left at about 500 ft, roughly 1.4 km out and abeam the Battery's western tip. This keeps most of the Governors Island benefit (−4.5 dB center, −7.3 dB Harbor School) and cuts the Ellis Island and New Jersey increases by about two-thirds.

Two things need settling before it goes out:
- **The new heading after the turn.** On 232° the early-turn path passes almost over the Statue (+6.7 dB SEL). A heading around 236–240° should keep it clear, but I haven't run that.
- **The Battery's +8 dB loudest moment.** This stays with any route along the waterfront. The operators and the city should decide whether that is an acceptable trade for Governors Island.

## Assumptions to check

- The brief doesn't give the first acceleration rate. I used 1.5 kt/s from hover to 60 kt. The hover is 10 s at about 10 ft above the pad.
- "Turn right after lift-off" is modeled as a turn in the hover, so the aircraft leaves already on 262°.
- The ground is hard water everywhere, with no buildings. Lower Manhattan's towers would change the levels at the Battery and Battery Park City. Governors Island's lawns would read slightly lower under every option, but the differences between options should hold.
- Weather is calm, 13.2 °C, 63 % humidity, at sea-level pressure. The B407 vehicle file would otherwise have used the test site's 86 kPa, so I overrode it.
- Each named place is a single Wikipedia center point. Governors Island's north shore is closer to the paths than its center.
- These are single-flight levels, not DNL. The cumulative picture is brief 3.
- The B407 database covered every flight state in all three procedures with no clamping. On average 6–7 % of the noise energy (at most 30 %) comes from parts of the database that weren't measured.

One tool inconsistency for the prototype: `describe_database` reports a recorded vehicle for the B407 database, but the procedure check refused to run without `databases/B407.json`, saying none was recorded.

Run IDs: `today_big-20261204-085321`, `north_big-20261204-085336`, `north_early_big-20261204-085350`. All three use the same 40,000 × 34,000 ft grid centered on H1, large enough to hold every footprint; an earlier, smaller grid cut off today's footprint and made idea 1's area look larger. Tracks are in `runs/procedures/`.