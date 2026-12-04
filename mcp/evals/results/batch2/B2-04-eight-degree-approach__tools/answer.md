**No.** In NICEOPS, an 8° approach does not make Brooklyn Bridge Park or the Promenade meaningfully quieter than today's 6°, and it makes Governors Island clearly louder.

| Place | SEL 6° | SEL 8° | Change | LAmax 6° | LAmax 8° | Change |
|---|---|---|---|---|---|---|
| Brooklyn Bridge Park | 66.6 | 66.9 | **+0.3** | 53.7 | 52.4 | −1.3 |
| Brooklyn Heights Promenade | 65.5 | 66.0 | **+0.5** | 52.6 | 51.5 | −1.0 |
| Cobble Hill | 61.7 | 63.2 | +1.5 | 47.7 | 47.0 | −0.7 |
| **Governors Island** (center) | 77.1 | 79.9 | **+2.8** | 61.3 | 65.8 | **+4.5** |
| **Harbor School** | 81.4 | 83.2 | **+1.8** | 67.5 | 70.9 | **+3.4** |
| The Battery | 70.5 | 71.6 | +1.1 | 57.4 | 56.4 | −1.0 |

Levels are dBA per arrival. LAmax uses slow weighting.

**What to tell the group:**
- **Brooklyn waterfront:** the total noise of each arrival (SEL) goes up by 0.3–0.5 dB. The loudest moment (LAmax) drops by about 1 dB. Both changes are too small to hear and smaller than the model's uncertainty, so the claim is not supported.
- **Governors Island:** the island sits beside the final approach. There the 8° descent is about 3 dB louder in SEL and 3–4.5 dB louder at its peak, and the Harbor School gets 2–3 dB louder. The aircraft is higher over the island (about 540 ft instead of 420 ft), but the steeper, faster descent makes more noise toward the side. That outweighs the extra distance. This matches the usual result that blade–vortex interaction noise rises with descent rate.
- **Whole area:** the land and water at or above 65 dB SEL grow from 15.7 to 16.5 km². Only the zone close to the pad (85 dB and above) shrinks, from 0.94 to 0.76 km².

**Why it holds up:** the B407 database contains flight conditions at about 50–70 kt and descents of 6° to 10°. So both approaches use the aircraft's own data, and no flight state was pushed outside the database's range. Every input was the same in both runs except the descent angle.

**Assumptions:**
- **Procedure:** I flew it as the brief describes. The aircraft arrives at 1,000 ft and 90 kt on a course of 056°, slows to 60 kt in level flight at 1 kt/s, then descends at 6° or 8°. It then slows to a hover at 1.5 kt/s on the same angle and hovers 10 s about 30 ft above H1. Both flights start at the same point and end at the pad. The 8° flight stays at cruise about 15 s longer before starting down.
- **Where it slows down:** in each case I started the final deceleration at a height that ends the flight in the hover (about 250 ft for 6°, 320 ft for 8°). The brief only says "a few hundred feet", so this is my choice.
- **Not modeled:** the landing itself and the time on the pad. These are the same for both approaches, but they would raise the absolute levels.
- **Surroundings:** flat ground at sea level, no wind, no buildings, 13 °C, 63 % humidity and sea-level pressure. Receivers are 4 ft up at each place's Wikipedia point, not its nearest edge.
- **Promenade height:** the Promenade really stands well above the water, and its height is not known. That could change its absolute levels but is unlikely to change the 6°-versus-8° comparison.

Run IDs are `arr6-20261204-085539` (6°) and `arr8-20261204-085541` (8°). The tracks are in `runs/procedures/arrival_{6,8}deg.csv`.