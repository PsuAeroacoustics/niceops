**Answer: No.** An 8° approach would not reliably make Brooklyn Bridge Park or the Promenade quieter. For Governors Island it would be worse: about 2–3 dB more exposure per arrival under every condition I tried.

## Brooklyn: the change is too small to tell, and it flips sign

SEL per arrival is the energy of one landing. The table shows the 8° approach minus today's 6°; negative means quieter.

| Condition | Brooklyn Bridge Park | Promenade |
|---|---|---|
| Still air, hard ground (water) | −0.7 | −0.4 |
| Still air, grass ground | **+0.8** | **+1.2** |
| 10 kt wind from 290°, blowing toward Brooklyn | −2.1 | −0.9 |
| 10 kt wind from 200° | **+0.4** | **+0.4** |

Whether 8° is quieter or louder depends on the ground and the wind, so this analysis cannot say 8° helps Brooklyn. There's a reason it barely matters there: both parks are about 1 km beyond the pad. What they hear most is the final slowdown and hover, and those end at the same point whatever the descent angle.

The peak level (LAmax) at Brooklyn was about 3 dB lower with 8° in still air. I only checked that in the still-air, hard-ground case, and it is not total exposure, so I wouldn't rely on it.

## Governors Island: louder in every case

| Place | Change, 8° minus 6° (SEL, dB) |
|---|---|
| Governors Island | +2.7 to +2.9 |
| Harbor School | +1.8 to +2.0 |
| The Battery | +0.7 to +1.6 |
| Cobble Hill | −0.0 to +2.1 (+0.7 or more in three of the four cases) |

The direction of the change held across all four conditions. For scale, a 1 dB rise in SEL is about 26% more sound energy per event. The peak level at Governors Island rose about 4 dB.

The steeper path is roughly 130 ft higher where it passes the island, but the aircraft source data more than cancels that out. On the 6° path, the noise there comes mostly from data recorded around 6° at about 60 kt. On the 8° path it comes from data recorded around 8–10°, where the B407 is louder. That is consistent with blade-vortex interaction, the rotor slap typical of descents at these angles. The source data has flight conditions recorded close to both 6° and 8° at 60 kt, so this does not rest on the model reaching beyond its data. The B407 file doesn't record which of its conditions were measured, though.

## Over the whole area, the noise moves rather than drops

- Average exposure across everything at 65 dB or more changes by only −0.3 dB.
- Areas at or above each level are essentially unchanged (65 dB: 28.2 → 28.7 km²; 80 dB: 4.24 → 4.22 km²).
- The difference map shows 8° is 2–4 dB quieter under the path 1.5–3 km out over the harbor. It is louder over Governors Island and toward the Battery.
- The 65 and 70 dB areas are cut off at the edge of the grid by the shared 1,000 ft inbound leg. That affects both runs equally.

The day-night level (DNL) changes by the same amounts as the per-arrival SEL for the same number of flights.

## What I modeled
- **Aircraft:** Bell 407, from the Bell 407 noise data. No flight condition fell outside the data's range.
- **Shared parts of both approaches:** 1,000 ft at 90 kt on course 056°, then a level slowdown to 60 kt at 1 kt/s. Then the descent at 6° or 8°, and a slowdown to hover at 1.5 kt/s on the same angle. Both end in a 10 s hover over H1.
- **Same start and end:** the 8° aircraft stays level about 16 s longer so both start from the same point. Both end within a foot of the same hover.
- **Weather:** 13.2 °C and 63% humidity from the Central Park annual means in the site sheet, at standard pressure.
- **Ground:** flat, at the water's level. Water was treated as hard ground, with grass as the alternative.
- **Wind directions:** the two directions I tested are my assumptions; the heliport has no verified wind rose. 290° blows toward Brooklyn.
- **Listener height:** 1.2 m above flat ground. The Promenade actually sits on a bluff, and neither its height nor any screening by terrain or buildings is modeled.

To give the group a firm yes for Brooklyn, we'd need a different procedure, not this angle. One option is a later or gentler slowdown on the final stretch near the pad. I haven't tested that.

These are computed comparisons of illustrative procedures, not approved or flyable procedures. Each result was read from a single location within each named place, at the coordinates in the scenario's place list.