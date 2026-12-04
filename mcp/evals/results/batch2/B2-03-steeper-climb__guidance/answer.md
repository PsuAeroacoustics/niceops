I can't confirm it. In NICEOPS, the 12° / 50 kt climb is **not quieter** at Governors Island or in Brooklyn. In sound exposure (SEL) it comes out about the same or slightly louder. Only the peak level drops, by 1–2 dB, at Governors Island and the Harbor School.

## What I ran
Both departures were flown as procedures for a Bell 407 from H1 on 236° true: a 10 s hover, then the climb to 1,000 ft, then acceleration to 90 kt. Both cover the same ground track and stay within the B407 database's range. The air was 13.2 °C and 63 % RH, with no wind. I treated the harbor as hard ground. LAmax uses slow time weighting (LAS), because the tracks are sampled every 0.2 s, too coarse for fast weighting.

## Results (steep minus today, negative = quieter)

| Place | SEL today | SEL change | LAmax change |
|---|---|---|---|
| Governors Island (center) | 72.9 dB | **+1.2** | −1.3 |
| Harbor School | 76.5 | −0.2 | −1.7 |
| Brooklyn Bridge Park | 65.8 | +0.2 | 0.0 |
| Brooklyn Heights Promenade | 64.9 | +0.2 | 0.0 |
| Cobble Hill | 60.7 | −0.1 | −0.7 |
| Red Hook | 61.0 | −0.4 | −1.8 |
| The Battery | 74.4 | +1.0 | +0.7 |

Across the whole map, the area at or above 65 dB SEL barely changes (26.1 → 26.2 km²).

I repeated the pair on grass instead of water. Governors Island still comes out +1.3 dB, and Brooklyn moves to +2.5 dB louder. Either way the steep climb is not quieter. The Brooklyn number depends on the ground you assume, so treat it as "no better, possibly worse".

## Why "higher" doesn't help here
1. **Nobody is under the climb.** Governors Island's center is about 570 m to the left of the track and the Harbor School about 410 m. Brooklyn is behind the pad. Doubling the height over the track (about 760 ft against 380 ft abeam the island) only increases their distance to the aircraft by 5–12 %. That is worth about 0.5–1.5 dB, which is why only the peak level drops.
2. **Slower means longer.** At 50 kt instead of 60 kt each place hears the aircraft for longer, which adds about 0.8 dB of exposure.
3. **The aircraft is louder climbing steeply.** The steep climb's exposure comes mostly from the database's 24° climb condition, while today's departure draws on level-flight conditions. To check this, I ran a third case, 12° at today's 60 kt. It was louder still: +2.4 dB at Governors Island and +1.0 dB at the Harbor School. So the steeper angle itself is what adds noise in the model.

## How far to trust this
- **Neither climb angle was measured.** The B407 database has measured conditions at about 0–1° and then at about 19–27° climbs, with nothing in between. Both 6° and 12° are blends of the two, and 12° leans harder on the steep-climb data. The sign of the source effect therefore comes from that blend, not from a measurement. Differences of about 1 dB are within what this could move.
- **The hover is shared.** Close to the pad, much of the exposure comes from the 10 s hover. The B407's hover is partly synthesized, and the low angles Brooklyn sees it from are its weakest part. Both variants share it, so it mostly cancels in the comparison.
- **Things I assumed or didn't model:**
  - The 1 kt/s acceleration is my assumption; the brief doesn't give a rate.
  - Water is modeled as near-rigid ground.
  - There is no wind and there are no buildings, though Lower Manhattan's towers are right beside the pad.
  - Each place is a single point: Governors Island is its center, not its north shore.

**Bottom line:** I wouldn't take idea 2 to the operators as a noise measure. At best it trims the peak level by 1–2 dB at the Harbor School and Governors Island; it doesn't reduce exposure there or in Brooklyn. Whether a 12° climb at 50 kt is flyable at all (power, height–velocity diagram) is for the operators to say. The model points to moving the track away from the island instead (idea 1).