# Steep (15°) arrival vs today's 6° arrival into H1, B407

**Short answer: no, you can't take these numbers as they are.** NICEOPS ran both arrivals without a single warning. But the 15° arrival's result rests partly on noise data that was never measured, and nothing in the run tells you that. The 15° numbers below show the direction of the effect. They aren't a prediction you could defend at a meeting.

## Does the B407 data cover a 15° approach?

Not really. The database's descent angles run from −24° to +35°, so a 15° descent is inside its stated range. That's why nothing was clamped and nothing complained. But look at the individual conditions in the database:

- **Steepest real-looking descents:** about −13.9° and −13.1°, both at about 51 kt. Nothing lies between −14° and −24°.
- **Every −24° and +35° entry is a pair attached to a level-flight condition** (for example −24° at 46.4 kt is level flight at 46.4 kt). Hover also has entries at −24° and +35°. That is the pattern panam uses when it copies measured conditions out to steeper and shallower angles. The AS350 and S-76D databases use the same pattern and label those entries "extended". This is my inference from the database's structure; the file itself doesn't say.
- **The B407 file doesn't record which entries were measured.** When that's missing, NICEOPS counts every entry as measured. So its usual check, a warning when an arrival leans mostly on made-up entries, can't trigger. The provenance output confirms it: the share from extended or synthesized entries comes back "unknown", and the low unmeasured-cell figure (0.5%) is only about missing cells inside entries, not this.

The run's own provenance shows the made-up entries being used. Near the pad, observers get their largest single contribution from the −24° copy of 46 kt level flight (31 observers) and from the −24° hover entry (7 observers). The 6° arrival leans on none of these. It is dominated by a −5.8° condition at about 62 kt that sits among plenty of 3–8° descents. The 6° arrival is well covered; the 15° final is not.

## The comparison

Both arrivals start at the same point, 1,000 ft and 90 kt on 056°, with the same 5.9 km of ground track, and both end hovering over H1. I assumed sea-level air at 13 °C and 63 % humidity, and hard ground for the water.

| Place | Sound exposure 6° | Sound exposure 15° | Change | Peak 6° | Peak 15° | Change |
|---|---|---|---|---|---|---|
| Governors Island (center point) | 78.6 dB | 78.8 dB | +0.1 dB | 62.9 dB | 66.3 dB | **+3.4 dB** |
| Harbor School | 82.8 dB | 80.7 dB | −2.1 dB | 69.1 dB | 68.6 dB | −0.5 dB |
| Brooklyn Bridge Park | 72.7 dB | 71.2 dB | −1.5 dB | 59.5 dB | 54.0 dB | −5.5 dB |
| Brooklyn Heights Promenade | 72.0 dB | 70.4 dB | −1.6 dB | 58.9 dB | 53.3 dB | −5.5 dB |

"Sound exposure" is the per-flight energy total (SEL); "peak" is the loudest moment (LAmax). Taken at face value:

- **Brooklyn waterfront:** about 1.5 dB less exposure and a peak about 5.5 dB lower.
- **Harbor School:** about 2 dB less exposure.
- **Governors Island's center point:** no change in exposure and a louder peak. The steep final comes in closer to the pad at a lower speed.

The exposure differences of 1.5–2 dB are the same size as, or smaller than, the error this database shows on measured approaches. They also come from the part of the flight that leans on the made-up entries. The Brooklyn peaks are dominated by the last few hundred feet, which is exactly that part.

## How the 15° arrival was set up

The brief only says "for the last stretch", so I chose:

- level to 60 kt, then 6° down to 850 ft;
- slow to 45 kt while steepening to 15°;
- 15° down to about 310 ft, then slow to a hover at 15°.

I picked 45 kt because 60 kt at 15° would be a descent of nearly 1,600 ft/min. The operator's actual speed, and where the steep segment starts, would change the numbers.

## What would make the 15° numbers usable

- **Ask whoever built the B407 database** whether any B407 descents steeper than about 14° were measured, and have it rebuilt so it records which entries were measured. Re-running would then give a real warning and a measured share.
- **Or use another type's database for this question.** The AS350 database does record which entries were measured, so its runs would warn and report the share. The site sheet suggests AStars are in the tour fleet, though the current fleet isn't verified.

One small oddity: in the 15° run's state file, the final hover sits about 3 ft below the observer plane, although the track ends about 8 ft above the pad. It only affects observers right at the pad. I didn't chase it.