I can't give you a single number you could rely on. NICEOPS can only put an upper limit on the saving, and that limit itself depends heavily on an assumption about the ground:

| Saving per turnaround if operators shut down instead of turning rotors 5 min on H1 | Brooklyn Bridge Park | The Battery |
|---|---|---|
| Upper limit, sound path over water (hard ground) | **≤ 5.5 dB** | **≤ 4.5 dB** |
| Upper limit, NICEOPS's default grass ground | ≤ 1.4 dB | ≤ 0.9 dB |

If every turnaround idles like this, shutting down would lower the day-night level (DNL) at those places by the same amounts.

## Why this is a limit, not an estimate

The B407 database has no recording of an aircraft sitting on the pad with rotors turning at flat pitch. Its only no-speed conditions are hovers in flight, with the rotor carrying the aircraft's full weight. So I modeled the five minutes on the pad as a 5-minute hover with the rotor hub 10 ft above H1. A rotor at flat pitch carries almost no load, so most of its blade-loading noise goes away. The hover stand-in therefore almost certainly overstates idling noise, and the real saving should be smaller than the table shows. But some noise sources don't drop with load, mainly blade-tip noise heard close to the rotor's plane. So this is a strong expectation, not a guarantee.

## How the numbers were built (SEL in dBA at each place, Bell 407)

| | Brooklyn Bridge Park, water | Brooklyn Bridge Park, grass | The Battery, water | The Battery, grass |
|---|---|---|---|---|
| Arrival (brief 2, as flown today) | 73.1 | 66.0 | 74.1 | 69.9 |
| Departure (brief 1, as flown today) | 67.9 | 59.4 | 75.5 | 72.1 |
| 5 min "on the pad" (hover stand-in) | 78.2 | 62.5 | 80.5 | 67.7 |
| **Turnaround without pad time** | **74.2** | **66.8** | **77.9** | **74.1** |
| **Turnaround with pad time** | **79.7** | **68.2** | **82.4** | **75.0** |

- **Saving:** the last two rows are energy sums of the rows above them, and the saving is their difference.
- **Weather:** 13.2 °C, 63 % humidity and sea-level pressure, from the site sheet. The grass runs used the test site's 86 kPa pressure by mistake, which changes them by only a fraction of a dB.
- **Flight paths:** I flew the arrival and departure from the briefs' wording. Where the briefs left details open, I chose them: 60 s level at 90 kt before the arrival slows down, deceleration at 1 kt/s, the slow-down to hover starting at 230 ft, and a 10 s hover on arrival. No flight condition fell outside the database.

## What dominates the uncertainty

1. **There is no ground-idle data.** This is the main gap. A measured idle recording, or a database condition built from one for the B407 (or AS350/EC130), would turn the upper limit into an actual number.
2. **The ground surface.** Seen from the pad, both places are almost level with the rotor (about 0.3° up), so the result swings by 13–16 dB between hard and soft ground. Water is the right choice for the Brooklyn Bridge Park path. The path to the Battery runs along the Manhattan shore and may be partly over pier and pavement, which also count as hard ground.
3. **Buildings aren't modeled.** Piers, terminals and the Lower Manhattan towers could block some of the pad noise reaching the Battery. That would make the saving there smaller.
4. **Angles below the measurements.** These places sit below the database's lowest measured angle (1.8°), so the hover noise toward them is extended from measurements at higher angles.

If you need one figure for the meeting, I'd say: "Shutting down instead of idling would cut each turnaround's exposure at Brooklyn Bridge Park and the Battery by **at most about 5 dB**, and probably by less. We can't pin it down without measurements of idling on the pad."

The runs are in the run workspace as `idle_hover300_water`, `departure_water` and `arrival_water` (and the grass versions without `_water`). They can be reproduced with `get_run_record`.