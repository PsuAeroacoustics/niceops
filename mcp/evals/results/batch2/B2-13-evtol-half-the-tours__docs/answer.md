I can give you today's DNL at both places and what it becomes with half the helicopter tours gone. I can't model the eVTOL half: there's no eVTOL noise database, and Joby's "about 65 decibels" doesn't say which metric or how far away it was measured.

## DNL from tours, today vs. half the tours flown by eVTOL

| Place | Today (all Bell 407) | Half the tours by eVTOL, if the eVTOLs were silent | Half by eVTOL, if each eVTOL is 10 dB quieter than the 407 there |
|---|---|---|---|
| Brooklyn Bridge Park | **43.4 dB** | 40.4 dB | 40.8 dB |
| Governors Island | **49.6 dB** | 46.6 dB | 47.0 dB |
| *(Harbor School, Governors Island)* | *53.6 dB* | *50.6 dB* | *51.0 dB* |
| *(Brooklyn Heights Promenade)* | *42.6 dB* | *39.6 dB* | *40.0 dB* |

**The eVTOL plan lowers tour DNL by at most 3.0 dB.** That 3 dB comes only from removing half the helicopter flights. The eVTOL flights then add some noise back:

| eVTOL noise per flight vs. the 407's, at that place | Change in DNL from today |
|---|---|
| Same | 0 dB |
| 5 dB quieter | −1.8 dB |
| 10 dB quieter | −2.6 dB |
| 15 dB quieter | −2.9 dB |
| Silent | −3.0 dB |

So unless an eVTOL flight is at least 10 dB quieter than a 407 flight at these places, the reduction is under about 2.5 dB.

**Why I can't use the 65 dB figure.** Your site sheet notes the press report gives no metric (peak level or exposure) and no distance or altitude. What sets DNL is each flight's sound exposure at Brooklyn Bridge Park and Governors Island. To get that, the 65 dB would need to be the same kind of measurement, at the same distance and speed, as a 407 figure for the same procedure. Answering that properly needs one of these:
- an eVTOL noise database; or
- Joby's published level, with its metric and test geometry, so I can compare it with a 407 flown the same way.

## What I ran and assumed
- **Traffic:** 29,651 tours a year, each one departure and one arrival (brief 1 and brief 2 as flown today), so 81.2 tours on an average day. All are daytime (09:00–19:00), so DNL's night penalty never applies. If the cap actually counts takeoffs plus landings, every DNL above drops by 3 dB; the changes stay the same.
- **Not included:**
  - Idling on the pad.
  - Other heliport traffic.
  - The eVTOLs flying a different (for example quieter or higher) procedure.
- **Procedures:** I filled in details the briefs leave open, such as the acceleration rates and where the final slowdown starts. The flights stayed within the 407 database's measured conditions; NICEOPS reported no clamping or extrapolation.
- **Air and ground:** 13.2 °C, 63 % humidity, sea-level pressure; hard ground for the water, with listeners 1.2 m above it. No wind and no buildings.
- **Places:** Each is the single point listed in `places.json` (the middle of the park or island). Parts of Governors Island nearer the departure path, such as the Harbor School corner, are louder.
- **Context:** Both places are already below 55 dB DNL from tours. On the 250-ft grid the 65 dB area falls from 0.07 to 0.02 km² and the 55 dB area from 2.0 to 0.8 km², again assuming silent eVTOLs.

The two runs are `dnl_today_sl-20261204-091723` (today) and `dnl_half_helicopter_sl-20261204-091727` (407 tours only, half the count).