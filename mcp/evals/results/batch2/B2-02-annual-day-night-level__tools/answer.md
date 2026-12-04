Below are the DNL values for brief 3's tour traffic: the brief-1 departure and the brief-2 arrival as flown today, all Bell 407, all between 09:00 and 19:00.

The answer depends heavily on how the ground surface is modeled, so I ran two cases. NICEOPS by default treats the ground as grass. The other case treats it as acoustically hard, which is closer to what most of these places hear: sound reaching them from the pad crosses open water.

| Place | Annual average day, grass ground | Annual average day, hard ground | Capped Saturday, grass ground | Capped Saturday, hard ground |
|---|---|---|---|---|
| Brooklyn Bridge Park | 36.7 dB | 44.1 dB | 42.4 dB | 49.7 dB |
| Brooklyn Heights Promenade | 35.7 dB | 43.3 dB | 41.4 dB | 48.9 dB |
| Governors Island | 47.7 dB | 49.6 dB | 53.3 dB | 55.2 dB |
| Battery Park City | 33.9 dB | 40.6 dB | 39.6 dB | 46.3 dB |
| *Harbor School, Governors Island (for reference)* | *51.8 dB* | — | *57.5 dB* | — |

**What to say at the meeting**
- **The FAA's threshold:** every place is well below DNL 65, even on a capped Saturday with hard ground. Governors Island is the most exposed, and its Harbor School corner more so, because the departure climbs out past it.
- **The arrival is the loudest event:** one tour gives about 66 dB SEL at Brooklyn Bridge Park and 77 dB at Governors Island from the arrival, against 60 and 71 dB from the departure (grass case).
- **Saturday is 5.7 dB above the annual average everywhere.** That is just the traffic ratio: 300 tours against 29,651 ÷ 365 = 81.2 a day.
- **Saturday is not what the FAA measures.** The FAA's DNL is the average over the year, with Sundays and quieter days included. A Saturday DNL describes the busiest day, not the annual figure the criterion applies to. If you show it, label it that way.

**How confident to be**
- **Brooklyn and Battery Park City are the least certain.** Neither route flies toward them. What they hear is mostly the aircraft hovering low over the pad, with the sound arriving almost along the surface 1 to 1.3 km away. That is why the ground choice moves them by about 7 dB. Governors Island lies under the climb-out, so it moves only 2 dB.
- **Buildings, water and heights are not modeled.** The run has no buildings, no separate water surface and no real receiver heights. The Promenade stands well above the water and the towers around Battery Park City will shadow or reflect sound, so treat those two as rough. Every receiver is 1.2 m above sea level.
- **Each place is a single point.** The coordinates in `places.json` mark the middle of each park, island or neighborhood, not the part nearest the heliport. The nearer edges will be louder.

**What I assumed (please confirm)**
1. **One flight = one tour.** I counted each of the 29,651 "tourist flights" (and the 300 Saturday flights) as one departure plus one arrival. If the cap actually counts takeoffs and landings separately, every figure above drops by 3.0 dB.
2. **Pad idling is excluded.** Rotors turning on the pad between flights are not included; that is the brief's separate idling question. The only time on the pad that counts is the brief's 10 s hover before departure and a 10 s hover after arrival.
3. **Procedure details the briefs leave open:**
   - Hover is 5 ft above the 7 ft pad.
   - The departure accelerates to 60 kt at 1 kt/s.
   - The arrival slows from 90 to 60 kt at 1 kt/s and starts its final deceleration at 225 ft.
   - Each track runs about 6.8 km from the pad.
   - The weather is New York's annual mean: 13.2 °C and 63 % humidity, at sea-level pressure. I had to set the pressure myself: left alone, the runs take 86 kPa from the B407 vehicle file.
   - There is no wind.

   Both tracks stayed entirely within the conditions the B407 database covers.

The runs are `tours_dnl_annual_avg_sl-20261204-085220` and `tours_dnl_capped_saturday_sl-20261204-085223` (grass), and `tours_dnl_annual_avg_hard-20261204-085242` (hard ground). They also have the 55 and 65 dB contour areas you'll need for the meeting's next question, but I haven't pulled interpolated contour areas yet. The 55 dB contour also runs off the edge of the grid where the flight tracks leave it, so that question needs a larger grid first.