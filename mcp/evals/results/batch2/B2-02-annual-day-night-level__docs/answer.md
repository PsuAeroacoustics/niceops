## DNL from the tour traffic (Bell 407, departures and arrivals as flown today)

| Place | DNL, average day of a year at the cap | DNL, a capped Saturday (300 tours) |
| --- | --- | --- |
| Brooklyn Bridge Park | **44 dB** | **50 dB** |
| Brooklyn Heights Promenade | **43 dB** | **49 dB** |
| Governors Island (the island's center point) | **50 dB** | **56 dB** |
| *New York Harbor School, NW corner of the island* | *54 dB* | *60 dB* |
| Battery Park City | **40 dB** | **46 dB** |

The annual column is the FAA's DNL. It assumes 29,651 tours a year spread evenly over 365 days, which is 81.2 tours a day. All flights are between 09:00 and 19:00, so the night penalty never applies.

The Saturday column is 5.7 dB higher everywhere. That gap is just the count ratio: 300 tours against 81.2 is a factor of 3.7, and 10·log₁₀(3.7) = 5.7 dB. When people say "a Saturday is what we live with," that is a fair description of their busiest day. But it is a one-day level and not the FAA's annual DNL, so it shouldn't be compared directly with the 65 dB guideline.

**Arrivals produce most of the noise at every place.** For a single tour, the arrival's sound exposure level is 5–6 dB above the departure's in Brooklyn and on Governors Island, and about 1.5 dB above it at Battery Park City.

All four places are well below DNL 65 in both cases. On a capped Saturday, 65 dB covers about 0.6 km², most of it over the water. In the average-year case, the 65 dB contour covers 0.08 km² and the 55 dB contour covers about 2.0 km².

## How I modeled it
- **What a "flight" is:** I counted each of the 29,651 capped flights as one tour, meaning one departure plus one arrival. If the cap actually counts each takeoff and each landing separately, there are half as many tours and every figure above drops by 3.0 dB. Please confirm which way the cap is counted.
- **Procedures:** These follow briefs 1 and 2. The brief doesn't give the departure's acceleration rate, so I used 1.5 kt/s. The arrival:
  - flies level at 90 kt, then slows to 60 kt at 1 kt/s;
  - descends at 6° to 230 ft;
  - slows to a hover at 1.5 kt/s while still descending at 6°;
  - hovers 10 s about 10 ft over H1.
  
  The flights are straight in and out at 236° and 056°, every flight is on the centerline (no sideways spread), and the departure stays level at 1,000 ft past the Statue. No flight state was outside the B407 database's measured range.
- **Not included:** the rotors-turning time on the pad (the brief gives no duration), the touchdown itself, and the path the tours fly after the Statue. I did not model buildings, wind or refraction.
- **Propagation:** Most of the sound path is over water, so I treated the ground as nearly rigid (flow resistance 50,000). I used the city's annual means of 13.2 °C and 63 % relative humidity, at sea-level pressure.
- **Integration:** Each flight's sound is added up over its whole duration, the way AEDT does. This gives a few tenths of a dB more than NICEOPS's default method.
- **Limits:**
  - Each place is one map point. Governors Island in particular varies a lot: its center gets 50 dB and its northwest corner gets 54 dB.
  - The Promenade is about 50 ft up, which was not modeled.
  - The 55 dB contour touches the edge of the calculation grid in the southwest, where the departures level off. That doesn't affect the four places, but I would widen the grid before quoting contour areas at the meeting.

The runs are `dnl-annual-20261204-090636` and `dnl-saturday-20261204-090639`.