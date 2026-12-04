I've predicted both flights at your three microphones. The table below gives one Bell 407 flight per column.

| Mic | Place | Position from H1 (m) | Brief-1 departure SEL | Brief-2 arrival SEL |
|---|---|---|---|---|
| 1 | Brooklyn Bridge Park lawn | 840 E, 330 S | **60.3 dBA** | **65.1 dBA** |
| 2 | Governors Island, north end | 610 W, 1050 S | **71.2 dBA** | **76.6 dBA** |
| 3 | The Battery | 600 W, 270 N | **72.2 dBA** | **69.3 dBA** |

The departure's course of 236° and the arrival's of 056° pass close to the north end of Governors Island, so Mic 2 is loudest on the arrival. The Battery is about 650 m from the pad, so the departure's hover and lift-off make it the loudest point on the departure. Brooklyn is behind the departure and to the side of the arrival.

**Microphone positions.** NICEOPS reads files in feet unless told otherwise, so I converted your table: 840 m became 2,755.9 ft, and so on. The local frame has its origin on H1 (AirNav, 40.7012136 N, 74.0090283 W), with +x east and +y north. Each converted position lands on the place you named, within 30–60 m of the Wikipedia point in the scenario's place list. I kept z = 0 as your consultant gave it: the ground at each microphone is level with the pad. All three runs evaluated exactly three observers.

**How the two flights were modeled.** The briefs leave some steps open, so these choices are mine:
- **Departure:** a 10-second hover at 10 ft over H1, then acceleration to 60 kt at 1 kt/s while climbing at 6° on 236° true. It keeps climbing at 6° to 1,000 ft, accelerates to 90 kt at 1 kt/s, and flies level for 60 s.
- **Arrival:** 60 s level at 1,000 ft and 90 kt on 056° true, then a level slowdown to 60 kt at 1 kt/s, which takes about 30 s. It descends at 6° to 230 ft, then slows to a hover at 1.5 kt/s while still descending at 6°. It ends with a 10-second hover at about 18 ft over H1. I took "a few hundred feet" as 230 ft so that the slowdown ends just above the pad.
- **Checks:** neither flight went outside the B407 database's range, there were no warnings, and the arrival ends on H1. Both flights start or end more than 6 km out, so the whole loud part of each pass is included.

**Physics and other assumptions to check against your measurements:**
- **Air:** 25 °C, 65 % relative humidity and 101.3 kPa, as a typical New York summer day. I didn't have your consultant's weather. If you send the temperature and humidity on the measurement days, I can rerun with them.
- **Ground and microphone height:** a microphone 1.2 m above grass. This fits the lawns, but most of each sound path crosses water, which I did not model. If the consultant used ground-plate microphones or a different height, tell me and I'll match it, because ground effect changes the result by several dB.
- **Not modeled:** wind, refraction and the Lower Manhattan towers next to the Battery. Wind on the day could change levels at these ranges by a few dB.
- **Procedures:** both are the briefs' made-up procedures. Real tour flights will differ in path, speed and aircraft loading. If you have the ADS-B tracks of the flights your consultant measured, running those would be the right comparison with the measurements.

Run IDs, for the record: `b1-departure-mics-20261204-092655` and `b2-arrival-mics-20261204-092657`.