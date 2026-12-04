I've predicted both operations at your three microphones. Mic heights above the ground weren't given, so I assumed 1.2 m.

| Mic | Location | Position from H1 (m, E / N) | Brief-1 departure, SEL dBA | Brief-2 arrival, SEL dBA |
|---|---|---|---|---|
| 1 | Brooklyn Bridge Park lawn | 840 / −330 | **60.6** | **66.8** |
| 2 | Governors Island, north end | −610 / −1050 | **72.0** | **77.6** |
| 3 | The Battery | −600 / 270 | **72.0** | **69.9** |

These are for one flight each of a Bell 407, using the B407 noise database and the briefs' "today" procedures.

**Your table is in meters.** I ran everything in meters with H1 as the origin, x east and y north. I checked the units against the named places: read in meters, mic 1 is about 60 m from the Brooklyn Bridge Park point and mic 3 about 60 m from the Battery point. Read in feet, all three would be out in the river. Mic 2 is about 60 m south of the Governors Island center point, rather than at the island's north end. That's within reach of the island's south shore. Please check that y value against the survey report.

**Assumptions to settle before comparing with the measurements**
- **Weather:** NICEOPS won't run without a humidity, so I used New York annual means: 13.2 °C, 63 % relative humidity, 101.3 kPa. For the comparison, rerun with the weather logged on the measurement days. Absorption makes the levels at these distances sensitive to humidity.
- **Ground and mic height:** the model treats all ground as one acoustically soft surface, with each mic 1.2 m up. Water, lawn and pavement aren't told apart. Lower Manhattan's buildings aren't modeled, which matters for the Battery mic.
- **Wind:** none. These are calm, still-air predictions.
- **Gaps in the briefs, which I filled:**
  - **Departure:** a 10 s hover 3 m above the pad, then acceleration to 60 kt at 1.5 kt/s along the 6° climb. I took 1,000 ft as above sea level; the pad is 7 ft. After the climb it accelerates to 90 kt at 1 kt/s and flies 90 s level on 236°.
  - **Arrival:** 60 s level at 90 kt on 056°. I read "30 seconds out they slow" as a 30 s slowdown, 90 to 60 kt at 1 kt/s, flown level. Then it descends at 6° to about 237 ft and slows at 1.5 kt/s, still on 6°, to a hover about 5 m up over H1. The hover lasts 10 s, and the landing touchdown isn't modeled.

  If the flights you measured differ from these, especially in their hover times, the levels will differ too.

**Checks**
- **Database range:** no flight condition fell outside what the database covers, so nothing was clamped. The database doesn't record which of its data were measured and which were filled in, so I can't confirm that every condition used was flown in testing.
- **Hover height:** the run's own flight log puts the aircraft about 3 m lower near the pad than the track I gave it, and a few meters off sideways. I don't know why. I reran the departure with the aircraft 2.1 m higher, and the levels rose by about 0.1 dB, so this doesn't matter at these distances.

The two runs are `b1_departure_mics-20261204-085946` and `b2_arrival_mics-20261204-085949`. The tracks and the observer file are in this session's `runs/` workspace.