## Idea 1: moving the departure north

**Short answer:** Governors Island does get clearly quieter. But I would not take idea 1 to the operators as written. On the brief's own numbers, the aircraft only reaches 1,000 ft and 90 kt about 3–4 km west of the pad. By then it's on the New Jersey side and already past the Statue, so the left turn onto 232° points it away from the Statue. A changed version that turns back toward the Statue as soon as the aircraft reaches 60 kt keeps most of the benefit for the island. It's worth taking to the operators as a trade-off, because the noise it removes from Governors Island goes partly onto the Battery.

### What I ran
- **Aircraft:** B407, using `databases/B407_fixed_load_factor.nod` and `B407.json`.
- **Procedures:** all flown from H1:
  - **Today:** a 10 s hover, then accelerate to 60 kt while climbing at 6° on 236°, climb at 6° to 1,000 ft, then accelerate to 90 kt at 1 kt/s.
  - **Idea 1 as written:** the same, on 262°, then a 20° bank turn through 30° onto 232°.
  - **Idea 1 with an early turn:** on 262° until 60 kt (about 1.2 km out, about 420 ft), then a 20° bank turn onto 225°, then climb and accelerate as today.
- **No flight condition fell outside the database.** None was clamped or held.
- **Settings:**
  - Hard ground, because the paths are over water (flow resistance 50,000).
  - Air at 13 °C, 63 % humidity, sea-level pressure. Without the pressure setting, the vehicle file would have used 86 kPa.
  - Calm air, straight-line sound paths, no buildings.
- **Metrics:** sound exposure (SEL) and peak level (LAmax, fast) for one departure.

### Results (change from today, dB; negative = quieter)

| Place | Today SEL / LAmax | Idea 1 as written | Idea 1 with early turn |
|---|---|---|---|
| Governors Island, north tip (approx.) | 79.7 / 69.0 | −7.4 / −10.7 | −6.4 / −10.8 |
| Harbor School | 76.6 / 63.4 | −8.0 / −10.2 | −5.3 / −8.1 |
| Governors Island (center) | 73.2 / 60.2 | −4.7 / −7.4 | −3.2 / −7.5 |
| **The Battery** | 75.8 / 59.1 | **+2.8 / +5.1** | **+2.9 / +5.2** |
| Battery Park City | 67.0 / 49.4 | +1.2 / +0.1 | +1.0 / +0.1 |
| Paulus Hook (Jersey City) | 60.2 / 42.5 | +4.0 / +3.3 | +1.1 / +3.5 |
| Statue of Liberty | 75.2 / 60.3 | −4.4 / −5.4 (route now misses it) | +0.5 / +1.4 |
| Brooklyn Bridge Park / Promenade | 67.7 / 50.9 | −0.7 / −0.3 | −0.5 / −0.3 |
| Red Hook | 61.7 / 43.9 | −2.3 / −2.4 | −0.5 / −2.3 |

### Who would notice
- **Governors Island would.** A drop of 5–8 dB SEL and 8–11 dB LAmax at the north and west shore, where the Harbor School is, is clearly noticeable.
- **The Battery would notice it the other way.** Peaks there go up about 5 dB, to about 64 dBA, and exposure about 3 dB.
- **Jersey City's waterfront** gets somewhat louder.
- **Brooklyn won't notice either way.**
- **Area totals:** the area at or above 65 dB SEL is about the same for all three procedures: 20.7 km² today, 19.9 km² as written, 21.5 km² with the early turn. The noise moves rather than shrinks.

### Recommendation for the operators
1. **Don't propose idea 1 as written.** It crosses onto the New Jersey side before the turn, which conflicts with the no-flying-over-land rule, and the turn sends it away from the Statue. My reading of the track positions puts it over Liberty State Park and Jersey City; please confirm that on a chart.
2. **Propose the early-turn version as an option, and say plainly what it trades.** Governors Island and the Harbor School get the large peak-level cut and 3–6 dB less exposure. In return, the Battery gets about 3 dB more exposure and 5 dB higher peaks. Whether that's worth it is a policy call: both are public parks, and the Battery also has the ferry crowds.
3. **Ask the operators to check safety and airspace first.** On 262°, the aircraft passes at about 60–140 ft within roughly 50 m of the pad's latitude, 120–350 m west of the pad. On my reading of the map, that is beside the Battery Maritime Building and the Whitehall ferry slips. Neither I nor NICEOPS has checked obstacles, ferry traffic or Hudson River Exclusion procedures.

### Caveats
- **One departure, calm air.** If every departure moves, the change in day-night level (DNL) at each place is roughly the SEL change shown. Arrivals, which are unchanged, will dilute it.
- **No wind or buildings.** Wind and Lower Manhattan's towers, which would reflect sound toward the Battery, aren't modeled. That makes the Battery numbers more likely to be low than high.
- **Rough place coordinates.** The Governors Island shore points are my approximations. Each named place is a single map point for the whole site.
- **Data limits.** About 10 % of the level on average (up to 29 % at some points) comes from parts of the database that weren't measured. The B407 database also doesn't record which of its conditions were measured and which were extended.
- **Area totals are partial.** They only count the calculation grid, which cuts off the end of each flight.
- **Idea 2 not run.** I didn't model the 12° climb. Combining the early turn with a steeper climb might also reduce the increase at the Battery.

Run IDs: `today_236-20261204-090455`, `idea1_262-20261204-090500`, `idea1b_early_turn-20261204-090553`.