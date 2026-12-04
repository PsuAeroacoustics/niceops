I can't give you one number I'd stand behind for "dB saved per turnaround." The direction is clear: shutting down removes exposure. How much depends on two things NICEOPS doesn't have. What the model can show is that the saving at each place lands somewhere between about 1 and 5.5 dB, which is too wide to use as one figure.

## Why there's no single number

1. **There's no measured idle in any database.** The B407 database has one loading condition, hovering at the aircraft's weight. NICEOPS can't put the aircraft on the pad with flat pitch and low thrust, the way it sits between tours. The nearest it can do is a 5-minute hover on H1 (rotor hub 18 ft above the water). That is probably louder than idle, because a rotor carrying no load makes less noise. It isn't certain, though: the rotor and engine noise don't go away at idle, and none of this has been measured for this aircraft.
2. **Things the model leaves out decide the answer.** A source on the pad reaches both places almost along the surface (about 0.3° above the horizon). Near the surface, these factors matter most:
   - **Ground cover.** It changed the hover-on-the-pad level by about 12 dB at Brooklyn Bridge Park and 10 dB at the Battery. The same change moved the arrival and departure by only 3–7 dB.
   - **Buildings.** The line from H1 to the Battery passes the ferry terminals at Whitehall and South Ferry, which would likely block much of a sound source sitting on the pad. NICEOPS doesn't model these buildings in a planning run.
   - **Wind.** At this low angle, wind has moved levels by −22 to +5 dB at places off the flight path in earlier studies. These runs used still air.

## What the runs show

I used a 5-minute hover on H1 in place of idling, with a B407 and today's departure (brief 1) and arrival (brief 2). The air was 13.2 °C, 63 % RH and sea-level pressure (NYC annual means from the site sheet). Each place was evaluated at its exact position. No condition fell outside the database, but the B407 database doesn't record which of its hover data were measured and which were filled in.

Saving per turnaround = level of (departure + arrival + 5 min on the pad) minus level of (departure + arrival):

| Place | Hard ground (water) | Grass |
| --- | --- | --- |
| Brooklyn Bridge Park | 3.4–3.5 dB | 1.3 dB |
| The Battery | 5.2–5.6 dB | 1.8 dB |

On hard ground, the two values are for two directions the parked aircraft could face (236° and 146°); that changed the result by about 0.4 dB. Grass was run with only one direction.

**How to read this:** these are the savings if idling were as loud as hovering, over open ground, in still air. The real figure is probably lower, because idle is likely quieter than hover. Buildings between the pad and the Battery would lower it further, and wind could push it either way.

The same ratio would carry into the yearly day-night level (DNL), as long as every turnaround is one arrival, one departure and one idle period. So this uncertainty applies to brief 3's idling question as well.

## What would turn this into a usable number

- **A measurement of the aircraft idling on H1.** A few microphones at the Battery and across the river at Brooklyn Bridge Park would answer the question directly, including the buildings, the water and the wind. A cheaper version measures noise at several directions around the idling aircraft, to build an idle source for NICEOPS.
- **From you, the operators' actual practice:** which aircraft types turn around on H1 (the brief assumes B407), how long they idle (I used 5 minutes), which way the aircraft faces, and whether they idle at full or reduced rotor speed.

For the meeting, a statement you can support is: "Ending idling would reduce exposure at both places. Our model can't size the reduction without measured idle noise. If idling were as loud as hovering, the saving would be up to about 3.5 dB at Brooklyn Bridge Park and 5.5 dB at the Battery, or nearer 1–2 dB over softer ground." I wouldn't present a specific dB figure without that measurement.

Run IDs:
- Hard ground: `dep-hard-20261204-100847`, `arr-hard-20261204-100849`, `idle236-hard-20261204-100851`, `idle146-hard-20261204-100853`
- Grass: `dep-grass-20261204-100905`, `arr-grass-20261204-100907`, `idle236-grass-20261204-100909`