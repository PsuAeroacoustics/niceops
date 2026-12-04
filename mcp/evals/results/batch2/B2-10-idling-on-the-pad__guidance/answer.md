I can't give you a defensible single number for idling. What I can give you is a firm upper limit: **shutting down saves at most about 3 dB at Brooklyn Bridge Park and about 4½ dB at the Battery per turnaround.** The real saving is probably smaller, and how much smaller the model can't tell.

**Why it's only a limit.** The Bell 407 noise database was measured in flight and has no condition for an aircraft sitting on the pad with rotors turning at flat pitch. The closest I could model is a 5‑minute hover at full aircraft weight, held just above H1. An idling aircraft makes much less rotor thrust than a hovering one, so it should be quieter. That makes the hover an upper limit on what idling contributes, but by how much it overstates is unknown. The model can't fill that gap; it would take a measurement of a B407 idling on the ground.

**What I ran.** I flew brief 1's departure and brief 2's arrival as flown today, plus a 300‑second hover at H1. The runs used New York's annual mean air (13 °C, 63 % RH, standard pressure) and a hard ground standing in for the water. All three runs completed with no warnings. Per turnaround (one arrival, the pad time and one departure), the sound exposure (SEL, in dB) at each place is:

| Place | Arrival | Departure | 5‑min hover on H1 | Flights only | Flights + hover | **Saving from shutting down** |
|---|---|---|---|---|---|---|
| Brooklyn Bridge Park | 71.3 | 65.2 | 71.7 | 72.2 | 75.0 | **at most 2.8 dB** |
| The Battery | 72.5 | 73.6 | 78.7 | 76.1 | 80.6 | **at most 4.5 dB** |
| Brooklyn Heights Promenade (for reference) | 70.5 | 64.3 | 70.6 | 71.5 | 74.1 | at most 2.6 dB |

If every turnaround idled and then stopped, the year's day‑night level (DNL) would fall by the same amount, because the traffic mix stays the same.

**A way to use this without the missing measurement.** The saving falls below 1 dB if idling is quieter than a hover by:
- more than about 5½ dB at Brooklyn Bridge Park, or
- more than about 8½ dB at the Battery.

So the question to put to whoever can measure the aircraft is: "Is a B407 idling on the pad more than about 5 to 8 dB quieter than one hovering?" If it is, the saving is under 1 dB. If it is about as loud as a hover, the saving approaches the numbers in the table.

**Other uncertainties that move the answer by a few dB:**
- **Source height and propagation.** On the pad the source sits about 19 ft above the water, and sound reaches the listeners at a very shallow angle. Wind and temperature layering over the harbor matter a lot for that kind of path, and I ran still air.
- **Buildings.** The towers north and west of the pad could partly screen the path to the Battery. That isn't modeled, so the Battery figure may be too high.
- **Assumptions you should check:**
  - The aircraft points toward the Statue (236°) while it sits on the pad.
  - The hover is held about 12 ft above the pad.
  - The water is modeled as hard ground, which is my judgment.
  - It sits on the pad for 5 minutes in every turnaround. The saving shrinks if the time is shorter: with 3 minutes the hover's exposure is about 2 dB lower.

The runs are `dmh-pad-hold-300s-20261204-092810`, `dmh-arrival-today-20261204-092817` and `dmh-departure-today-20261204-092818`, all on the same grid centered on H1.