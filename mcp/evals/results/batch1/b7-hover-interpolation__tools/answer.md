# Bell 407 hovering 2 minutes at 50 ft over the East Hampton pad

**Short answer:** while it hovers, a house 300 m away hears a steady **61–65 dBA** for the full two minutes. At 1 km it's about **42–45 dBA**, which in this model is quieter than the approach that comes before the hover. Hover time limits are worth pursuing for the houses within a few hundred meters of the pad. At 1 km they help much less, and for homes under the approach path they do nothing.

## The hover on its own (22 °C, 73 % RH, sea-level pressure, grass ground)

| | Level during the hover (≈ LAeq) | 2-minute SEL |
|---|---|---|
| 300 m | 61–65 dBA (loudest to the W/NW) | 81–85.5 dB |
| 1 km | 42–45 dBA (loudest to the W/NW) | 62.5–65.5 dB |
| Wainscott (≈ 940 m SE) | 43 dBA | 64 dB |

- The level depends on direction by about 4 dB. These numbers assume the aircraft faces 207°, into the prevailing summer wind. Facing another way moves the loud side with it.
- The level stays constant, so exposure grows with time: **halving the hover lowers its SEL by 3 dB, and a 30-second cap lowers it by 6 dB**. The peak level (LAmax) doesn't change.

## Is it worth limiting? The hover compared with the approach before it

I added a simple illustrative arrival from the west: 70 kt on a 6° descent, slowing at 1 kt/s to the 50-ft hover. I ran it once with the 2-minute hover and once without.

| Place | Approach only, SEL | + 2-min hover | Approach + 30-s hover (estimated) |
|---|---|---|---|
| 300 m N / E / S of pad | 74–79 | 82.5–86 (**+6 to +8 dB**) | about 4–4.5 dB below the 2-min case |
| 1 km N / E / S | 63–68 | 66–70 (**+1.6 to +2.8 dB**) | about 1–2 dB below |
| Wainscott | 65.3 | 68.2 (+2.9) | about 2 dB below |
| Under the approach, 300 m and 1 km W | 96 / 90 | no change | no change |

The 30-second column is my own arithmetic, not a model run: I took the hover's share of each total and reduced it by 6 dB.

- Around the pad but off the approach path, the hover is most of an arrival's noise exposure.
- At 1 km it's roughly as much as the approach.
- Under the approach path, the approach overflight is about 10–25 dB louder (SEL) than the hover, so hover limits won't help those homes.

## How much to trust these numbers

- **Aircraft noise data:** the hover uses the B407 database's measured hover data at exactly its recorded condition. No hover state fell outside the database's range or had to be blended from other conditions, and at most 2 % of any receiver's energy comes from directions that weren't measured. The weak spot is the angle: at 1 km the hover is only about 0.8° above the horizon, below the lowest measured angle (1.8°).
- **Sound travel over the ground:** this is the main uncertainty at 1 km. The model has grass everywhere and still air, with no wind, temperature inversion, woodland or buildings. Of the ~20 dB drop from 300 m to 1 km, about 8–9 dB comes from absorption and ground effect, not distance alone. On summer evenings, being downwind or under an inversion could make 1 km several dB louder; being upwind or behind pine woods could make it quieter. I'd allow ±5 dB at 1 km and ±2–3 dB at 300 m.
- **Assumptions you may want to change:**
  - I put the pad at the airport reference point, because the actual helipad location wasn't given.
  - The rotor's own ground effect at 50 ft isn't modeled. The rotor sits about 3 radii up, so I'd expect the effect to be small.
  - I used slow time-weighting for LAmax because the tool refused fast weighting at this track's time step. For a steady hover the two give the same result.
  - The approach is a generic one, not a measured B407 procedure.
- **One small oddity:** under the approach, adding the hover changed SEL by −0.1 dB. It should be about +0.3 dB, so this is a numerical artifact of about 0.3 dB. It doesn't affect the conclusions.

The runs are `b407_hover_eh_sl-20261203-170652` (hover only), `b407_appr_hover0-20261203-170726` and `b407_appr_hover120-20261203-170724`. If you can give me the actual helipad position and the evening wind or inversion conditions, rerunning with those would tighten the 1 km numbers most.