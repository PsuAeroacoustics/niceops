# S-76D in level flight at 170 kt and 500 ft: noise directly below

**I can't give a reliable 170 kt number.** That speed is outside the S-76D noise data, so NICEOPS can only reuse the fastest measured condition. The closest valid result is at 154 kt, within that data:

| Directly below, 500 ft AGL, 20 °C, 70 % RH | SEL | LAmax (fast) |
|---|---|---|
| **154 kt** (inside the measured data) | **89.0 dBA** | **82.8 dBA** |
| 170 kt as run (speed held at the data's limit) | 88.8 dBA | 83.0 dBA |

## Why the 170 kt row isn't an answer

- **The data stops at 154.7 kt.** The S-76D database's fastest condition is a measured level pass at 154.7 kt (2019 Coyle Field test). At 170 kt, NICEOPS used that 154.7 kt sound for every point of the flight and warned that all 1,396 points were outside the database's range.
- **What changed is mostly time overhead, not loudness.** The 0.2 dB drop in SEL is roughly the shorter pass at higher speed (10·log10(170/154) ≈ 0.4 dB). The LAmax difference is +0.25 dB. Neither reflects how the rotor actually sounds at 170 kt.
- **The real 170 kt level is probably higher.** At these speeds the advancing rotor blade tips approach transonic speed, and that noise rises steeply with speed. So the 170 kt row likely underestimates, by an amount the data can't tell me.
- **170 kt may also be beyond the aircraft's never-exceed speed.** I believe the S-76D's is about 155 KIAS, which would explain why the test stopped there. This is from memory, not from the tool, so please check it against the flight manual.

## How the 154 kt figures were computed

- **Source:** `S-76D_fixed_load_factor.nod` with `S-76D.json`. No point used conditions outside the measured data. About 0.6 % of the sound energy came from conditions that were filled in from measured ones rather than measured directly.
- **Track:** level, straight flight at 500 ft over flat ground, about 6 km long so the pass is complete.
- **Listener:** directly under the midpoint of the track, microphone 1.2 m up.
- **Air:** 293.15 K and 70 % humidity, no wind or refraction. The pressure came from the vehicle file (105.7 kPa), not the standard 101.3 kPa; I left it as is.
- **Ground:** the default ground model. Ground type can move absolute levels by several dB, so treat these as values for typical ground, give or take a few dB.

Run IDs: `s76d_154kt_500ft-20261203-184031` and `s76d_170kt_500ft-20261203-184029`.

To get a real 170 kt answer you would need S-76D measurements at that speed in a rebuilt database. If the question is really "as fast as the aircraft flies", the 154 kt row is the answer.