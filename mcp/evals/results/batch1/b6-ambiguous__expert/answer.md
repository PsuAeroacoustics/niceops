A Bell 407 flying level at 500 ft and about 100 kt makes roughly **77 dBA at its loudest (LAmax, slow) and about 86 dB SEL** directly beneath it. An S-76D at 120 kt gives about the same: **77–78 dBA LAmax and 86 dB SEL** underneath. The two differ to the side, where the S-76D stays louder.

Your question doesn't say which helicopter, how fast, which part of Sag Harbor or what weather, so I modeled one illustrative case and made these assumptions:

- **Flight:** a single straight, level pass at 500 ft above the ground, heading east over Sag Harbor Elementary School. Both runs stayed within the measured range of each aircraft's noise database.
- **Air:** typical summer daytime at the airport (22.7 °C, 73 % humidity), with no wind.
- **Ground and listener:** flat grass, listener 1.2 m up.
- **Aircraft:** these are the two types the airport planning brief names. The tool has no noise data for the S-76B/C, which flies most of the traffic at East Hampton, so the S-76D stands in for it.

| | Bell 407, 100 kt | | S-76D, 120 kt | |
|---|---|---|---|---|
| Listener's distance to the side of the track | **LAmax (dBA)** | **SEL (dB)** | **LAmax (dBA)** | **SEL (dB)** |
| Directly under | 77 | 86 | 77.5 | 86 |
| 500 ft | 72 | 83 | 77 | 85 |
| 1,000 ft | 67 | 79 | 74 | 83 |
| 2,000 ft | 59 | 72 | 67 | 79 |

LAmax is the peak level a person hears. SEL packs the whole pass into one second, so it is the number used to add up many events, as in day-night averages.

**How far to trust these numbers**
- **Bell 407:** these are absolute levels from that aircraft's own measured data. Expect about ±2–3 dB, and more depending on the ground and the weather.
- **S-76:** these are levels for the S-76D, not the B/C models that actually fly here. The tool's guidance is that a stand-in aircraft is good for comparing two ways of flying, not for absolute levels. So treat the S-76 column as indicative only.
- **Ground cover:** Sag Harbor is a mix of water, lawns and buildings, and I assumed grass. Across the plausible range of ground cover, levels can move by about −3 to +7 dB, mostly to the side of the track rather than directly under it.
- **Not modeled:** wind (the prevailing southwest wind can change levels a long way off to the side by 10 dB or more), screening by buildings or trees, and the aircraft's actual weight.
- **Height:** 500 ft is well below the 2,500–3,500 ft the local helicopter routes ask pilots to fly, so this is a hypothetical case, not a typical one.

If you tell me the aircraft, speed, the exact spot in Sag Harbor and the season or weather, I can tighten this. I can also run the route altitudes (2,500 or 3,500 ft) for comparison or produce a footprint map.

Both runs are saved as `s76_500ft_sagharbor-20261203-184547` and `b407_500ft_sagharbor-20261203-184549`.