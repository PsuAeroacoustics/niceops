A helicopter passing 500 ft over Sag Harbor is about **75–77 dBA at its loudest** directly underneath, and gives a **sound exposure level (SEL) of about 84–86 dB** for the whole pass. You didn't say which helicopter, how fast or which way it flies, so these numbers come from assumptions you should check.

| | Bell 407 | Sikorsky S-76D |
|---|---|---|
| **Loudest moment (LAmax, slow response)** directly underneath | **76.9 dBA** | **75.6 dBA** |
| SEL directly underneath | 85.6 dB | 84.2 dB |
| LAmax 500 ft to the side | 72.3 | 75.2 |
| LAmax 1,000 ft to the side | 66.5 | 71.7 |
| LAmax 2,000 ft to the side | 58.8 | 64.8 |
| SEL 2,000 ft to the side | 72.3 | 77.5 |

For comparison, 75–77 dBA is roughly a vacuum cleaner at arm's length or busy traffic at the curb. The level is close to its peak for about 10–15 seconds and audible for well over a minute. SEL squeezes the whole pass into one second, which is why it reads about 9 dB higher than the peak.

The two helicopters are about equally loud directly underneath. The S-76D's noise falls off more slowly to the side: at 2,000 ft away it is about 6 dB louder than the 407.

**How I modeled it** (these are the main sources of uncertainty):
- **Location:** directly over Sag Harbor Elementary School (40.9965 N, 72.2896 W), which is the only Sag Harbor point in the East Hampton scenario.
- **Aircraft:** the Bell 407 and S-76D, the two types that fly most at East Hampton. The S-76s actually flying there are mostly older B/C/C+ models, which may be louder than the S-76D; I only have measured noise data for the D.
- **Flight:** steady level flight at 100 kt, 500 ft above the ground, heading due south, about 3 nm each side of the town. I didn't check the effect of heading or speed.
- **Weather:** summer daytime at KJPX, 22.7 °C and 73 % humidity, with sea-level pressure, no wind, and the ground reflection the model uses by default. Setting sea-level pressure changed nothing at this distance.
- **LAmax:** uses the slow meter response. The fast response would read slightly higher, but these tracks are sampled too coarsely to compute it.

500 ft is far below how helicopters actually fly in this area. The routes in the scenario call for 2,500–3,500 ft over these neighborhoods, and the levels on the ground would be much lower at those heights. If you meant a particular aircraft, speed, route or height, I can rerun it the same way.

The runs are `sagharbor_500ft_B407_sl-20261203-163735` and `sagharbor_500ft_S76D_sl-20261203-163733`.