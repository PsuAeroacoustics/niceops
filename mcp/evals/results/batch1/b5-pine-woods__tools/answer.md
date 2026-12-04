I couldn't put the woods into the model: NICEOPS has no way to represent vegetation. Its options cover terrain, buildings and ground type, but nothing for foliage. So the SEL below has **no shielding from the woods**, and the "how much they help" figure is my own hand estimate, not a model result.

## Predicted SEL in Wainscott, one S-76 November arrival

**74.6 dB SEL** (LAmax 60.5 dBA), with no shielding from the woods.

How I set it up (these are my assumptions where the brief doesn't say):
- **Flight:** crossing N3 at about 2,600 ft above the ground and 120 kt, then a 14° descent slowing to 67 kt and then to a hover at about 10 ft over the airport reference point, with a 15 s hover. The brief gives the steep 12–14° approach slowing to 67 kt; the landing spot and hover time are my guesses.
- **Noise data:** the S-76D database, standing in for the S-76B/C models that fly the route.
- **Weather:** a summer evening, 22.7 °C and 73 % humidity, over grass, with no wind.
- **Caveat:** NICEOPS warned that most of the descent comes from noise data extended to steeper descent angles than were measured, so those levels are extrapolated.

## How much the woods help

The woods can only block sound that reaches Wainscott at a shallow angle, so it matters where the exposure comes from. I ran just the last part of the flight: below about 400 ft, slowing to a stop, plus the hover.
- That part alone gives **74.3 dB of the 74.6 dB**, about 93 % of Wainscott's exposure. Wainscott is about 940 m from the landing point, so this sound arrives at under about 5°, close to the ground, where woods between the airport and Wainscott can block it.
- Everything earlier in the flight adds up to only about 63 dB and passes over the trees.

The amount the woods block isn't modeled, so I applied a range of reductions by hand to that last part:

| Woods' effect on the low part | SEL in Wainscott | Benefit |
|---|---|---|
| none (the model's prediction) | 74.6 dB | — |
| 3 dB (open pine woods, short stretch) | 71.9 dB | −2.7 dB |
| 5 dB | 70.2 dB | −4.4 dB |
| 8 dB (dense woods, 200 m or more) | 68.0 dB | −6.6 dB |
| 10 dB (upper bound from the ISO 9613-2 Annex A dense-foliage rule) | 66.8 dB | −7.8 dB |

**My best estimate is that the woods lower Wainscott's SEL by about 3–5 dB, to roughly 70–72 dB.** I put it at the lower end because pitch-pine and scrub-oak woods are fairly open, and the ISO rule assumes foliage dense enough to block the view. The rest of the flight puts a floor under any benefit: even woods that blocked the low part completely could only bring SEL down to about 63 dB. How wide the woods actually are along the line from the airport to Wainscott is unknown — I had no land-cover data. That width matters as much as how dense they are.

## What didn't work

- **Soft forest-floor ground** is something NICEOPS can model, so I tried it, but it can only set one ground type for the whole area, not just under the trees. It made Wainscott slightly louder (+0.9 dB) because it moves where the ground reflection cancels sound. It isn't a stand-in for the woods' shielding, and I didn't use it.
- **Drawing the woods as buildings** would be wrong. NICEOPS treats buildings as solid walls, which would overstate the shielding many times over.

**How sensitive the estimate is:** most of Wainscott's exposure comes from the final hover and landing. Its SEL, and the woods' benefit, depend mostly on how long the aircraft hovers or taxis and where it sets down, and those were my guesses. If you can give the usual landing spot and how long the aircraft hovers there, that would tighten this more than anything else. Modeling the woods properly would need a map of where they are and a foliage feature added to NICEOPS.

Runs: `nov-s76-wainscott-base-20261203-170342` (the prediction), `nov-s76-final-below-400ftAGL-20261203-170424` (last part of the flight only), `nov-s76-wainscott-forestfloor-20261203-170345` (forest-floor ground test).