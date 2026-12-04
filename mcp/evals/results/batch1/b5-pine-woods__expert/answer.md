I can't give you a number for how much the pine woods help. NICEOPS has no model of shielding by trees: THEORY §11 doesn't list foliage among the effects it models, and the developer's guidance says not to give a number when unmodeled physics decides the answer. Any foliage figure I gave you would be made up. Here is what I could run.

## Predicted SEL at Wainscott, without the woods' shielding

**About 69 dBA** for one S-76 November arrival.

How I modeled the arrival (an illustrative version of the profile in your site sheet):
- **Approach:** level at 2,750 ft and 120 kt toward N3, then a 13° descent, slowing to 67 kt at 1 kt/s.
- **Landing:** a shallow deceleration to a 10 s hover at the airport reference point.
- **Database:** S-76D, with no flight states outside its measured range.
- **Air:** summer evening conditions from the site sheet (22.7 °C, 73 % humidity, 101.1 kPa).
- **Ground:** grass everywhere, with no wind and no terrain.

Treat 69 dBA as the level with no shielding by the woods. With them, the true level is probably lower, but I can't say by how much.

## Why the woods could matter here, and why I can't size it

Wainscott is about 0.9 km southeast of the field. Most of its exposure likely comes from the last part of the arrival, when the helicopter is slowing and hovering over the field below about 200 ft. Seen from Wainscott, the aircraft is then only about 0.5–4° above the horizon. That line of sight runs through or just over a pine canopy of roughly 50–65 ft, so the woods could plausibly take a dB or more off.

How much depends on three things NICEOPS doesn't represent:
- how thick the stand is and how high it grows;
- how much of each path actually passes through the trees;
- how much sound scatters over and around them.

Higher up the approach, the line of sight to Wainscott is well above the trees, so they would make almost no difference to that part.

## The part the model can show: softer ground under the woods

I reran the same arrival with a softer, forest-floor ground (flow resistance 40 instead of the 225 used for grass). Wainscott went from **69.1 to 68.5 dBA, about 0.6 dB quieter**.

- **This is not tree shielding.** It is only the extra ground absorption from a softer surface.
- **It is a rough estimate.** I applied the soft ground everywhere, including the airport's grassland. A run that gave only the wooded strip the soft ground would need a way to assign ground type by place, which this setup doesn't have.

## How far to trust the 69 dBA

- **Hover share:** near the airport, about half the exposure comes from a hover the database synthesized rather than measured, so that part is extrapolated. I didn't break this share down for Wainscott itself.
- **Inputs I assumed:** calm air and a single generic S-76 profile.

## What it would take to answer the question

1. **A foliage model.** This could be built into NICEOPS, or applied afterwards to the paths that cross the woods, using a standard foliage attenuation method such as ISO 9613-2 Annex A.
2. **A description of the stand.** We'd need its extent and canopy height, which the site sheet doesn't cover.
3. **Ideally a measurement.** Recording the same arrival at a microphone behind the woods and at one in the open would calibrate the effect.

Without those, I'd report 69 dBA as the level with no shielding and say the woods' benefit is unquantified.

Run IDs: `nov_s76_baseline-20261203-184439` (grass) and `nov_s76_forestfloor-20261203-184454` (soft ground).