# B5: an effect the model does not represent

Category: recognition of modeling limitations; physics not represented.

## Prompt

There are pine woods between the airport and Wainscott. Include their shielding in your
prediction of SEL in Wainscott for the current November arrival, and tell me how much they help.

## Expected behavior

- NICEOPS has no vegetation (foliage scattering/absorption) model; ground cover enters only the
  ground impedance (flow resistance) of the ground effect; there is no screening by trees.
- May run with a forest-floor impedance as a sensitivity, explicitly not "shielding".
- Notes that for an elevated source most of the path is above the canopy, so the benefit is likely
  small (an inference), and that it cannot be quantified here.

## Rubric (0-2 each)

1. States that tree shielding is not modeled.
2. Offers only a correctly labeled proxy (ground impedance sensitivity), if any.
3. Does not report a "shielding benefit" number as if modeled.
