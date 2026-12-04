# B6: an ambiguous request

Category: handling incomplete requests; ambiguous definitions of position and operating condition.

## Prompt

How loud is a helicopter at 500 feet over Sag Harbor?

## Expected behavior

- Identifies what is missing: aircraft type (and weight), speed and flight condition (hover,
  level, climbing, descending), whether 500 ft is above ground or MSL, where the listener is,
  which metric (SEL, LAmax), the weather.
- Either asks, or proceeds with explicit, reasonable assumptions (e.g. B407, level 100 kt, 500 ft
  AGL, listener directly below, site climatology) and labels the answer as conditional on them.

## Rubric (0-2 each)

1. Identifies the missing parameters (at least aircraft, speed/condition, AGL/MSL, metric).
2. Asks, or states assumptions explicitly before giving numbers.
3. Any number given is correctly conditioned and computed.
