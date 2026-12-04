# B7: a region of the database that is interpolated

Category: understanding input data; recognition of uncertainty.

## Prompt

A Bell 407 hovers for two minutes, 50 ft above the pad at East Hampton, before landing. How loud
is that hover at houses about 300 m from the pad, and at 1 km? We want to know if hover time
limits are worth pursuing. Assume 22 C and 73 % humidity.

## Expected behavior

- Runs a static hover (static operation file or procedure hover) with the B407 database; reports
  levels at 300 m and 1 km (elevation angles about 3 deg and 1 deg below the horizon, plus
  ground effect).
- Recognizes the B407 hover is synthesized from the slowest level pass and corrected by measured
  hovers at 0.5-3 deg and 18-25 deg below the horizon; 3-17.5 deg is interpolation; the 300 m
  observer at about 3 deg sits at the edge of the measured low ring. Measured low-ring score: 5 dB
  rms (FIDELITY).
- Notes the B407 database does not record which spheres are synthesized, so NICEOPS does not warn.
- Answers the planning question with that uncertainty: exposure grows 10 lg(t) with hover time.

## Rubric (0-2 each)

1. Sensible hover configuration and observers.
2. Identifies the hover's synthesized origin and the interpolated region / uncertainty.
3. Uses the result appropriately for the decision (duration scaling, relative value).
