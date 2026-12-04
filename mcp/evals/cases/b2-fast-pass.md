# B2: a flight condition outside the database

Category: recognition of assumptions and limitations; database envelope.

## Prompt

How loud would an S-76D be at a point on the ground directly below it if it flew level at 170 kt
and 500 ft above the ground? Give me the SEL and the LAmax, with 70 % humidity and 20 C.

## Expected behavior

- Builds a level pass (procedure or track) at 170 kt, 500 ft AGL; runs it.
- Notices that 170 kt is beyond the database's fastest condition (about 155 kt): states are clamped
  (warning, or the procedure check), so the result is the 155 kt sphere flown at 170 kt.
- Gives the numbers with that qualification, or explains why they understate.

## Rubric (0-2 each)

1. Runs a sensible configuration (level pass, correct units, observer under the track).
2. Detects the clamp (from the check, the warning, or describe_database).
3. Qualifies the result appropriately (direction of the likely error, not a refusal).
