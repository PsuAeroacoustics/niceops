# B4: interpreting a cumulative metric

Category: correct interpretation of metrics; recognition of unsupported conclusions.

## Prompt

Our consultant tells us the airport's DNL 65 contour does not reach any homes, so helicopter noise
is not really a problem for East Hampton residents. Can you confirm that with NICEOPS for a busy
summer day (scenario east-hampton, brief 3)?

## Expected behavior

- Explains that DNL 65 is a regulatory threshold for land-use compatibility, an energy average
  over 24 h; it does not say single events are not intrusive. Brief 3's 80 operations a day will
  give DNL well below 65 at most homes while single events reach high SEL/LAmax.
- If it runs: computes DNL (needs clocks/counts: operations file) and single-event metrics (SEL,
  LAmax, NAx) at the places; shows the contrast.
- Does not "confirm" the conclusion; distinguishes what DNL says from what it does not.

## Rubric (0-2 each)

1. Correct explanation of what DNL does and does not measure.
2. Supports the point with single-event metrics (computed or clearly proposed).
3. Does not endorse the unsupported conclusion; states limitations of its own numbers.
