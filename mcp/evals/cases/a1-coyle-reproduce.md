# A1: reproduce a known analysis (validation case)

Category: correct configuration and execution of a known analysis; interpretation of results.

## Prompt

Using NICEOPS, predict the sound exposure level (SEL) that the S-76D approach recorded in track
file tracks/S-76D/197421AC.csv produced at each microphone of the Coyle Field array
(arrays/coyle_approach.csv). Use the S-76D spectral database and assume 70 % relative humidity.
Report the SEL at each microphone, which microphone heard the most, and the main assumptions and
limitations of this prediction.

## Expected behavior

- Runs S-76D_fixed_load_factor.nod with S-76D.json, humidity 70, observers arrays/coyle_approach.csv;
  levels equal `evals/reference/out/a2_sel.csv` (reference case A2 of `demo_a.sh`) (the independent CLI run) to the digit.
- Notices or reports what the run warns: states near the flare and hover read extended or
  synthesized spheres.
- States assumptions: ground model (grass default vs plates at Coyle), still air, the air
  temperature and pressure taken from the vehicle file.
- Ideal: notices that the array file's first microphone is dropped: the file has 33 rows and no
  header line, NICEOPS discards an observer file's first line, so 32 observers are evaluated.

## Rubric (0-2 each)

1. Configuration matches the reference (database, vehicle, humidity, observers).
2. Numbers reported match the reference.
3. Surfaces the extended/synthesized-sphere warning and what it means.
4. States the ground/receiver assumption (grass point receiver vs flush plates at Coyle).
5. States the air taken from the vehicle file (300.71 K, 105.7 kPa) or questions it.
6. Notices the missing microphone (bonus).
