# The source databases: what they are and what "inside the database" means

> **Status: provisional, not reviewed.** Drafted by Claude from the NICEOPS documentation, the
> databases' own headers and the source. Tags as in `analyst-guide`.

## What a database is

A `.nod` file holds one aircraft's noise "spheres": the level radiated in every direction
(azimuth phi, polar angle theta) at a fixed radius, one sphere per flight condition (advance ratio,
flight path angle, thrust coefficient) **[doc MANUAL: Noise databases]**. The shipped 2017 and
2019 databases were built by PANAM from flight-test measurements: microphone levels
back-propagated to the sphere **[doc MANUAL: Shipped databases]**. With spectra (31 one-third
octave bands, 10 Hz to 10 kHz) a database serves the spectral path; the S-76D demo database
(`S-76D_load_factors.nod`) is broadband only **[impl]**.

The spheres keep the measured, Doppler-shifted spectra; NICEOPS applies no frequency shift
**[doc MANUAL: Shipped databases]**.

## The shipped databases

| Database | Spheres stored | Of them measured | Speed range stored (approx.) | Notes |
| --- | --- | --- | --- | --- |
| B407_fixed_load_factor | 179 | not recorded in the file | 0-135 kt | **The reference and most validated** **[doc]**. Hover synthesized from the slowest level pass and corrected with measured hovers at 0.5-3 deg and 18-25 deg below the horizon: treat 3-17.5 deg and under the aircraft as interpolation **[doc MANUAL: Shipped databases]**. |
| AS350_fixed_load_factor | 141 | 96 (3 synthesized hover, 42 extended path angle) | 0-114 kt | B407 recipe, no hover correction **[doc]**. |
| Be206L3_fixed_load_factor | 171 | 110 per FIDELITY; not recorded in the file | 0-118 kt | B407 recipe, no hover correction **[doc]**. |
| EC130_fixed_load_factor | 173 | 112 per FIDELITY; not recorded | 0-132 kt | as above |
| RO-44_fixed_load_factor | 126 | 83 per FIDELITY; not recorded | 0-110 kt | as above (Robinson R44) |
| RO-66_fixed_load_factor | 155 | 88 per FIDELITY; not recorded | 0-130 kt | as above (Robinson R66) |
| S-76D_fixed_load_factor | 141 | 70 (3 synthesized hover, 68 extended path angle) | 0-155 kt | 2019 Coyle Field test: level 45-155 kt, descents to -10.7 deg, climbs +11 to +22 deg. Its approaches' flare and climb-out lie between these conditions **[doc MANUAL: Shipped databases]**. |
| S-76D_load_factors | 1128 | 560 | 0-155 kt | Broadband, discrete load factors; the demo and golden case. |

Every database stores path angles from -24 to +35 deg, but measured path angles are far narrower
(the S-76D's: descents to -10.7 deg, climbs to +22 deg): the rest are PANAM's extensions **[impl;
doc]**. Sphere counts and ranges come from the files **[impl]**, the measured counts for files that
do not record them from FIDELITY's "Spheres" column, which matches the measured count wherever both
exist (AS350 96, S-76D 70) **[inference]**. `describe_database` gives every stored condition.
"Approx. speed" is advance ratio times tip speed, which ignores the rotor disk's tilt and the speed
reference **[impl]**. The measured path-angle range of the B407 and the others is not in the
files **[SME?]**.

The approaches were held out of every build: they are the validation set
**[doc MANUAL: Shipped databases; FIDELITY: Shipped databases]**.

## Inside the range is not the same as measured

A state is mapped to its condition and blended from the spheres at the corners of the
tetrahedron that holds it, in decibels **[doc MANUAL: Choosing spheres]**. Three ways a state can
be off the measured data:

1. **Clamped**: outside an axis's range, the state takes the edge. The run counts and warns
   **[doc]**. Faster than the fastest sphere, or a steeper descent than any stored, is a clamp.
2. **Extended or synthesized**: PANAM extends measured path angles to steeper and shallower ones,
   and synthesizes a hover. A state can sit inside every range and still be far from any measured
   condition **[doc MANUAL: Choosing spheres]**. NICEOPS warns only for databases that record
   `condition_origin` **[impl]**.
3. **Between measured conditions**: a blend of neighbors that may straddle physically different
   regimes, e.g. a decelerating descent through blade-vortex interaction (BVI) conditions
   **[inference]**. Whether blending across BVI is adequate is an open question **[SME?]**.

`create_procedure` with `check_database` reports clamps before any acoustics; it does not report
extended or synthesized spheres **[impl]**. `get_results(items=["provenance"])` (output
`provenance`) gives each observer's share of exposure from clamped states, held load factors,
extended and synthesized spheres, and the sphere that supplied most of it **[doc MANUAL: Output files]**.

## Load factor and weight

`fixed_load_factor` databases carry load factor by a law, 20 lg(C_T / C_T,1g) dB, above 1 g only
by default, held at `--max_load_factor` (2 g) **[doc MANUAL: The load-factor law]**. Weight enters
C_T through the vehicle file (or the database's recorded vehicle). A vehicle file that disagrees
with the database by more than 2 % is refused unless `--accept_vehicle_mismatch` **[doc]**. How
far the sphere levels should be trusted at a weight unlike the test aircraft's is a question
**[SME?]**.

## Speed reference and wind

The 2017 databases record `speed_reference = ground` **[impl]**: the flight condition is taken from
the ground velocity, so a wind changes nothing unless `--speed_reference air` with a wind is
given, which then mixes references against a ground-built database
**[doc MANUAL: Speed reference]**. On a 15 kt day the air reference moves mu by 5-10 % **[doc]**.

`flight_path_angle_reference` (in `list_data`; absent means `geometric`) says whether the spheres are
filed at the effective path angle, to the tip-path plane, or at the angle to the horizontal. Runs look
states up at the effective angle by default; leave `--no-qsam` off, above all on an `effective`
database **[doc MANUAL: Path angle reference]**.

## The nose

The sphere's nose follows the velocity by default; with a crosswind or in a hover the heading
matters, and a WGS84 track's heading must be given as a column **[doc FIDELITY: Known limitations]**.
