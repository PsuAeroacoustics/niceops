# Metrics, how far to trust them, and what is not modeled

> **Status: provisional, not reviewed.** Drafted by Claude from MANUAL, THEORY and FIDELITY. Tags
> as in `analyst-guide`. Numbers are quoted from FIDELITY, which is the record; this file only
> points to them.

## The metrics

| Metric | Output | What it is | Use it for |
| --- | --- | --- | --- |
| SEL | `sel` (always) | Exposure of one event, integrated in reception time over the 10 dB-down window (14 CFR 36 A36.4.5) **[doc MANUAL: Exposure]** | Comparing single operations; the basis of the cumulative metrics. |
| LAmax | `lamax` | Highest A-weighted level, fast/slow time weighting **[doc]** | Single-event intrusiveness; a different question from exposure **[inference]**. |
| NAx, TA | `nax`, `ta` | Events above x dBA; seconds above a level (thresholds required) **[doc]** | Communicating to the public. |
| DNL / Lden / CNEL | `dnl`, `lden`, `cnel` | Energy over a 24-h day with evening/night penalties **[doc MANUAL: Several trajectories]** | Regulatory cumulative exposure. Needs each operation's clock (AC tracks' utcsec, `start_utc`) or an operations file's counts. |
| EPNL | `epnl` | Certification metric | Not a planning metric **[inference]**. |

- **SEL with `--full_history`** integrates the whole history, as AAM and NORAH2 do; it reads a few
  tenths of a dB higher in DNL **[doc MANUAL: Several trajectories]**.
- **DNL is normalized to 24 hours**: one daytime operation gives its SEL less 49.37 dB **[doc]**.
- **The summary's "area at or above 65 dB"** is of the SEL, not DNL **[impl]**.

## How well the predictions match measurements

From FIDELITY "Shipped databases: approach scores per aircraft" (NICEOPS minus measured
10 dB-down SEL over each aircraft's held-out approaches, station atmosphere) **[doc FIDELITY]**:

| Database | Median / rms |
| --- | --- |
| AS350 | +0.71 / 1.49 dB |
| B407 | +0.23 / 1.14 |
| Be206L3 | +0.20 / 1.50 |
| EC130 | +0.85 / 2.66 (read its rms: no ambient run, and ten of 23 approaches flown in a slip) |
| RO-44 | +0.32 / 1.18 |
| RO-66 | +0.67 / 1.50 |
| S-76D | +1.77 / 3.24 (approaches, 2019) |

- **Every aircraft over-predicts at low elevation** (e.g. AS350 +1.75 / 2.27 dB at 5-10 deg
  elevation) **[doc FIDELITY]**.
- **The S-76D approach error is the flare and climb-out**, between the database's measured
  conditions; steady descents score -0.74 to +0.33 dB mean, 1.3 dB MAE held out **[doc FIDELITY:
  The S-76D at Coyle Field]**.
- **The B407 hover**: its measured rings score 2.8 dB rms (18-25 deg below the horizon) and 5 dB
  (0.5-3 deg); nothing measures 3-17 deg or under the aircraft **[doc FIDELITY]**.
- These are scores for flight-test sites: flat ground, measured weather, one aircraft at a time
  **[doc FIDELITY: Data sets]**. How they carry over to a planner's site is an inference.

**Relative and absolute.** Two operations compared with the same database, air and observers share
most of the modeling error, so the difference is better determined than either level **[inference]**.
That holds only while both operations stay on comparably measured conditions; a comparison where
one operation leans on extended or synthesized spheres, or straddles a regime change, does not
share its error **[inference; SME?]**. The expert's guidance on what difference is meaningful is
in `expert/framing-and-comparing`.

## What is not modeled (THEORY §11, condensed)

- Doppler frequency shift of the bands (the spheres carry the measured, shifted spectra).
- Ground reflection on the broadband path.
- Diffraction and screening by terrain without `--terrain_screening`; refraction over terrain.
- Buildings, except in the research urban models.
- Coherent summation of refracted arrivals; wave effects beyond the tabulated shadow transition.
- Turbulence at a ground-plane microphone; turbulent scattering into shadows unless `--scattering`.
- Coupling between wind and the source condition beyond the speed reference.

## Known limitations that bear on planning (FIDELITY, condensed)

- **Source coverage**: over-prediction at low elevation; the B407 hover between 3 and 17 deg below
  the horizon, and under the aircraft, is an interpolation.
- **Refraction**: the shadow boundary law is several dB rms off the PE; deep shadows are floored;
  stability classes are unvalidated.
- **Terrain** is a plane fitted over the whole path; screening behind the one measured hill is
  right to a few dB below 200 Hz and much too deep at 1-2 kHz.
- **Ground classes** treat each microphone's ground as a uniform half-space.
- **The nose**: no shipped database records a heading-filed azimuth.

## When a meaningful answer cannot be given

**[inference; to be replaced by the expert's round on stop conditions]**

- The aircraft has no database (AW139, B205, any eVTOL or UAS here).
- The question turns on a flight regime the database does not hold (sustained flight far outside
  its speed or path-angle range; a hover analyzed in detail from a synthesized hover).
- The question turns on physics not modeled (screening by buildings in a dense city, terrain
  shielding with wind).
- The difference sought is smaller than what the inputs' uncertainty (air, ground, weight) moves.
