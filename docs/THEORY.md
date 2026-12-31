# NICEOPS theory

This document states the models NICEOPS implements, as equations, with the references they
come from. It describes the code as it runs: where NICEOPS departs from a cited reference, the
departure is stated. [The manual](MANUAL.md) covers the options that select each model and when
to use them. [FIDELITY.md](FIDELITY.md) holds the evidence: how each model was checked, and how
well it agrees with exact solutions and with measurements. The
[developer guide](internals/README.md) covers the implementation.

References are numbered in order of first citation and listed at the end.

## Contents

1. [Overview and notation](#1-overview-and-notation)
2. [The source](#2-the-source)
3. [Trajectories](#3-trajectories)
4. [Spreading and atmospheric absorption](#4-spreading-and-atmospheric-absorption)
5. [Ground effect](#5-ground-effect)
6. [Receivers and terrain](#6-receivers-and-terrain)
7. [The stratified, moving atmosphere](#7-the-stratified-moving-atmosphere)
8. [Refraction](#8-refraction)
9. [The parabolic equation and reference solutions](#9-the-parabolic-equation-and-reference-solutions)
10. [Noise metrics](#10-noise-metrics)
11. [What is not modeled](#11-what-is-not-modeled)
12. [References](#references)

## 1. Overview and notation

NICEOPS is a source–path–receiver model. For each state of a flight trajectory it forms a
source directivity from a database of measured noise "spheres" [1]. For each observer it
carries the level along a path through the atmosphere to the ground. It then integrates each
observer's level history into exposure metrics. The approach follows the maneuvering-flight
noise model of Greenwood and Rau [2]. Every observer is paired with every state; by default a
pair is skipped only where a bound proves it below the observer's 10 dB-down window, which
leaves the result unchanged. The demo case has 6,551 states and 14,400 observers.

| Symbol | Meaning |
| --- | --- |
| $f$, $\omega = 2\pi f$ | frequency, angular frequency |
| $c$, $k = \omega/c$ | sound speed, wavenumber |
| $L$ | sound pressure level, dB re 20 µPa |
| $\lg$ | base-10 logarithm |
| $r$ | slant range from source to observer |
| $R_s$ | the database's sphere radius |
| $r_0$ | the source radius (`--source_radius`; $R_s$ by default) |
| $h_s$, $h_r$ | source and receiver heights above the ground plane |
| $d$ | horizontal distance |
| $\beta = 1/Z$ | normalized surface admittance ($Z$ the normalized impedance) |

The time dependence is $e^{-i\omega t}$, so a passive ground has $\mathrm{Re}\,\beta > 0$. SI
units are used throughout. The `--units` option changes only the interface.

## 2. The source

### 2.1 The operating condition

Each trajectory state is reduced to three non-dimensional parameters, following the
quasi-static acoustic mapping (Q-SAM) of Schmitz, Greenwood and co-workers [3, 1, 4]. The
load-factor vector $\mathbf{n}$ is the aircraft's acceleration less gravity, in units of
$g = 9.80665$ m/s²:

$$
\mathbf{n} = \frac{\mathbf{a}}{g} + \hat{\mathbf{z}}, \qquad n = \lvert\mathbf{n}\rvert, \qquad \hat{\mathbf{n}} = \mathbf{n}/n .
$$

$\hat{\mathbf{n}}$ stands in for the main rotor's tip-path-plane normal. With the velocity
$\mathbf{u}$, the tip speed $V_\mathrm{tip}$, rotor radius $R$, weight $W$ and air density $\rho$
from the vehicle file:

$$
\mu = \frac{\lvert\mathbf{u}\rvert}{V_\mathrm{tip}}, \qquad
C_T = \frac{n\,W}{\rho\,V_\mathrm{tip}^2\,\pi R^2}, \qquad
\gamma = \arcsin\frac{\mathbf{u}\cdot\hat{\mathbf{n}}}{\lvert\mathbf{u}\rvert}\ \ (\text{Q-SAM, default}), \qquad
\gamma = \arcsin\frac{u_z}{\lvert\mathbf{u}\rvert}\ \ (\texttt{--no-qsam}).
$$

The Q-SAM path angle is the velocity's angle to the tip-path plane. It is the angle at which a
steady flight condition presents the same rotor inflow, which is what lets steady-flight spheres
represent a maneuvering state. Below 3 kt the two angles' sines are scaled toward zero, where the
velocity is a hover's drift (§3):

$$
\sin\gamma \to w\,\sin\gamma, \qquad
w = \begin{cases} 0, & \lvert\mathbf{u}\rvert \le u_0 \\ \sigma^2 (3 - 2\sigma), & u_0 < \lvert\mathbf{u}\rvert < u_1 \\ 1, & \lvert\mathbf{u}\rvert \ge u_1 \end{cases}, \qquad
\sigma = \frac{\lvert\mathbf{u}\rvert - u_0}{u_1 - u_0}, \qquad u_0 = 1\ \mathrm{kt}, \quad u_1 = 3\ \mathrm{kt}.
$$

**The angle the spheres are filed at.** The flight that made a sphere was seldom quite steady
itself. The database's root attribute `flight_path_angle_reference` says how that was treated:

- `effective`: PANAM forms $\hat{\mathbf{n}}$ for the stretch of flight each sphere is built from,
  with $\mathbf{a}$ the slope of a line fitted to each component of the velocity over it. It files
  the sphere at the Q-SAM angle above of the stretch's mean velocity, and takes the emission
  directions in the axes of §2.4. A state and a sphere are then placed by one definition.
- `geometric`, or no attribute: the sphere is filed at the mean velocity's angle to the horizontal,
  in level axes, as if the stretch were steady.

For the same $\mathbf{u}$ and $\mathbf{a}$ the two angles are related by

$$
\sin\gamma_\mathrm{eff} = \frac{1}{n}\left(\sin\gamma_\mathrm{geo} + \frac{\mathbf{u}\cdot\mathbf{a}}{\lvert\mathbf{u}\rvert\,g}\right),
$$

so near level flight a speed that grows by 1 kt/s adds 3.0° to the effective angle. The angle a
state is looked up at is set by `--qsam` alone, not by the attribute.

**The density.** By default (`--condition_density vehicle`) $\rho$ is the vehicle file's density
in every case, including when `--temperature` or `--pressure` sets the propagation atmosphere.
`--condition_density atmosphere` forms $C_T$ with the run's air at the state's height $z$
instead, the trajectory's $C_T$ scaled by the ratio of the two densities:

$$
C_T = \frac{n\,W}{\rho(z)\,V_\mathrm{tip}^2\,\pi R^2}, \qquad
\rho(z) = \frac{p(z)}{R_d\,T(z)}, \qquad R_d = 287.05\ \mathrm{J/(kg\,K)},
$$

with $p$ and $T$ from the `--atmosphere` profile at $z$ (its pressure hydrostatic from the surface
when it gives none, §4.3), or else uniform: `--temperature` and `--pressure` over the vehicle
file's. Where neither is given the run's air is the vehicle file's own, and $\rho(z)$ is the
density that file states. The air is taken as dry; humidity lowers the density by under 1
percent at flight-test conditions. A database's root attribute `thrust_coefficient_density`
records which density its $C_T$ axis was formed with (`vehicle`, absent, or `run`).

**The speed reference.** $\mathbf{u}$ is taken in the reference the database records it was
built with, over the ground if it records none; `--speed_reference` overrides it, and an
air-referenced run needs a wind profile. Through the air, $\mathbf{u}$ is the ground velocity
less the profile's wind at the state's height, turned into the local frame by the compass
rotation of §3. The same velocity sets the sphere's nose (§2.4). The load factor, and so $C_T$,
stays inertial: the rotor's thrust balances the aircraft's acceleration over the ground whatever
the air does.

**Multirotor databases.** A database whose root attribute `condition_axes` is `multirotor` gives
its conditions in momentum similarity's axes instead. A fixed-pitch multirotor holds its thrust
coefficient nearly fixed and sets its thrust by rotor speed, so neither $\mu$ on one tip speed nor
$C_T$ indexes it. With the database's rotor count $N$, rotor radius $R$ and hover thrust
coefficient $C_{T,h}$ (per rotor, $T/(\rho\pi R^2(\Omega R)^2)$), the vehicle file's weight $W$,
the load factor $n$ and thrust direction $\hat{\mathbf{n}}$ above, and the air-relative velocity
$\mathbf{u}$ (in the speed reference above):

$$
v_h = \sqrt{\frac{nW}{2\rho N\pi R^2}}, \qquad
\Omega_h R = \sqrt{\frac{nW}{N\rho\pi R^2 C_{T,h}}}, \qquad
x = \frac{\lvert\mathbf{u} - (\mathbf{u}\cdot\hat{\mathbf{n}})\hat{\mathbf{n}}\rvert}{v_h}, \qquad
z = \frac{\mathbf{u}\cdot\hat{\mathbf{n}}}{v_h}, \qquad
M_h = \frac{\Omega_h R}{c} .
$$

$v_h$ is the hover induced velocity and $\Omega_h$ the shaft rate that hovers at this weight and
density; $x$ and $z$ are the in-plane and axial air speed over $v_h$ (hover the origin, $z > 0$ a
climb), and $M_h$ is the multirotor's loading axis, the counterpart of $C_T$. $\rho$ is the run's
air at the state's height by default (`--condition_density atmosphere`; `vehicle` takes the
vehicle file's), and $c$ the run's sound speed there. The load factor is held at 0.1 below it. The
conditions blend over $(x, z, M_h)$ as over $(\mu, \gamma, C_T)$ (§2.3), leaving out an axis the
database does not vary: one whose conditions span no more than 0.02 in $x$ or $z$ (0.1 m/s of a
5 m/s $v_h$) or 0.005 in $M_h$, unless leaving it out would merge two conditions. Measured
conditions are means, so level flight's $z$ and one weight's $M_h$ differ between them by noise,
and an axis normalized by that noise would put every state far outside it. There is no scaling
law in $M_h$: a state off the database's $M_h$ takes its spheres as they are.

### 2.2 The sphere database

A database (`.nod`, netCDF) holds one sphere per operating condition $(\mu, \gamma, C_T)$, or a multirotor's $(x, z, M_h)$ (§2.1). Each
sphere gives the A-weighted level $L_\mathrm{sph}(\phi, \theta)$, an excess-attenuation factor
$\mathrm{EAA}(\phi, \theta)$, and optionally one-third-octave band levels
$L_{\mathrm{sph},b}(\phi, \theta)$, all on the sphere of radius $R_s$ around the rotor hub. The
spheres are built by PANAM; the shipped spectral databases come from the 2017 Noise Abatement
flight test [5], and the broadband AW139, B205 and S-76D databases from the medium-sized
helicopter noise abatement flight test [6]. Measured levels are propagated back from the
microphones to $R_s$ ("depropagated") through each run's own atmosphere. The received spectra
keep their Doppler shift (§11).

A format 2 database may also carry pure-tone sources, one per rotor, in every condition: each a
hub position in the sphere frame, a signed shaft rate, shaft-order tones whose amplitude and phase
are given over the same grid, and a `phase_reference`. Under `rotor_azimuth` the stored amplitude
is the far-field directivity with the rotor's azimuth removed, $\hat{A} = A\,e^{-im\psi_\mathrm{ref}}$,
so rotors on one shaft rate combine coherently; `relative` phases are known between directions
only, and `none` carries amplitude alone. Rotors held at a fixed phase to each other share a
`sync_group`. A predicted sphere is centered on its rotor's hub and carries no absorption to its
radius (`sphere_levels_lossless`). §4.4 evaluates the tones.

### 2.3 Blending the spheres

The conditions are normalized into the unit cube,
$\tilde{x} = (x - x_\min)/(x_\max - x_\min)$ for each of $\mu$, $\gamma$ and $C_T$, and
triangulated by an incremental Delaunay triangulation [7, 8]. The triangulation is built on
exact orientation and in-sphere predicates [9], with the error-free sum of [10]. Before
triangulating, every condition on a face of the unit cube is duplicated, with each coordinate
at 0 or 1 moved to −0.1 or 1.1. The copy carries the same sphere, so the clamped edge of the
envelope falls inside the hull. A state's normalized condition $\mathbf{q}$, clamped to the
cube, lies in one simplex with vertices $\mathbf{P}_v$. Its barycentric weights are

$$
w_v = \frac{\left\lvert \det\left(\mathbf{P}_k - \mathbf{q}\right)_{k \ne v} \right\rvert}
           {\sum_{v'} \left\lvert \det\left(\mathbf{P}_k - \mathbf{q}\right)_{k \ne v'} \right\rvert},
$$

and the sphere levels are blended linearly **in decibels**:

$$
L(\phi,\theta) = \sum_v w_v\, L_v(\phi,\theta), \qquad
\mathrm{EAA}(\phi,\theta) = \sum_v w_v\, \mathrm{EAA}_v(\phi,\theta).
$$

A raw weight of 1 or more on a vertex takes that sphere whole. A sphere that has no data in a
direction (stored at or below −999 dB) is dropped from that direction's blend, and the remaining
weights are renormalized, however small they are: where the sphere nearest the state is the empty
one, the level there is another condition's, and it steps as $\mathbf{q}$ crosses into a simplex
with other vertices. The run warns of it. A query still outside the hull takes the nearest (extended) vertex.
The blend depends only on the operating condition, so it is formed once per state.

**Alternatives.** Two other ways to choose the spheres exist for comparison with other models.
`--blend nearest` takes the stored condition nearest the state, whole, at every state. Nearest
is measured in the normalized space the triangulation is built in, with the state clamped into
it first, and a tie goes to the database's earlier sphere. This is the closest a trajectory
model can come to the one-hemisphere-per-segment practice of ECAC Doc 32 [11].

`--blend aam` is the rotorcraft sphere search of the Advanced Acoustic Model, v3.1
[12, §2.5.1.1, pp. 31–34]. AAM has no thrust axis. On a database whose load factors are
spheres, each state searches only the layer of spheres whose $C_T$ is nearest its own (a tie
takes the higher). A `fixed_load_factor` database has one layer, and the load-factor law below
carries $C_T$ as it does under the barycentric blend. Within the layer:

1. The spheres are sorted into rows of one flight path angle, each angle rounded to the nearest
   0.5° first (halves away from zero). A row's angle is its rounded one; the state's is not
   rounded.
2. The rows bracketing the state's path angle are interpolated between if they are at most 3°
   apart on approach ($\gamma < 0$) or 5° apart on departure ($\gamma \ge 0$) [12, Table 2-7].
   A wider pair is not interpolated: the nearer row is taken alone, as is the end row for a
   state past either end. A pair exactly as wide as a limit is still interpolated.
3. Within each row, the speeds $\mu V_\mathrm{tip}$ bracketing the state's are interpolated
   between if they are at most 20 kt apart. Otherwise the nearest speed in the row is taken,
   however far: speed does not disqualify a sphere. A state exactly halfway takes the faster
   sphere.
4. The two rows' speed blends are blended in path angle: up to four spheres, linearly in dB,
   speed first and then path angle [12, Fig. 2-20].

The 20 kt gate is converted to advance ratio with the database's tip speed, or the vehicle
file's for a database that records none. The path angle is the one the run uses (§2.1). The
reference leaves three cases open, and NICEOPS settles them so:

- **Ties in path angle** go toward level flight: an approach takes the higher (less steep)
  angle, a departure the lower. This follows the labels of [12, Table 2-8], whose signs
  contradict the same document's convention that positive angles climb.
- **A state past every gate** takes the nearest row in path angle, then the nearest speed in
  it, which is the "closest matching flight condition" fallback of [12, p. 31]. Path angle
  comes first; it is not the sphere nearest in a combined distance.
- **Two spheres in one row at one speed** (their angles round alike): the one whose own angle
  is nearer the state's.

Two consequences of these rules follow. The path-angle gate changes at level flight, so a state
between rows 2° either side of level is interpolated while it climbs (5° gate) and takes the
nearer row alone once it descends (3° gate): the output steps there, as it does wherever a
bracketing pair crosses a gate. And the shipped databases pad their envelope at
$\gamma = -24°$ and $35°$, so that the triangulation covers steep states, with copies of the
spheres nearest level flight (within 2° of it) at the same speeds, not of the steepest measured
ones. A descent steeper than the measured angles is therefore blended toward the level-flight
source, under every selection rule. To the AAM search the copies are ordinary rows, wider than
either gate from the outermost measured row, so a state more than halfway from that row to a
padding row takes the padding row alone: a level-flight sphere.

AAM's FRAME option (load factor as a searched axis), its duration adjustment and its
nacelle-angle axis are not reproduced.

**Load factor.** A `fixed_load_factor` database stores only the 1 g spheres and is triangulated
over $(\mu, \gamma)$. The load factor enters through the thrust law

$$
\Delta L_n = 20 \lg \frac{C_T}{C_{T,\mathrm{ref}}}, \qquad C_T > C_{T,\mathrm{ref}},
$$

added to every level and band. $C_T$ is capped at `--max_load_factor` (default 2) times
$C_{T,\mathrm{ref}}$. By default the law applies only above 1 g, as PANAM applies it.
`--load_factor_correction two_sided` applies it below 1 g too, down to `--min_load_factor`
(default 0.5), below which the correction is held. Both $C_T$ are formed with the vehicle file's
density whatever `--condition_density` says, since the law is of thrust and not of air: near zero load factor, or below it where
$C_T$ is negative, the logarithm would fail. The law is that of steady loading noise, whose pressure
is proportional to thrust, taken for every band; the measurements test it only modestly above 1 g,
and to small load factors ([FIDELITY](FIDELITY.md#source-options-blend-and-load-factor-law)).

### 2.4 Reading the sphere

Each sphere is fixed to the rotor. Its axes are $\hat{\mathbf{n}}$, the nose $\hat{\mathbf{e}}$
(a horizontal direction $\mathbf{v}$, below, projected into the tip-path plane) and starboard
$\hat{\mathbf{s}} = \hat{\mathbf{e}} \times \hat{\mathbf{n}}$. When the projection vanishes (no
velocity, or a velocity along $\hat{\mathbf{n}}$), the nose falls back to $+x$ (or $+y$, if
$\hat{\mathbf{n}}$ lies near the $x$ axis, $\lvert n_x\rvert \ge 0.9$) projected into the
tip-path plane.

**The nose.** By default the database's `azimuth_reference` decides: a database built on the
heading takes `--nose heading` (below), and any other takes the velocity of §2.1
(`--nose velocity`). `--nose ground_velocity` takes the ground velocity whatever the speed
reference. Near hover the
velocity is drift, so when the track carries a heading and the run knows its frame, the nose
turns toward the heading at low speed. With $b$ the frame's bearing (`--frame_bearing`, or 90°
for a geodetic frame settled without one), compass heading $h$ points at the local angle
$\psi_h = b - h$, since compass bearings turn clockwise. With $\lvert u_h\rvert$ the horizontal
speed of that velocity, $V_g$ the horizontal ground speed and the smoothstep weight

$$
w = s^2(3 - 2s), \qquad s = \frac{\min(V_g, \lvert u_h\rvert) - 3\ \mathrm{kt}}{5\ \mathrm{kt}}\ \text{clamped to}\ [0, 1],
$$

the horizontal angle of $\mathbf{v}$ turns from $\psi_h$ toward the velocity's own by the
fraction $w$, the short way round, and its vertical part is $w\,u_z/\lvert u_h\rvert$. The ground
speed says whether the aircraft is hovering, since against the air a hover's velocity is the wind;
the slower of the two matters only when drifting with the wind, which leaves $\mathbf{v}$ without a
direction. Below 3 kt the nose is the heading alone, and from 8 kt up it is the velocity. Under `--nose heading` the
horizontal direction is $\psi_h$ at every speed, with the same climb $w\,u_z/\lvert u_h\rvert$, so
a heading along the track gives the velocity's nose; in a crosswind it is turned by the crab
angle. When the run has no frame, the low-speed turn uses instead the circular mean of heading
against track over the states above 20 kt (at least 50 of them), and `--nose heading` is
refused. Without a heading, or with neither a frame nor that mean, the nose is the velocity at
every speed.
$\mu$, $\gamma$ and $C_T$ do not depend on the nose.

**The angles.** For the unit vector $\hat{\mathbf{d}}$ from source to observer:

$$
\theta = \arccos(\hat{\mathbf{e}} \cdot \hat{\mathbf{d}}), \qquad
\phi = \arctan\!\left(\frac{\hat{\mathbf{s}} \cdot \hat{\mathbf{d}}}{\lvert \hat{\mathbf{n}} \cdot \hat{\mathbf{d}} \rvert}\right) .
$$

This form of $\phi$ holds below the tip-path plane. $\theta$ is 0° ahead and 180° behind.
$\phi$ is 0° straight down along $-\hat{\mathbf{n}}$, +90° to starboard, −90° to port and,
above the plane, ±180° straight up. A direction above the tip-path plane reads its mirror
image below unless every sphere stores its upper half. The level in a direction is interpolated
bilinearly between grid nodes, periodically in $\phi$. $\theta$ has no period: beyond its first
or last node the level is that node's. The blend in §2.3 is applied at each of the four grid corners first. A
corner with no data after the blend is dropped from the bilinear interpolation in the same way,
and the other corners' weights are renormalized.

**The frame.** In steady flight $\hat{\mathbf{n}}$ is vertical and the nose horizontal, so the
sphere is level, as NORAH2's hemispheres are and PANAM's `geometric` spheres are taken to be. A
sphere of an `effective` database (§2.1) is measured in these same axes, tilted with its own flight's
$\hat{\mathbf{n}}$. AAM's sphere is fixed to the
body, whose pitch is the deck's angle of attack plus the flight path angle; with AOA 0 its
nose is the velocity, the level frame pitched nose-up by $\gamma$. PANAM pitches measured spheres
to level as it builds. A database whose root `sphere_frame` is `flight_path` (WOPWOP's predicted
spheres, kept in their own frame so their phase is not re-interpolated) is read in that frame
instead. Its nose is $\mathbf{v}$ itself, climb included, and its up the part of $\hat{\mathbf{n}}$
perpendicular to it:

$$
\hat{\mathbf{e}} = \frac{\mathbf{v}}{\lvert\mathbf{v}\rvert}, \qquad
\hat{\mathbf{n}}' = \frac{\hat{\mathbf{n}} - (\hat{\mathbf{n}}\cdot\hat{\mathbf{e}})\,\hat{\mathbf{e}}}
  {\lvert\hat{\mathbf{n}} - (\hat{\mathbf{n}}\cdot\hat{\mathbf{e}})\,\hat{\mathbf{e}}\rvert}, \qquad
\hat{\mathbf{s}} = \hat{\mathbf{e}} \times \hat{\mathbf{n}}' ,
$$

with the angles as above on $(\hat{\mathbf{e}}, \hat{\mathbf{n}}', \hat{\mathbf{s}})$. In level flight
($\mathbf{v} \perp \hat{\mathbf{n}}$) this is the level frame. With no velocity, or one along
$\hat{\mathbf{n}}$ (a vertical climb), the frame is the level one with its fallback; near hover
$\mathbf{v}$ is already the heading (the nose, above). Any other `sphere_frame` is refused.
`--export_aam` writes a level database the other way: each cell of the exported grid is a
direction in the flight-path frame at the exported $\gamma$, $(f, s, d)$ (forward, starboard,
down), read at its level direction

$$
f_\ell = f\cos\gamma + d\sin\gamma, \qquad s_\ell = s, \qquad d_\ell = -f\sin\gamma + d\cos\gamma
$$

with the stencil above. AAM pitches it back by the track's $\gamma$, so a deck flown at AOA 0
hears the levels NICEOPS hears. At $\gamma = 0$, or from a flight-path database, the export is the
sphere's own grid.

## 3. Trajectories

**AC state tracks** (the 27-column NASA/FAA format) carry positions, velocities and
accelerations, and are used as sampled. The format does not agree with itself about the sign of
the vertical speed, so it is decided from the track: with $\dot z_i$ the central difference of
the heights, if both $v_z$ and $\dot z$ have an rms of at least 0.15 m/s and the uncentered
cosine $\sum v_{z,i}\dot z_i / \sqrt{\sum v_{z,i}^2 \sum \dot z_i^2}$ is −0.5 or less, $v_z$ is
negated and the path angles are recomputed. $\mu$ and the load factor do not depend on the sign.

**Static operations** are holds at one point, each for a given duration with the nose on a
compass heading. They are sampled every 0.02 s at 1 g with zero velocity, so $\mu = 0$. At
zero velocity (true hover, flown or static) both path angles are zero: the arcsine of §2.1 is
undefined there, and a stationary aircraft neither climbs nor descends. Below 3 kt of air speed
the angles' sines are scaled by the smoothstep $w$ of §2.1, zero at or below 1 kt: there the
velocity is a hover's drift, its angle to the horizontal noise, and a drifting hover would
otherwise read climbs and descents. The weight is continuous, so a climb flown near 3 kt does not
step between hover and its own angle, and from 3 kt the angles are the velocity's. A genuine
vertical climb or descent slower than 3 kt is drawn toward hover too: on the helicopter axes
$(\mu, \gamma, C_T)$ slow vertical flight and drift are not told apart. A multirotor database's
axes need no such rule: its axial speed over the induced velocity reads drift as hover.

**WGS84 tracks** carry positions, and optionally east, north and up velocities. Without
velocities, velocities and accelerations come from a cubic smoothing spline [13] that
minimizes

$$
\sum_i \left(y_i - f(t_i)\right)^2 + \lambda \int f''(t)^2\, dt
$$

per axis, each with its own $\lambda$, so that a turn's fit depends slightly on where the axes point.
$\lambda$ is chosen so that $\sum_i (y_i - f(t_i))^2 = N\sigma^2$, with $\sigma$ =
`--path_smoothing` (default 10 ft rms per axis, in `--units`) and $N$ the number of points;
$\sigma = 0$ interpolates. The velocity is the spline's first derivative, and the load factor
of §2.1 comes from its second. A dense track (mean spacing 0.5 s or less, $\sigma > 0$) is
padded at each end with 10 s of points on a quadratic fitted to the last 3 s, so the spline's
natural end conditions, which pin the acceleration to zero, do not bend the ends of the track;
the sum and $N$ then include the padded points. If the file gives the velocities, they are
rotated into the frame, interpolated exactly, and differentiated once for the acceleration.
States are resampled at min(`-s`, the file's mean step); a track is never coarsened, and a
uniform track already at or finer than `-s` keeps its own samples.

**Coordinates.** Latitude and longitude are mapped to a local plane by the American polyconic
projection about a reference point [14] on the WGS84 ellipsoid [15]
($a = 6\,378\,137$ m, $f = 1/298.257223563$). $z$ is the altitude less `--ground_elevation`
(the observer plane's elevation), otherwise untransformed. The plane is then rotated so that
$+x$ points along `--frame_bearing` $b$:

$$
x = E \sin b + N \cos b, \qquad y = -E \cos b + N \sin b .
$$

The same rotation, without the translation, turns velocities and compass bearings (wind
directions, headings) into the local frame. Without `--frame_bearing` the axes are east and
north ($b = 90°$).

**Lateral subtracks.** An operations file's `offset` $d$ (positive to the left) moves a track
square to its horizontal direction of travel, as dispersed subtracks do in airport noise models
[16]. With $\mathbf v = (v_x, v_y)$ the horizontal velocity and $\mathbf a = (a_x, a_y)$
the horizontal acceleration, the left normal and the signed curvature (positive turning left)
are

$$
\hat{\mathbf n} = \frac{(-v_y,\ v_x)}{|\mathbf v|}, \qquad
\kappa = \frac{v_x a_y - v_y a_x}{|\mathbf v|^3},
$$

and the displaced path $\mathbf r + d\,\hat{\mathbf n}$ moves at $(1 - d\kappa)$ times the
original's speed, on a radius $1/\kappa - d$. An offset with $1 - d\kappa \le 0.1$ at any
point, 90% of the radius or more toward the inside of a turn, is refused. Where
$|\mathbf v|$ is below 3 kt, $\hat{\mathbf n}$ is taken from the nearest point that is faster.
A slow interval bounded by different travel directions is refused: switching held normals
would introduce a discontinuity in the displaced path. Normals within $10^{-6}$ in Euclidean
norm are treated as the same direction, to allow for roundoff.

- **WGS84 tracks.** Both derivatives in $\kappa$ come from a preliminary fit
  of the raw samples at the same $\sigma$. The file's velocity columns, when present, set
  only $\hat{\mathbf n}$ and the 3 kt threshold, not the curvature. Each raw sample is moved
  by $d\,\hat{\mathbf n}$, and the displaced samples are fitted as above.
  The velocity and load factor are the displaced path's, and the file's velocities are not
  used for them.
- **AC tracks.** Each state is moved by $d\,\hat{\mathbf n}$ from its own recorded velocity,
  and keeps its recorded velocity and acceleration: exact on a straight leg, while in a turn
  the speed and load factor stay the centerline's. The $\kappa$ of the fold test comes from a
  fit of the recorded $x$ and $y$ at $\sigma = 10$ ft, not from the recorded acceleration,
  whose sample-to-sample scatter exceeds a turn's centripetal term.

## 4. Spreading and atmospheric absorption

### 4.1 The broadband path

A database without spectra, or a run with `--no-spectral`, propagates the A-weighted level
directly:

$$
L = L_\mathrm{sph}(\phi,\theta) - 20 \lg\frac{\max(r, r_0)}{R_s} -
  \mathrm{EAA}(\phi,\theta)\,\frac{\max(r, r_0) - R_s}{1000\ \mathrm{m}} + \Delta L_n .
$$

EAA is the A-weighted atmospheric attenuation over 1000 m in the database's build atmosphere.
PANAM writes it as the difference between the A-weighted level with and without absorption over
that distance. Spreading is capped at the source radius $r_0$, by default the sphere surface:
inside $R_s$ the sphere level is then taken as is. A source much smaller than its sphere (a
multirotor on a 100 ft sphere) sets $r_0 < R_s$: between $r_0$ and $R_s$ both terms are gains,
the inverse of the build's depropagation of the microphones inside the radius out to it, and
below $r_0$ the level is held.

**Lossless spheres.** A measured sphere is depropagated to $R_s$, so its levels already carry the
absorption from the hub to the sphere, and absorption runs from $R_s$ outward. A predicted sphere
(root attribute `sphere_levels_lossless = 1`) has none, and absorption runs from the hub: the
excess attenuation above becomes $\mathrm{EAA}\,\max(r, R_s)/1000\ \mathrm{m}$, and $\max(\ell - R_s, 0)$
in §4.2 becomes $\max(\ell, R_s)$. Inside $R_s$ the level is the surface's, absorbed over the
radius. Rays among buildings (§6.5) absorb over their whole length and so add back the part
inside the sphere for measured spheres only.

### 4.2 The spectral path

When the database carries spectra (the default for such a database), each band $b$ is
propagated separately:

$$
L_b = L_{\mathrm{sph},b}(\phi,\theta) - 20 \lg\frac{\max(r, r_0)}{R_s} -
  \alpha_b \left(\max(\ell, r_0) - R_s\right)^{+} + \Delta L_n - \Delta L_{\mathrm{extra},b} + 10 \lg G_b .
$$

$r$ is the spreading range, $\ell$ the absorbed path length ($\ell = r$ on a straight ray),
$(x)^{+}$ is $\max(x, 0)$ at the default $r_0 = R_s$ and $x$ itself when $r_0 < R_s$, $G_b$
the ground or receiver power ratio (§5, §6), and $\Delta L_{\mathrm{extra},b}$ any shadow-zone
loss or table correction (§8, §9.3). The bands are then weighted and summed in energy (§10.1).

### 4.3 Atmospheric absorption

The absorption coefficient is that of ISO 9613-1 [17], evaluated at each band's center
frequency rather than integrated over the band, as PANAM takes it when it builds the spheres
([FIDELITY](FIDELITY.md#band-center-absorption) has what that costs). With $T_0 = 293.15$ K, $T_{01} = 273.16$ K, $p_r = 101.325$ kPa, ambient temperature
$T$, pressure $p_a$ and relative humidity $h_r$ in percent:

$$
\frac{p_\mathrm{sat}}{p_r} = 10^{\,-6.8346\,(T_{01}/T)^{1.261} + 4.6151}, \qquad
h = h_r \frac{p_\mathrm{sat}}{p_a},
$$

$$
f_{rO} = \frac{p_a}{p_r}\left(24 + 4.04\times10^4\, h\, \frac{0.02 + h}{0.391 + h}\right), \qquad
f_{rN} = \frac{p_a}{p_r}\left(\frac{T}{T_0}\right)^{-1/2}
         \left(9 + 280\, h\, e^{-4.170\left[(T/T_0)^{-1/3} - 1\right]}\right),
$$

$$
\alpha = 8.686\, f^2 \left[ 1.84\times10^{-11} \frac{p_r}{p_a}\left(\frac{T}{T_0}\right)^{1/2} +
  \left(\frac{T}{T_0}\right)^{-5/2}\left(
   \frac{0.01275\, e^{-2239.1/T}}{f_{rO} + f^2/f_{rO}} +
  \frac{0.1068\, e^{-3352.0/T}}{f_{rN} + f^2/f_{rN}} \right) \right] \ \mathrm{dB/m}.
$$

The sound speed is $c = 343.2\sqrt{T/T_0}$ m/s. The spectral path refuses to run without a
relative humidity: absorption depends strongly on it, so no default is assumed.

**Layered absorption.** Through a stratified atmosphere (§7), $\alpha_b(z)$ is tabulated at 1 m
intervals and integrated exactly for a piecewise-linear coefficient,
$F_b(z) = \int_0^z \alpha_b\, dz'$. The path takes the height-mean coefficient

$$
\bar{\alpha}_b = \frac{F_b(z_s) - F_b(z_o)}{z_s - z_o}
$$

times its length. This is the fine-layer limit of the layered absorption of 14 CFR 36,
Appendix A [18, A36.2.2.3], whose layers are at least 30 m deep, and the approach of the sonAIR
model [19]. Two approximations come with it. The mean is
taken over the whole height span, including the part inside the sphere radius that the path
length excludes. And on a curved ray the mean is still taken over the straight span
$[z_o, z_s]$, a first-order approximation; the ray's own arc length is what it multiplies.
Pressure in the profile, when not given, is hydrostatic for dry air:
$p(z) = p(0) \exp\!\left(-\frac{g}{R_d}\int_0^z \frac{dz'}{T}\right)$, with
$R_d = 287.05$ J/(kg K), from the surface pressure of the vehicle file or `--pressure`.

### 4.4 Pure tones (format 2)

A format 2 database may carry pure-tone sources beside its spheres, one per rotor (§2.2). When
its band spectrum leaves the tones out (`band_content = broadband`), every tone of every source
is evaluated at each of its arrivals at an observer, with its phase, and added to the bands in
energy. When the bands already hold the tones (`total`), the bands are used alone.

**The source at a state.** Each source's hub, shaft rate $\Omega_r$ and tone frequencies are
the blend-weighted means of its conditions' (the weights of §2.3); the hub, stored in the sphere
frame, is placed at $\mathbf{x}_r = \mathbf{x}_c + c_f\,\hat{\mathbf{e}} + c_s\,\hat{\mathbf{s}}
+ c_u\,\hat{\mathbf{n}}$ about the state's position, with the frame of §2.4. The tones are shaft
orders $m$ in the emission frame, $f_e = m\lvert\Omega_r\rvert/2\pi$, so unlike the bands they
are Doppler-shifted below. $\Omega_r > 0$ is counterclockwise seen from above (about the sphere
frame's up axis). On a multirotor database (§2.1) each condition stores the rotor's speed ratio
$s_r = \lvert\Omega_r\rvert/\Omega_h$ at that condition, and the state's shaft rate is the
blended ratio times its own hover shaft rate, $\Omega_r = \mathrm{sign}(\Omega_r)\,
\bar{s}_r\,\Omega_h$, which carries the state's weight and air into the tones' frequencies.

**An arrival.** Each hub reaches a point $\mathbf{x}_p$ (the observer, or its image in the
ground plane) along a straight path. With the hub moving at the state's velocity $\mathbf{V}$
and every arrival of the state received at one time, $T = \lvert\mathbf{x}_o - \mathbf{x}_c\rvert/c$
after the state's, its emission time $\delta$ (relative to the state's) solves

$$
c\,(T - \delta) = \left\lvert \mathbf{x}_p - (\mathbf{x}_r + \mathbf{V}\delta) \right\rvert ,
$$

the root before reception of $(c^2 - V^2)\delta^2 - 2(c^2T - \mathbf{d}\cdot\mathbf{V})\delta +
(c^2T^2 - d^2) = 0$, $\mathbf{d} = \mathbf{x}_p - \mathbf{x}_r$. The path length is
$L = c(T - \delta)$, the direction leaving the hub $\hat{\mathbf{k}}$, and the received frequency
$f = f_e/D$, $D = 1 - \mathbf{V}\cdot\hat{\mathbf{k}}/c$.

**Its phasor**, in the $e^{+i\omega t}$ convention the spheres are written in ($p \propto A\,
e^{-ikR}/R$ at reception):

$$
a = 10^{(L_A(\hat{\mathbf{k}}) - \alpha(f)\,\ell)/20}\, \frac{R_s}{\max(L, r_0)}\,
  e^{\,i\left(\varphi_A(\hat{\mathbf{k}}) + m\psi_r + 2\pi f_e \delta\right)},
\qquad \ell = \max(L, r_0) - R_a.
$$

$L_A$ is the tone's level at the sphere radius $R_s$, interpolated over the grid cell in dB with
the band spectrum's weights (empty entries dropped as there), with the blend's load-factor
correction. At each of the cell's corners its conditions are blended with the condition weights
$w_c$ (present entries, renormalized) in one of two ways:

- **As complex amplitudes,** $L = 20\log_{10}\lvert\sum_c w_c A_c\rvert / \sum_c w_c$, for a tone whose
  phase is locked to its rotor (`phase_reference = rotor_azimuth`) and resolved on the grid. A
  rotor's field is linear in its loading, so a tone whose unsteady loading grows with the condition
  is blended exactly. A prediction's conditions share that reference by construction; a measured
  build's do once its runs' timing offsets are fitted together (one common offset left unknown
  moves every condition's phases alike). A database whose conditions' references are independent
  says so (`tone_phase_across_conditions = independent`).
- **In mean-square pressure,** $L = 10\log_{10}\left(\sum_c w_c\lvert A_c\rvert^2 / \sum_c w_c\right)$, for a
  tone without a usable phase (`relative` or `none`, unresolved on the grid, or a database that
  says independent), and for the incoherent part.

`--tone_blend` forces one blend, or the levels' dB average. $\varphi_A$ is the argument of the complex amplitudes summed with
the same weights, which needs no unwrapping and does not dip where neighbors' phases differ.
Shaft order $m$ of a rotor turning at $\Omega_r$ winds its phase as $e^{+i\sigma m\alpha}$
about the shaft, $\sigma = \mathrm{sign}(\Omega_r)$ and $\alpha$ the direction's azimuth
about the sphere frame's up axis toward starboard. The sum is taken over the unwound amplitudes
$A\,e^{-i\sigma m\alpha_j}$ at the cells $j$, and the result multiplied by $e^{+i\sigma
m\alpha}$ at the direction itself:

$$
\varphi_A = \arg\Big(e^{\,i\sigma m\alpha}\sum_j w_j A_j\, e^{-i\sigma m\alpha_j}\Big) .
$$

At the grid's nodes it is the stored phase. Each tone is unwound only where that makes its phase
the smoother of the two on the grid (its widest step between neighboring cells within 20 dB of
its peak), which is the phase the resolution check judges: a tone whose phase steps more than 90°
between neighboring cells within 20 dB of its peak is not resolved, and is summed in energy.

**Rotating modes.** A tone whose conditions blend as complex amplitudes (a `rotor_azimuth` tone,
or any tone with a phase reference under `--tone_blend complex`) is also fitted, at every condition, with spherical harmonics in the shaft axes: polar angle $\beta$ from the
sphere frame's up axis, azimuth $\alpha$ about it. These are the rotating modes,

$$
A(\beta, \alpha) = \sum_{l \le L} \sum_{|k| \le l} c_{lk}\, Y_l^k(\beta, \alpha), \qquad
Y_l^k \propto P_l^{|k|}(\cos\beta)\, e^{ik\alpha},
$$

the rotor-alone mode $k = \sigma m$ and the interaction modes beside it all included.

- **The fit** is least squares over the cells that hold the tone, with a smoothness penalty
  $\lambda N \sum l(l+1)\lvert c_{lk}\rvert^2$ ($\lambda = 10^{-6}$, $N$ the cells).
- **The degree** is the smallest even $L \ge 4$ that leaves at most 1 % rms at the nodes within
  30 dB of the peak, at every condition, up to $0.8 \times 180°$ over the grid's widest step (and
  16). Failing that, it is the degree with the least residual, if that is at most 5 %. Otherwise
  the tone keeps the grid's interpolation.
- **Where it is fitted,** the tone is resolved whatever its steps between cells, and a tone that
  blends its conditions as complex amplitudes is read from its modes: $A = \sum_c w_c A_c(\beta,
  \alpha) / \sum_c w_c$, its level and phase that sum's.
- **A stored directivity** (`directivity_real`, `directivity_imag`: panam's fit, in its own frame
  and units) is read as the modes in place of a fit, at its own degree. Its polar angle is measured
  from the down axis, so its coefficients enter as $c_{lk} (-1)^{l+k} / (\sqrt{2}\, p_{\mathrm{ref}})$
  ($Y_l^k(\pi - \beta, \alpha) = (-1)^{l+k} Y_l^k(\beta, \alpha)$, and peak pressure to rms over
  20 µPa). It must reproduce the grid to 0.1 % rms within 30 dB of the peak.
- **The near-field term** of a tone read from its modes is theirs, exactly. $D = 1 - \mathbf{M}\cdot
  \mathbf{n}$ is of degree 1 in the direction, so $D A$ is a series of degree $L + 1$. It is projected
  onto the harmonics by Gauss-Legendre quadrature in $\cos\beta$ ($L + 2$ nodes) and a uniform rule
  in $\alpha$ ($2L + 4$ points), exact for the products of degree $2L + 2$. Each degree then takes
  its eigenvalue:

  $$
  \nabla^2_S [D A] = -\sum_{l \le L + 1} l(l + 1) \sum_{|k| \le l} b_{lk}\, Y_l^k, \qquad
  b_{lk} = \oint D A\, \overline{Y_l^k}\, d\Omega .
  $$
- `--tone_interpolation grid` keeps the grid's interpolation for every tone.

**Body axes.** A source whose `frame` is `body` is read in the airframe's axes. Its direction
$\mathbf{n}$ is taken in the body's forward, starboard and up axes, in place of the sphere
frame's, for the grid, the modes and the incoherent part alike. Its hub offset is turned the same
way. The axes come from the aerospace angles of `--attitude`: heading $\Psi$, pitch $\Theta$ and
roll $\Phi$ turn north-east-down into the body's forward-right-down,

$$
\hat{\mathbf{x}}_b = (\cos\Theta\cos\Psi,\ \cos\Theta\sin\Psi,\ -\sin\Theta), \quad
\hat{\mathbf{z}}_b = (\cos\Phi\sin\Theta\cos\Psi + \sin\Phi\sin\Psi,\
\cos\Phi\sin\Theta\sin\Psi - \sin\Phi\cos\Psi,\ \cos\Phi\cos\Theta),
$$

with $\hat{\mathbf{y}}_b = \hat{\mathbf{z}}_b \times \hat{\mathbf{x}}_b$, the north and east
components then turned into the local frame by `--frame_bearing` (CompassToLocal). Each angle is
interpolated linearly in time. The near-field term's $\mathbf{M}$ stays the condition's, along the
source frame's nose. Without `--attitude` the body axes are the sphere frame.

$\psi_r$ is the rotor's azimuth (`--rotor_azimuth`, in its own sense of rotation); by default the
azimuth its phases were locked to (the source's `azimuth`, the first sphere's), which reproduces
the phasing it was predicted with, and zero, the stored rotor-locked phase itself, where the
database records none. $\alpha(f)$ is the path's absorption (§4.3) at the received
frequency, interpolated between the band centers linearly in $\lg f$ and $\lg\alpha$. $R_a$ is
where absorption starts, the sphere radius or, for lossless spheres, 0 (§2.2). With `--rotor_history`, $\psi_r$ and $\Omega_r$ are each
replayed rotor's logged azimuth and shaft rate at the state's time, and the replayed rotors are one
coherent group: the sum below is then the instantaneous one of free-running rotors, which beats as
their azimuths drift apart.
Where the database gives `tone_speed_exponent` $\nu$, each tone's pressure (direct and
reflected) is scaled by $(|\Omega_r| / |\Omega_{r,0}|)^{\nu}$, the run's shaft rate (logged, or the
sync group's mean) over the database's $\Omega_{r,0}$: $\nu = 3$ is the level as rpm to the sixth of
a hovering rotor's tones [79]. Without the attribute $\nu = 0$ and the amplitudes are
the stored ones.

**Incoherent part.** A source may give each tone an incoherent level $I(\mathbf{n})$
(`incoherent_amplitude`): the rms pressure at $R_s$ of what the rotor radiates at that shaft order
with no stable phase against its azimuth. It takes the tone's arrivals with $|A|$ replaced by
$I$ and no directivity phase or azimuth term, so its direct and reflected arrivals keep their
path difference, and adds in energy for each source alone,

$$
P_I = |I_d|^2 + |I_r|^2 + 2\gamma\,\mathrm{Re}(I_d \bar{I}_r),
$$

scaled by $(|\Omega_r| / |\Omega_{r,0}|)^{2\nu}$ like the tone's power. Taking no directivity phase
treats the part as radiated from the hub, with no phase difference between the directions of a
source's two arrivals.

**In wind** $\mathbf{W}$ (the profile's, averaged over the heights between the ground and the
state) the solve is the same in the frame moving with the air, where sound travels at $c$: the
hub moves at $\mathbf{V} - \mathbf{W}$ and the point, at rest on the ground, is received at
$\mathbf{x}_p - \mathbf{W}T$, so

$$
c\,(T - \delta) = \left\lvert \mathbf{x}_p - \mathbf{W}T - (\mathbf{x}_r + (\mathbf{V} - \mathbf{W})\delta) \right\rvert ,
\qquad
f = f_e\,\frac{1 + \mathbf{W}\cdot\hat{\mathbf{k}}/c}{1 - (\mathbf{V} - \mathbf{W})\cdot\hat{\mathbf{k}}/c},
$$

with $\hat{\mathbf{k}}$ the wave normal in that frame, along which the directivity is read (the
spheres are the rotor's in still air at its airspeed). The paths stay straight. $\mathbf{W} = 0$
is the still-air solve above, to the bit.

Between two hubs a distance $\mathbf{d}$ apart the emission times differ, in the far field, by
$\hat{\mathbf{k}}\cdot\mathbf{d}/(c(1 - \mathbf{M}\cdot\hat{\mathbf{k}}))$, so their phasors by
$e^{+i\omega\,\hat{\mathbf{k}}\cdot\mathbf{d}/(c(1-\mathbf{M}\cdot\hat{\mathbf{k}}))}$: the
whole-vehicle form PSU-WOPWOP's [82] per-rotor spheres sum to.

**Over the ground** (`--tone_ground frequency`, the default), the image arrival also carries the
reflection coefficient of §5.2 at its own frequency and grazing angle,
$a_r \leftarrow a_r\,\overline{Q(f_r)}\,e^{-2(k\sigma_r\cos\vartheta)^2}$: $Q$ is written for
$e^{-i\omega t}$, so it enters conjugated. The admittance is the ground model's, tabulated at
96 points per octave and interpolated in $\lg f$. The geometry is the band model's (§5): the
level plane at the observer's $z$, the hub's height above it, the model's receiver height $h_r$ and the horizontal
separation. The direct arrival is the observer's own, as the band path's direct level is; the
image arrival goes to the image of a receiver $h_r$ up at the observer's horizontal position, and
is carried onto the observer's direct arrival by the ratio of the two fields there,
$a_r \leftarrow a_d\,a_r/a_v$, with $a_v$ the direct arrival at that receiver. An observer at
$h_r$ is that receiver, and $a_r$ stands as it is. So at one frequency the tone's ground is
$\lvert 1 + Q\,(R_1/R_2)\,e^{-ik(R_2-R_1)}\rvert^2$ of the band model's own $R_1$, $R_2$ for any
observer height. A source's direct and reflected arrivals add with the turbulence
coherence $T(f)$ of §5.3 on their cross term, taken from the state's center as there:

$$
P = \lvert S_d\rvert^2 + \lvert S_r\rvert^2 + 2\,T(f)\,\mathrm{Re}\left(S_d\,\overline{S_r}\right).
$$

**Sums.** In a coherent group (§2.2 sync groups of rotor-locked sources, or `--sync_group`) $S_d$
and $S_r$ are the members' direct and reflected phasors summed harmonic by harmonic, and $f$ is
the first member's direct received frequency. A run-time group holds its members at their mean
shaft rate. Every other source sums alone, and sources add in energy. A tone without phase
(`phase_reference = none`, or one whose phase the grid does not resolve) drops the cross term.
Each $P$ is filed into the band whose edges (halfway between centers in $\lg f$) hold $f$, and
counts in the A-weighted level as $P\,10^{A(f)/10}$, weighted at its own frequency, where that
band is inside the band limits. A tone received outside every band is not counted.

**The band fallback.** Plate microphones, propagation tables, terrain, screening, refraction and
urban tables have no per-frequency form: there the tones are evaluated in free field (direct
arrivals only) and each band's tone power is multiplied by the band path's own ratio
$G_b = 10^{(L_b - L_b^{\mathrm{free}})/10}$ of its level with every term to its straight-ray
free-field level. `--tone_ground band` takes the fallback everywhere.

**The near field** (`--tone_near_field on`, the default). The spheres hold the far-field
directivity $A(\mathbf{n})$, $R e^{ikR}p$ as $R \to \infty$ about the hub. At a finite range the
field of any time-periodic source in uniform flight is, to first order (the Atkinson-Wilcox
expansion of the field outside the source [80, 81], in the frame moving with it),

$$
R\,e^{ikR}\,p_R(\mathbf{n}) = A(\mathbf{n}) + \frac{i}{2kR}\,\Delta_{\mathbf{n}}\big[D(\mathbf{n})\,A(\mathbf{n})\big]
+ O(R^{-2}), \qquad D = 1 - \mathbf{M}\cdot\mathbf{n},
$$

in the $e^{+i\omega t}$ convention of the spheres, with $k = 2\pi f_e/c$ at the emission frequency,
$\mathbf{M}$ the condition's flight Mach vector in the sphere frame and $\Delta_{\mathbf{n}}$ the
Laplace-Beltrami operator on the unit sphere of emission directions. $C = \Delta[DA]$ is taken
once per tone and condition when the database loads, on the grid, and interpolated as $A$ is (the
same cell, weights and unwinding). Each arrival's phasor becomes

$$
a = \Big(A + \frac{i}{2kR}\,C\Big)\,10^{-\alpha(f)\ell/20}\,\frac{R_s}{R}\,
  e^{\,i(m\psi_r + 2\pi f_e\delta)}, \qquad R = \max(L, r_0),
$$

with the term capped at twice the tone's largest $\lvert A\rvert$ over the sphere, which only a
range within a wavelength or two of the hub reaches. $\mathbf{M}$ lies along the nose in the
flight-path frame and climbs at the condition's flight path angle in the level frame; its speed is
a multirotor condition's `airspeed`, or a helicopter condition's advance ratio times the
database's tip speed, over $c = 340.29$ m/s ($D$ depends on $c$ only to second order); without
either it is zero ($D = 1$, as in hover). A tone without phase on the grid takes no term.

$\Delta$ is second-order differences on the $(\phi, \theta)$ grid, $\Delta f = f_{\theta\theta} +
\cot\theta\, f_\theta + f_{\phi\phi}/\sin^2\theta$ ($\theta$ from the nose), periodic across a full
circle's seam and extended evenly across the horizontal plane for a lower hemisphere (the other
half being its mirror image, §2.4). Where it varies less there, the unwound
$B = f e^{-i\sigma m\alpha}$ is differentiated instead and the winding restored exactly,

$$
\Delta\big(e^{i n\alpha}B\big) = e^{i n\alpha}\Big[\Delta B + 2in\,\nabla\alpha\cdot\nabla B
 - \frac{n^2}{\sin^2\beta}\,B\Big], \qquad n = \sigma m,
$$

$\alpha$ being harmonic away from the shaft ($\beta$ the angle from it), so a coarse grid
differentiates a smooth function; never for $\lvert n\rvert = 1$ (whose $B$, like $\sin\beta$,
has a cone point on the shaft) or on the shaft itself. The grid's poles and an open edge take a
quadratic least-squares fit over the nodes within two grid steps, in the tangent plane.

The first-order term is reliable while it is small against $A$; the run counts the arrivals where
it exceeds half of $\lvert A\rvert$ there (a null being filled, or the expansion stretched,
$(m+1)c/(2\lvert\Omega\rvert R) \gtrsim 1/2$ for a rotor). The term vanishes as $R\to\infty$,
and for a source whose $A$ is uniform in hover. `--tone_near_field off` is the far field alone,
$a$ of the phasor above with $C = 0$, to the bit.

## 5. Ground effect

The ground model applies to the spectral path and is on by default there. It returns a gain,
the ratio of the mean-square pressure over the ground to the free-field mean-square pressure.
It is ported from PANAM's `ega()`, which follows the formulation of Stusnick, Plotkin and
Sutherland [20], and is pinned to it at $10^{-9}$ dB. The model assumes a point
source over flat, locally reacting ground, with straight rays.

### 5.1 Ground impedance

The ground is locally reacting, with a normalized impedance $Z$ given by one of four models.
$X = f/\sigma$, with $f$ in Hz and the flow resistivity $\sigma$ in kPa·s/m² (`--flow_resistance`,
default 225, grass):

| Model | Impedance |
| --- | --- |
| Delany–Bazley [21] (default) | $Z = 1 + 9.08 X^{-0.75} + 11.9 i X^{-0.73}$ |
| Miki [22] | $Z = 1 + 5.50 X^{-0.632} + 8.43 i X^{-0.632}$ |
| Variable porosity [23] | $Z = (1+i)\sqrt{\dfrac{\sigma_e}{\pi \gamma \rho_0 f}} + \dfrac{i c\, \alpha_e}{8 \pi \gamma f}$ |
| Hard-backed layer of depth $d_l$ [23] | $Z = Z_c \coth(-i k_c d_l)$ |

In the variable-porosity model $\sigma_e$ is the effective flow resistivity in Pa·s/m², 1000
times `--flow_resistance`, which is given in kPa·s/m² for every model. $\alpha_e$ is the rate of
change of porosity with depth (`--porosity_rate`), $\gamma = 1.4$ and $\rho_0 = 1.2$ kg/m³. For
the layer, $Z_c = 1 + 9.08X^{-0.754} + 11.9iX^{-0.732}$ and
$k_c = k\,(1 + 10.8X^{-0.70} + 10.3iX^{-0.595})$. The models use $\beta = 1/Z$, and a ground with
$\mathrm{Re}\,\beta \le 0$ in a band the run sums is refused as non-passive.

**The convention for $\alpha_e$.** The variable-porosity term $c\,\alpha_e/(8\pi\gamma f)$ is what a
first-order (WKB) solution gives for porosity $\Omega_0 e^{-\alpha z}$ with isothermal
compressibility, taking $\alpha_e = \alpha/\Omega_0$. The form usually quoted,
$0.436(1+i)\sqrt{\sigma_e/f} + 19.48\,i\alpha_e/f$, has twice the coefficient, so its $\alpha_e$
is defined differently: halve an $\alpha_e$ fitted in that form before passing it to
`--porosity_rate`. Eq. (10) of [23] has this coefficient, $b = c_0/(8\pi\gamma)$. The 2017 site
ground uses $\alpha_e = 0$.

### 5.2 The spherical-wave reflection coefficient

For a source at height $h_s$ and receiver at $h_r$, a horizontal distance $d$ apart, the direct
and image paths are $R_1 = \sqrt{d^2 + (h_s - h_r)^2}$ and $R_2 = \sqrt{d^2 + (h_s + h_r)^2}$. With
$\cos\vartheta = (h_s + h_r)/R_2$ measured from the normal:

$$
R_p = \frac{\cos\vartheta - \beta}{\cos\vartheta + \beta}, \qquad
Q = R_p + (1 - R_p)\, F(w),
$$

$$
p_w = \sqrt{\frac{i k R_2/2}{1 + \beta\cos\vartheta}}\,(\cos\vartheta + \beta), \qquad
F = 1 + i\sqrt{\pi}\, p_w\, \mathrm{w}(p_w),
$$

where $w = p_w^2$ is the numerical distance and
$\mathrm{w}(z) = e^{-z^2}\mathrm{erfc}(-iz)$ is the Faddeeva function. This is the
Chien–Soroka form of the reflection coefficient [24, 25, 23]. Writing $F$
through $\mathrm{w}(p_w)$, rather than $e^{-w}\mathrm{erfc}(-i\sqrt{w})$, keeps it stable at
any $\lvert w\rvert$. It also keeps the branch of $p_w$ itself, so a mass-like ground
($\mathrm{Im}\,\beta > 0$) does not acquire a spurious growing surface wave.

$\lvert Q\rvert$ is not bounded by 1. Toward grazing incidence the surface wave carried by
$F$ takes it to about 2.02 for an ordinary soil, a gain of up to $(1 + \lvert Q\rvert)^2$,
+9.6 dB, rather than the +6 dB of pressure doubling.

**The Faddeeva function** is computed by Weideman's rational series with $N = 32$ terms
[26]:

$$
\mathrm{w}(z) = \frac{2 P(Z)}{(L - iz)^2} + \frac{1}{\sqrt{\pi}(L - iz)}, \qquad
Z = \frac{L + iz}{L - iz}, \qquad L = \sqrt{N/\sqrt{2}},
$$

with $P$ a polynomial of degree 31. The lower half-plane uses
$\mathrm{w}(z) = 2e^{-z^2} - \mathrm{w}(-z)$. For speed, the hot path uses the asymptotic series
for $\lvert z\rvert \ge 6$ in the upper half-plane or where $x^2 - y^2 \ge 36$ ($z = x + iy$), a
sixth-order Taylor expansion about nodes 0.05 apart for $\lvert z\rvert < 6$ with
$\mathrm{Re}\,z \ge 0$ and $-0.25 \le \mathrm{Im}\,z \le 6$, and Weideman's series for every
other argument. How closely the fast paths follow the series is in
[FIDELITY](FIDELITY.md#ground-and-plate-tables), and the series' own accuracy in the
[developer guide](internals/ground.md#faddeeva-function).

**Roughness.** An rms roughness height $\sigma_r$ (`--roughness`, default 0) reduces the
coherent reflection by the Kirchhoff (Ament) factor [27]:
$Q \leftarrow Q\, e^{-2(k\sigma_r\cos\vartheta)^2}$.

### 5.3 Band averaging and turbulence

A one-third-octave band is not a pure tone. NICEOPS uses Chessell's band-averaged form
[28], with the corrections noted by Daigle, Embleton and Piercy [29], with the path delay
$\tau = (R_2 - R_1)/c$ and range ratio $\varrho = R_2/R_1$:

$$
G = 1 + \frac{\lvert Q\rvert^2}{\varrho^2} +
  \frac{2}{\varrho}\left[\mathrm{Re}\,Q\cos(\Omega f\tau) - \mathrm{Im}\,Q\sin(\Omega f\tau)\right]
    T(f)\, \frac{\sin(\Delta f\tau)}{\Delta f\tau}, \qquad \Delta L_g = 10\lg G,
$$

with $\Omega = \pi(2^{1/6} + 2^{-1/6}) = 6.325159$ and $\Delta = \pi(2^{1/6} - 2^{-1/6}) = 0.727477$.
They place the interference at the band's arithmetic center and average it over the band's
width.
Over a rigid surface with the receiver on the ground, and with no turbulence ($C = 0$, the
default) or under HARMONOISE, $G \to 4$ (+6 dB). Chessell's factor depends on range alone, so
it decorrelates even coincident paths.

$T(f)$ is the coherence of the direct and reflected waves, reduced by atmospheric turbulence.
It uses the direct range $R_1$ in both models:

- **Chessell** (default) [28]: $T = \exp\left[-\left(\tfrac12 C f \sqrt{R_1}\right)^2\right]$,
  with $C$ (`--turbulence`, rad·s/√m) zero by default.
- **HARMONOISE** [30, 23]:
  $T = \exp\left[-\tfrac38\, B\, k^2 \gamma_p^{5/3} R_1\, \gamma_T\right]$, with $B = 0.364$,
  $\gamma_p = h_s h_r/(h_s + h_r)$ and the turbulence strength $\gamma_T$ below.

The HARMONOISE turbulence strength combines the temperature and wind-velocity structure
parameters $C_T^2$ and $C_v^2$ [31]:

$$
\gamma_T = \frac{C_T^2}{T_0^2} + \frac{22}{3}\frac{C_v^2}{c_0^2}\quad (\mathrm{m}^{-2/3}).
$$

### 5.4 Tabulated ground gain

The point-receiver gain of §5.2–§5.3 depends on the geometry only through the source height
and the horizontal distance, the receiver height being fixed for a table. By default it is not
evaluated for every pair. Per trajectory it is computed exactly at the nodes of a grid in
$s = \sqrt{h_s/r}$, $r = \sqrt{h_s^2 + d^2}$, and $\ln r$ (641 values of $s$, 40 nodes per
decade of range), and interpolated bilinearly between them as a power ratio. $s$ resolves
grazing incidence, where the model changes fastest. Ranges outside the table are clamped to its
edge. The interpolant is a convex combination of exact values, so it never leaves the model's
bounds. `--exact_ground` evaluates the model directly. The accuracy of the table is in
[FIDELITY](FIDELITY.md#ground-and-plate-tables).

### 5.5 Ground classes

`--ground_classes` gives a few surfaces $c$, each with its own impedance model, flow resistance,
porosity rate, layer depth and roughness, and an observer file names the class each microphone
stands on. A microphone on class $c$ takes $\beta_c(f) = 1/Z_c(f)$ (§5.1) and its roughness in
§5.2–§5.3, with every other term unchanged. Turbulence is a property of the air and stays the
same for every class. Each table of §5.4 holds one receiver height over one class.

The class is taken as the whole ground under every path to that microphone: a locally reacting
uniform plane. That is right when the patch around the microphone covers the specular point and
its first Fresnel zone. Over flat ground the specular point lies

$$
x_s = \frac{d\,h_r}{h_s + h_r}
$$

from the microphone: about 8 m for a 1.2 m pole with the source 150 m up and 1 km away, and
38 m with the source 30 m up, while the Fresnel zone reaches well past $x_s$ at grazing
incidence and low frequency. A flush plate microphone ($h_r = 0$) reflects at the microphone, so
a patch larger than the plate qualifies. Weighting the surfaces over the Fresnel zone, as
Nord2000 and HARMONOISE do [32, 30], is not done.

For the peak search (§1) the point receiver's bound, $(1 + \max|Q|)^2$ per band, is the
largest over the classes the run's point receivers stand on. It does not depend on the receiver
height, so one bound still serves every observer.

## 6. Receivers and terrain

### 6.1 The point receiver

The default receiver is a point `--receiver_height` above the ground (1.2 m, as 14 CFR 36
prescribes [18]), or each microphone's own height from an observer file. It is §5's model
with $h_r$ set to that height, over the run's ground or over the microphone's ground class
(§5.5).

### 6.2 Ground-plane microphones

`--plate_table` models a microphone mounted in a circular plate on the ground: the GRAS 67AX in a
GR1425 plate, 0.2 m in radius, with the microphone 3/4 of the radius from the center. These are
the plate size and microphone position of SAE ARP 4055 [33], though ARP 4055's microphone is
inverted above the plate, not flush. The plate's response is tabulated by PANAM's axisymmetric boundary
element method as complex transfer functions of the direct and image waves, $P_d$ and $P_r$,
over frequency, elevation and azimuth. The band gain averages the table's $N_\mathrm{sub}$
sub-frequencies $f_j$ across the band (five in the GR1425 tables):

$$
G_b = \frac{1}{N_\mathrm{sub}} \sum_{j=1}^{N_\mathrm{sub}} \left\lvert P_d(f_j) + Q(f_j)\, P_r(f_j) \right\rvert^2 ,
$$

with $Q$ the spherical-wave coefficient of §5.2 *without* the roughness factor, evaluated at
the plate's top surface. Neither turbulence model (§5.3) applies, because the plate's image
path is millimeters longer than the direct path. This is the reference form. A run takes $Q$
at each band's edges and center and interpolates it quadratically in $\lg f$ to the $f_j$
(by default from a per-trajectory table of $Q$ over the grazing cosine and the image path's
length); how closely that follows the reference is in
[FIDELITY](FIDELITY.md#ground-and-plate-tables). `--exact_ground` evaluates those values of $Q$
directly instead of from the table.

$P_d$ and $P_r$ are interpolated bilinearly, real and imaginary parts, in elevation and
azimuth. They are held below the table's lowest elevation and above its highest, and periodic
in azimuth. The azimuth is that of the horizontal propagation direction, source to microphone,
in the plate's frame, whose $+y$ is the microphone's offset from the plate's center. The offset
points along a fixed azimuth or, by default, outboard: away from the flight track, along the
horizontal line from the track's nearest state to the observer, or to the track's right for an
observer directly under it. The table records the ground it was computed over, and a run with
a different ground is refused.

### 6.3 Terrain

With `--terrain`, each source–observer pair takes its own mean ground plane: a least-squares
line $z = a + b s$ fitted to the terrain heights along the pair's horizontal path, with $s$ the
horizontal distance from the observer. This is the mean-plane construction of CNOSSOS-EU
[34, 35], also used over terrain in NORAH2 [36]. The ground model then runs
in the rotated frame of that plane:

$$
h_s' = \frac{z_s - (a + bD)}{\sqrt{1 + b^2}}, \qquad
h_r' = \frac{z_m - a}{\sqrt{1 + b^2}}, \qquad
d' = \frac{D + b(z_s - z_m)}{\sqrt{1 + b^2}},
$$

with $D$ the horizontal distance and $z_m$ the microphone's height. This is a rotation of the
plane, so the source–microphone distance is unchanged. A negative equivalent height is raised
to zero, as in CNOSSOS-EU. For a flush plate microphone the plate lies along the line under the
microphone: the ground model takes the source height $h_s' - h_r'$ (raised to zero if negative),
and the receiver keeps its plate. A negative $d'$ (a nearly overhead source over ground falling
toward it) is used by its magnitude, which keeps the ground model's direct path equal to the
true range, and the arrival azimuth the plate reads is reversed.

The per-pair line is not fitted pair by pair. It is interpolated linearly in bearing and in
length from per-observer fits along 1440 bearing rays (0.25°), each sampled one raster step
apart, which is exact on a uniformly sloping plane. For an elevated source the specular
reflection point lies near the receiver, at $d'h_r'/(h_s' + h_r')$, so a line fitted over the
whole path also weighs terrain the reflection never sees. That is the standard practice, and it has a
cost for an elevated source and a microphone on a pole: relief far from the microphone tilts the line
or lifts it over the microphone's foot, which shrinks $h_r'$, often to zero, and turns the
interference dip into pressure doubling. The two agree on a plane, not on undulating ground: a 5 m
undulation moves the level by up to 2 dB and a valley under the source by up to 3 dB
([FIDELITY](FIDELITY.md#the-mean-ground-plane-and-relief-away-from-the-microphone)). Spreading, absorption and the sphere
direction still use the true straight line. On level terrain at $z = 0$ every quantity reduces
to the flat-ground geometry. A propagation table (§9.3) is read in the same rotated frame.
With `--terrain_screening` a path the terrain blocks is screened instead (§6.4).

### 6.4 Terrain screening

`--terrain_screening` lowers the paths the terrain blocks, in the vertical plane through the
microphone's foot and the source's footprint, by one of two models: `cnossos`, the CNOSSOS-EU
diffraction over the path's terrain profile [34, 35], as amended [37, 38], with the ground on each
side of its edges in place of the whole path's; or `kirchhoff`, the Fresnel-Kirchhoff loss of one
equivalent knife edge [39], taken off the level the path would have unscreened. Heights are
taken relative to the terrain at the microphone's foot, $s$ is the horizontal distance from it,
and $\Delta$ is the terrain sampling step. The microphone is
$R = (0, h_m)$, with $h_m$ its height above the ground (zero for a plate), the profile is
$P_k = (k\Delta, z_k)$ for the samples strictly between the ends, $1 \le k < D/\Delta$, and the
source is $S = (D, z_S)$, raised onto the profile at its footprint if it lies below it. The
profile is the one the mean plane is fitted to (§6.3), blended linearly in bearing between the
two rays around the path.

**Which paths.** A path is screened when some sample lies above the line of sight by more than
$h_{\min}$ (`--screening_min_height`, 0.5 m by default):

$$
\max_k \left[ z_k - h_m - \frac{z_S - h_m}{D}\, k\Delta \right] > h_{\min} .
$$

Every other path, including one that grazes the profile, is evaluated as in §6.3, unchanged. Both
models screen the same paths.

**The path difference.** The diffracted path is the upper convex hull of $R$, the $P_k$ and $S$
(the "rubber band"): its interior vertices $O_1, \dots, O_m$, from the microphone's side, are the
diffracting edges, and

$$
\delta = |R O_1| + \sum_{i=1}^{m-1} |O_i O_{i+1}| + |O_m S| - |R S| > 0, \qquad
e = \sum_{i=1}^{m-1} |O_i O_{i+1}| .
$$

**CNOSSOS-EU: diffraction.** At wavelength $\lambda = c/f_b$ for each band,

$$
\Delta_\mathrm{dif}(\delta) = \begin{cases} 10 \lg\!\left(3 + \dfrac{40}{\lambda} C'' \delta\right) &
\dfrac{40}{\lambda} C'' \delta \ge -2 \\ 0 & \text{otherwise,} \end{cases} \qquad
C'' = \frac{1 + (5\lambda/e)^2}{1/3 + (5\lambda/e)^2},
$$

with $C'' = 1$ for one edge, or for several with $e \le 0.3$ m. The frequency factor $C_h$ of
the 2012 report is 1, as the Directive has it. The term for the direct path,
$\Delta_\mathrm{dif}(S, R)$, is capped at 25 dB; the terms inside the ground corrections below
are not. Since $\delta > 0$ on a screened path, $\Delta_\mathrm{dif}(S,R) \ge 10 \lg 3 = 4.77$
dB, so screening switches on with a step of at least that size as a source drops behind a
crest.

**CNOSSOS-EU: ground on each side.** The source side's mean line is fitted to the profile from
$O_m$ to the footprint, and the receiver side's from the microphone to $O_1$, as in §6.3. $S'$ and $R'$ are
$S$ and $R$ mirrored in them, and $\Delta_\mathrm{dif}(S', R)$ and $\Delta_\mathrm{dif}(S, R')$
are evaluated over the same edges, a path difference being negative when the line of sight
between its ends passes over every edge. Then

$$
\Delta_\mathrm{ground}(S,O) = -20 \lg\!\left[1 + \left(\sqrt{G_S} - 1\right) F_S\right], \qquad
F_S = \min\!\left(1, 10^{-[\Delta_\mathrm{dif}(S',R) - \Delta_\mathrm{dif}(S,R)]/20}\right),
$$

and $\Delta_\mathrm{ground}(O,R)$ likewise with $G_R$ and $R'$. $G_S$ is the ground power ratio
of §5 for the source over the source side's line with $O_m$ as the receiver, and $G_R$ that for
$O_1$ as the source with the microphone over the receiver side's line: the point receiver at its
own height above the line, or the plate (§6.2) at the edge's height above the microphone, for
which $R' = R$. Both sides take the microphone's ground class (§5.5), and heights below a line
are raised to zero. The Directive writes $\sqrt{G}$ as $10^{-A_\mathrm{ground}/20}$ with its own
ground model; §5's is used here. The clamp on $F$ departs from the Directive only where an
image path is shorter than the real one, which only steeply tilted side lines give.

**CNOSSOS-EU: the level.** The screened path keeps the straight line's spreading, absorption
and sphere direction (§4), and its band levels are lowered by

$$
A = \min\!\left[\Delta_\mathrm{dif}(S,R), 25\right] + \Delta_\mathrm{ground}(S,O) + \Delta_\mathrm{ground}(O,R),
$$

in place of the whole path's ground term of §5 or a propagation table's level (§9.3): the
ground is counted once, on the two sides. Without a ground model $A = \Delta_\mathrm{dif}(S,R)$.

**CNOSSOS-EU: the peak search.** Each side's factor $|1 + (\sqrt{G} - 1)F|^2$ is at most
$\max(1, G)$ for $F \in [0, 1]$, and $\Delta_\mathrm{dif}(S,R) \ge 10 \lg 3$, so a screened path is at most
$\max(1, G_S^\mathrm{max}) \max(1, G_R^\mathrm{max})/3$ above free field, with
$G^\mathrm{max}$ the bounds of §5 and §6.2. That term joins the bound per band.

**Kirchhoff: the equivalent edge.** Along the line of sight from $R$ to $S$, of length $L$, a
point $P$ lies a distance $a(P)$ from $R$, measured along the line, and a height $h(P)$ above it,
measured perpendicular to it. The aperture plane stands perpendicular to the line of sight through
the sample that rises highest above it, $P_*$ (the nearest the microphone, on a tie), at
$a_* = a(P_*)$. The edge is the lowest point of that plane both ends see over the terrain: the
higher of the points where the microphone's horizon ray, through $O_1$, and the source's, through
$O_m$, cross it,

$$
H = \max\!\left[\frac{h(O_1)\, a_*}{a(O_1)},\; \frac{h(O_m)\,(L - a_*)}{L - a(O_m)}\right], \qquad
d_1 = L - a_*, \quad d_2 = a_*,
$$

with $d_1$ and $d_2$ the source's and the microphone's distances to the plane, and the path
difference through it is taken exactly,

$$
\delta_K = \sqrt{d_1^2 + H^2} - d_1 + \sqrt{d_2^2 + H^2} - d_2 .
$$

Every sample lies on or below the lines through the hull's edges, so $H \ge h(P_*) > 0$. A single
crest is its own edge, $\delta_K = \delta$; over several, the edge sits where the deepest
protrusion is and is as high as the higher horizon there.

**Kirchhoff: the loss.** Past a knife edge, the power relative to the free field in the
Fresnel-Kirchhoff approximation [39] is

$$
|F(v)|^2 = \tfrac12\left(\left[\tfrac12 - C(v)\right]^2 + \left[\tfrac12 - S(v)\right]^2\right),
\qquad v = 2\sqrt{\delta_K f / c},
$$

with $C(v) = \int_0^v \cos(\pi t^2/2)\,dt$ and $S(v) = \int_0^v \sin(\pi t^2/2)\,dt$ the
Fresnel integrals [40], by power series to $v = 1.5$ and a continued fraction beyond [41]. It is
1/4 on the shadow boundary and falls monotonically into the shadow, as $1/(2\pi^2 v^2)$ deep in
it. A band's loss is its mean over the band, uniformly in frequency from $f_b 2^{-1/6}$ to
$f_b 2^{1/6}$:

$$
A_K = -10 \lg \frac{1}{f_\mathrm{hi} - f_\mathrm{lo}} \int_{f_\mathrm{lo}}^{f_\mathrm{hi}} |F(v)|^2\, df ,
$$

by eight-point Gauss-Legendre quadrature. In $u = f/f_b$ the integrand is
$|F(2\sqrt{x u})|^2$ with $x = \delta_K f_b / c$, so $A_K$ depends on the edge, the band and the
sound speed only through $x$. It is tabulated once against $\ln x$, every 1/32 from
$x = 10^{-8}$ to $10^6$, with its exact slope, from

$$
\frac{d|F|^2}{d\ln x} = -\frac{v}{2}\left(\left[\tfrac12 - C(v)\right]\cos\frac{\pi v^2}{2}
+ \left[\tfrac12 - S(v)\right]\sin\frac{\pi v^2}{2}\right)
$$

averaged over the band likewise, and read by cubic Hermite interpolation in $\ln x$; outside the
table the quadrature is evaluated directly.

**Kirchhoff: the level.** The blocked path keeps everything it would have unscreened: the ground
model over its mean plane (§6.3), the plate (§6.2), a propagation table's level (§9.3), or the
free field without any of them. Its band levels are lowered by $A_K$. Since
$|F(v)|^2 \le 1/4$ for $v \ge 0$, $A_K \ge 10 \lg 4 = 6.02$ dB, so screening switches on with a
step of at least that size as a source drops behind a crest.

**Kirchhoff: the peak search.** A blocked path is at least 6.02 dB below its unscreened level,
which the bounds of §5, §6.2 and §9.3 already cover, so the knife edge adds no term to the bound.

Neither model has lateral paths around obstacles, the rays are straight, and an edge is resolved
only to the sampling step, which rounds a sharp crest slightly. $\Delta_\mathrm{dif}$ and
$|F(v)|^2$ are compared with Sommerfeld's exact solution for a rigid half-plane [42] in
[FIDELITY](FIDELITY.md#terrain-screening).

### 6.5 Urban receivers

Buildings enter in two ways. A plane-wave table per receiver (`--urban_table`, built by
`niceops_urban_table`) carries what a street or a district does to a distant source's sound at one
microphone. Rays from a point source among the buildings (`niceops_point_field`; in a run,
`niceops --buildings`) carry it for a source near them. The tables come first below; then the
point source's rays, by how many edges they diffract at, over shared faces and steps, the
edge-source integral, the band sum and the surfaces the ends lie on, diffuse and grating
reflection, pitched roofs, rows of roofs, turbulence in the shadows, and last how a run evaluates
all of it along a trajectory. Below a few hundred hertz a canyon's table takes the wave solution
of §6.6; the full-wave reference the rays are held to is §9.4's.

#### Plane-wave tables (`--urban_table`)

A microphone with a receiver in `--urban_table` takes, per band $b$,

$$
L_b = 10\lg\left(10^{(L_{d,b} + G_b(\beta, \varepsilon))/10} + \sum_k 10^{(L_{k,b} + 10\lg\rho_{k,b})/10}\right),
$$

where $L_{d,b}$ is the direct path's band level as the run takes it without buildings (§4.2 with
§5 or §6.2), $G_b(\beta, \varepsilon)$ is the receiver's table at the compass bearing $\beta$ and
elevation $\varepsilon$ of the source seen from the microphone, interpolated bilinearly in dB, and
the sum runs over the receiver's facades $k$ with a valid first-order reflection, $\rho_{k,b}$
being the facade's energy reflection coefficient. $G$ is relative to open ground: $L_{d,b}$
already carries the ground's reflection, and $G$ says what the street makes of the two rays open
ground has. With no valid reflection the level is $L_{d,b} + G_b$ exactly, so a table of 0 dB
with no facades is the run without one.

**First-order reflections.** A facade is a vertical rectangle: a base segment with unit left
normal $\hat n$ and two heights. The reflected path is the straight line from the source $S$ to
the microphone $M$ mirrored in the facade's plane,
$M' = M - 2\,((M - P_0)\cdot\hat n)\,\hat n$, valid when $S$ and $M$ stand strictly on the same
side of the plane, the point where $SM'$ crosses it lies within the rectangle, and no other facade
of the receiver crosses either leg. It takes its own sphere direction (the line's, leaving the
source), spherical spreading and absorption over its unfolded length $|SM'|$, and the ground term
at $M'$: the mirror keeps heights, so the source height and horizontal distance the ground model
takes are those of the unfolded path. The ground term carries the reflection's floor partner,
which is open only if the same reflection reaches the microphone's image in the floor, $M_f$, among
the walls carried below the floor; when it does not, the reflection is taken in free field and the
partner, if it arrives some other way, is the table's. A plate microphone (§6.2) is its own image
and takes the azimuth of the arrival as it reaches the microphone, the line's horizontal direction
mirrored back.

**The ideal canyon.** The tables `niceops_urban_table --canyons` builds are those of an ideal street
canyon [43], here with walls of unequal height and a distant source: two parallel walls of
infinite length a width $W$ apart, with heights $H_A$ and $H_B$ above
the floor, and the microphone $y_r$ from wall A at height $z_r$. Each entry is for a plane wave,
the source being far compared with the street. Let the arrival direction (toward the source) have
components $u_c$ across the canyon, positive toward wall B, and $u_z$ upward. A ray traced back
from the microphone with horizontal component $v_c = \pm u_c$ climbs $u_z/|v_c|$ per unit of
travel across the canyon and reflects at each wall it meets below the wall's top, until it passes
over one. The ray leaving along $v_c = u_c$ arrives back along the source's direction after an even
number of reflections, and the one leaving along $v_c = -u_c$ after an odd number; each ray
reflects exactly as often as the walls make it, so each family holds at most one path. A ray off
the floor is traced the same way from the microphone's image in it, $2 z_r$ lower: it clears the
roofs after a different number of reflections, and is often open where the direct ray is blocked.
Four families, then, at most one path each: from above or off the floor, direct ($d$, $d_f$) or
mirrored ($m$, $m_f$).

**Roof-edge diffraction.** Each roof edge is a rigid right-angle wedge ($n = 3/2$: its roof and its
wall), lit unless the other wall stands between it and the source. The uniform theory of
diffraction [44], which makes Keller's geometrical theory [45] uniform across the shadow and
reflection boundaries, gives its diffracted wave, for the time convention $e^{-i\omega t}$, as

$$
u_d = e^{-ik\,\hat{\mathbf{u}}\cdot\mathbf{E}}\,D(\theta, \theta_0)\,\frac{e^{ikr}}{\sqrt r},
\qquad
D = -\frac{e^{i\pi/4}}{2n\sqrt{2\pi k}}\sum_{\beta = \theta \mp \theta_0}\left[\cot\frac{\pi + \beta}{2n}\,F(kr\,a^+(\beta)) + \cot\frac{\pi - \beta}{2n}\,F(kr\,a^-(\beta))\right],
$$

with $\theta$ and $\theta_0$ the departure and the source's direction in the edge's own angle (roof
0, wall $3\pi/2$), $a^\pm(\beta) = 2\cos^2((2n\pi N^\pm - \beta)/2)$ for the integers $N^\pm$ nearest
$(\beta \pm \pi)/2n\pi$, and the transition function
$F(X) = -i\sqrt{\pi X}\,e^{i\pi/4}\,w(e^{i\pi/4}\sqrt X)$ through the Faddeeva function. $F \to 1$ away
from the shadow and reflection boundaries, where the geometrical-optics field jumps, and keeps the
total field continuous across them. On a boundary itself a cotangent's pole meets $F$'s zero, and
the product's limit is taken from the side where that boundary's geometrical-optics wave exists,
the side a ray grazing the edge is kept on: the diffracted wave is then $-\tfrac12$ of it, and the
two make the half the field has there. For a half-plane this is Sommerfeld's exact solution [42]; for
the right-angle wedge it is compared with the exact eigenfunction series [46] in
[FIDELITY](FIDELITY.md#roof-edge-diffraction). The
diffracted rays reach the microphone straight and through its images in the walls (to 40
reflections) and the floor, an unfolded line valid while every wall it crosses stands above the
crossing.

**The table.** The rays sum coherently, because diffraction's continuity across a boundary is a
matter of phase: with optical lengths $L_r$ (the plane wave's phase at the microphone being
$kL_r$) and amplitudes $A_r = \prod\sqrt{\rho}$ over the ray's reflections, times $D/\sqrt r$ for a
diffracted ray,

$$
T = \frac{\left\langle\left|\sum_{r \notin \text{run}} A_r\,e^{ikL_r}\right|^2\right\rangle_\text{band}}{\left\langle\left|1 + \sqrt{\rho_f}\,e^{2ikz_r u_z}\right|^2\right\rangle_\text{band}},
$$

the denominator being open ground's direct ray and floor reflection. The band average is taken pair
by pair, $\langle e^{ik\,\Delta L}\rangle = e^{i\bar k\,\Delta L}\,\mathrm{sinc}(h\,\Delta L)$ for
half-width $h$, over three sub-bands each with its diffraction coefficients at its center; a pair
whose sinc has fallen below 1/30 is left out. The rays the run evaluates itself -- the first-order
reflection when it is open from above, and its floor partner when that is open too -- are left out
of the sum, with their interference with the rest: the run adds them in energy. Without
diffraction (`niceops_urban_table --no_diffraction`) the four families are summed in energy,

$$
T = \frac{[d]\,P_d + \rho_f\,[d_f]\,P_{d_f} + [m]'\,P_m + \rho_f\,[m_f]'\,P_{m_f}}{1 + \rho_f},
$$

where $[\cdot]$ is 1 for a family that reaches the source, $P = \rho_A^{a}\rho_B^{b}$ for its
reflections off each wall, and the primes leave out the run's. $G = 10\lg T$, floored at $-300$ dB.
Left out: diffraction from one edge to the other and of the reflected rays at a third, diffuse
reflection, the canyon's ends, turbulent scattering into the shielded directions, and every wave
effect below the frequencies where the street is several wavelengths wide, which the wave solution
supplies (§6.6). A microphone above both walls, or a direction along the axis, gives $T = 1$.

**Buildings.** Among LoD1 buildings (`niceops_urban_table --buildings`), footprints extruded from
the floor to flat roofs and possibly enclosing courtyards, the table is the same coherent ratio
over the rays the buildings give. A
facade is vertical, so a reflection keeps a ray's vertical component and mirrors its horizontal
one. A specular ray, traced back from the microphone or from $M_f$ through the floor's mirror world
(every building standing from $-H$ to $H$), therefore leaves along one of the directions that
reflections in the facades' orientations make of $\hat{\mathbf u}$, and is kept when it escapes along
$\hat{\mathbf u}$. Two reflections in parallel facades cancel, so the candidates are counted in
changes of orientation (four on a street grid) while a ray may bounce many times up a street.

Every convex edge diffracts: each roof edge ($n = 3/2$) and each convex corner,
$n = 2 - \alpha/\pi$ for the footprint's interior angle $\alpha$. A wave arriving at the angle
$\beta_0$ to an edge of unit direction $\hat{\mathbf e}$ from $\mathbf E_0$ is diffracted onto Keller's
cone, at the same angle [45], so the ray to a target $\mathbf T$ leaves from

$$
\mathbf Q = \mathbf E_0 + \hat{\mathbf e}\left[(\mathbf T - \mathbf E_0)\cdot\hat{\mathbf e} + \frac{(\hat{\mathbf u}\cdot\hat{\mathbf e})\,\rho_\perp}{\sin\beta_0}\right],
$$

$\rho_\perp$ being the target's distance from the edge's line; a $\mathbf Q$ off the edge drops the
ray. The field is the wedge's in the plane normal to the edge, at the wavenumber and distance
projected into it, $D(\theta, \theta_0)$ at $k\sin\beta_0$ and $r = s\sin\beta_0$ over
$\sqrt{s\sin\beta_0}$ for the distance $s = |\mathbf T - \mathbf Q|$, which for a plane wave is the
oblique-incidence form [44] with $L = s\sin^2\beta_0$. The targets are the microphone, $M_f$ and
their images in the facades within a radius. The images are found by beam tracing in plan view:
each carries the part of its last facade through which the microphone can be reached, a further
facade counts only where it lies in that beam and buildings do not hide it whole -- a path among
vertical walls runs under the straight line to the next wall's top, so they do where they block
every such line -- and an edge only where it crosses it. Every
candidate is then tested exactly in three dimensions: within each facade it reflects in, from in
front, with no leg through a building. Buildings that share a side stand against each other
there: of the shared wall only what rises above the other's roof is a facade, and an edge or a
corner that does not stand above it is none -- judged along the side, the two roofs' heights over
it compared stretch by stretch (straight between either's breaks and where they cross), so that
over a neighbor's pitched roof a wall's bottom slopes with it. A side shared in part -- one building's wall against
part of another's, at a T-junction -- is first split at the other's vertices on it, so that the
part they share is shared exactly; a vertex within $10^{-6}$ m of the line through its neighbors
is no corner. Two roofs level across a shared side are one roof there, the side the earlier
building's. The buildings that share a side are one solid: a corner or a ridge that two or more
make together -- each layer of height taken by itself, the buildings standing at that height being
the solid's angle there -- diffracts as a wedge of the angle they fill, and edges that run on in
line from one building to the next are one edge. An edge point or a facade patch inside another
building takes no part. Two exactly aligned surfaces are a knife edge for these rules -- a wave
exactly parallel to a wall is neither reflected by it nor diffracted at its corner, and a hair
off it is -- so the table evaluates each direction $10^{-6}$ rad clockwise of its azimuth. Walls
whose orientations agree within a tolerance (1° by default) reflect a direction alike: in a street
whose walls are a degree out of parallel the specular candidates stay those of a canyon, and a ray
bounces up it as up the canyon it nearly is, at a cost of up to twice the tolerance per reflection
in its direction. The first-order reflections the run evaluates are exact. A microphone flush on
a wall takes the wall's reflection at the microphone, as the point source's ends do (below): every
ray arrives with its partner off the wall, of the same length, and takes $1 + \sqrt{\rho_w}$, or
half that where it was diffracted at an edge with the wall as a face, whose coefficient holds the
wall's reflection already; its diffuse energy takes $(1 + \sqrt{\rho_w})^2$. Since the run's
first-order reflections would need the factor too, the table holds them for such a microphone, and
the run evaluates none. Over rigid walls this is a microphone a hair off the wall with the wall's
rays traced ([FIDELITY](FIDELITY.md#microphones-on-roofs-and-walls)). Among buildings the rays
leave out, beyond the canyon's list: diffraction at two edges in turn, an edge lit only by a
reflected wave or off the floor, and a diffraction point off the end of its edge (the corner's own
diffraction). The roofs below a microphone over them reflect as the point source's do: a specular
ray off one level roof anywhere along its facades, traced down from the microphone to the first
roof top it meets and up from there, or off a slope next to the microphone, the departure mirrored
in its plane; and a diffracted ray to the microphone's mirror in a level roof (its facade images'
too) or in a slope. A microphone on a roof or a slope takes that surface's reflection there as one
on a wall does. With them the plane wave's diffuse lighting reflects in a level roof too.

**Diffuse reflection** (`--facade_scattering`, among buildings). A facade reflects the fraction
$\rho$ of the energy reaching it and scatters the share $s$ of that diffusely, by Lambert's law;
the rays then carry $\rho(1 - s)$ per reflection, the run's own first-order reflections included.
The buildings with a facade within a radius of the microphone are cut into patches, and the diffuse
energy is radiosity among them; one beyond it has no patches to return its share, so it reflects its
whole $\rho$, in the rays and in what lights the patches:

$$
\mathbf B = S\,\mathbf E + D\,F\,\mathbf B, \qquad S = \mathrm{diag}(\rho s),\ D = \mathrm{diag}(\rho),
$$

with $\mathbf B$ the patches' exitance, $F_{pq} = A_q\cos\theta_p\cos\theta_q/\pi r_{pq}^2$ the
irradiance at patch $p$ per unit exitance of $q$ through the air, plus $\rho_f$ times the same off
the floor, and $\mathbf E$ the irradiance the plane wave delivers: the sum, over every specular
arrival at the patch (traced from it as from the microphone, in the floor's mirror world too), of
$\cos\theta$ times $\prod\rho(1 - s)$ over the arrival's reflections and $\rho_f$ if it came off the
floor. Every specular reflection therefore scatters its share, not only the first; diffracted
waves light nothing. Energy a patch receives from other patches it re-emits diffusely with its
whole $\rho$: a field arriving from every direction reflects, specularly or not, into every
direction. The microphone gathers $\mathbf g\cdot\mathbf B$, where
$g_q = A_q\cos\theta_q/\pi r^2$ along each of the two paths, direct and off the floor, and the two
interfere band-averaged as open ground's rays do. Solving the adjoint once per band,

$$
\mathbf g\cdot\mathbf B = \mathbf w\cdot\mathbf E, \qquad \mathbf w = S\,(I - F^{\mathsf T} D)^{-1}\,\mathbf g,
$$

leaves a direction the cost of its arrivals. The diffuse energy adds to the table's band energy
before the ratio to open ground. Patches near one another, or near the microphone, are summed
over 4 by 4 parts; each is lit, and seen, from its center.

**Separating the paths.** A table keyed on the arrival direction alone assumes every path leaves
the rotor in the direct path's direction at the direct path's range. Close to the buildings a
reflection leaves 10 to 40 degrees away, which is why the first-order reflections are evaluated
explicitly; the error that remains is in [FIDELITY](FIDELITY.md#urban-receivers).

**The peak search's bound** (§10.2) takes the table's largest gain per band, $\max(1, 10^{G_{\max}/10})$,
on top of the ground's, for every pair. The direct path and each valid reflection are bounded by
their own direction's numerator $n_i$ over their own squared range, so their sum is bounded by
$\max_i n_i / \left(\sum_i r_i^{-2}\right)^{-1}$, as for several eigenrays (§8.2); a reflection
loses $\rho \le 1$ and needs nothing more.

#### Point-source rays

**A point source among buildings** (`niceops_point_field`). For a source near the buildings -- a
loudspeaker in a street, a drone among the roofs -- a plane wave will not do, and the field at a
microphone is a sum of rays from the source itself, every leg through the visibility tests above.
The facades and edges taken are those within a horizontal radius of the source or the microphone
(150 m by default; `--radius` in `niceops_point_field`, `--path_radius` in a run), whichever side of
an edge they reflect on, so that a source and a microphone may be exchanged.
Specular rays are the microphone's images in the facades (to `--max_reflections`, 4 by default)
and the floor, each $\prod\sqrt\rho\;e^{ikL}/L$ for a unit source. A ray diffracted once runs from
an image of the source to one of the microphone, each to `--max_edge_reflections` facade
reflections (2 by default) and with the floor or without, so
that an edge lit only by a reflection or off the floor diffracts too. For the spherical wave the
edge's coefficient is the wedge's in the plane normal to it at $k\sin\beta$, with
$L = s s'\sin^2\beta/(s + s')$ [44]:

$$
u = \frac{D(\theta, \theta_0;\ k\sin\beta,\ L/\sin\beta)}{\sqrt{\sin\beta}}\,\frac{e^{ik(s + s')}}{\sqrt{s s'(s + s')}}.
$$

**An edge's ends.** $D$ is the stationary-phase limit of the integral along an infinite edge; a
building's edge stops at its ends, and each end takes away the integral's tail beyond it. With
$\Delta$ the excess of the path through an end over the ray's own, the tail's share is

$$
T(x) = \frac{1}{\sqrt\pi\,e^{i\pi/4}}\int_{\sqrt x}^{\infty} e^{it^2}\,dt
= \frac{F(x)\,e^{i(x + \pi/4)}}{2\sqrt{\pi x}}, \qquad x = k\Delta,
$$

$\tfrac12$ at the end and falling as $1/\sqrt x$ with the end's own phase. Each of $D$'s four terms,
of transition parameter $X_i$, is multiplied by

$$
1 - w_\mathrm{lo}\,T(k\Delta_\mathrm{lo}) - w_\mathrm{hi}\,T(k\Delta_\mathrm{hi}), \qquad
w = \frac{1}{\sqrt{1 + k\Delta/X_i}}.
$$

Far from the term's boundary $w = 1$ and this is the integral cut at the ends; at the boundary
$w = 0$, the term there being the geometrical-optics wave's jump, which the ends do not touch, so a
ray's own boundary stays continuous. Past an end the Keller point is off the edge, and the end's
wave is kept within a reach (the run's: 30 radians at its lowest band): a ray through the end, its
length and launch the end's, with the Keller point's $\sin\beta$ and distance -- so that it is
reciprocal -- each term multiplied by
$(w_\mathrm{near}T_\mathrm{near} - w_\mathrm{far}T_\mathrm{far})\,e^{-ik\Delta_\mathrm{near}}$ and
the Keller ray's spreading over the end ray's, and faded out between 15 and 30 radians of
$k\Delta_\mathrm{near}$. At the end both forms are half of each term, so the field does not step as
the Keller point leaves the edge. There the end is a vertex, and its wave reaches wherever the end
sees, which the wedge's infinite faces do not decide: a microphone or source beyond a face's plane
takes that face's coefficient, its angle put onto the face, weighed by

$$
\frac{1}{\sqrt{1 + L\,2\sin^2(\delta/2)/\Delta_\mathrm{near}}},
$$

$\delta$ its angle into the wedge's solid side and $L$ the ray's distance parameter: 1 at the
face's plane, where the air side's coefficient takes over, and 0 at the end, where the ray inside
the edge on its far side is no ray. On a twice-diffracted ray each edge's excesses take the other
edge's point free on its line (the least path through it), and on a chain every other edge's, so
that the two edges' coupling is in them ($A - C^2/B$, as the edge source's end ratios have it) and a
chain's ends are its pair's where an edge leaves the path. A shared face's aperture takes the ratio
of its cascade's two coefficients with their ends to without. The plane-wave tables take the same
at their edges, the source's distance infinite.

**Where an edge goes on.** An end is no end where the edge's line goes on as the same wedge. A side
a junction cut in two goes on as the next piece; an edge ending square on a rigid plane -- a corner
standing on the floor, an eave running into a taller neighbor's wall -- goes on as its image there,
its whole line mirrored, and between two such planes, a low roof between taller neighbors, for
ever. The wall must cover the edge's wedge about the end -- the air above the roof, before the
facade and below the eave -- for the image to be whole: a taller neighbor flush with the eave's
own facade stands only behind it, no mirror for a wave from the street, and the end there is a
vertex. The ends are the line's, and only a true end has a ray past it: past a piece's end the
Keller point lies on the next piece, whose ray it is, or on the image, whose ray is the same ray by
image theory. A plane at an angle to the edge, or a neighbor no taller, leaves a true end.

**Roofs reflect.** Among vertical walls a ray changes its vertical direction only at a horizontal
surface, and once it leaves one rising it keeps rising, so it reflects in one horizontal surface
at most: the floor, or a roof below both ends of its stretch. A roof at height $h$ takes the
floor's place, its image $(x, y, 2h - z)$, the bounce on the roof's footprint, and
$\sqrt{1 - \alpha}$ for its building's absorption, on a specular ray and on either side of a
once-diffracted one, where it counts as one of that side's reflections. A twice-diffracted ray
takes a roof between a bare end and its edge, on either side or both: the end's image in the
roof's plane stands in for the end. The edge must stand above
the roof, since a roof's own edges carry its reflection in their coefficients. Under
`--edge_source` a ray off a roof takes UTD: the roof's outline bounds the stretch of the edge its
image sees.

#### Two edges and more

A ray diffracted twice runs between two edges, the source's and the microphone's images to
`--max_twice_reflections` each (2 by default), through the points where the path is stationary:
where Keller's condition holds at both edges at once, a fixed point of meeting it at each in turn
(by Steffensen's method, and in closed form for parallel edges, where the path unfolds into a line).
Where the two edges meet at a building's corner the fixed point is the corner itself, which is no
ray. In general it is the cascade of two coefficients: the first edge's wave reaches the second
curved about the first edge across it (radius $s_2$) and about the source along it ($s_1 + s_2$).
Past the second edge it spreads by its curvature along that edge,
$1/\rho_e = c^2/(s_1 + s_2) + (1 - c^2)/s_2$ by Euler's formula, $c$ the cosine between the two
edges' directions projected normal to the ray between them [44], as
$\sqrt{\rho_e/(s_3(\rho_e + s_3))}$, so the spreading is

$$
\frac{1}{\sqrt{s_1 s_3\left((s_1 + s_2)(s_2 + s_3) - s_1 s_3 c^2\right)}},
$$

$1/\sqrt{s_1 s_2 s_3 (s_1 + s_2 + s_3)}$ for parallel edges, and the same from either end. The
distance parameters are the first's $s_1 s_2/(s_1 + s_2)$ and the second's $s_2 s_3/(s_2 + s_3)$, which
are reciprocal too.

**A reflection between the two edges** (`--max_between_reflections`, 1 by default). Mirrored in a
facade or the floor, the second edge -- its faces with it, so that its own angles are its own -- and
the microphone's image make the path a double diffraction of its own, which the same search solves.
A facade must face both edges and pass within three times the pair's extent -- the greatest plan
distance between the ends of the two edges, each taken whole, at least 1 m -- of one of those ends; its
reflection point must lie on it, and both edges' points in front of it. The floor is always tried,
its bounce in the air: where a twice-diffracted ray's point runs down a corner to the wall's foot,
the ray that bounces on the floor between the edges takes over. Its wedge terms are the
mirrored pair's. Between the two edges of a low roof in a notch -- the low house between two tall
ones -- the ray grazes the roof and meets the tall walls at their foot, where roof and wall make a
right angle whose image is exact, and the mirrored pair still shares a face. Near a facade's end
the reflected wave is in the end's transition, whose partner diffracts at the end's corner: where
that corner meets the first edge, the point of the partner closes on the vertex, which the model
leaves out, and the reflected ray is there kept whole.

**Three edges** (`--triple_diffraction`). With the middle edge's point $q_2$ given, the outer two's
are each Keller's toward their own end and independent of each other; $q_2$ is then Keller's between
them, and the path is stationary at a fixed point of that, found as for two edges. The cascade
carries on by Euler's formula: past each edge its wave spreads from its own caustic at the edge and
from a second at the incident wavefront's radius of curvature along it,

$$
\rho_1 = s_1, \qquad
\frac{1}{\rho_{k+1}} = \frac{c_k^2}{\rho_k + s_{k+1}} + \frac{1 - c_k^2}{s_{k+1}},
$$

$c_k$ the cosine between edges $k$ and $k+1$ projected normal to the leg between them, the spreading
being $s_1^{-1} \prod_k \sqrt{\rho_k/(s_{k+1}(\rho_k + s_{k+1}))}$; two edges give the expression
above, and three parallel ones $1/\sqrt{s_1 s_2 s_3 s_4 S}$, $S = s_1 + s_2 + s_3 + s_4$. The
distance parameters are again $s_k s_{k+1}/(s_k + s_{k+1})$ about each edge. The third edge keeps the
field continuous where a middle corner cuts the ray between the outer two. A middle edge that meets
either outer one at a corner is left out: the path's points close on the vertex there, as two edges
that meet have their fixed point at the corner. By default only roof edges are taken (`roofs`): rows
of buildings across a street. Taken among all edges (`all`), the chains of vertical corners round a
block add many weak rays. The ends' images go to `--max_thrice_reflections` facade reflections each
(0 by default), and nothing reflects between the edges. What the third edge and the choice of edges
change is measured in [the developer guide](internals/urban.md#three-edges-and-chains-of-more) and
[FIDELITY](FIDELITY.md#the-full-wave-reference-among-buildings).

**Four edges and more** (`--max_chain` in `niceops_point_field`, up to 8 edges by default, at most
14). From low beside a building to a
microphone low and close behind, the path over a mansard's or a gambrel's roof bends at more
edges than three -- the near deck edge, the far one, the far break and the far eave -- and over
several rows of roofs too. Such a path lies near the vertical plane through its two ends, so its
edges are found there: the buildings' cross-section in that plane, each roof's profile along it
(its corners where the plan line crosses a footprint's side or the least plane changes; "Pitched
roofs" below), and the
upper convex hull of those corners between the source and the microphone, the taut string over
them. Each corner of the string with more than three is matched to the roof edge it lies on, a
corner at a footprint's vertex ending the search. The ray over the edges $g_i$ meets each at
$\mathbf Q_i = \mathbf E_i + t_i\hat{\mathbf e}_i$ where

$$
L(\mathbf t) = |\mathbf Q_1 - \mathbf S| + \sum_i |\mathbf Q_{i+1} - \mathbf Q_i| + |\mathbf M - \mathbf Q_N|
$$

is stationary, which is Keller's law at every edge. $L$ is a sum of norms of affine functions of
$\mathbf t$, so it is convex, its Hessian is tridiagonal, and damped Newton from the string's
corners finds its least in a few steps; a least on an edge's end is no ray. The ray takes the
cascade of the edges' coefficients, each wedge term the thrice-diffracted ray's: its distance
parameter from the legs either side, its spreading by the same recursion over each edge's $\rho_e$,
and a term halved where the leg reaching it runs along a face it shares with the edge before. Each
end's floor image gives its own string, so a ray off the floor at either end or both is found the
same way. No facade reflects on a chain. Over a mansard's nearly flat wedges ($n \approx 1.1$), each
pair sharing the face the ray runs along, the cascade itself is the limit, with three edges as with
four ([FIDELITY](FIDELITY.md#pitched-roofs)).

#### Shared faces and steps

**Over a shared face.** Where the two edges are parallel and share a face -- a flat roof from one
edge to the other, a wall from one corner to the next -- the second edge lies in the first's
transition region whenever an end is near the face's plane, and there the first edge's wave is a
transition field, not a ray, which the cascade loses. In the plane normal to the edges, with the
first edge at the origin, the second at $(w, 0)$, the face between them and the air above it, and
the source $S$ below the face's plane and before the first edge, the field above the first edge is
taken as a Kirchhoff aperture [47] on the half-line $P_t = (0, t)$, $t > 0$, each of its points a
line source of the incident wave, and each such wave diffracted by the second wedge:

$$
u(R) = c\int_0^\infty \frac{e^{ik|P_t - S|}}{\sqrt{|P_t - S|}}\;\frac{\cos\chi_S + \cos\chi_2}{2}\sqrt{\frac{k}{2\pi}}\,e^{-i\pi/4}\;W_2(P_t; R)\,dt,
$$

where $\chi_S$ and $\chi_2$ are the angles of the waves from $S$ and toward the second edge to the
face's normal at the aperture, and $W_2(P; R)$ is the second wedge's whole field at $R$ of the wave
$e^{ik|x - P|}/\sqrt{|x - P|}$: its geometrical-optics waves and
$D_2(\theta, \theta_0(P))\,e^{ik(r + s_3)}/\sqrt{r s_3}$, distance parameter $r s_3/(r + s_3)$, with
$r = |P - E_2|$. The integral's end point at the edge is the cascade with Kirchhoff's edge
coefficient, $\tfrac12(1 + \cos\gamma)\,e^{i\pi/4}/(\sqrt{2\pi k}\sin\gamma)$ for the source $\gamma$ below the
face; $c$ is the first wedge's own coefficient on the face, without transition function and
halved because the face doubles it, over that one. Both grow as $1/\gamma$ and $c \to 1$ as the
source nears the plane, where Kirchhoff's approximation is right. The integral runs out to 30
wavelengths or three Fresnel zones, its far half tapered. Its integrand is four waves -- $W_2$'s
diffraction, and the incident wave and its reflections off the two faces where they pass the
second wedge -- each a smooth amplitude times $e^{ik\ell(t)}$, $\ell$ a path length that grows along
the aperture. Each wave reaches $R$ or not, and $D_2$ jumps, only where the second wedge's shadow
and reflection boundaries cross the aperture, so the integral is cut there, and between cuts each
wave is taken by Filon's rule in its own $\ell$ [48]: the amplitude per unit length
quadratic over each panel, the oscillation exact. The panels grow geometrically away from the
edge and the cuts. How closely that reproduces the integral is in
[FIDELITY](FIDELITY.md#a-point-source-among-buildings).

Above the face's plane the receiver sees the first edge, whose rays carry that wedge's field
there; the same integral with the face continuing past the second edge, $W_2$ replaced by the
incident and the face-reflected waves, is that field in the aperture's own approximation and is
subtracted. Either end below the face's plane can be the aperture's source, the other then being
the receiver; the two evaluations are weighted by their source's angle below the plane,
$u = (\gamma_S u_S + \gamma_R u_R)/(\gamma_S + \gamma_R)$, which is reciprocal and gives way smoothly as either end
reaches the plane. With both ends above it, each end's mirror (below). An aperture whose source lies
within $10^{-3}$ rad of the plane is evaluated at that angle: its limit as $\gamma \to 0$, which
double precision cannot reach directly, its end-point terms each growing as $1/\gamma$; its weight
stays its own $\gamma$. In space the ray is the field in
the plane at $k\sin\beta$ times $\sin\beta/\sqrt{\ell_t}$, $\ell_t$ the ray's length in the plane: a
wave $e^{ik_t\ell_t}/\sqrt{\ell_t}$ in the plane is $e^{ik\ell}/\ell$ in space, $\ell = \ell_t/\sin\beta$.

Edges within half a degree of parallel (a cosine of $1 - 4\times10^{-5}$) are taken as parallel here:
a wall surveyed a few centimeters out of square is a square one to a hundredth of a decibel, and
the cascade it would otherwise keep is up to 1.1 dB off.

**Both ends above the face's plane.** With the source and the receiver both above a shared
face's plane, each before its own edge, neither can be the aperture's source, and the cascade fails
as an end nears the plane for the same reason as below it: the second edge lies in the first's
transition. Near the plane the wave one edge diffracts toward the other is odd in the end's angle
$\gamma$ off the plane -- the transition's Fresnel integral on one side is minus the other's -- so
the pair's field with an end $\gamma$ above the plane is minus its field with that end mirrored to
$\gamma$ below, the aperture's own case, and the ray over the near edge alone, which the ray set
traces once the end is above the plane, carries the rest. Each end's mirror gives an estimate:

$$
u = -\frac{\gamma_R\,u_{S'} + \gamma_S\,u_{R'}}{\gamma_S + \gamma_R},
$$

$u_{S'}$ the aperture with the source's mirror as its source and $u_{R'}$ the same from the
receiver's end, each weighted by the other end's angle above the plane, so that the end nearer it,
whose transition it is, governs. As an end falls to the plane its own mirror takes all the weight
and meets its aperture from below: either side, the pair's field there is half the near edge's ray.
Only the transition is odd in $\gamma$. Away from the plane what the near edge sheds along the face is
its coefficient at the end's own angle, so the aperture's end correction (the ratio of the edge's
coefficient to the aperture's own end wave) takes that coefficient, negated, not the mirror's, which
has a pole of its own where the mirror meets the reflection boundary of the edge's other face: 45°
above a roof, and an angle $2\beta$ off a wall that turns by $\beta$ at its corner. A wall between
two corners is the same problem turned on its side, the ends in front of the wall beyond its
corners, and takes the same rule. The mirror needs the face along the line between the edges. Across
a step (below), the near edge's transition at the far one is not odd in that sense, and the mirrored
field does not hold there ([FIDELITY](FIDELITY.md#a-point-source-among-buildings)): the cascade
stands, and the field steps at the line unless `--tilted_step_split` splits the jump (below).

**Across a step.** Two parallel edges that share no face -- a ridge above a step down to a lower
roof's edge, a taller block's far edge above a lower neighbor's -- take the same integral where the
line between them touches both wedges from above: each wedge's face toward the other lies below the
line, tilted off it by $\delta_1$ at the first edge and $\delta_2$ at the second, and its other face
half a turn or more round -- and where the two faces below the line meet, the step closed beneath
it, as the aperture's second wedge takes its face to run back to the first's. Across a street, where
the lower roof stops short of the taller block, the cascade stands. The plane's frame is the line's,
the first edge at the origin and the second at $(w, 0)$, and the aperture is normal to the line, so
Kirchhoff's end-point coefficient stays as above. The second wedge's angles are measured from its
tilted face, $\theta_0(P_t) = \arctan(t/w) + \delta_2$; its face reflections are taken in that
face's plane, and the cuts lie where $\theta_0$ meets its boundaries. The end correction $c$ is the
first wedge's coefficient toward the second edge, $\delta_1$ off its face, whole: no face between
the edges doubles it. The receiver sees the first edge on or above the line, within the path
search's contact distance, where the first edge's ray grazes past the second; the face's reflection
of the first edge's wave reaches it where $\theta + \delta_2 < \pi$. The unbounded field subtracted
holds the incident wave in the first case and its reflection in the second. A source that sees the
tilted face's plane would leave its own reflection off that plane, past the second edge, in the
subtracted field in the second case, a wave no ray carries; its end's aperture is not taken there.
Each end's aperture is taken only with the other end past it, a receiver behind the first edge -- an
image in the step's own wall -- being on the source's side. On either boundary the aperture's rule meets -- an end in the
line's plane, a receiver on the face's reflection boundary -- it takes the side the ray set gives
that point, which judges a roof's edge within $10^{-9}$ m: an end in the plane is below it, where
the ray over the first edge alone is blocked, and a receiver on the boundary is in the reflection,
where the roof's reflected ray is traced. With $\delta_1 = \delta_2 = 0$ all of
this is the shared face's.

**The jump across a step's line** (`--tilted_step_split`, off by default). Where the receiver
crosses the line through the two edges the rays change: below it the pair is the receiver's
aperture and the first edge's ray is blocked; above it that ray appears beside the pair's cascade.
With the second edge deep in the first's transition, the once-diffracted ray (distance parameter
$s_1(s_2+s_3)/S$, $S = s_1 + s_2 + s_3$) is not the jump the aperture and the cascade make (theirs
$s_1s_2/(s_1+s_2)$ and Kirchhoff's), so by default the level steps at the line, most with the source
near it. The option splits the jump between the two sides. With $\hat n$
the normal to the plane through both edges, toward the open air, the receiver $R$ off it by
$o = (R - E_1)\cdot\hat n$, and its foot $F = R - o\,\hat n$, the field's jump there is

$$
D = p(F + \epsilon\hat n) - p(F - \epsilon\hat n), \qquad \epsilon = 10^{-4}\ \mathrm{m},
$$

each $p$ the whole field as the rays give it. It is carried from $F$ to $R$ as the first edge's
diffracted wave, $C = \sqrt{s'_R\,e_F(s'_F + e_F) / (s'_F\,e_R(s'_R + e_R))}\;e^{ik\Delta}$, $s'$ and
$e$ the distances from the source and to the end from the edge's Keller point for each, $\Delta$ the
difference in their paths; and faded by

$$
g = \left(\frac{|T(x)|}{|T(0)|}\right)^{2}, \qquad x = k\sin\beta\,\frac{h^2(d_1+d_3)}{2d_1d_3},\quad h = |o|\,\frac{d_1}{d_1+d_3},
$$

$T$ the Fresnel integral's tail (`fresnel_tail`), $d_1$ the edges' separation and $d_3$ the foot's
distance from the second edge, both in the plane normal to the edges: $x = \pi v^2/2$, $v$ the
second edge's Fresnel parameter for the receiver off the line. The field is $p - \beta_s DCg$ on or
above the line and $p + (1-\beta_s)DCg$ below it, $\beta_s = 0.85$, so it is continuous across the line
by construction. Along the line it lasts as long as the pair's rays reach the receiver, past the
edges' ends too, and stops with them, where the rays themselves step. Where $F \pm \epsilon\hat n$
would lie under the floor or in a building (the line gone into the ground or a wall past the
street), $F$ slides back along the line toward the second edge to the last point where neither
does, and $d_3$, $C$ and $g$ are taken from there. $\beta_s$ puts most of the jump above the line,
because the receiver's aperture is the accurate field below it. This is a fitted transition, not a
diffraction coefficient, and it is not reciprocal, the step being looked for from the receiver's side
only: $\beta_s$ and the fade's power were fitted against boundary-element
solutions over one step, which is why it is not the default
([FIDELITY](FIDELITY.md#a-point-source-among-buildings), "Across a step"). Where $g$
falls below $10^{-3}$ it is tapered to 0 and the two foot fields are not taken. A source on
either side of the line takes it, the source before the first edge and the receiver past the
second. $D$ is the difference of the two foot fields, ray by ray, and holds only where the rays add
with their phases: summed in energy the twin rays each add, and the split is not taken.

**The shared face sampled.** The integral is needed only where the second edge lies in the first's
transition region. Its transition parameter there is

$$
X(k) = k\sin\beta\;\frac{s\,w}{s + w}\,(1 - \cos\gamma),
$$

$\gamma$ an end's angle off the face's plane (across a step, off the line between the edges) -- above it
or below, the face's reflection boundary leaving the edge as far above as its shadow boundary below
-- and $s$ its distance from its edge, taken over
the ends before the first edge and past the second, the smaller. The field is the cascade's $u_c$
times $R = u/u_c$, the integral taken at the run's wavenumbers $k_j$: the lowest, then each the first
at least $2^{2/3}$ times the last taken, while $X < 30$, and the last with $X < 30$. $R$ is 1 from the
first wavenumber with $X \ge 30$, and between these points $\ln|R|$ and the unwrapped $\arg R$ go
linearly in $\ln k$. With an end in the plane, $X = 0$ and $R \approx -1$: the cascade has the wrong
sign there. Where a sampled cascade vanishes, or $R$ is not finite, the integral is taken at every
wavenumber, as `--exact_shared_faces` takes it always.

#### The edge-source integral (`--edge_source`)

UTD, which the rays above take by default, is the high-frequency limit of an exact
solution: the field a rigid wedge diffracts is the integral along its edge of secondary sources
[49, 50, 51], which holds an edge's ends, and edges a wavelength apart, where the coefficient's
asymptotics do not. For a unit point source at $S$ the field the stretch $[z_\mathrm{lo}, z_\mathrm{hi}]$
of the edge diffracts to $R$ is

$$
p_1 = -\frac{\nu}{4\pi}\sum_{i=1}^{4}\int_{z_\mathrm{lo}}^{z_\mathrm{hi}} \beta_i\,\frac{e^{ik(m + l)}}{m\,l}\,dz,
\qquad
\beta_i = \frac{\sin\nu\varphi_i}{\cosh\nu\eta - \cos\nu\varphi_i},
$$

$\nu = 1/n$, $\varphi_i = \pi \pm \theta_S \pm \theta_R$,
$\cosh\eta = (m l + (z - z_S)(z - z_R))/(r_S r_R)$, with $m$ and $l$ the distances from $S$ and $R$ to
the edge's point $z$ and $\theta$, $r$, $z$ each end's angle from face 0, distance from the edge's
line and parameter along it. Over the whole line it is the wedge's exact diffracted field; its
stationary point, $\eta = 0$, is UTD's ray. It is integrated in $\eta$, with $dz/(m l) = d\eta/R$ and
$R = m + l = \sqrt{R_0^2 + 4 r_S r_R \sinh^2(\eta/2)}$, the two sides of the stationary point sharing one
integrand. The denominator is taken as $2\sinh^2(\nu\eta/2) + 2\sin^2(\nu\varphi_i/2)$, which does not
cancel at the apex. Near a boundary a $\beta_i$ is a narrow peak at $\eta = 0$ whose integral is closed,

$$
\int_0^{\eta}\beta_i\,d\eta' = \frac{2}{\nu}\arctan\frac{\tanh(\nu\eta/2)}{\tan(\nu\varphi_i/2)},
$$

taken against the integrand's value at the start; on the boundary it is $\mp\tfrac12$ the
geometrical-optics wave, which keeps the sum continuous there. The smooth rest is taken by
Gauss–Legendre near the start and, beyond, either along the integrand's steepest-descent paths
[52], $R(h) = R(\eta) + ip$, by Gauss–Laguerre at each wavenumber, or for many wavenumbers at once by
Filon's rule [48] of degree four in $R$, on panels geometric in $R - R_0$, the integrand there,
$\beta/(r_S r_R\sinh\eta)$, being the same at every $k$.

A ray diffracted twice takes the integral's second order,

$$
p_2 = f\,\frac{\nu_1\nu_2}{16\pi^2}\sum_{i,j}\iint \beta_{1,i}\,\beta_{2,j}\,\frac{e^{ik(m + n + l)}}{m\,n\,l}\,dz_1\,dz_2,
$$

$\beta_1$ the first edge's directivity for the source and the second edge's point, $\beta_2$ the
second's for the first edge's point and the receiver, $n$ the distance between the two points, and
$f = \tfrac12$ where the path between the edges runs along a face both share -- each edge's directivity
there counts that face's reflection, and the pair would count it twice -- else 1. It is taken over
its level curves: with $\Lambda = m + n + l$,

$$
p_2 = f\,\frac{\nu_1\nu_2}{16\pi^2}\int G(\Lambda)\,e^{ik\Lambda}\,d\Lambda,
\qquad
G(\Lambda) = \oint_{m + n + l = \Lambda}\frac{\beta_1\beta_2}{m\,n\,l\,|\nabla\Lambda|}\,ds,
$$

and $G$ does not depend on $k$. $\Lambda$ is jointly convex in $(z_1, z_2)$, a sum of distances between
points that move linearly, so each curve is one closed curve, clipped by the rectangle of the two
stretches. For each $z_1$ on it the two points of the second edge with $n + l = \Lambda - m$ are
$\eta_2 = 2\,\mathrm{arsinh}\sqrt{((\Lambda - m)^2 - R_{2,0}^2)/(4 r_1 r_R)}$, in closed form, and

$$
G(\Lambda) = \sum_\pm\int \frac{\beta_1\,\beta_2}{m\,r_1 r_R\sinh\eta_2}\,dz_1
$$

over the interval of $z_1$ where the curve lies, its ends' inverse square root taken out by
$z_1 = c + (d - c)(1 - \cos\pi t)/2$. Between breaks $B$ -- the least path, the least along each side
of the rectangle, its corners, and the points where a directivity term's pole meets its ridge, where
a boundary of one edge crosses the other -- $u\,G$ is smooth in $u = \sqrt{\Lambda - B}$; it is
interpolated in Chebyshev points of $u$ and the transform taken by Filon's rule in $\Lambda$, for every
wavenumber from the one set of curves.

For edges that are not parallel a boundary of the first edge -- the plane through it and the source,
or the source's image in one of its faces -- crosses the second edge at a point, and there $p_2$
carries half that wave's once-diffracted field by the second edge, which in the exact sum of orders
is cancelled by that once-diffracted field cut off where the wave stops. The ray model keeps a
partner ray whole or leaves it out, so the twice-diffracted field it takes is

$$
p_2 + \sum_w\left[p_1^{(w)}(\mathcal P_w) - [z_w^\ast \in \mathcal P_w]\;p_1^{(w)}(\text{edge})\right],
$$

over each wave $w$ of either edge whose boundary crosses the other edge: $p_1^{(w)}(\mathcal P_w)$ its
once-diffracted field by the other edge over the part $\mathcal P_w$ of it the wave reaches, and
$z_w^\ast$ that field's own Keller point (the second edge's waves toward the receiver, from its images
in the second edge's faces, likewise over the first edge). A partner the model traces adds back the
part subtracted; one it does not trace was never in the field.

A vertical edge standing on the floor goes on below it as its image, and the floor's images split
that doubled edge between a ray and its mirror -- the ray from the source's image to the
microphone's is the one from the source to the microphone by the edge's image -- of which the tracer
keeps the one whose point stands above the floor. With the integral each such ray takes the edge
with its image, $[-L, L]$, so the floor is no end; as it takes an edge's line wherever it goes on
(above, "Where an edge goes on"). A once-diffracted ray whose Keller point lies past
an end of its edge still has that end's wave, which the integral over the edge carries; it is kept
while the path through the end exceeds the Keller path by no more than 100 radians at the lowest
band, weighted by $T(k\Delta_\mathrm{end};\ 50, 100)$, $\Delta_\mathrm{end}$ that excess.

Once-diffracted rays take the integral over the whole edge always, but those off a roof, which take
UTD (above). A twice-diffracted ray takes, at each wavenumber,

$$
w\,p_2^\mathrm{loc} + (1 - w)\,p_\mathrm{casc},
\qquad
w = \max\left(T(k\bar X;\ 0.3, 1),\ T(k\bar\Delta;\ 100, 1000)\right),
$$

with $T(x; a, b) = 1$ for $x \le a$, 0 for $x \ge b$, and
$\cos^2\!\left(\tfrac\pi2\ln(x/a)/\ln(b/a)\right)$ between; $\bar X$ the smaller wedge's transition
parameter per unit wavenumber, $L\sin\beta\,\min_\pm a_\pm$, and $\bar\Delta$ the least excess over
the ray's path of a path through either edge's end (the other edge's point free) or a partner's
boundary point; and $w = 1$ over a shared face. Across a step the aperture holds the transition:
$T(k\bar X)$ is left out of $w$, and $p_\mathrm{casc}$ there is the aperture's field
([FIDELITY](FIDELITY.md#a-point-source-among-buildings) has why). Each wavenumber is decided on its
own, so a band does not depend on which others a run takes. Where $k\bar X \ge 1$, out of both
transitions, no partner's boundary point is within the excess window, and one of the edges has both
ends past its near side ($k\Delta \ge 100$), only the other's ends can need the integral, and the
ray takes in its place

$$
w\,p_\mathrm{casc}\,\rho_1\,\rho_2 + (1 - w)\,p_\mathrm{casc},
\qquad
\rho_e = \frac{p_1^{(e)}(\text{edge})}{p_1^{(e)}(\text{line})},
$$

each edge's once-diffracted integral over its length over the infinite line's UTD ray: two
once-diffracted integrals for the twice-diffracted one. The two edges are coupled -- as the first
edge's point moves, the path through the second is least at a point of the second's own, which
takes the path's curvature along the first from $A$ to $A - C^2/B$ ($A$, $B$, $C$ its second
derivatives in the two edges' parameters at the stationary points) -- so the first edge's integral
runs from the source not to the second's stationary point but to a point on the leg beyond it at
the distance with that curvature: for parallel edges the unfolded path's, exact all along the edge.
Likewise the second's. With both edges' ends near, at a corner of their parameters, no product of
the two holds, and the ray takes the integral, as it does near a partner's boundary point, which the
ratios know nothing of. The twice-diffracted integral itself is held to $10^{-3}$ in its curves'
quadrature and $10^{-4}$ in their interpolation. An end within $10^{-4}$ rad of a face's plane is
taken at that angle from it: closer, the plane's boundary is a peak of the integrand narrower than any
quadrature resolves, and the field does not change with it. How closely the ratios and these tolerances
reproduce the integral is in [FIDELITY](FIDELITY.md#a-point-source-among-buildings).

**What the rays leave out.** Four edges or more except over roof edges (`--max_chain`, above); more
than one reflection between two edges; any reflection between three edges, and more than
`--max_thrice_reflections` (0 by default) at their ends; a shared face's aperture on a ray of three,
which takes the cascade; more than `--max_twice_reflections` on either side of two edges; a roof
bounce on a twice-diffracted ray other than between a bare end and its edge; and a vertex's own
coefficient where an end's transition meets a face's plane through it (the double transition), where
the ends' weights above stand in for it. `--edge_source` takes the ends exactly, except on a ray
that bounces on the floor between its edges, is diffracted three times or more, or reflects in a
roof, which takes UTD's; one that reflects in a facade between its edges takes it unfolded about the
facade, the second edge and the microphone's image mirrored. Continuity across a ray's boundary
rests on the diffracted ray that takes over there being traced: one with the same reflections, split
about the boundary's edge, which a specular ray of more reflections than `--max_edge_reflections` on
one side, or a diffracted ray whose own leg meets another edge, does not have. There the field steps
([FIDELITY](FIDELITY.md#a-point-source-among-buildings) has how often and how far).

#### Band levels, the floor and the surfaces the ends lie on

The air absorbs each ray along its length: in each sub-band its amplitude is multiplied by
$e^{-a L_r}$, $a = \alpha \ln 10 / 20$ with $\alpha$ the ISO 9613-1 coefficient (dB/m, §5) at the
sub-band's middle frequency, $\tfrac12(f_1 + f_2)$; a run takes the band's $a_b$ in all three. The
rays sum coherently, band-averaged pair by pair over three sub-bands as the table's are, and the
band level is $10\lg$ of the result, re the source's level at 1 m. The same average is the integral
of the sum's square over the sub-band,

$$
\left\langle|S|^2\right\rangle = \tfrac12\int_{-1}^{1}\left|S(\bar k + h t)\right|^2 dt
\approx \tfrac12\sum_m w_m \left|S(\bar k + h t_m)\right|^2,
\qquad S(k) = \sum_r A_r\,e^{ikL_r},
$$

with the amplitudes held at the sub-band's center, which the GPU takes by Gauss–Legendre
quadrature wherever it needs fewer operations than the pairs, for rays adding coherently. $|S|^2$ is a sum of
$e^{ik\,\Delta L}$ with $|\Delta L|$ at most the rays' spread of lengths $\Delta$, so with
$M \ge h\Delta/2 + 4\,(h\Delta)^{1/3} + 6$ nodes the rule is exact to round-off, and it keeps every
pair.

**A floor of finite impedance.** By default the floor's $\sqrt{1-\alpha}$ (`--floor_absorption`) is
one number for every angle and frequency. With a ground model (`--ground_effect`) each bounce
instead takes the spherical-wave reflection coefficient of §5.2, at its own grazing angle $\psi$ and
with its own leg $\ell$ as the image path:

$$
Q_j = R_p(\psi, \beta_j) + \bigl(1 - R_p(\psi, \beta_j)\bigr)\,F(w_j),\qquad
w_j \text{ at } \kappa = k_j \ell / 2,
$$

times the roughness's coherent part $e^{-2(k_j\sigma\sin\psi)^2}$, with $k_j$ and the admittance
$\beta_j$ at sub-band $j$'s middle. The leg runs from the source or the edge before the bounce to
the edge or the microphone after it, unfolded in the floor: $\sin\psi = (z_a + z_b)/\ell$ for ends
at heights $z_a$ and $z_b$, which facade reflections on the leg leave as they are, since the facades
are vertical. A diffracted wave is not a point source's, and taking its leg from the edge is the
usual engineering choice (Nord2000 takes the same [32]). Over open ground the field is then the
direct ray and the floor's, summed over the three sub-bands; held at the band's center, $Q$ gives
exactly the open-ground model's band average (§5.3, Chessell's), whose sinc is the sub-band integral
of the same two rays. What separates the two is $Q$'s change across a band, which the ray sum keeps
and the model's single $Q$ does not ([FIDELITY](FIDELITY.md#the-point-source-model-in-a-run), "A
ground model's floor"). The ground model's turbulence is not taken: among the buildings how the
rays' phases relate is the source's (below).

A flush microphone on a ground plate (`--plate_table`) has $p/p_{free} = P_d + Q P_r$ (§6.2) for
the pair of a ray and its floor partner beside the microphone, which are one length: the ray that
arrives directly takes $P_d$ and its partner $Q P_r$, both at the elevation and plate-frame azimuth
the ray arrives from, $P_d$ and $P_r$ interpolated in log frequency to each sub-band's middle. Under
`--edge_source` a vertical edge standing on the floor is still taken through it (`through_floor`),
the image half weighted as the ray's own bounces: exact on a rigid floor, and on a soft one the
edge's foot is left without an end wave of its own, as UTD leaves it.

The diffuse facades and the turbulence's fill of the shadows carry energy alone, and take the
ground's diffuse-field reflection, $2\int_0^1 |R_p(\mu)|^2\mu\,d\mu$ (one less Paris's statistical
absorption coefficient), in each band -- the diffuse field its bands' mean.

**Ends on a surface.** A source or a microphone may lie on a surface of the district, within the
`contact` tolerance (1 µm): a microphone flush on a flat roof or a mansard's deck, or on a wall, a
loudspeaker on a roof. The floor's partners are traced as any ray's, its image coinciding with
the point; a wall's or a roof's are not, the image trees and the roof reflection reaching only
points strictly in front of them. Instead every ray arriving at such an end has a partner
reflected off its surface at the end itself, of one length, so the pair is the ray times
$1 + R$, $R$ the surface's specular amplitude reflection $\sqrt{\rho(1-s)}$ (1 for a rigid
roof). Where the ray's wedge at that end has the surface as a face, its coefficient already holds
that face's reflection (rigidly: a hard wedge's four terms pair on its face), and the ray takes
$(1 + R)/2$; the leg to the end is then on the face, which every test admits for such an end and
no other, and the angle there is the face's own. The end's image in a wall square to its surface, or
in the floor, lies on the same face and is taken as the end is. A leg that comes to the end in its
surface's plane but over a gap in it, from another arm of an L's roof or a wall in line beyond a
passage, grazes the surface as one from its own edge does and takes $(1 + R)/2$ too; where the leg
on the far side of the edge runs in that plane as well, the coefficient is its limit from the
surface's own side. Whether the end lies on the face is geometric,
within `contact` of its plane, as the surface itself is; an end whose wedge's other leg runs along
the same face (an edge's grazing backscatter along its own roof) is no ray. A grating ray takes
$(1 + R)^2$ in energy, the diffuse field's gathering at the microphone the same, and the
turbulent fill's doubling at the receiver is the surface's. A plate on a roof takes
$P_d + R\,P_r$ on each ray where the floor's takes $P_d$ and its partner $Q\,P_r$. A pitched
roof's slope is such a surface too, with the roof's reflection. An end on an edge, where no one
surface stands for it, is refused, as is a plate on a wall or a slope: a plate lies level. A point
a hair off the surface, whose partners are traced, hears the same but for an edge's backscatter
along the face, which the point on the face leaves out
([FIDELITY](FIDELITY.md#microphones-on-roofs-and-walls)).

An end off every surface but in the plane of a wall, within 10 µm, is taken 2 µm before that plane:
its legs along the wall would graze it exactly, and the field, which may step there, has the value
on the wall's air side. Of walls that face each other in one plane the nearest decides.

#### Diffuse reflection and facade relief

**Diffuse reflection from a point source** (`niceops_point_field --scattering`). The radiosity of
the plane wave's diffuse reflection above, lit by the source instead: a unit source, whose free
field is $|p|^2 = 1/r^2$, delivers to patch $p$

$$
E_p = \sum_{\text{paths}} \frac{\cos\theta_p}{L^2}\,\prod\rho(1 - s)\;\rho_f^{\,[\text{floor}]}\;e^{-2aL},
$$

the sum over the specular paths from the source to the patch's center, to `--max_reflections`
facades and the floor or not -- the patch's images, traced as the microphone's are, less those whose
first reflection is the patch's own wall -- and, where the roofs reflect, those with one level roof
or slope among their reflections, which carries its building's $\rho(1-s)$ as a wall does: a level
roof below the source and the patch anywhere along the chain, since it commutes with the walls, and
a slope the source stands over next to the source, the source's mirror in its plane standing in for
it -- with $L$ each path's length, $\theta_p$ its incidence on the patch and $a$ the air's
attenuation at the band's center, which the gathering $g_q$ takes too, as $e^{-2ad}$ along each of
its two paths. $\mathbf w\cdot\mathbf E$ is then energy in $|p|^2$ and adds to each band's energy of
the rays, which carry $\rho(1 - s)$ per reflection at the walls within the radius
(`--diffuse_radius`, by default the rays' own radius) and $\rho$ beyond it. For a source and
microphone together at $d$ from an infinite wall, it is $\rho s / 2d^2$, against the specular
image's $\rho(1-s)/4d^2$. The roofs, which the rays reflect in, scatter too: each is cut into
patches facing up, with its building's $\rho$ and $s$ (those of its first wall, as its reflection
takes them), and a building scatters as a whole, walls and roof, where any of its walls is within
the radius. A roof is lit from above only, so the floor's image paths light none, and sends nothing
by the floor; between patches and to the microphone it is taken as the walls are, its patch's normal
mirrored with it below the floor.

In a run (`niceops --buildings --facade_scattering`) the source is the sphere, and each path carries
its power along the path's launch, $|A_b(\hat l)|^2$ with $A_b$ as a ray's (below, "In a run"),
$\ell$ the path's length and $\hat l$ the direction from the source to the patch's image, which is
the path's first leg. Each microphone's weights $\mathbf w$ are solved once for the run, and its
diffuse energy adds to its rays' at every state evaluated.

**A facade's relief as a grating** (`--relief`, `--facade_relief`). A relief periodic along a wall
and the same up it -- ribs, a sawtooth in plan, a container's corrugation -- does not scatter by
Lambert's law: it reflects a plane wave into its grating orders. Arriving at incidence $\psi$ in the
profile's plane, order $m$ leaves at

$$
\sin\theta_m = -\sin\psi + m\,\frac{\lambda}{\Lambda},
$$

$\Lambda$ the period, with a share $e_m(\psi, f)$ of the reflected energy that the boundary
elements give (§9.4): the far field binned by the nearest order, the shares of the orders that
propagate summing to one. A wave arriving out of the profile's plane keeps its component up the
wall and sees the profile at its horizontal wavenumber, so it takes the table at $f\cos e$ and each
order leaves on the cone of its elevation $e$ -- unlike Lambert's law, which sends a wall's
scattering into every elevation. Three things follow:

-  A ray that reflects in a relief and diffracts nowhere takes $\sqrt{e_0}$ there, at the incidence
  it meets the wall at (each ray records it where it is built), in each third of each band. A ray
  that diffracts reflects whole: what it would scatter reaches nothing in the model, the grating
  rays and the diffuse field's lighting being specular paths, so it carries on the specular way. - A
  **grating ray** of order $m \ne 0$ off wall $F$ leaves its point $P$ with its direction's
  component along $F$ raised by $m\lambda/\Lambda$ and its vertical component kept. Before $F$ and
  after it it reflects specularly in the walls through which the source's and the microphone's image
  trees reach $F$, `--grating_reflections` at most besides it (2 by default); $P$ is where
  $|P - S'| + |P - M'| + m(\lambda/\Lambda)x$ is least, $S'$ and $M'$ the ends' images through those
  walls and the floor, $x$ along $F$ -- convex, so Newton's method from the specular point finds it.
  It carries $e_m$ times the other walls' coefficients (a relief's $e_0$ among them), the floor's,
  the air's, and its tube's spreading $d\Omega/dA$, found by perturbing its launch ($1/L^2$ for
  $m = 0$). It is solved at each band's center, since its path follows the wavelength, its share the
  mean of $e_m$ over the band's three sub-bands as $e_0$ is taken in each. The source's image tree
  goes as deep as the grating rays' reflections need, whatever the edges' orders. A grating ray and
  its floor partner are one length near the floor, as a specular ray and its partner are, so the
  floor variants of one order add with their phases over the band; the orders add in energy. That
  phase is the least's, $k(|P - S'| + |P - M'|) + 2\pi m x/\Lambda$: near the wall the variants meet
  it at different $x$. The band averages over the length alone, the phase's rate with $k$. -
  **What a relief scatters further** (`--relief_scattering`). With `orders` that is all; a path with
  two non-specular orders is left out. With `lambert` the grating rays are off, and the diffuse
  field takes the rest by Lambert's law, each lighting path depositing $s(\psi) = 1 - e_0(\psi)$ at
  the incidence it meets the wall at (and reflecting $\rho\,e_0$ at the walls it crosses), scaled
  from the patch's random-incidence $s$. The `hybrid`, the default, does both and counts nothing
  twice: the grating rays carry a relief's first scattering straight to the microphone (or off the
  floor), and the diffuse field only what the relief scatters onto other walls, its own direct share
  left out ($\mathbf w = S(\mathbf y - \mathbf g)$ on its patches); a grating ray that reflected in
  another wall on its way to the microphone would be counted again by the diffuse field, which
  re-emits what reaches that wall. A relief's scattering is its walls': the roof, which takes a
  wall's coefficients, does not scatter by it. Beyond a microphone's diffuse reach, by Lambert's law
  alone, a relief reflects whole, as a plain wall there does. A grating ray's floor bounce takes the
  floor's coefficient with its phase and its roughness's coherent part, and at a plate microphone
  $P_d$, or $P_r$ off the floor.

The ray model of a grating holds where a receiver sees many periods (a Fresnel zone wider than the
period); nearer, the relief's facets are what it sees, and a relief that size is geometry, modeled
as its own facets and ridges. How the orders, Lambert's law and the hybrid compare against measured
reliefs and the FDTD is in [FIDELITY](FIDELITY.md#scattering-walls-point-source).

#### Pitched roofs (`--roofs`, LoD2)

A building's roof may be planes $z = a x + b y + c$ instead of
a level top: its height over $(x, y)$ is the least of them, capped at the building's top. A least of
planes is convex, so every line where two of them meet over the footprint is a ridge, a hip or a
break that turns outward, and a roof that is not convex -- a valley, a step -- is several buildings
sharing sides. Its geometry follows:

- **Walls.** Each side of the footprint splits where the least plane changes along it, and each
  stretch is a facade whose top runs straight from one end's roof height to the other's (a gable's
  end wall is two). A ray reflects in it only below that top, and blocking tests a segment against
  the roof over each point it crosses: the planes' crossings with it are breakpoints of the exact
  test as the footprint's sides are, and below the floor the building and its image stand from
  $-z_\text{roof}$ to $z_\text{roof}$.
- **Edges.** Along each stretch's top a roof edge, its faces the wall and the plane: an eave where
  the plane rises from the wall ($n = 3/2 - \phi/\pi$ for a pitch $\phi$ across it), a rake where
  the stretch climbs to a ridge; along each line where two planes are least together, clipped to
  the footprint, an edge whose faces are the two planes ($n = 1 + (\phi_1 + \phi_2)/\pi$ for a ridge
  between pitches $\phi_1$ and $\phi_2$). Each edge's air is above its plane. A corner's vertical
  edge is as tall as the roof at its vertex. Every path search, reflection order and UTD or
  edge-source coefficient of the flat-roofed model then applies unchanged.
- **What a slope reflects.** A slope is a mirror in its plane, with the roof's reflection
  coefficient: the source mirrored in the plane, the line from the image to the microphone crossing
  the plane where that plane is the roof, both ends on its air side and every leg open, with the
  floor or without at either end. The floor's spherical-wave coefficient takes the whole unfolded
  path as its image's, the slope being a mirror and not a new source. Facade reflections may
  precede or follow the slope. If $A$ and $B$ are the ends' images through their respective
  facade chains (and the floor, if present), the slope reflection is the intersection of
  $M_S(A)B$ with the slope, where $M_S$ mirrors in its plane. The path length is
  $|B-M_S(A)|$. Both chains are folded back from that intersection and checked against the
  actual walls and buildings. The order matters: a tilted mirror generally does not commute
  with a vertical one. There is one slope per ray, within the specular reflection order;
  the floor may occur on either side.
  Where the reflection point reaches the slope's edge -- the eave, the ridge, a hip -- is that
  edge's reflection boundary, across which each edge's coefficient carries half the reflection, so
  the field is continuous there. Where another building's edge cuts off the wave reaching the slope,
  or leaving it, the partner is the ray diffracted at that edge with the slope's reflection on that
  side: a once-diffracted ray takes a slope on either side of its edge as it takes a level roof, the
  end (after the floor or not) mirrored in the plane, the reflection where the line from the edge to
  that image crosses the plane where it is the roof, the edge on the plane's air side.
  The end may first reflect in facades before reaching the slope; the other side of the edge
  may also contain facade reflections. The slope is adjacent to the edge on its side, and
  counts with that side's floor and facade reflections toward the single-edge reflection
  limit. Its coefficient remains UTD, including the finite-edge correction, also when the
  edge-source option is selected. A twice-diffracted ray takes a slope, as it takes a level
  roof, between a bare end (after the floor or not) and its edge, at one end or both. Not traced: a
  slope followed by facades before the edge, a roof with facades on a twice-diffracted ray's
  side, and roofs on rays diffracted three times or more. A mansard's deck reflects and scatters as
  a flat roof does ("Roofs reflect", above).
- **What a slope scatters.** The slopes scatter as the walls and the level roofs do, with their
  building's $\rho$ and $s$, so that their rays' $\rho(1 - s)$ loses nothing: each is cut into
  patches in plan, each lifted onto the plane, its area the plan cell's over the plane's cosine, its
  normal the plane's. A slope can face what the floor sends up, which a level roof cannot, so its
  patches are lit off the floor too. A wall's patches stop at its top.
  A ridge is a line with one of its two planes least on either side, so a level plane through a
  ridge makes no second one. The
  turbulence screen's height is the roof's over the crossing. The pruning's visibility proof takes
  a convex pitched building as its prism cut by each roof plane, mirrored in a facade and in the
  floor as the footprint is, and finds the rays the unpruned search does.

The rays among pitched roofs are compared with boundary-element solutions, with level roofs standing
in for the pitched ones, and with EDGE's measured pitched scenes in
[FIDELITY](FIDELITY.md#pitched-roofs).

#### Over a row of roofs

On by default; `--no_profile_pe` turns it off. Where three or more roof edges lie in each other's
transition regions -- a street between two rows of roofs, or a dip between two higher roofs,
crossed near grazing -- the cascades over two, three and four of them each carry a share of the
field, and their sum does not settle as edges are added. There the rays over the row give way to
its two-dimensional field, from a parabolic equation over its cross-section. The row is what the
plan line from the source to the microphone crosses: two or more flat-roofed footprints, each
entered and left once through two of its sides, every crossed side within 1° of parallel to the
first, and either a street between at least one pair or a dip: a touching roof lower than both its
neighbors, a run of touching blocks with one top counting as one roof. In a dip as over a street
the cascade's collinear edges sit on each other's shadow boundaries at the roofs' plane, and only
the two-dimensional field carries the grazing wave over the rigid roofs; touching blocks that step
only up or down keep their cascades. The rays it stands for are those whose points
between the ends all lie on its roof edges, its roofs, its crossed walls or the floor, and that
reflect only in those roofs and walls: the direct and floor rays, the roofs' reflections, the
diffracted rays and chains over it, and the walls' rays in its streets.

The march costs as the row's size in wavelengths squared, so it is taken only so far: with $D$ the
row across, its first front face to its last back face in the plane, and $k$ the march's
wavenumber, the profile's weight falls from whole at $kD = 3000$ to nothing at $6000$, a smoothstep
in $\log k$, the rays it stands for taking the rest, and beyond it is not marched. That is 1-2 kHz
over a terrace of eight rows 160 m across, 5.5-11 kHz over one street 30 m across, and beyond any
band for a scale model's row.

In the plane normal to the edges, $u$ across the blocks from the source and $z$ up, the field
$p = \psi\,e^{iku}$ is marched on the wide-angle equation by Collins' split-step Padé method [53], in the
propagators of the parabolic equation (§9.1),

$$
\psi(u + \Delta u) = \Bigl[c_0 + \sum_j c_j\,(q - p_j)^{-1}\Bigr]\psi(u)
\approx e^{ik\Delta u\,(\sqrt{1 + q} - 1)}\,\psi(u),
\qquad q = \frac{\delta_z^2}{(k\,\Delta z)^2} + i\,a(z),
$$

$\delta_z^2$ the second difference, accurate for every mode within 50° of horizontal. Each roof and
each street is crossed in steps of 8, 4, 2, 1, ½, ¼ and ⅛ wavelengths, the longest as often as it
fits and each shorter at most once, and what is left, under an eighth, by one Crank–Nicolson step,
$(1 + \tfrac{1 - ik\Delta u}{4}q)\,\psi(u + \Delta u) = (1 + \tfrac{1 + ik\Delta u}{4}q)\,\psi(u)$,
so that every face is met exactly and the propagators are fitted once. The grid has twenty points a
wavelength in height, shortened by up to a tenth so that the roofs fall on nodes, with rigid ground
(a ghost node) at the roof or the street's floor beneath. The column holds what the line at the
march's end needs -- the roofs, the receiver, and where the straight line from the source to the
receiver crosses it -- and, at the start, the source's wave that comes down to that within the
march: up to where the source's ray to the top of it crosses the first front face. The source's own
height is not needed, only its wave's angles (what the cut moves is in
[FIDELITY](FIDELITY.md#a-point-source-among-buildings), "Over a row of roofs"). Above that the
physical domain reaches a margin $h$ further, and an absorbing layer as thick lies on it, $a$ rising
as the square of the depth into it, with

$$
h = \max\bigl(15\lambda,\ \sqrt{8\lambda L}\bigr),
$$

$L$ the march's length. A layer a fixed number of wavelengths thick reflects the waves that meet it
near grazing, whose vertical wavelength $\lambda/\sin\theta$ is far longer than $\lambda$; what has
to be absorbed is what would come back down to the roofs within the march, which leaves at
$\sin\theta \approx h/L$, so the layer must go as $\lambda L/h$, and reach and layer together as
the root. The march starts on the first block's front face with the incident wave above the roof,
dropping what would meet the face below it (Kirchhoff, as wherever the ground steps up), and stops
on a vertical line $\min(4\lambda, w/2)$ before the last block's back edge, $w$ that block's width.
From that line the field reaches the receiver through the back corner's own Green's function $G_W$,
the rigid right-angled wedge's by UTD -- its direct wave and face reflections where they reach $R$,
and its diffraction:

$$
p(R) = \int \Bigl(-G_W(Q, R)\,\frac{\partial p}{\partial u} + p\,\frac{\partial G_W}{\partial u}\Bigr)\,dz,
\qquad \frac{\partial p}{\partial u} = ik\,\frac{1 + 3q/4}{1 + q/4}\,\psi\,e^{iku},
$$

along the line from the roof to 30 wavelengths above the highest roof or end, tapered by a raised
cosine over its upper half. The free-space
kernel in its place misses the back corner. $\partial G_W/\partial u$ is a central difference,
one-sided where a shadow boundary passes between its points (the diffraction cancels a wave's step
there only to $O(1/k\rho)$), and a receiver within $10^{-9}$ rad of a boundary is moved off it for
both the wave's test and the coefficient, as `hard_wedge_field` does.

The source's floor image starts a second march on the same matrices, and the receiver's takes the
integral again, so the field comes in four parts: from the source or its image to the receiver or
its image. Each goes as $e^{ik l_t}$, $l_t$ its own path in the plane, the taut string over the
roofs' corners between those two points, and the point model carries each as a ray. A band's sum
then averages the parts' interference over each sub-band as it does the traced rays off the floor,
where one ray carrying the whole field would take that interference at the sub-band's middle. The
line source is normalized to a free field $e^{ikr}/\sqrt r$, and each part's ray takes it into
space as a shared face's does: the field at $k\sin\beta$, $\beta$ from the shortest ray over the
row, times $\sin\beta/\sqrt{l_t}$, its phase $e^{ik\sin\beta\,l_t}$ replaced by $e^{ikl}$ with
$l = \sqrt{l_t^2 + v^2}$, $v$ the ends' separation along the edges.

The march holds to about 40°. It starts from the end nearer grazing over its neighboring roof's
edge, so that the steeper end is the corner's, whose Green's function takes any direction; with the
ends' elevations within 5° of each other both ways round are taken and weighed, which keeps the
field reciprocal. The profile's rays are weighed in by

$$
w = S\Bigl(\frac{40^\circ - \min(e_s, e_m)}{15^\circ}\Bigr)\,
    S\Bigl(\frac{m/\ell_p - 0.1}{0.1}\Bigr)\,
    S\Bigl(\frac{\phi_s}{15^\circ}\Bigr)\,S\Bigl(\frac{\phi_m}{15^\circ}\Bigr)
$$

and the rays they stand for by $1 - w$: $S$ the smoothstep, $e$ each end's elevation over its
neighboring roof's edge, $m$ the least distance along a crossed wall from the plan line's crossing
to the wall's nearer end, the wall running on through touching flat-roofed buildings of the same
height whose sides carry its line on (a terrace's, not each house's),
$\ell_p$ the plan line's length from the source to the microphone, and
$\phi$ each end's angle off the vertical over its outer corner, 90° at or below that roof's height,
where it would come over the roof and the profile stop applying. A row of touching blocks that only
steps up or down keeps the cascades, which hold across a step, as do pitched roofs and a footprint
the line crosses more than once. Each part's bounces off the floor at the ends are a ray's, so a
floor of finite impedance takes them as it does any ray's, its spherical-wave coefficient at the
bounce's grazing angle over its unfolded leg, and a plate under a flush microphone its transfer by
the arrival. What it leaves out: the waves it cannot carry back, chiefly a street's reverberation
between its walls, whose rays go with those it stands for; and the roofs' and the streets'
absorption, the march's floors being rigid. The reverberation shapes the field at single
frequencies, the street a cavity with resonances a few hertz apart, but a band's level averages
them; how close the march comes to boundary-element solutions in a band, and why round trips across
each street are not taken, is in [FIDELITY](FIDELITY.md#a-point-source-among-buildings) ("Over a row
of roofs").

#### Turbulence scattering into the shadows

`--scattering` $\gamma_T$ with `--buildings`; off by default. Still air leaves a shielded microphone
the diffracted rays alone; turbulence scatters energy into the shadow, most at high frequency. The
scattered level relative to free field is the engineering model of Forssén et al. [54], in its form
without a canyon,

$$
L_s = b_1 + b_2 \lg\frac{h}{10\ \mathrm m} + b_3 \lg\left(\frac{h^2}{d_S d_R} + 0.0012\right)
  + \frac{10}{3} \lg\frac{f}{1\ \mathrm{kHz}},
$$

with velocity turbulence's coefficients $b_1 = -52.8 + 10\lg C_v^2$, $b_2 = 11.3$, $b_3 = -17.1$
($C_v^2$ in m$^{4/3}$ s$^{-2}$). $h$ is a thin screen's height above the source–receiver line and
$d_S$, $d_R$ the distances along it to its foot; the screen is the roof top that stands farthest
above the line where the line's plan crosses a footprint's side. The fit doubles the energy by the
ground at both ends; NICEOPS takes $((1 + R)/2)^2$ of that for a floor reflecting $R$, multiplies by
the direct path's free-field energy, read from the sphere along the straight line as a ray's is,
and absorbs it along that line. The sum with the rays is held to open ground's, the free field and
the floor's reflection in energy. NICEOPS's strength is HARMONOISE's $\gamma_T$ (§5.3): through a
shadow's small scattering angles the cross section goes as
$C_v^2/c_0^2 \cos^2(\theta/2) + 0.14\,C_T^2/T_0^2$, which per unit $\gamma_T$ is 3/22 for velocity
turbulence and 0.14 for temperature, so $\gamma_T$ is taken as velocity turbulence of
$C_v^2 = (3/22)\,c_0^2\gamma_T$, within 0.1 dB of either reading. The paper's temperature
coefficients are not used. Left out: its canyon correction, whose street widths and heights a
district does not carry, and turbulence's decorrelation of the rays themselves.

#### In a run (`niceops --buildings`)

**Each microphone's floor.** In a run, a microphone's floor is the plane the buildings stand on for
it: the district's own, $z = 0$, where its observer stands there or on a surface of the district;
otherwise the observer's own $z$, as open ground and the urban tables take an observer's ground.
The microphones of each floor are evaluated together, the source and they lowered by its height.

**The sphere as the source.** In a run the source is the rotor's sphere, and each ray's amplitude in
band $b$ is multiplied by the sphere's along the direction $\hat d$ the ray leaves the source,

$$
A_b(\hat d) = 10^{(L_b(\hat d) + 20\lg r_s)/20}\,\min(1, \ell/r_s)\,e^{a_b \min(\ell, r_s)},
$$

$L_b(\hat d)$ the sphere's level at its radius $r_s$, $\ell$ the ray's length and $a_b$ the air's
attenuation of amplitude per meter, so each ray spreads from the sphere and is absorbed beyond it,
as the straight path is (§4.2). $\hat d$ is $-\nabla_S \ell$, the ray's length being stationary in
every point between its ends. The microphone is the observer's point raised by its height column,
as in a run without a ground model, and with one (a floor of finite impedance) as in the
open-ground run. With no buildings and a floor
that absorbs everything, the one ray left is the straight path and the level is the run's without
a ground model.

**Along a track** the rays are not evaluated at every state. Per microphone, band $b$'s transfer at
state $s$ is its level less the direct ray's in free field,

$$
T_b(s) = L_b(s) - D_b(s),\qquad
D_b = L_b(\hat d_0) + 20\lg r_s + 20\lg\min(1, r/r_s) - 20\lg r - 20\lg(e)\,a_b\,(r - \min(r, r_s)),
$$

$\hat d_0$ and $r$ the straight path's direction and length. The rays are evaluated at every 32nd
state and the last. A stretch $[s_a, s_b]$ between evaluated states is accepted where, at its middle
$s_m$,
$\hat L_b(s_m) = D_b(s_m) + T_b(s_a) + \frac{s_m - s_a}{s_b - s_a}\bigl(T_b(s_b) - T_b(s_a)\bigr)$
gives an A-weighted level within $\tau$ (`--state_tolerance`, 0.02 dB by default) of the evaluated
one, and every band within 30 dB of its loudest A-weighted band within $15\tau$, of the bands above
the floor below; otherwise each half is a stretch. A middle with no band above the floor -- no ray,
or every band at it -- is matched by an estimate with none, and the stretch is accepted on that
alone. The states inside accepted stretches take $\hat L_b$. A band's transfer is not known where it
lies more than 120 dB under the state's loudest $D_b$, or where its rays' sum is at the band level's
floor of $-300$ dB; it is silent where no ray arrives. Between a known and an unknown end the known
one stands; with neither known, the nearest band known at both ends lends its transfer; a state
where $D_b$ puts such a band within 30 dB of the loudest is evaluated outright. Between a known and
a silent end the transfer goes in energy. The phase interval's ends go linearly as offsets from the
level. With $\tau = 0$ every state is evaluated.

**How rays leaving the source apart add.** The spheres carry band levels, not phases, so what two
rays share is a model of the source's coherency between their launch directions $\hat d_i$,
$\hat d_j$. Rays that leave together are one emission and must stay coherent, or the field jumps at
every shadow and reflection boundary, where a diffracted ray makes up for the ray it replaces, and
a flush microphone's pressure does not double. In sub-band $p$ of band $b$ (wavenumber $k_p$ at its
middle, half width $h_p$) the energy is

$$
E_p = \sum_i |A_i|^2 + \sum_{i<j} 2\,\bar g_{ij}\,\mathrm{Re}\!\left(A_i A_j^* e^{ik_p \Delta_{ij}}\right)
\mathrm{sinc}(h_p \Delta_{ij}),
$$

$A_i$ ray $i$'s amplitude without its path phase, $\Delta_{ij}$ the pair's path difference, and
$\theta_{ij} = (180/\pi)\,\lvert\hat d_i - \hat d_j\rvert$ the separation as a chord in degrees
(within a few hundredths of a degree of the angle while $\bar g$ is not negligible).

By default nothing is assumed of the source (`cone`): with $\theta_c$ = `--coherence_angle`
(1°),

$$
\bar g_{ij} = \begin{cases} 1, & \theta_{ij} \le \tfrac34\theta_c \\
\cos^2\!\left(\dfrac{\pi}{2}\,\dfrac{\theta_{ij} - \tfrac34\theta_c}{\tfrac12\theta_c}\right), & \tfrac34\theta_c < \theta_{ij} < \tfrac54\theta_c \\
0, & \theta_{ij} \ge \tfrac54\theta_c, \end{cases}
$$

the same in every band, and $\Delta_{ij} = L_i - L_j$. Measured on rotorcraft, nothing simple adds
A-weighted levels better than the energy sum
([FIDELITY](FIDELITY.md#coherence-between-emission-directions)); the cone keeps the one emission
together. It is a device rather than a source's coherence: no source has a coherency flat to an
angle and gone soon after, so it is not a positive-definite kernel. Three rays at 0, 0.9° and 1.8°,
each coherent with the next and the first not with the last, give a coherency matrix with an
eigenvalue of −0.12, and where such rays cancel the sum can fall below zero. $E_p$ is then taken as
zero ([FIDELITY](FIDELITY.md#coherence-between-emission-directions) has how often, and what it
costs).

Where a database records its vehicle's coherence (MANUAL, Source coherence), or under
`--ray_coherence measured`, the mean is the measured decay

$$
\bar g_{ij} = \exp\!\left[-\left(\frac{f_b\,\theta_{ij}}{\theta_0}\right)^{p_0}\right],
$$

$f_b$ the band's center, with a pair whose $\bar g$ is below $e^{-14}$ left out: a positive-definite
kernel in the chord for $p_0 \le 2$. Where the database
gives the main rotor's blades $B$ and sense $s$ ($+1$ counterclockwise seen from above, $-1$
clockwise), $\Delta_{ij}$ also carries, in bands up to $f_{\mathrm{rot}}$, the delay a pattern
turning rigidly with the rotor puts between the two directions: it reaches azimuth
$\psi + \delta\psi$ about the shaft $\delta\psi/\Omega$ later, so

$$
\Delta_{ij} = L_i - L_j + \frac{c\,s}{\Omega}\,\mathrm{wrap}(\psi_i - \psi_j),
$$

$\psi$ the launch's azimuth about the tip-path plane's normal from the nose, $\Omega$ the rotor's
rate (the database's `rotor_rpm`, else the vehicle file's tip speed over radius), and wrap to
$(-\pi, \pi]$. At a blade-passage harmonic $mB\Omega/2\pi$ that is the spinning mode's phase
$mB\,\delta\psi$. The delay holds to $f_{\mathrm{rot}} = 4.5\,B\Omega/2\pi$ and not beyond, where
the field is not a pattern turning rigidly with the blades. With the delay $\theta_0 = 850$ Hz deg
and $p_0 = 1.6$; without it $\theta_0 = 475$ Hz deg and $p_0 = 2.3$, since the unremoved rotation
reads as a faster decay; the database's own fits replace these. Under `--ray_coherence coherent`
$\bar g = 1$; under `energy` no pair adds.

**The phase interval.** About its mean $\bar g_{ij}$, the cone's or the measured model's, a pair's
coherency spreads by

$$
\sigma_{ij}^2 = \max\!\left(\gamma_{ij}^2 - \bar g_{ij}^2,\; 0\right),
\qquad
\gamma_{ij}^2 = T_b + (1 - T_b)\exp\!\left[-\left(\frac{f_b\,\theta_{ij}}{\theta_s}\right)^{p_s}\right],
$$

$\gamma^2$ the coherence, which tends to the band's coherence between distant directions $T_b$ (its
tonal fraction; by default $1/(1 + (f_b/58\,\mathrm{Hz})^{1.67})$), with $\theta_s = 2120$ Hz deg and
$p_s = 1$ by default. A database's record supplies $T_b$, $\theta_s$ and $p_s$ where it gives them,
under the cone as under the measured model: they measure the coherence the interval is about,
whichever mean the sum takes. Rays whose $\bar g \ge 0.99$, by single linkage, deviate together, so each pair of such
groups $G$, $H$ contributes one term to the band energy's variance:

$$
\mathrm{Var}\,E_b = \sum_{G<H} \tfrac12 \Bigl\lvert \sum_p w_p \sum_{i\in G,\, j\in H} 2\,\sigma_{ij}\,
A_i A_j^* e^{ik_p \Delta_{ij}} \mathrm{sinc}(h_p \Delta_{ij}) \Bigr\rvert^2,
\qquad w_p = \frac{g_{2,p} - g_{1,p}}{f_2 - f_1},
$$

the sub-bands sharing the band's deviation, and the bands independent. The A-weighted energy then
has mean $\mu = \sum_b G_b E_b$ and variance $\sigma^2 = \sum_b G_b^2\,\mathrm{Var}\,E_b$, and the
interval's ends are the quantiles of the gamma distribution with shape $k = \mu^2/\sigma^2$ and
scale $\sigma^2/\mu$; past $k = 10^4$ by Wilson and Hilferty's
$\mu\,\bigl(1 - 1/9k + z_q/3\sqrt k\bigr)^3$, $z_q$ the normal quantile, which is the gamma's to
$4\times10^{-7}$ dB there. `--phase_interval` takes the SEL of the history whose every state sits at the same
end: one vehicle's phases do not change from state to state.

### 6.6 The canyon's wave solution

Below a few hundred hertz a street is a few wavelengths wide and rays stop describing it.
`src/canyon_wave` solves the canyon of §6.5 with flush roofs ($H_A = H_B = H$) by the linear
acoustic equations in its cross-section,

$$
\frac{\partial p}{\partial t} = -\rho c^2\,\nabla\cdot\mathbf{v} + \rho c^2\,q(t)\,\delta(\mathbf{r} - \mathbf{r}_m),
\qquad \rho\,\frac{\partial \mathbf{v}}{\partial t} = -\nabla p,
$$

on a staggered grid (pressure at cell centers, each velocity component on the faces normal to it)
with a split-field PML of quadratic profile on the sides and top, by reciprocity: the line source
$q$ stands at the microphone $\mathbf{r}_m$ and radiates a pulse, $q \propto (t - t_0)\,e^{-(t-t_0)^2/2\tau^2}$,
which has no mean. Roofs and floor are rigid; each wall is rigid or locally reacting with a real
impedance $Z = \zeta\rho c$, $\zeta = (1 + \sqrt{1-\alpha})/(1 - \sqrt{1-\alpha})$ for a
normal-incidence absorption $\alpha$, imposed over the half cell between the wall and the cell
center with the wall's pressure averaged over the step:

$$
v^{n+1/2}\left(\frac{\rho}{\Delta t} + \frac{Z}{h}\right) = v^{n-1/2}\left(\frac{\rho}{\Delta t} - \frac{Z}{h}\right) \mp \frac{2}{h}\,p_\mathrm{cell},
$$

which is stable for any $Z \ge 0$. A rigid canyon rings for seconds in its cross modes, at
$n c / 2W$, which leak out of the opening only weakly; real facades damp them.

**The far field from the opening.** With $V(y', \omega)$ and $Q(\omega)$ the time transforms of the
vertical velocity across the opening and of the source ($P(\omega) = \int p\,e^{i\omega t}\,dt$),
the Neumann Green's function of the half-space $z > H$ gives, because $\partial p/\partial z$
vanishes on the rigid roofs,

$$
p(\mathbf{r}) = \frac{i}{2}\int_0^W H_0^{(1)}(k|\mathbf{r} - \mathbf{r}'|)\left(-\frac{\partial p}{\partial z'}\right)dy'
$$

exactly, and in the far field toward the angle $\phi$ from the $+y$ axis, relative to the line
source's own free field $\tfrac{i}{4}H_0^{(1)}$,

$$
G(\omega, \phi) = 4\left|\sum_{y'} h\,\frac{V(y', \omega)}{Q(\omega)}\,e^{-iky'\cos\phi}\right|^2,
\qquad G_\mathrm{open} = 4\cos^2(k z_m \sin\phi),
$$

the second for the microphone $z_m$ over flat rigid ground. A band's table entry is
$\sum G / \sum G_\mathrm{open}$ over the frequencies of the band.

**Oblique incidence.** A plane wave with a component $u_a$ along the street varies as
$e^{iku_a x}$ there, so in the cross-section it obeys the two-dimensional Helmholtz equation at
$k_\perp = k|\mathbf{u}_\perp|$, $|\mathbf{u}_\perp| = \sqrt{u_c^2 + u_z^2}$, arriving from
$\phi = \mathrm{atan2}(u_z, u_c)$; rigid walls do not mix the two, and open ground's
$\cos^2(k z_m u_z)$ is the same either way. A three-dimensional band $[f_1, f_2]$ toward
$(u_c, u_a, u_z)$ is therefore the two-dimensional band $[f_1, f_2]\,|\mathbf{u}_\perp|$ toward $\phi$, and one
run covers every direction. A reduced band below a floor frequency (5 Hz) is taken as open ground.
For an impedance wall the reduction is approximate, the admittance's $k$ being the full one.

**The blend.** `niceops_urban_table --wave_below` takes the wave table in the bands centered at or
below the crossover and fades into the geometric one over the next bands in energy,
$T = w\,T_\mathrm{wave} + (1 - w)\,T_\mathrm{geometric}$, $w$ falling in equal steps. The wave
solution already holds the first-order reflections, so each facade's $\rho_{k,b}$ is scaled by
$1 - w$ and the run's explicit reflections fade out as the wave table fades in.

## 7. The stratified, moving atmosphere

An `--atmosphere` profile gives temperature, relative humidity and optionally pressure and wind
against height. Values are linear in height between levels, pressure is log-linear, and the
lowest level is held below the profile. Sound in moving air is treated in the
effective-sound-speed approximation [31, 55]:

$$
c_\mathrm{eff}(z) = c\left(T(z)\right) + \hat{\mathbf{h}} \cdot \mathbf{v}_w(z),
$$

with $\hat{\mathbf{h}}$ the horizontal propagation direction and $\mathbf{v}_w$ the horizontal
wind. The approximation overstates the wind's effect on steep paths by a factor
$1/\cos(\text{elevation})$, which matters little because steep paths refract little.

**A profile from one surface wind** (`--wind`). The wind follows the neutral logarithmic law
[56] through the observation $u_\mathrm{ref}$ at height $z_\mathrm{ref}$,

$$
u(z) = u_\mathrm{ref}\,\frac{\ln(z/z_0)}{\ln(z_\mathrm{ref}/z_0)}, \qquad z_0 < z \le \delta,
$$

held constant above the surface-layer depth $\delta$ (`--surface_layer_depth`, default 200 m)
and zero at or below $z_0$. Its direction is the same at every height. The log law describes
only the neutral surface layer, about a tenth of a boundary layer one to two kilometers deep.
Above it the wind turns and grows slowly toward the geostrophic wind, which a single surface
observation says nothing about, so the profile holds the surface layer's top value rather than
extrapolate the law or model the turning. The roughness length $z_0$ (`--roughness_length`)
defaults to 0.03 m, the Davenport–Wieringa class "open flat terrain" [57, 58]. The anemometer
height $z_\mathrm{ref}$ defaults to the standard 10 m.

As run, the law is sampled at levels. The ground, $z = 0$, is calm. The first level above it is
at $\min(10 z_0, z_\mathrm{ref})$, and from there levels are spaced geometrically,
`--profile_levels` (default 16) per decade, to a top at the larger of $\delta$ and 5% above the
highest state or microphone; $z_\mathrm{ref}$, $\delta$ and the top are levels themselves. The
profile is linear between levels and from zero at the ground to the first level, so no level
above the ground is calm.

The temperature lapse is dry adiabatic (−0.0098 K/m), which makes the layer neutral. Water
vapor holds its surface molar concentration, so the relative humidity follows the cooling air,
capped at 100%. Pressure is hydrostatic (§4.3). The surface temperature, humidity and pressure
are the run's own: the vehicle file's, or `--temperature`, `--humidity` and `--pressure`.

**Stability classes** (`--stability`, unvalidated). Each class replaces the log law with a power
law $u = u_\mathrm{ref}(z/z_\mathrm{ref})^m$, held above $\delta$ as the log law is, and the lapse
with a class temperature gradient. The class gradient holds up to $\delta$, and every class
lapses dry-adiabatically above it. The exponents are the Klug–Manier classes of TA Luft [59],
and the gradients are mid-range values of the $\Delta T$ classes of U.S. NRC Regulatory
Guide 1.23 [60] (class A, which has no lower bound, takes −2.0 K/100 m):

| Class (TA Luft) | Pasquill | Character | $m$ | $dT/dz$ below $\delta$ |
| --- | --- | --- | --- | --- |
| I | F | very stable | 0.42 | +2.75 K/100 m |
| II | E | stable | 0.37 | +0.5 K/100 m |
| III/1 | D | neutral to stable | 0.28 | −1.0 K/100 m |
| III/2 | C | neutral to unstable | 0.22 | −1.6 K/100 m |
| IV | B | unstable | 0.20 | −1.8 K/100 m |
| V | A | very unstable | 0.09 | −2.0 K/100 m |

How the scheme scores is in [FIDELITY](FIDELITY.md#wind-profile-and-stability).

**A profile from measured columns** (`niceops_build_atmosphere build`). Each variable is taken
from its own measurements: temperature and relative humidity linear in height, the wind linear
in its east and north components, and pressure linear in $\ln p$, as the run interpolates them.
The ground level, $z = 0$, takes a surface station's value where one is given, otherwise the
measurements interpolated to $z = 0$ (levels below the ground serve only for that), otherwise
the lowest measurement held. The wind there is calm. Below the lowest wind level
$z_g$, with wind $\mathbf{w}_g$, the wind follows the law above through that level:

$$
\mathbf{w}(z) = \mathbf{w}_g\,\frac{\ln(z/z_0)}{\ln(z_g/z_0)}, \qquad z_0 < z < z_g,
$$

with $z_0$ given, never defaulted, and the fill's levels starting at $\min(10 z_0, z_g)$. A
measurement at or below $z_0$ enters the interpolation but is not a level, so no level above the
ground is calm. The alternatives hold
$\mathbf{w}_g$ down to the first level, or take the wind linearly from zero at the ground to
$\mathbf{w}_g$. Above each variable's highest measurement its value is held, or the temperature
lapses dry-adiabatically. Optionally the relative humidity above its highest measurement keeps
the molar concentration of water vapor there, as `--wind` keeps the surface's. Pressure outside
its measurements, or from a surface pressure alone, is hydrostatic (§4.3). With a single surface
observation and the `--wind` choices (the law continued to $\delta$, the lapse, the held
concentration), the profile is the `--wind` profile.

**A site roughness length from wind profiles** (`niceops_build_atmosphere fit_z0`). Over runs
$j$ and gates $z_i$ between two heights (46–197 ft by default), with speeds $U_{ij}$, the model
is the log law with one roughness length for the site and a slope per run [56, 61]:

$$
U_{ij} = A_j\,(\ln z_i - \ell), \qquad \ell = \ln z_0, \quad A_j = u_{*j}/\kappa .
$$

For a given $\ell$ each $A_j = \sum_i U_{ij} x_i / \sum_i x_i^2$ with $x_i = \ln z_i - \ell$, so
the least-squares fit is a search in $\ell$ alone, over $z_0$ from $10^{-4}$ to 3 m. Its minimum
is where $dS/d\ell = 2\sum_j A_j \sum_i (U_{ij} - A_j x_i)$ vanishes. A run enters only if it is
near neutral, by the bulk Richardson number between the lowest and highest gate [56],

$$
\mathrm{Ri}_b = \frac{g}{\bar\theta}\,\frac{\Delta\theta/\Delta z}{(\Delta U/\Delta z)^2},
\qquad \theta = T + 0.0098\,z,
$$

with $|\mathrm{Ri}_b| \le 0.05$, at least 3 m/s at the highest gate, and at most 20° of turning
across the gates (the law has none). The interval is the 2.5 and 97.5 percentiles of the fit
repeated over runs drawn with replacement [62]. The fit is ill-conditioned: with gates at 46 and
197 ft and $z_0$ near 0.03 m, a 1% error in the ratio of their speeds moves $z_0$ by a factor of
about 1.4, so runs are pooled and the interval is reported with $z_0$.

## 8. Refraction

### 8.1 Linear sound-speed profile: circular rays

`--refraction linear` fits each source–observer pair's $c_\mathrm{eff}(z)$ over the pair's
height span (at least 10 m) with a straight line $c(z) = c_0 + a z$ by least squares. This is the
equivalent-linear approach of HARMONOISE and Nord2000 [63, 64]. The rays are
then arcs of circles of radius $\mathcal{L} = c_0/\lvert a\rvert$ centered at height
$-c_0/a$. For the direct ray, with $\kappa(z) = z(2\mathcal{L} + \sigma z)$ and
$\sigma = \mathrm{sign}\,a$, the arc's center lies a horizontal distance
$x_c = [r^2 + \sigma(\kappa_r - \kappa_s)]/(2r)$ from the source. The ray-tube spreading range
is

$$
R_\mathrm{eq}^2 = r \left\lvert \frac{\partial r}{\partial \theta_s} \right\rvert \frac{\sin\lvert\theta_r\rvert}{\cos\theta_s}
 \;\;\Rightarrow\;\; R_\mathrm{eq} = \frac{r}{\cos\theta_s}\ \text{on a circle},
$$

and the travel time is
$t = \mathrm{artanh}\left(r\rho_c/(h_c^2 + x_c r)\right)/\lvert a\rvert$, with
$h_c = \mathcal{L} + \sigma z_s$ and $\rho_c = \sqrt{x_c^2 + h_c^2}$.
The level is read from the sphere at the ray's launch direction, and absorbed over the arc
length (§4.3). The reflected ray is found by iteration on its launch angle, and a point
receiver's ground model is evaluated at the equivalent straight geometry with the ray's grazing
angle $\psi$ and path length; a plate microphone takes the direct ray's arrival angle. Compass
wind directions are turned into the frame by `--frame_bearing` (§3; without it, 90°, $+x$
east). In uniform air the rays are the straight lines of §4.

**Shadow zone.** In an upward-refracting atmosphere ($a < 0$) no ray reaches beyond

$$
r_b = t(z_s) + t(z_r), \qquad t(z) = \sqrt{z(2\mathcal{L} - z)} \approx \sqrt{2\mathcal{L} z}.
$$

Beyond it, sound arrives as a creeping wave diffracted along the ground. The level starts from
the limiting ray's: its spreading range is continued in proportion to range,
$R_\mathrm{eq} = r\mathcal{L}/h_c$ ($h_c = \mathcal{L} - z_s$), and its travel time is
continued at $c_0$. Past $r_b$ the level decays at the rate of the first creeping mode
[47, §9-5; 65]. Over rigid ground, with $\tau_1 = 1.01879$ the first zero of
$\mathrm{Ai}'(-x)$:

$$
\alpha_\mathrm{sh} = \frac{20}{\ln 10}\,\tau_1 \sin 60^\circ\, \frac{(\pi f)^{1/3} \lvert a\rvert^{2/3}}{c_0}\ \ \mathrm{dB/m}.
$$

Over an impedance ground, the root $b_1$ of $\mathrm{Ai}'(b) + q\,\mathrm{Ai}(b) = 0$, with
$q = -i s\, e^{4\pi i/3} \beta$ and $s = (\pi f/\lvert a\rvert)^{1/3}$, replaces it:
$\alpha_\mathrm{sh} = 8.686\, \mathrm{Im}(b_1 e^{-2\pi i/3})\, \pi f/(c_0 s^2)$. Bands whose
admittance admits a surface wave ($\arg\beta < -60°$) cannot follow that root and take the
rigid-ground rate. Real ground is not always the deeper shadow. To first order the impedance
rate is up to 12% below the rigid one at low frequency and weak gradients, and up to 2.3 times
it once the ground is soft on the wave's scale: at 1 kHz in the benchmark's case 3 (§9.2, $c$
falling 0.1 /s) it is 146 dB/km against rigid ground's 70. The loss
$\min(\alpha_\mathrm{sh}(r - r_b), L_\mathrm{floor})$, with `--shadow_floor` $L_\mathrm{floor}$
(default 20 dB), is subtracted. The floor stands for the
energy turbulence scatters into the shadow.

**The shadow transition.** The ray picture is wrong near the boundary, where the field
diffracts smoothly from lit to shadow. Its ground term, taken at the grazing ray's straight
equivalent geometry, sinks toward the grazing ground wave over soft ground and doubles over
rigid ground, where the exact field does neither, and near the ground the equivalent-linear
method can depart from a PE by up to 10 dB [66]. When a ground model is on, NICEOPS replaces
the ray model there by a tabulated field.

For each band, and each microphone height, it tabulates $V(\xi, s)$: the level of the
residue-series field of a profile with $k^2$ linear in height over the impedance plane (§9.2),
relative to the ray's spreading alone. Its arguments are the Fock-scaled distance past the
boundary $\xi = (r - r_b)/F$, with the diffraction length $F = 2s^2/k_0$, and
$s = k_0 \ell$, $\ell = (c_0/(2\lvert a\rvert k_0^2))^{1/3}$. Relative to the ray's spreading it
hardly depends on the source's height, which is Fock's result [65], so one table serves every
path. The table is built with the source at $\min(20, 0.1 s^2)\,\ell$, over
$-2 \le \xi \le 6$ in steps of 0.1 and $5 \le s \le 3000$ at 8 nodes per decade. $V$ is capped at
$20\lg 2$, the most two coherent rays give, held at $V(0) - L_\mathrm{floor}$ deep in the
shadow, and extrapolated at its last slope past $\xi = 6$.

The level is the ray model's, ground term included, up to $\xi = -2$, and the ray's spreading
plus $V$ from $\xi = -1$ on, where $V$ replaces both the ground term and the creeping-wave
loss. Between them the two are blended linearly in $\xi$. A cramped band, one whose boundary
lies within two diffraction lengths of the source ($r_b < 2F$, which is
$\sqrt{y_s} + \sqrt{y_r} < 2$ in Airy lengths, $y = z/\ell$), leaves the table no lit zone to hand
over from, and its source is too low for Fock's collapse. Where the path sees one gradient, it
takes the residue series of §9.2 at the source's own height, on both sides of its boundary,
tabulated per band over $\xi$ (every 0.2), $s$ and $\sqrt{y_s}$ ($0$ to $2$ every 0.4). Otherwise,
and near the source, where the series is not used, it keeps the ray model up to its boundary and
blends to $V$ over $0 \le \xi \le 1$. A path sees one gradient as far as the layered boundary $r_s$
and the linear fit's $r_l$ (below) agree: with $q = \max(r_l/r_s, r_s/r_l)$, the series' share is
$(1.2 - q)/0.1$ held to 0–1, of the loss in dB and of the ground term's weight. It is 1 under
`--refraction linear` and 0 where the fit casts no shadow.
Bands with $s < 5$ keep the ray model and the creeping-wave loss. A flush plate microphone takes
the field for a receiver at the plate's top, plus a tabulated offset $K$(band, azimuth): the
plate's level over smooth bare ground in still air near grazing (computed at 2° elevation, where
it barely depends on elevation), every 10° of azimuth and interpolated linearly to the pair's own. Without a
ground model there is no transition, and the creeping-wave loss above applies.

**Each band's boundary.** Through layers (§8.2) a pair has two boundaries, the layered rays'
$r_s$ and the linear fit's $r_l$. A wave resolves the thin fast layer near the ground that sets
$r_s$ only once its diffraction length is short against the gap between them, so each band takes

$$
r_b = r_s + w\,(r_l - r_s), \qquad w = \frac{x}{x + C}, \qquad x = \frac{F_l}{r_l - r_s},
$$

with $F_l$ the band's diffraction length at the fit's curvature, $C = 0.363$ for a raised
receiver and $C = 0.75$ for a flush one (below 5 cm, or a plate). Where the fit casts no shadow
($r_l$ infinite, as over a strong inversion), $r_b = m\,(f/1\ \mathrm{kHz})^{-0.08}\, r_s$, with
$m = 1.60$ flush and $1.90$ otherwise. The band is then treated as a linear profile whose
boundary is $r_b$, gradient $\lvert a\rvert = c_0(\sqrt{2z_s} + \sqrt{2z_r})^2/r_b^2$, for
$s$, $\xi$ and the creeping-wave rate. With $r_s = r_l$, a linear profile, it is the one
boundary. The law and its constants are a fit to the parabolic equation particular to NICEOPS;
the calibration is in [FIDELITY](FIDELITY.md#shadow-transition-calibration).

**Turbulent scattering** (`--scattering`, off by default). Turbulence scatters energy into the
shadow. With `--scattering` $\gamma_T$, the scattered level

$$
S = \min\!\left(0,\ a_0 + 10\lg\gamma_T + b_0 \lg\frac{f}{1\ \mathrm{kHz}} +
  c_0' \lg\frac{R}{100\ \mathrm{m}} + d_0 \lg\frac{z_s}{100\ \mathrm{m}}\right)
$$

relative to free field, with $R$ the slant range, is added in energy to the coherent field $V$,
and replaces the `--shadow_floor` hold. $R$ is clamped to [100, 10 000] m and $z_s$ to
[10, 300] m, and the energy sum is capped at the table's maximum. A plate adds $K$ to $S$ as it
does to $V$. The coefficients are NICEOPS's own regression on parabolic-equation runs with
von Kármán phase screens (§9.1) through measured upwind profiles, not a published formula. The
flush coefficients, $(a_0, b_0, c_0', d_0) = (39.18, -1.55, 2.10, 5.30)$, apply below 5 cm or
on a plate, and $(36.67, 5.61, 5.13, 5.30)$, fitted for a receiver 1.2 m up, to every other
receiver. Scattering acts through the shadow transition, so it needs a ground model. How
strong a $\gamma_T$ the measurements support is in
[FIDELITY](FIDELITY.md#turbulent-scattering-strength).

### 8.2 Stratified profile: ray tracing through layers

`--refraction stratified` traces rays through $c_\mathrm{eff}(z)$, taken as piecewise linear
between the profile's levels and constant below the lowest and above the highest. Snell's law
fixes the ray parameter $p = \cos\theta/c$. Across a layer of gradient $g$ from $c_0$ to $c_1$,
with $q = \sqrt{1 - p^2c^2}$, the ray advances

$$
\Delta x = \frac{p\,(c_0 + c_1)\,\Delta z}{q_0 + q_1}, \qquad
\Delta t = \frac{1}{g} \ln\frac{c_1 (1 + q_0)}{c_0 (1 + q_1)} .
$$

The layered solve applies when the source is above the receiver ($z_s > z_r$) and the
horizontal distance is at least 1 mm; otherwise the pair takes the linear model's ray.

**Eigenrays.** The eigenrays are the roots of $X(p) = r$ over four direct families: launched up
or down, arriving on the first crossing of $z_r$, or on the second after dipping below $z_r$ and
turning back up without touching the ground. The primary arrival is the downward family's
root, found from the linear model's answer, and each root is solved by the Illinois variant of
regula falsi. Range need not be monotonic in $p$ along a family, so the other families are
sampled in launch angle, 32 times plus 8 for each bounce the path can hold (at most 512), and
every crossing of $r$ is solved for. The reflected eigenray has its own two families (launched
down or up). Rays launched up reach the receiver from aloft only if the air aloft outruns all
the air between source and receiver, and only past their skip distance; short of it the
ground-grazing boundary stands.

The spreading of each arrival comes from the ray tube,
$R_\mathrm{eq}^2 = r\lvert dX/d\theta_s\rvert\sin\lvert\theta_r\rvert/\cos\theta_s$, held for each ray within
10 dB of spherical spreading's over the chord, either way: at a caustic the tube closes, and where
the gradient jumps between two layers it opens without limit, neither of which the wave follows. In
the shadow the limiting ray's tube is carried out in
proportion to range and its travel time continued at $c(0)$, as in §8.1. Where the limiting ray
turns at the ground, the shadow is §8.1's, with its transition. The fastest air below the source
counts as at the ground also when it is a level so close over it that the limiting ray gathers
under one radian of vertical phase, $k\int\sin\theta\,dz < 1$, between the two at 1 kHz. Where it
turns at faster air further up, the ground term keeps the limiting ray's own grazing angle,
$\cos\psi = c(0)/c_\mathrm{max}$, and the shadow takes the creeping-wave loss alone.

**Ducts.** When the air above the source outruns all of the air below it, a ray that reaches
the ground turns aloft and comes back down. Rays that bounce $m$ times arrive at
$X_m = X_0 + m L_\mathrm{hop}$, with $L_\mathrm{hop}$ one hop from the ground to the turning
height and back, and are found from the same samples. Each intermediate bounce costs the
plane-wave loss $-10\lg\lvert R_p(\psi)\rvert^2$, and the last bounce takes the ground model.
Past the reach of every direct ray, the strongest bounced arrival becomes the primary. Every
solved arrival is kept, each through its own launch direction on the sphere and its own ray
tube, and they are summed **incoherently**, $L = 10\lg\sum_i 10^{L_i/10}$.

**The resolution limit.** A ray whose invariant is $1/c_\mathrm{max}$, with $c_\mathrm{max}$ the
fastest air on the path, runs horizontally where the air is that fast. In flat or nearly flat
air (a calm floor at the ground, for instance) ray theory then sends it, and the shadow
boundary with it, out without limit. A wave confined to a height $h$ diffracts out of it within
about $k h^2$. So the limiting ray's turning region is taken as the heights within one radian of
vertical phase of the fastest air, $k\int\sin\theta\,dz = 1$, and the ray's horizontal travel
across that region, of height $h$, is capped at $1.5\,k h^2$, with $k$ at the run's highest band.
In a linear gradient ray theory travels $\tfrac43 k h^2$ there, so the cap never binds on a
resolved turning. The cap is not applied where the fastest air is the source's own and there is
faster air above it (downward refraction). The phase is integrated beyond the path's ends,
through the profile, when the path ends before the radian is gathered.

**The hand-over and the shadow.** When a shadow transition serves the receiver (a ground model
is on) and the linear fit's boundary $r_l$ lies beyond the layered boundary $r_s$, the pair takes
the linear fit's ray from $0.9\,r_s$ onward, lit or in the fit's shadow, carrying both
boundaries for §8.1's per-band boundary. Near its boundary the layered ray focuses into a
caustic the wave does not show. Without a transition there is no hand-over, and the layered
shadow ray takes the creeping-wave loss at the fit's gradient. A boundary set by faster air
aloft is withdrawn where a ray from aloft or along a duct does arrive.

**Wave corrections.** By default a caustic's focusing gain is capped at 10 dB. Two opt-in Airy
corrections [47, §9-4] exist. `--tunneling` adds rays that turn back at a height $z_t$ just above
the receiver, which the wave reaches as the evanescent tail $\mathrm{Ai}^2(x)$,
$x = (\tfrac32\omega I)^{2/3}$, $I = \int_{z_r}^{z_t}\sqrt{p^2 - 1/c^2}\,dz$; near the family's
caustic the pair of rays is replaced by the caustic's band-averaged Airy field. `--skip_fill` adds
a caustic's tail on the dark side of an interior extremum of a family's range,
$I = C\,\mathrm{Ai}^2\!\left(\omega^{2/3} d\,(2/X'')^{1/3}\right)$, with $d$ the distance short of
the caustic and $C$ matched to the two rays' energy on the lit side. Each is averaged over 7
sub-frequencies of the third octave and normalized to the ray tube at the 10 kHz reference
frequency, so it is never a gain over the tube. Both arguments go as $\omega^{2/3}$, so a
band's mean of $\mathrm{Ai}^2$ depends only on the argument $x$ at its center, the sub-frequencies'
being $x\,2^{(k-3)/27}$, $k = 0, \dots, 6$: it is tabulated once against $x$ (its logarithm and
exact slope every 1/128 from $-60$ to $64$, read by cubic Hermite interpolation), taken as zero
past $x = 72$, where every sub-frequency's $\mathrm{Ai}^2$ is below the $10^{-300}$ floor, and
evaluated directly elsewhere.

**Interpolated states.** With `--ray_stride` $K > 1$ (4 by default) the layered solves -- the
direct eigenray, the arrivals and wave arrivals, and for a point receiver the reflected ray's grazing angle and
the length its ground term takes -- are made at the anchor states $nK$ and the last state, and a
state a fraction $t$ of the way between two anchors takes theirs interpolated, provided the two
agree: the same lit or shadowed primary, a boundary or none, the same hand-over to the linear fit,
the same arrivals with the same bounces and wave kinds, every launch, arrival and grazing angle
within $0.5^\circ$ of its partner, and every ray tube and path length, as a fraction of its
state's straight chord $d = |\mathbf{x}_s - \mathbf{x}_r|$, within 2%. Angles, boundaries and
wave arguments are then linear in $t$, and each tube, path length and travel time $L$ is
$L = d\,[(1-t)\,L_a/d_a + t\,L_b/d_b]$. Any other state is solved. Everything else in the
level -- the hand-over test, the sphere's direction, the ground, the absorption and the shadow
transition -- is formed from the state's own geometry.

### 8.3 The resolved shadow

`--shadow_model resolved`, with `--refraction stratified` and a ground model, changes how each
band's shadow boundary is set; the default, `legacy`, is §8.1–§8.2. Ray theory fixes a
ground-grazing boundary from $c(z_s)/c(0)$ alone, so a layer near the ground thinner than any
band resolves can set it. Under this option each band sees only the profile it resolves. For
the band at $f$ it finds the height $h_f$ where

$$
k_f \int_0^{h_f} \sqrt{\frac{2\max\left(c(0) - c(z), 0\right)}{c(0)}}\, dz = \Phi ,
$$

with $\Phi$ = `--shadow_phase` (default 1 rad, the radian of the resolution limit in §8.2).
Below $h_f$ the effective sound speed is replaced by its tangent there, the slope of the layer
containing $h_f$. The band's layered boundary $r_s(f)$ comes from that profile, and its
linear-fit boundary $r_l(f)$ is the path's fit corrected by the least-squares line through the
tangent's change to the profile. Both go through the boundary law of §8.1. A band whose
integral never reaches $\Phi$ resolves no upward refraction near the ground. On a linear
profile

$$
h_f = \left(\frac{3\Phi}{2k\sqrt{2\lvert a\rvert/c_0}}\right)^{2/3},
$$

1.31 creeping-wave layer thicknesses $\ell$ at one radian, the resolved profile is the profile
itself, and nothing changes. The decay keeps the boundary's curvature: the creeping-wave rate,
$s$ and the diffraction length are those of the linear profile whose boundary is $r_b(f)$.

A cramped band ($r_b < 2F$) takes, under `--cramped_ground series` (the default), the residue
series at the source's own height, as in §8.1, with the curvature whose boundary is the band's.
Near the source, where the series is not used, the band falls back to the ray model.
`--cramped_ground straight` takes the ground model along the straight path through the lit side
and the blend instead, and `ray` the ray model.

The per-band boundaries depend only on bearing, source height and receiver height, so a run
tabulates them once per trajectory, every 2° of bearing and at nodes even in $\sqrt{z_s}$, and
interpolates in $1/r_b$. Scattered observers are looked up at their receiver height above the
ground. The comparison with the PE and with flight data is in
[FIDELITY](FIDELITY.md#resolved-shadow-against-the-pe).

## 9. The parabolic equation and reference solutions

The parabolic equation (PE) never runs inside a footprint. It checks the refraction models
(`niceops_pe_compare`, `niceops_benchmark`) and builds propagation-loss tables (§9.3). The
analytic residue series of §9.2 does run in a footprint, at setup: it tabulates the
shadow-transition field of §8.1 and the cramped bands of §8.3.

### 9.1 The wide-angle parabolic equation

With $\psi = p\sqrt{r}\,e^{-ik_a r}$ and reference wavenumber $k_a = \omega/c(0)$, the one-way
equation is

$$
\frac{\partial \psi}{\partial r} = i k_a\left(\sqrt{1 + \mathcal{Q}} - 1\right)\psi, \qquad
\mathcal{Q} = \frac{1}{k_a^2}\left(\frac{\partial^2}{\partial z^2} + k^2(z) - k_a^2\right),
$$

with $k(z) = \omega/c_\mathrm{eff}(z) + i\alpha$ and the impedance condition
$\partial\psi/\partial z = -ik\beta\psi$ at the ground. It is marched in range by the split-step
Padé method of Collins [53]: $\exp[i k_a \Delta r(\sqrt{1+\mathcal{Q}} - 1)]$ is replaced
by a rational function $r_0 + \sum_j c_j/(\mathcal{Q} - p_j)$, so a step costs one tridiagonal
solve per term. **Departure:** the coefficients are not the Taylor–Padé coefficients. They come
from a rational interpolant fitted at run time on Chebyshev nodes over the propagation angles
needed (`--max_angle`, default 50°, up to 60°), with the fewest terms that meet a $10^{-7}$
tolerance. Collins's stability constraint enters as two further nodes among the evanescent
modes, at $\mathcal{Q} = -1.5$ and $-6$, where the interpolant is pinned to zero, so modes
steeper than the accurate interval decay within a few steps instead of lingering. Waves steeper
than `--max_angle` are therefore absorbed rather than carried, and a level on a path steeper
than that from the source is reported as NaN. The default range step is eight wavelengths.

The depth operator is discretized to fourth order (Numerov), with a fourth-order impedance row
at the ground and fourth-order interpolation that places the source on the grid and reads the
receivers off it. The grid is 10 points per wavelength (20 with a second-order option or
Crank–Nicolson). A Crank–Nicolson scheme, the Padé(1,1) case [55, App. G], is available as an
independent check. The field starts from Collins's self-starter [67], the first range step
applied to a delta function at the source, or from the Gaussian starter of [55]. An artificial
absorbing layer 100 wavelengths thick closes the top of the domain.

**Turbulence** enters as random phase screens [68; 55, App. J], one every outer scale
$L_0$ (default 10 m) of range. Each screen's phase spectrum is that of a von Kármán spectrum
with structure parameter $\gamma_T/4$, the value that puts Ostashev's coherence in HARMONOISE's
form, with $2\gamma_p$ in place of $\gamma_p$ [23, Eqs. 18–21]:

$$
S_\varphi(\kappa_z) = 2\pi k_a^2\, \Delta x\; 0.033\, \frac{\gamma_T}{4}\;
 \frac{\sqrt{\pi}\,\Gamma(4/3)}{\Gamma(11/6)}\;\left(\kappa_z^2 + L_0^{-2}\right)^{-4/3} ,
$$

the 3-D spectrum integrated across the plane, so the vertical coherence is the 3-D medium's.
The screen's phase variance is $0.782\,k^2\Delta x\,(\gamma_T/4)\,L_0^{5/3}$. A height-dependent
strength $\gamma(z)$ scales each row's phase by $\sqrt{\gamma(z)/\gamma_T}$, keeping the vertical
spectrum of a homogeneous field.

The relative level is $\Delta L = 20\lg(\lvert\psi\rvert R/\sqrt{r})$ relative to free field.
Band levels are energy means over sub-frequencies (five by default) at the midpoints of equal
slices of the band in log frequency. With turbulence each sub-frequency is its own realization,
and further realizations can be averaged in, so a band level averages over the band and the
ensemble at once.

**The scattering fit.** The coefficients of $S$ in §8.1 were fitted to the turbulent PE's level
deep in the shadow, at points where it is 10 dB clear of the still-air field.

### 9.2 Analytic reference solutions

These are the benchmark cases of Attenborough et al. [69]: a source at 5 m, a receiver at 1 m,
10, 100 and 1000 Hz, a locally reacting ground with the paper's four-parameter impedances, and
absorption entered as $\mathrm{Im}\,k_0$ from the values the paper quotes:

| Case | Profile | Exact solution |
| --- | --- | --- |
| 1 | uniform | direct and image rays with the spherical-wave reflection coefficient |
| 2 | $c$ rising 0.1 /s (downward refraction) | normal-mode series |
| 3 | $c$ falling 0.1 /s (upward refraction) | residue series of creeping waves |
| 4 | rising 0.1 /s to 100 m, falling to 300 m, uniform above (a duct) | none |

In homogeneous air the field is $p = e^{ikR_1}/R_1 + Q\,e^{ikR_2}/R_2$ (§5.2). In a linear
profile, $k^2(z) = k_0^2(1 \mp 2z/\mathcal{R})$, the field is a sum of normal modes,

$$
p = \pi i \sum_n \frac{u_n(z)\,u_n(z_s)}{N_n}\, H_0^{(1)}(\kappa_n r), \qquad N_n = \int_0^\infty u_n^2\, dz,
$$

with $\ell = (\mathcal{R}/(2k_0^2))^{1/3}$ and $\mathrm{w}_3 = e^{2\pi i/3}$:

- **Downward refraction:** $u_n = \mathrm{Ai}(t_n + z/\ell)$, with
  $\mathrm{Ai}'(t_n) + i k_0 \ell \beta\, \mathrm{Ai}(t_n) = 0$.
- **Upward refraction:** $u_n = \mathrm{Ai}(b_n - \mathrm{w}_3 z/\ell)$, with
  $\mathrm{Ai}'(b_n) - i k_0 \ell \beta\, \mathrm{w}_3^2\, \mathrm{Ai}(b_n) = 0$.

The Airy and Hankel functions follow the DLMF [40].

**Departure: the upward mode condition.** The condition printed in [69, Eq. 11],
$\mathrm{Ai}'(b) + i k_0 \ell \beta\,\mathrm{w}_3\,\mathrm{Ai}(b) = 0$, differs from the one derived
here by a factor $e^{i\pi/3}$ on the admittance term. The two agree over rigid ground. Over
impedance ground the printed form departs from the PE and the derived form agrees with it
([FIDELITY](FIDELITY.md#the-attenborough-et-al-benchmark)). Eq. (10) of [69] is right up to an
overall sign.

**Case 2's exact profile.** The normal-mode solution's profile, $c_0/\sqrt{1 - 2z/\mathcal{R}}$,
reaches infinite sound speed at $z = \mathcal{R}/2$, so every ray turns below that height,
near-vertical ones included. Those fall back within $\mathcal{R}$ of the source, at
$\mathcal{R}\sin(2 \times \text{elevation})$, and put structure into the mode sum that no PE,
and no linear profile, carries. The unit test's comparison with the PE leaves out modes steeper
than 75° (tapered over the last 5°); `niceops_benchmark` keeps them all. At long range
case 2 also depends on where the profile is cut off, as the paper says.

### 9.3 Propagation-loss tables

A `--propagation_table` stores $\Delta L(\text{bearing}, z_s, z_r, r, f)$ relative to free field
at the straight-line distance, over one stratified atmosphere and flat, uniform ground. It is
computed through one profile either by the PE (by default marched by reciprocity, one march per
receiver height) or by straight rays with the spherical-wave ground model
(`--method ground_model`). Reciprocity holds because, in the effective-sound-speed model, the
field from $z_s$ to $z_r$ along a bearing equals the field from $z_r$ to $z_s$ along the reverse
bearing with the wind reversed, which has the same effective profile; a source near the ground
is placed as the adjoint of the receivers' read.

A run interpolates the table multilinearly in dB and applies it in place of the ground and
refraction models, with the straight-line direction and range:

$$
L_b = L_{\mathrm{sph},b} - 20\lg\frac{\max(r, r_0)}{R_s} - \alpha_b \left(\max(r, r_0) - R_s\right)^{+} + \Delta L_n + \Delta L .
$$

A table that declares `includes_absorption` drops the $\alpha_b$ term. A pair the table does
not cover (outside an axis, or a NaN cell) falls back to the run's own ground and refraction
model. A flush plate microphone (§6.2) reads the table at its lowest receiver height $h_0$ and
adds

$$
K(f, \phi, \varepsilon) = L_\mathrm{plate}(f, \phi, \varepsilon) - L_\mathrm{bare}(f, \varepsilon; h_0),
$$

the plate's level (§6.2) less bare ground's at $h_0$ (§5) in still air with the roughness the
table records, for a source on a 1 km sphere at
azimuth $\phi$ in the plate's frame and elevation $\varepsilon$, interpolated bilinearly in
$\phi$ and $\varepsilon$. Unlike the shadow transition's $K$(band, azimuth) of
§8.1, taken at 2°, it depends on elevation, because over a raised $h_0$ the bare term is a comb
in elevation that $K$ has to follow; over $h_0 = 0$ it is the plate's offset from flush. A table
that records turbulence holds its loss, which grows with range and which a plate's level does not
have: the pair adds $L_\mathrm{bare}$ in still air less $L_\mathrm{bare}$ with the table's
turbulence, at its own geometry.

Over terrain (§6.3) the table is read in each pair's rotated frame:
$\Delta L(\beta, h_s', h_r', |d'|, f)$ for a point receiver, and
$\Delta L(\beta, \max(0, h_s' - h_r'), h_0, |d'|, f)$ plus $K(f, \phi', \varepsilon')$ for a flush
plate, with $\varepsilon' = \arctan(\max(0, h_s' - h_r')/|d'|)$ and $\phi'$ the plate-frame
azimuth of the separation as §6.3 turns it when $d' < 0$. The bearing $\beta$ is the true
horizontal separation's, not the turned one's, so an anisotropic table stays continuous as $d'$
passes through zero. Spreading, absorption and the sphere direction keep the true straight line,
and since the rotation preserves distance the table's free-field reference is the true range
except where a height was raised to zero. A point receiver whose $h_r'$ lies outside the table's
receiver heights is not clamped onto a row; it falls back to the run's own model. Reading a
refracting table this way takes its stratification to follow each path's mean plane. CNOSSOS-EU
evaluates its favorable (downward-refracting) conditions over the mean plane in the same way
[34, 35]. For a linear profile the circular ray tangent to a plane tilted by $\alpha$ has a
radius larger by $1/\cos\alpha$ (0.14% at 3°), so the read is a small perturbation of the
vertical-gradient geometry on gentle slopes.

Turbulence and ground roughness are the table's own. A ground-model table built with
Chessell's $C$ or HARMONOISE's $\gamma_T$ carries the coherence $T(f)$ of §5, and one built with
a roughness the Kirchhoff factor; a PE table's turbulence is its phase screens (§9.1). The run's
`--turbulence`, `--gamma_t` and `--roughness` reach only the pairs that fall back.

### 9.4 A full-wave field among buildings

`niceops_fdtd_field` solves the linear acoustic equations of §6.6 in three dimensions, for a point
source among rigid solids, as the reference for the point-source model of §6.5. Pressure lives at
the cells' centers and each velocity component on the faces normal to it (Yee [70]), cubic cells of
side $h$:

$$
v^{n+1/2} = v^{n-1/2} - \frac{\Delta t}{\rho h}\,\delta p^n, \qquad
p^{n+1} = p^n - \frac{\rho c^2\Delta t}{h}\,\delta\!\cdot\mathbf v^{n+1/2} + \frac{\rho c^2\Delta t}{h^3}\,Q^{n+1/2},
$$

with $\delta$ the difference across a cell or a face and $\Delta t = C\,h/(c\sqrt3)$, $C \le 1$, for
Yee's second-order differences. The default is fourth order,

$$
\delta f_{i+1/2} = \tfrac98\,(f_{i+1} - f_i) - \tfrac1{24}\,(f_{i+2} - f_{i-1}),
\qquad \Delta t = \frac{C\,h}{c\sqrt3\,(9/8 + 1/24)},
$$

with each far value that lies beyond a closed face replaced by its mirror in that face: the
pressure's even, and the velocity's $2v_f - v$, $v_f$ the face's own (odd about a rigid face).
The two differences are then each other's negative transpose on any arrangement of solids, so the
march conserves the discrete energy and is stable up to the limit; an absorbing face takes its
update from $\tfrac{25}{24}p_1 - \tfrac1{24}p_2$, its cell's pressure and the next one's where that
face is open, the transpose of its velocity's weights, and so only dissipates. Its phase error,
$\sin(\omega\Delta t/2) = (c\Delta t/h)\sqrt{\sum_d D(k_d h)^2}$ with
$D(x) = (27\sin(x/2) - \sin(3x/2))/24$, makes the grid fast by nearly the same amount in every
direction, so the transform reads each frequency $f$ at $\bar\omega(2\pi f/c)/2\pi$, the
direction average of the $\omega$ at which the grid carries the physical wavenumber: what is left
is the error's spread over directions. Yee's error, $D(x) = \sin(x/2)$, is slow along the axes,
where the phase speed is $c\,(1 - (kh)^2(1 - C^2/3)/24)$, and exact along the diagonals at $C = 1$;
it is not warped. A
cell is solid or air by its center; a face between two air cells is open, and one at a solid is
rigid ($v = 0$) or, with an absorption $\alpha$, the impedance face of §6.6. Under a pitched roof a
cell is solid where its center lies below the least of the planes, so a slope is a staircase of
cells, and a staircase diffracts as a smooth slope does only well below the step: behind a gable
it is too loud at high frequency and converges to the smooth slope only at first order in the step
([FIDELITY](FIDELITY.md#pitched-roofs)). The floor and a plane
of symmetry are rigid. The other sides are a convolutional PML [71]: in a slab
normal to $x$, $\delta_x p$ becomes $\delta_x p + \psi$ with
$\psi^n = b\,\psi^{n-1} + a\,\delta_x p^n$, $b = e^{-(\sigma + \alpha_c)\Delta t}$,
$a = \sigma(b - 1)/(\sigma + \alpha_c)$, $\sigma$ graded as the cube of the depth to
$\sigma_\mathrm{max} = 4c\ln(10^6)/2Nh$ over $N$ cells and $\alpha_c$ falling linearly from
$2\pi \times 100$ Hz, and the same for each divergence term.

Step $n$ marches only a box: the cells within $v_g\,t_{n+1} + 16h$ of the source's stencil along
every axis and within $v_g\,(t_N - t_n) + 16h$ of the receivers' stencils, over $N$ steps, where

$$
v_g = \max_{\mathbf k}\,|\nabla_{\mathbf k}\,\omega|
= \max_{\mathbf k}\,\frac{2c\,\sqrt{\sum_d \big(D(k_d h)\,D'(k_d h)\big)^2}}
{\sqrt{\sum_d D(k_d h)^2}\,\cos(\omega\Delta t/2)}
$$

is the dispersion relation's fastest group speed: $c$ for Yee's, as $k \to 0$, and $1.23\,c$ for
the fourth order at $C = 0.99$, near the Nyquist wavenumber on a diagonal. Outside the first box
nothing has arrived, and from outside the second nothing can reach a receiver within the run.

The source is a monopole of volume velocity $Q(t) = e^{-(t - t_0)^2/\tau^2}$,
$\tau = \sqrt2/2\pi f_p$, injected into the cells around it by the weights that read the
receivers: tricubic Lagrange over 4 by 4 by 4 cells at fourth order (trilinear over 2 by 2 by 2
near a solid, and at second order), a node beyond the floor or a plane of symmetry folded onto
its mirror cell. Its free field is $\rho\,Q'(t - r/c)/4\pi r$, so

$$
H(f) = \frac{4\pi\,P(f)}{-i\omega\rho\,Q(f)}, \qquad P(f) = \sum_n p^n e^{i\omega t_n}\Delta t,
$$

is the transfer re the source's field at 1 m, $|H| = 1/r$ in free field, and a band's level is
$10\lg$ of $|H|^2$ averaged over it, as the ray model's band average (§6.5). The march takes $Q$
into the pressure's time difference, so $-i\omega$ is taken as that difference's symbol,
$-i\,(2/\Delta t)\sin(\omega\Delta t/2)$; $-i\omega$ itself would leave $20\lg(\sin x/x)$,
$x = \omega\Delta t/2$, in every level. The air is lossless in the march; its absorption is
applied afterwards, every sample of $p$ and of $Q$ alike scaled by $e^{-\lambda (t - t_0)}$,
$\lambda = a c$, per sub-band. That is the transfer at the complex frequency $\omega + i\lambda$,
the difference's symbol taken there too, at which every arrival of path $L$ carries $e^{-aL}$ on
the lossless field; scaling $p$ alone leaves a bias of order $(\lambda\tau)^2$ from the pulse's
width.

**A relief's scattering coefficient** (`tools/profile_scattering.py`). A facade's relief extruded
along one direction scatters in the plane of its profile. By boundary elements in that plane
(as `tools/thick_barrier_bem.py`), for a plane wave from $\psi$, the far fields $p_1$ of the
sample and $p_0$ of a flat reference of the same outline give the correlation coefficient [72]

$$
s(\psi) = 1 - \frac{\left|\sum_\theta p_1 p_0^*\right|^2}{\sum_\theta|p_1|^2\,\sum_\theta|p_0|^2},
$$

averaged over $\psi$ with weight $\cos\psi$ and over the frequencies of a band. With `--orders`
it writes the grating orders' shares instead (§6.5): at each frequency and incidence, $|p_1|^2$
summed over the far-field directions nearest each order's,
$\sin\theta_m = -\sin\psi + m\lambda/\Lambda$, over its sum over all of them.

## 10. Noise metrics

### 10.1 Frequency weighting and band summation

The A and C weightings are the analytic forms of IEC 61672-1 [73]:

$$
W_C(f) = 10\lg\frac{K_C\, f^4}{(f^2 + f_1^2)^2 (f^2 + f_4^2)^2}, \qquad
W_A(f) = W_C(f) + 10\lg\frac{K_A\, f^4}{(f^2 + f_2^2)(f^2 + f_3^2)},
$$

with $f_1 = 20.598997$ Hz, $f_2 = 107.65265$ Hz, $f_3 = 737.86223$ Hz, $f_4 = 12194.22$ Hz,
$K_C = 2.242881\times10^{16}$ and $K_A = 1.562339$ (the constants normalize each to 0 dB at
1 kHz). Each band is weighted at its center frequency, and the bands inside `--band_limits`
(default 20 Hz–20 kHz) are summed in energy:

$$
L_A = 10\lg \sum_b 10^{\left(L_b + W_A(f_b)\right)/10} .
$$

### 10.2 Sound exposure level

The level history is sampled at emission times $t_i$, but exposure accumulates in reception time
$t_i + r_i/c$. A sample stands for half the span between its neighbors,
$T_i = (t_{i+1} - t_{i-1})/2$ (at either end, for its one interval), which is the constant step $T$
of an evenly sampled track. It therefore lasts $T_i(1 + \dot r_i/c)$, compressed while the aircraft
approaches and stretched while it recedes:

$$
\mathrm{SEL} = 10\lg\left( \frac{1}{t_\mathrm{ref}} \sum_{i=i_1}^{i_2} T_i \left(1 + \frac{\dot r_i}{c}\right) 10^{L_i/10} \right),
\qquad t_\mathrm{ref} = 1\ \mathrm{s},
$$

with $\dot r_i$ a central difference. The sum runs over the 10 dB-down window, from the first to
the last sample within 10 dB of the peak, dips between them included, as in 14 CFR 36
[18, A36.4.5]. `--full_history` sums every sample, here and in the day metrics (§10.4). Under
refraction $r_i$ is $c$ times the ray's travel time. An ambient level $L_\mathrm{amb}$ (`-a`) is
added in energy, $10\lg(10^{L/10} + 10^{L_\mathrm{amb}/10})$, before the window is found.

### 10.3 Maximum level, time above and number above

The signal is piecewise constant in mean square, $P_i = 10^{L_i/10}$, over the reception-time
durations above. The exponential time weighting of IEC 61672-1 [73] (fast, $\tau = 0.125$ s,
by default) is applied exactly for that input:

$$
y_i = P_i + (y_{i-1} - P_i)\, e^{-T(1 + \dot r_i/c)/\tau}, \qquad
L_{AF\mathrm{max}} = 10\lg\max_i y_i ,
$$

starting settled on the first sample. Across a sample the weighted level relaxes
monotonically, so its maximum falls at a sample's end. Slow weighting ($\tau = 1$ s) and a 0.5 s
running $L_\mathrm{eq}$, the maximum used by ECAC Doc 32 [11], are also available; the running
average is linear between the instants where either edge of its window crosses a sample
boundary. So is `instantaneous`, the largest sample with no time weighting. It is not a meter
quantity. A track whose mean step exceeds $\tau/2$ is refused under each time weighting
(0.25 s for the running $L_\mathrm{eq}$); `instantaneous` takes any step.

Time above a threshold (TA) is the reception time during which the weighted level strictly
exceeds it, solved for analytically within each sample (each sample counts whole under
`instantaneous`). The number of events above (NAx) counts the operations whose maximum reaches
the threshold. Over several operations, the maximum level is the largest of theirs and TA adds.
A trajectory $j$ standing for $N_j$ operations (an operations file's count, or its period
counts added up as in §10.4; 1 otherwise) is counted that many times:

$$
\mathrm{NA}x = \sum_j N_j \left[L_{\mathrm{max},j} \ge x\right], \qquad
\mathrm{TA} = \sum_j N_j\, \mathrm{TA}_j, \qquad
L_\mathrm{max} = \max_j L_{\mathrm{max},j} .
$$

The coverage report's two energies and the provenance's per-state energies are weighted by
$N_j$ in the same way, so their shares are $N_j$-weighted ratios over the trajectories.

### 10.4 Day–night metrics

Each operation's exposure is computed with a penalty $P$ added to every sample heard in a
penalized period, by local time at emission (the propagation delay is not added). The 10 dB-down
window is found on the penalized history, or the whole history is summed under
`--full_history`. The operations are then summed and normalized to a 24-hour day:

$$
L_\mathrm{dn} = 10\lg\left(\frac{1}{86\,400\ \mathrm{s}} \sum_j N_j\, t_\mathrm{ref}\, 10^{\mathrm{SEL}_{P,j}/10}\right),
$$

where trajectory $j$ stands for $N_j$ operations: an operations file's count, or 1. The count
multiplies the energy after the exposure is formed; it does not enter the levels, the window
or the penalty. An operations file's `local_time` sets the clock the penalties are read from.

| Metric | Evening | Night | Definition |
| --- | --- | --- | --- |
| DNL | — | 22:00–07:00, +10 dB | 14 CFR Part 150 [74] |
| Lden | 19:00–23:00, +5 dB | 23:00–07:00, +10 dB | Directive 2002/49/EC [75] |
| CNEL | 19:00–22:00, +10 lg 3 dB | 22:00–07:00, +10 dB | Cal. Code Regs. tit. 21, §5001 [76] |

A period's opening hour belongs to it. The directive's form,

$$
L_\mathrm{den} = 10\lg\left[\frac{12\cdot10^{L_d/10} + 4\cdot10^{(L_e+5)/10} + 8\cdot10^{(L_n+10)/10}}{24}\right],
$$

with each $L$ the equivalent level over its own period, is the same number as the penalized
energies summed over 86 400 s. Title 21's weighting of each evening operation three times and
each night operation ten times is the same again.

The period levels (`--lday_file`, `--levening_file`, `--lnight_file`) are those $L_d$, $L_e$ and
$L_n$, and `--laeq_file` is the same over a clock window $[t_1, t_2)$ of length $T_w$:

$$
L_{\mathrm{Aeq},T} = 10\lg\left(\frac{1}{T_w} \sum_j N_j\, t_\mathrm{ref}\, 10^{\mathrm{SEL}_{w,j}/10}\right),
$$

where $\mathrm{SEL}_w$ is the operation's exposure over its samples inside the window (its 10 dB-down
window found among them), $T_w$ is 12 h, 4 h and 8 h for the three periods, and no penalty
applies. An operation lying wholly in one period recombines into $L_\mathrm{den}$ exactly; one
that straddles a period's edge does so exactly under `--full_history`, and to the difference of
the windows otherwise.

Period counts replace the clock. A trajectory given $N_{d,j}$, $N_{e,j}$ and $N_{n,j}$
operations by day (07:00–19:00), evening (19:00–23:00) and night (23:00–07:00) contributes, to
metric $m$,

$$
w_{m,j}\, t_\mathrm{ref}\, 10^{\mathrm{SEL}_j/10}, \qquad
w_{m,j} = a_{m,d} N_{d,j} + a_{m,e} N_{e,j} + a_{m,n} N_{n,j},
$$

with the unpenalized $\mathrm{SEL}_j$ and $a_{m,p} = 10^{P_{m,p}/10}$ the weighting of an
operation flown in period $p$ (1 inside a period level's period, 0 outside):

| Metric | $a_d$ | $a_e$ | $a_n$ |
| --- | --- | --- | --- |
| DNL | 1 | 1 | 10 |
| Lden | 1 | $\sqrt{10}$ | 10 |
| CNEL | 1 | 3 | 10 |
| $L_d$ | 1 | 0 | 0 |
| $L_e$ | 0 | 1 | 0 |
| $L_n$ | 0 | 0 | 1 |

DNL and CNEL weight an evening operation as one flown 19:00–22:00, so DNL counts it as day, the
AEDT and INM convention; by the clock, 22:00–23:00 is night in both. The entries are each
metric's weighting at 13:00, 21:00 and 03:00. $L_{\mathrm{Aeq},T}$ has no periods to count. In
§10.3 (number above, time above, coverage and provenance), $N_j = N_{d,j} + N_{e,j} + N_{n,j}$.

### 10.5 Effective perceived noise level

EPNL follows 14 CFR 36, Appendix A, §A36.4 [18], which is harmonized with ICAO Annex 16, Vol. I,
Appendix 2 [77] but not identical to it; AC 36-4D calls them "nearly identical" [78, §201(b)(1)].
It is ported term for term from PANAM.

**The records.** The one-third-octave spectra are formed as linear averages over 0.5 s records
in reception time (§A36.3). Each state's band energy is spread evenly over its reception-time
duration $T(1 + \dot r_i/c)$ and split among the records it overlaps in proportion:

$$
L_k = 10\lg\left(\sum_i 10^{L_i/10}\, \frac{\text{overlap}_{i,k}}{0.5\ \mathrm{s}}\right).
$$

Record $k$ covers $[0.5k, 0.5(k+1))$ s on the trajectory's clock, so together the records hold
the whole history's exposure in every band. The first and last records are averaged over the
whole 0.5 s. All 24 bands from 50 Hz to 10 kHz are required, each matched to the database band
whose center is within 5 percent of the nominal one; bands outside that range do not enter
EPNL. For each record $k$ and band $i$:

1. Noy values $n(i,k)$ from the formulas of Table A36-3 (§A36.4.7.3): four regions bounded by
   SPL(a), SPL(b), SPL(e) and SPL(d), and 0 noy below SPL(d).
2. $\mathrm{PNL}(k) = 40 + \dfrac{10}{\lg 2}\lg\left(0.85\, n_\max + 0.15 \sum_i n(i,k)\right)$.
3. The tone correction $C(k)$ of §A36.4.3.1, from the ten-step slope procedure: slopes from
   band 4 (80 Hz has none); a slope that changes by more than 5 dB is encircled, and with it
   SPL($i$) when the slope is positive and rising, or SPL($i-1$) when it has turned from
   positive to zero or negative; encircled levels are replaced by their neighbors' mean (band
   24 by SPL(23) + s(23)); the slopes are recomputed with $s'(3) = s'(4)$ and an imaginary 25th
   band; three adjacent slopes are averaged; the background SPL″ is built from
   SPL″(3) = SPL(3); and $C$ is the largest Table A36-2 factor of
   $F = \mathrm{SPL} - \mathrm{SPL}''$ over $F \ge 1.5$ dB: $F/3 - 1/2$, $F/6$ and $10/3$ below
   500 Hz and above 5 kHz, and $2F/3 - 1$, $F/3$ and $20/3$ from 500 Hz to 5 kHz inclusive.
   Bands 1–3 never carry a tone correction. A NaN band makes PNL and $C$ NaN, and an EPNL
   history holding one is refused.
4. $\mathrm{PNLT}(k) = \mathrm{PNL}(k) + C(k)$ and its maximum PNLTM.
5. The band-sharing check of §A36.4.4.2: when $C$ at PNLTM is below its mean $\bar C$ over the
   five records centered there (over the records that exist, at either end of the history),
   $\Delta_B = \mathrm{PNL}(k_M) + \bar C - \mathrm{PNLTM}$, added to EPNL as a separate term;
   otherwise $\Delta_B = 0$. This departs from Annex 16 [77, App. 2, §4.4.2–4.6.3] and AC 36-4D
   [78, §401(d)(6)], which add $\Delta_B$ to PNLTM and use the adjusted PNLTM for the 10 dB-down
   points and for EPNL. It is kept separate because, read literally, 14 CFR 36 raises PNLTM by
   $\Delta_B$ and takes $D$ from the raised PNLTM, so the two cancel in $\mathrm{PNLTM} + D$: the
   adjustment could never raise EPNL, only lower it through a narrower duration.
6. The duration correction $D$, from the unadjusted PNLTM, over the records $k_1 \ldots k_2$
   found as follows. $k_1$ and $k_2$ start at the first and last records with
   $\mathrm{PNLT} \ge \mathrm{PNLTM} - 10$ (the longest duration when there are several peaks),
   and each moves one record outward when that record is strictly closer to
   $\mathrm{PNLTM} - 10$. Every record between them is summed, dips included (§A36.4.5.5, as
   PANAM's F026 reads it). With $T_0 = 10$ s and $\Delta t = 0.5$ s:

$$
D = 10\lg\sum_{k=k_1}^{k_2} 10^{\mathrm{PNLT}(k)/10} + 10\lg\frac{\Delta t}{T_0} - \mathrm{PNLTM}, \qquad
\mathrm{EPNL} = \mathrm{PNLTM} + D + \Delta_B ,
$$

where $10\lg(\Delta t/T_0)$ is taken as exactly −13 for $\Delta t = 0.5$ s, the constant
§A36.4.5.4 states, rather than −13.0103.
Nothing checks that the history holds the whole 10 dB-down event beyond flagging a duration
that reaches the first or last record (the `clipped` column of `--epnl_file`), whose event
may have been cut off.

**Departures.** A band of $-\infty$ (zero energy), for which the tone correction is undefined,
enters it at its noy threshold SPL(d) and carries no tone, as in PANAM. By default
(`--epnl_masking`), every band below its noy threshold is masked: it enters the procedure at
that threshold and carries no tone correction itself, following the exclusion of tones in
masked bands in FAA AC 36-4 [78]. Without masking, deeply absorbed high bands would read as
tones. PNL is unchanged by masking, since a masked band is 0 noy either way. The corrections the
regulation applies to a measured spectrum (instrumentation, background noise, reference
conditions, pseudo-tones from ground reflections) are not applied to a prediction, so every
tone in the predicted audible spectrum counts, ground-effect ripple included.

### 10.6 C-weighted sound exposure level

C-SEL is the exposure integral of §10.2 over the C-weighted level, formed from the same band
levels at the microphone as the A-weighted level, over the same `--band_limits`, with the same
reception-time weights. Its 10 dB-down window is found on the C-weighted history itself, so it
is not the A-weighted window; `--full_history` sums every sample. The ambient of `-a` is an
A-weighted level with no spectrum, so it does not enter, and a run combining the two is refused.
C-weighting gives the low bands their full weight, so `--band_limits` matters more for C-SEL
than for SEL.

## 11. What is not modeled

- **Doppler frequency shift of the bands.** The spheres carry the measured, Doppler-shifted
  spectra, and NICEOPS applies no shift to them. A database whose spheres have had the shift
  removed is refused. The source's motion enters only through the reception-time factor
  $1 + \dot r/c$ (§10.2). A format 2 database's pure tones are the exception: they are emission
  shaft orders, and each arrival is shifted (§4.4).
- **Pure tones off the straight, level-ground path, and the spheres' near field.** Tones over
  plates, tables, terrain, screening, refraction and urban tables take the band path's
  correction (§4.4), and `--buildings` is refused with tones. The spheres' near field is
  corrected to first order only (§4.4): the $O(R^{-2})$ terms remain.
- **Buildings**, except through an urban table at its microphones or `--buildings` (§6.5). The
  rays among buildings leave out what §6.5 lists ("What the rays leave out"); they are straight,
  in uniform air over a level floor, so `--buildings` is refused with `--refraction`,
  `--atmosphere`, `--wind` and `--terrain`; a row of roofs takes a two-dimensional field without
  the roofs' and streets' absorption; and turbulent scattering into the buildings' shadows is
  taken only under `--scattering`.
- **Diffraction and screening by terrain** without `--terrain_screening`, when terrain enters
  only through each path's mean ground plane (§6.3). Screening by terrain (§6.4) takes the
  vertical plane only, with no lateral paths.
- **Refraction over terrain.** The ray models assume flat ground, so `--terrain` is refused
  with `--refraction`. A propagation table is read over each path's mean plane (§9.3), which
  for a refracting table assumes a stratification that follows the ground.
- **Ground reflection on the broadband path.** The broadband path has only spreading and
  EAA (§4.1).
- **Coherent summation of refracted arrivals.** Arrivals are summed in energy (§8.2).
- **Wave effects inside a footprint run** beyond the tabulated shadow transition (§8.1, §8.3),
  the opt-in Airy corrections (§8.2) and a propagation table (§9.3). The PE itself never runs
  in a footprint.
- **Turbulence and roughness at a ground-plane microphone** (§6.2), and turbulent scattering into
  a shadow unless `--scattering` is given (§8.1).
- **Coupling between wind and the source condition** beyond the speed reference (§2.1).

## 12. Operational checks of a procedure

`niceops_procedure --flight_check` (MANUAL, Companion tools) checks each flown state for the vortex
ring state, the engine power it needs and the rotor speed that negative power would drive. Each
check is made in calm air and in each wind asked for; the air velocity is the flown ground velocity
less the wind, $\mathbf{v} = \mathbf{v}_g - \mathbf{w}$, uniform with height.

**Thrust and disc.** The acceleration $\mathbf{a}$ is the central difference of the flown
velocities. The rotor's thrust balances inertia, weight and the fuselage's drag:

$$\mathbf{T} = m(\mathbf{a} - \mathbf{g}) + \tfrac12 \rho f |\mathbf{v}|\,\mathbf{v},$$

with $f$ the effective flat-plate area (`Vehicle.drag`). The disc is normal to $\mathbf{T}$; the
air's components through it and along it are $V_z = \mathbf{v}\cdot\hat{\mathbf{T}}$ (climb
positive) and $V_x = \sqrt{|\mathbf{v}|^2 - V_z^2}$, made non-dimensional by the hover induced
velocity at that thrust, $v_h = \sqrt{T/(2\rho A)}$: $X = V_x/v_h$, $Z = V_z/v_h$.

**Vortex ring state.** The boundary is the ellipse through Johnson's corners [83]: $Z$ from $-0.45$ to $-1.5$, and $X$ up to $0.95$ at its middle,

$$\eta = \sqrt{(X/0.95)^2 + \big((Z + 0.975)/0.525\big)^2}.$$

$\eta \le 1$ is inside, and refuses the procedure; $\eta$ up to `--vortex_ring_margin` (default
1.3) is reported.

**Induced velocity.** $\lambda = v_i/v_h$ is Glauert's relation,
$\lambda^2\big(X^2 + (Z + \lambda)^2\big) = 1$, taking its largest positive root (the normal working
state), or below $Z = -2$ its smallest (the windmill-brake state). For $X < 1$ and $-2 < Z < 0$,
where momentum theory has no valid solution, it is blended linearly in $X$ into Leishman's
empirical curve [84] with its induced-power factor divided out:

$$\lambda = (1 - X)\,\frac{1.15 - 1.125 Z - 1.372 Z^2 - 1.718 Z^3 - 0.655 Z^4}{1.15} + X\,\lambda_G.$$

**Power.** The main rotor's power is

$$P_{mr} = \kappa T \lambda v_h + \frac{\sigma \bar C_d}{8} \rho A V_t^3 (1 + 4.65\mu^2) + \tfrac12 \rho f |\mathbf{v}|^3 + W v_{up} + m\,\mathbf{a}\cdot\mathbf{v},$$

with $\kappa = 1.15$, $\mu = V_x/V_t$ and $\sigma$ the solidity. The last two terms are the rates of
change of potential and kinetic energy. The blades' mean section drag follows their loading: at the
mean angle of attack $\bar\alpha = 6 C_T/(\sigma a)$, $C_T = T/(\rho A V_t^2)$, $a = 5.73$,

$$\bar C_d = 0.0081 - 0.0216\,|\bar\alpha| + 0.400\,\bar\alpha^2,$$

a NACA 0012 polar [88]: about 0.0089 at $C_T/\sigma = 0.075$, more in a turn, in a pull or at low
rotor speed. A trimmed blade-element integral of the same polar over the disc reduces to this below
stall [89, ch. 5]; the stall it adds matters only near the glide's
rotor-speed and loading limits. The tail rotor's profile power takes its own loading the same way. The tail rotor reacts the main rotor's torque:
its thrust is $|P_{mr}|/(\Omega \ell)$, $\ell$ the tail arm (`Tail Rotor.arm`, or $R + r + 0.3$ m), and
its power the same induced (Glauert, in edgewise flow at the horizontal airspeed) and profile build-up,
the induced part divided by $\sqrt2$ for a ducted fan. The fin's side force is not credited. The
engine's power adds 4 % of the rotors' power for the gearboxes and shafting, and accessories at 1.5 %
of the rotors' hover power:

$$P_e = P_{rotors} + \Big(\frac{1}{0.96} - 1\Big)|P_{rotors}| + 0.015\,P_{rotors,hover}.$$

The build-up neglects nonuniform inflow, compressibility, blade stall and the fuselage's real drag
polar, all of which grow with speed: it reads low, a little at minimum-descent speed and more at high
speed, and is meant for approaches and steep descents.

**Rotor speed.** The engine drives the rotor through a freewheeling clutch, and the tail rotor,
gearboxes and accessories are on the rotor's side of it, so when $P_e < 0$ the governor cannot absorb
the surplus and the rotor speeds up. The surplus energy integrates as

$$E_{n} = \max\big(0,\ E_{n-1} - P_{e,n}\,\Delta t\big), \qquad \frac{\Omega}{\Omega_0} = \sqrt{1 + \frac{2E}{I\Omega_0^2}},$$

with $I$ the main rotor's polar moment of inertia (`Main Rotor.inertia`): once power is needed again,
the surplus pays for it before the engine does. A rotor speed past the power-off (autorotation) limit
(`Main Rotor.maximum rotor speed`) is warned of, not refused (the power reads low in descents; FIDELITY,
"Operational checks"). The limit is the power-off one: with the engine at idle the rotor is in the
power-off regime, and the 206L, 407 and UH-1 govern at the top of their power-on range, so a power-on
limit would refuse any negative power at all. A steady deficit $P$ reaches it in

$$t = \frac{\tfrac12 I\Omega_0^2\big((\Omega_{max}/\Omega_0)^2 - 1\big)}{|P|},$$

which is the time scale of "sustained" negative power: no fixed duration is assumed.

### 12.1 Vehicle performance estimates

The shipped vehicle files' performance keys are estimates, made the same way for every type so that
the checks are comparable across aircraft. Manufacturers publish neither rotor inertia nor solidity for
these types, and the checks are meant to catch procedures well outside safe practice, not to certify
margins. Each estimate's basis, and what an error in it does to the checks:

- **Rotor, air and weight.** The main and tail rotor radius and tip speed, the air density and
  temperature, and the weight are those of the panam `vehicle.cfg` each sphere database was built
  from, so the flight check and the noise run see the same aircraft. The weight is a representative
  test weight, not the maximum.
- **Drag area $f$.** The level-flight fit from pitch attitudes ([FIDELITY](FIDELITY.md#effective-flat-plate-drag-area)),
  where the 2017 test data cover the type. The AW139, B205 and S-76D keep a 1.2 m² placeholder. A low
  $f$ makes the power read low at speed, which flags negative power early and leaves a torque margin
  optimistic there.
- **Main rotor solidity** $\sigma = N c / (\pi R)$, from the blade chord: the flight manuals' for the
  Robinsons (the mean of their tapered chord), typical published chords for the others. Where no
  chord is known (AW139), from the blade loading at maximum gross weight: across the types whose
  chords are known, $C_T/\sigma$ at maximum gross weight in sea-level standard air is
  $0.072 \pm 0.008$, so $\sigma = C_{T,\max}/0.072$. Profile power is linear in $\sigma$: a 10 %
  error in it moves hover power by 2–3 %.
- **Tail rotor solidity**, likewise from chords. The EC130 B4's Fenestron is taken as a ducted fan of
  10 blades (the type certificate's count) and solidity 0.40; its radius is panam's, itself an
  estimate.
- **Rotor inertia $I$.** None is published for these types. It is read from the autorotative-energy
  plot of Fradenburgh [85] and Leishman [84] as replotted by Scaramuzzino et al. [86],
  $I\Omega^2/(2W)$ against disc loading, at each type's own point (206B, AS350, S-76), or scaled from a
  neighbor at constant rotor-to-gross-mass ratio, $I \propto W R^2$ (R44 and R66 from the R22; 407
  from the AS350's composite rotor; B205 from the UH-1B's published 1660 slug ft²; AW139 from the
  S-76). Two checks hold: the plot gives the AH-1's published 2800 slug ft², and the R22's point
  gives its maximum weight. The time to an overspeed is proportional to $I$, and the estimates are
  uncertain by about ±25 % (plot points) to ±40 % (scaled).
- **Power-off rotor-speed limit**, from the type certificates' [87] power-off maximum as a percentage of
  their 100 % rotor speed; the B205's from the UH-1H operator's limits (339 of 324 rpm), and the AW139's
  110 % from a secondary source. The time to the limit scales with $(\Omega_{max}/\Omega_0)^2 - 1$, so the
  limit matters as much as $I$: 105 % gives half the margin of 110 %.
- **Takeoff power**, the type certificate's takeoff rating, the transmission's where it is the lower
  (206L-3, 407, B205). The twins' all-engine transmission limits were not established, so the AW139
  and S-76D files give none and their torque margin is not reported.
- **Tail arm** $\ell = R + r + 0.3$ m for every type. The tail rotor takes 3–11 % of hover power, so
  a 10 % error in $\ell$ moves the total by under 1 %.

| File | $\sigma$ | $\sigma_{tr}$ | $I$, kg m² (range) | Power-off limit | Takeoff power, kW | $f$, m² |
| --- | --- | --- | --- | --- | --- | --- |
| `RO-44.json` | 0.033 | 0.112 | 350 (250–480) | 108 % | 182.7 | 0.404 |
| `RO-66.json` | 0.038 | 0.117 | 400 (280–550) | 106 % | 201.3 | 0.381 |
| `Be206L3.json` | 0.037 | 0.10 | 1000 (850–1150) | 107 % | 324.4 | 0.694 |
| `B407.json` | 0.065 | 0.12 | 950 (700–1300) | 107 % | 502.6 | 0.67 |
| `AS350.json` (B3) | 0.063 | 0.13 | 950 (800–1150) | 111 % | 535 | 1.05 |
| `EC130.json` (B4) | 0.063 | 0.40, ducted | 950 (800–1150) | 111 % | 536 | 0.747 |
| `B205.json` | 0.046 | 0.105 | 2900 (2300–3700) | 105 % | 820.3 | 1.2 (placeholder) |
| `S-76D.json` | 0.075 | 0.21 | 2230 (1800–3000) | 115 % | — | 1.2 (placeholder) |
| `AW139.json` | 0.098 | 0.20 | 3300 (2500–4500) | 110 % | — | 1.2 (placeholder) |

At a steady 100 kW deficit these give about 0.5 s to the limit for the Robinsons, 1–2 s for the
light turbine singles and the B205, and 3.5–4 s for the AW139 and S-76D.


### 12.2 Margins for a route search

`niceops_route` searches for routes whose flight checks pass, so it needs each check as a continuous
margin $m$, met where $m \ge 0$, rather than as a refusal found after flying. Over the flown states $n$
in each wind checked:

$$m_{VRS} = \min_n f(X_n, Z_n) - 1, \qquad m_{\Omega} = 1 - \frac{(\Omega_{max,flown}/\Omega_0)^2 - 1}{(\Omega_{max}/\Omega_0)^2 - 1},$$

with $f$ the vortex-ring ellipse of §12 (refused exactly where $m_{VRS} \le 0$) and $m_\Omega$ the share of
the rotor's kinetic energy to its power-off limit that the largest surplus leaves unspent (warned of
exactly where $m_\Omega < 0$; it is $1 - E_{max}/(\tfrac12 I\Omega_0^2((\Omega_{max}/\Omega_0)^2-1))$).
Before anything is flown, each straight leg is screened in steady flight with the disc level,
$X = V\cos\gamma/v_h$, $Z = V\sin\gamma/v_h$ at its speed $V$ and the path angle $\gamma$ its end
altitudes set, and the final approach also in the tailwind $w$ along its course, where the air sees
$(V\cos\gamma - w,\ V\sin\gamma)$: a glide shallower than about 28° stays out of the ellipse in calm
air, and it is the tailwind that brings a steep, slow final into it. The operator's limits (height,
areas, path angle, descent rate, time) are margins in their own units. A leg flown to a fix changes speed
from $V_0$ to $V_1$ on the way at the acceleration $a$ (0.5 m/s²), and must come within
$\delta$ = 1 kt of $V_1$; its margin is

$$m_V = 1 - \frac{|V_1'^2 - V_0'^2|}{2 a \ell}, \qquad \ell = \sqrt{c^2 + \Delta z^2} + R\,[\theta - \sin\theta + (\sqrt 2 - 1)(1 - \cos\theta)] + V\tau(1 - \cos\theta) + \ell_0,$$

with $V_1'$ the speed $\delta$ short of $V_1$ and $V_0'$ the start's $\delta$ nearer $V_1$ (after another
leg, which may have missed by as much), $c$ the leg's length and $\Delta z$ its climb, $\theta$ the largest turn onto
it, $V$ the faster of the two speeds, $R = V^2/(g \tan\phi_{max})$, $\tau$ = 6 s and $\ell_0$ = 50 m; an arc has
no turn onto it ($\theta = 0$), and a leg whose fix lies within 1.3 $R$ of that turn's center has $2\pi R$ more, a
circle about the fix. A leg may end still turning, off its own course by up to $\min(\theta,\ 2\arcsin(R/D))$,
with $D$ the distance from its fix to that center (by any angle where $D < 1.3 R$; an arc ends on its tangent), and
$\theta$ and $D$ for the next leg are the worst over those courses. $\ell$ is a generous estimate of the path
flown, meant to make $m_V < 0$ only where the leg cannot make its speed. A leg it passes that still misses its speed when flown has the same margin with
the distance flown for $\ell$. A candidate's violation is

$$v = \sum_i \max\Big(0, -\frac{m_i}{s_i}\Big),$$

each margin over its scale $s_i$ (1 for the checks and the ratios, 0.03 for $m_V$, 100 m for heights,
500 m for a no-overflight area's distance, 60 s for times, 3 dB for a protected place); a candidate that
cannot be flown for any other reason has $v = 10$. The search ranks a feasible candidate by its metric
$J$ and puts every infeasible one after all feasible ones, in order of $v$: key $J$, or $10^6 + 10^3 v$. The
key of the weight above a threshold (below) is $100 J / \sum w_k$, its percent of all the weight.

**Protected places.** A place $p$ with an allowed increase $\Delta_p$ over the baseline's level $L_p^0$, and
a level $Q_p$ under which any change is allowed (0 dB where none is given), has the margin

$$m_p = \max(L_p^0 + \Delta_p,\ Q_p) - L_p,$$

on the levels combined over the weather days, or its smallest over the days where the study is of the
worst one. It is known only once a candidate is scored, and a candidate that breaks a flight limit is
not. One that holds them all and breaks only protected places' limits, by $v$ over those margins, ranks
between the feasible and the rest: key $5 \times 10^5\,(1 + \tfrac{1}{2} v / (1 + v))$.

**Peak power.** A route's highest engine power over the states and winds checked, $P_e$ of §12, is
reported over the takeoff power and warned of above 1; it is not a margin.

**The metrics**, over points of weight $w_k$ (people, or 1 for a place) at levels $L_k$ (SEL or
LAmax, niceops's own at each point):

$$J_{mean} = 10\log_{10}\frac{\sum w_k 10^{L_k/10}}{\sum w_k}, \qquad J_{sum} = 10\log_{10}\sum w_k 10^{L_k/10},$$

the weight at or above a threshold $T$, searched as $\sum w_k / (1 + e^{-(L_k - T)/1\,dB})$, and the
loudest point, searched as $L_{top} + \ln \sum e^{(L_k - L_{top})/1\,dB}$. The smooth forms are what
the search ranks by; the report gives the exact ones.

**The search** is mesh adaptive direct search by default (below), on the unit cube of the route's
coordinates, restarted where it converges from starting points on either side of the straight line.
The methods take the same budget of evaluations and the same keys:

- **CMA-ES** [90]: each candidate clipped to the cube and its key raised by $10^2$ (feasible) or
  $10^3$ (infeasible) times the squared distance clipped.

- **Differential evolution** [91] (DE/rand/1/bin): each target $x_i$ of a population of
  $\max(\lambda, 3n)$ is challenged by the trial that takes $v = x_{r_1} + F (x_{r_2} - x_{r_3})$ in
  each coordinate with probability 0.9 (and in one coordinate surely), $F$ drawn in $[0.5, 1]$ each
  generation; the trial replaces the target where its key is no larger. A coordinate leaving the cube
  is put halfway between the target's and the bound.
- **Mesh adaptive direct search** [92, 93]: the poll is $x_0 \pm \Delta_m\,\mathrm{round}(h_j \Delta_p /
  (\Delta_m \max_i |h_{ij}|))$ for the columns $h_j$ of a Householder matrix $I - 2 u u^T$, $u$ a random
  unit vector, with mesh size $\Delta_m = \Delta_p^2$; a poll that improves the key moves $x_0$ and
  doubles $\Delta_p$ (to 0.5), one that does not halves it, and a success is followed one step further
  along its direction.
- **Bayesian optimization** [94, 95]: Gaussian processes with the Matérn 5/2 kernel and a length per
  coordinate, their hyperparameters at the marginal likelihood's maximum, model the objective $f$ over
  the feasible points and the smallest scaled margin $c = \min_j m_j / s_j$ (clipped to $\pm 2$; an
  unflyable candidate $-1$, unless it missed a speed) over all of them. Each next point maximizes
  $\mathrm{EI}(x)\,P(c(x) > 0)$, with $\mathrm{EI} = \sigma (z \Phi(z) + \phi(z))$,
  $z = (f^* - \mu)/\sigma$, $f^*$ the best feasible objective; before any feasible point, $P(c > 0)$
  alone. The first $2(n + 1)$ points are a Latin hypercube.
- **CMA-ES, then MADS**: CMA-ES's restarts share 80 % of the budget, in whole generations; MADS then
  starts from the candidate with the lowest key of them all, at $\Delta_p = 1/16$, with the rest.
- **Random search**, uniform in the cube, is the reference the others must beat.

**Weather days.** With days $d$ of weight $\omega_d$ (normalized to sum to 1), each candidate is
scored at each point in each day's atmosphere, $L_{k,d}$. The robust mean combines the levels as
energy before the metric is taken,

$$L_k = 10\log_{10}\sum_d \omega_d\, 10^{L_{k,d}/10},$$

and the robust worst ranks by $\max_d J(L_{\cdot,d})$. With one day $L_k = L_{k,1}$ exactly.

**Clusters of points.** With $K$ clusters the search scores at the centroids of a weighted k-means
partition of the points in the local plane [96, 97] (seeded by k-means++, at most 100 Lloyd
iterations), each centroid $\bar x_c = \sum_{k \in c} w_k x_k / W_c$ carrying its members' weight
$W_c = \sum_{k \in c} w_k$. The finalists are scored again at the points. The tool checks the
substitution on 30 candidates by Spearman's rank correlation between the two scores and the RMS of
their difference.

**The time bound.** Before a candidate is flown, its flight time is bounded below by

$$t \ge \sum_\ell \frac{|P_\ell - P_{\ell-1}|}{\max(V_0, V_1, \dots, V_\ell)} + t_{hover},$$

the chords between successive fixes (the start, the free fixes, any lead-in, the intercept fix, the
final approach fix, the braking point and the site) over the fastest speed targeted so far: a guided
leg's ground path is at least its chord, and the speed never exceeds the largest target. Only a
candidate whose bound already exceeds a time limit is refused on it.

**A curved final.** The arc of radius $R$ ends at the final approach fix $F$ tangent to the final
course $\psi$, turning with sense $\sigma = \pm 1$ (right positive). Its center is
$C = F + \sigma R(\cos\psi, -\sin\psi)$ (east, north), and the arc starts at the bearing
$\beta_0 = \beta_F - \sigma\,\min(\ell/R, 150°)$ from $C$, $\beta_F$ the bearing of $F$ and $\ell$
the intercept distance. The lead-in fix lies back along the tangent at the start, $\beta_0 + \sigma 90°$,
by $\max(5r, 1000\ \mathrm{m})$, $r = V^2/(g\tan\phi_{max})$ the turn radius at the intercept speed.
The arc's own bank is $\phi = \arctan(V^2/(gR))$; the prescreen keeps it within $0.85\,\phi_{max}$ at
the faster of the speeds into and out of the arc. An RF leg (`arc_to`) is flown at that bank plus the
bank that closes the course error in 4 s, toward the course $\beta + \sigma(90° + \arctan(e/4V))$
at a radial error $e$ (outward positive) and bearing $\beta$ from the center.

**An allowed fix as the intercept.** With the intercept at a fix $P$, the arc tangent to the final
course at $F$ through $P$ has the radius $R = |P - F|^2 / (2|d|)$, $d = (P - F)\cdot(\cos\psi, -\sin\psi)$
the fix's offset to the right of the final course, and turns toward $P$'s side ($\sigma = \mathrm{sgn}\, d$).
The intercept distance is the arc's length from $P$ to $F$, and the lead-in is as above. A fix within
1 m of the extended final, or one giving $R$ over 30 km, is joined straight. The prescreen refuses a
fix less than 200 m behind $F$ along the final course.

**A late descent.** A leg with a fix altitude $z_f$ below its start $z_0$ holds $z_0$ until it is
$(z_0 - z_f)/\tan\gamma_l + V^2\gamma_l/(g n)$ from its fix (the second term the pushover at the
procedure's pull $n$ = 0.1 g, at the faster of the leg's speeds), then aims at the fix's altitude, with
$\gamma_l = \min(0.9\,\gamma_{max},\ \arcsin(0.9\,\dot h_{max}/V))$ over the limits given, or 5°.

## References

1. Greenwood, E., "Fundamental Rotorcraft Acoustic Modeling from Experiments (FRAME)," Ph.D. Dissertation, Dept. of Aerospace Engineering, University of Maryland, College Park, MD, 2011. http://hdl.handle.net/1903/11518
2. Greenwood, E., and Rau, R., "A Maneuvering Flight Noise Model for Helicopter Mission Planning," *Journal of the American Helicopter Society*, Vol. 65, No. 2, 2020, Paper 022007. https://doi.org/10.4050/JAHS.65.022007
3. Schmitz, F. H., Greenwood, E., Sickenberger, R. D., Gopalan, G., Sim, B. W.-C., Conner, D., Moralez, E., III, and Decker, W. A., "Measurement and Characterization of Helicopter Noise in Steady-State and Maneuvering Flight," *Proceedings of the American Helicopter Society 63rd Annual Forum*, Virginia Beach, VA, May 2007. https://doi.org/10.4050/VFS-F63-000258
4. Greenwood, E., Schmitz, F. H., and Sickenberger, R. D., "A Semiempirical Noise Modeling Method for Helicopter Maneuvering Flight Operations," *Journal of the American Helicopter Society*, Vol. 60, No. 2, 2015, Paper 022007. https://doi.org/10.4050/JAHS.60.022007
5. Watts, M. E., Greenwood, E., Smith, C. D., and Stephenson, J. H., "Noise Abatement Flight Test Data Report," NASA TM-2019-220264, NASA Langley Research Center, Hampton, VA, March 2019.
6. Pascioni, K. A., Greenwood, E., Watts, M. E., Smith, C. D., and Stephenson, J. H., "Medium-Sized Helicopter Noise Abatement Flight Test," *Proceedings of the Vertical Flight Society 76th Annual Forum*, Virtual, October 2020. https://doi.org/10.4050/F-0076-2020-16497
7. Bowyer, A., "Computing Dirichlet Tessellations," *The Computer Journal*, Vol. 24, No. 2, 1981, pp. 162–166. https://doi.org/10.1093/comjnl/24.2.162
8. Watson, D. F., "Computing the n-Dimensional Delaunay Tessellation with Application to Voronoi Polytopes," *The Computer Journal*, Vol. 24, No. 2, 1981, pp. 167–172. https://doi.org/10.1093/comjnl/24.2.167
9. Shewchuk, J. R., "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates," *Discrete & Computational Geometry*, Vol. 18, No. 3, 1997, pp. 305–363. https://doi.org/10.1007/PL00009321
10. Knuth, D. E., *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed., Addison-Wesley, Reading, MA, 1997.
11. "Report on Standard Method of Computing Rotorcraft Noise Contours," ECAC.CEAC Doc 32, 1st ed., European Civil Aviation Conference, Neuilly-sur-Seine, France, May 2026.
12. Page, J. A., Rapoza, A., Oberg, A., Hastings, A., Baker, G., and Shumway, M., "Advanced Acoustic Model (AAM) Technical Reference and User's Guide," Software Manual, Version 3.1, U.S. Department of Transportation, Volpe National Transportation Systems Center, Cambridge, MA, May 2021.
13. Reinsch, C. H., "Smoothing by Spline Functions," *Numerische Mathematik*, Vol. 10, No. 3, 1967, pp. 177–183. https://doi.org/10.1007/BF02162161
14. Snyder, J. P., "Map Projections — A Working Manual," U.S. Geological Survey Professional Paper 1395, U.S. Government Printing Office, Washington, DC, 1987. https://doi.org/10.3133/pp1395
15. "Department of Defense World Geodetic System 1984: Its Definition and Relationships with Local Geodetic Systems," NIMA TR8350.2, 3rd ed., Amendment 1, National Imagery and Mapping Agency, July 1997 (amended January 2000).
16. "Report on Standard Method of Computing Noise Contours around Civil Airports, Volume 2: Technical Guide," ECAC.CEAC Doc 29, 4th ed., European Civil Aviation Conference, Neuilly-sur-Seine, France, December 2016.
17. "Acoustics — Attenuation of Sound during Propagation Outdoors — Part 1: Calculation of the Absorption of Sound by the Atmosphere," ISO 9613-1:1993, International Organization for Standardization, Geneva, 1993.
18. "Noise Standards: Aircraft Type and Airworthiness Certification," Title 14, Code of Federal Regulations, Part 36, Appendix A, "Aircraft Noise Measurement and Evaluation Under § 36.101." URL: https://www.ecfr.gov/current/title-14/part-36 [retrieved 8 October 2026].
19. Zellmann, C., and Wunderli, J. M., "Influence of the Atmospheric Stratification on the Sound Propagation of Single Flights," *Proceedings of INTER-NOISE 2014*, Vol. 249, No. 4, Institute of Noise Control Engineering, Melbourne, Australia, 2014, pp. 3770–3779.
20. Stusnick, E., Plotkin, K. J., and Sutherland, L. C., "Short-Range Acoustic Propagation Model," Wyle Laboratories Research Report WR 85-19, Wyle Laboratories, Arlington, VA, July 1985.
21. Delany, M. E., and Bazley, E. N., "Acoustical Properties of Fibrous Absorbent Materials," *Applied Acoustics*, Vol. 3, No. 2, 1970, pp. 105–116. https://doi.org/10.1016/0003-682X(70)90031-9
22. Miki, Y., "Acoustical Properties of Porous Materials — Modifications of Delany-Bazley Models," *Journal of the Acoustical Society of Japan (E)*, Vol. 11, No. 1, 1990, pp. 19–24. https://doi.org/10.1250/ast.11.19
23. Attenborough, K., and Taherzadeh, S., "Prediction of Outdoor Ground Effect," *Applied Acoustics*, Vol. 242, 2026, Paper 111067. https://doi.org/10.1016/j.apacoust.2025.111067
24. Chien, C. F., and Soroka, W. W., "Sound Propagation Along an Impedance Plane," *Journal of Sound and Vibration*, Vol. 43, No. 1, 1975, pp. 9–20. https://doi.org/10.1016/0022-460X(75)90200-X
25. Chien, C. F., and Soroka, W. W., "A Note on the Calculation of Sound Propagation Along an Impedance Surface," *Journal of Sound and Vibration*, Vol. 69, No. 2, 1980, pp. 340–343. https://doi.org/10.1016/0022-460X(80)90618-5
26. Weideman, J. A. C., "Computation of the Complex Error Function," *SIAM Journal on Numerical Analysis*, Vol. 31, No. 5, 1994, pp. 1497–1518. https://doi.org/10.1137/0731077
27. Ament, W. S., "Toward a Theory of Reflection by a Rough Surface," *Proceedings of the IRE*, Vol. 41, No. 1, 1953, pp. 142–146. https://doi.org/10.1109/JRPROC.1953.274171
28. Chessell, C. I., "Propagation of Noise Along a Finite Impedance Boundary," *Journal of the Acoustical Society of America*, Vol. 62, No. 4, 1977, pp. 825–834. https://doi.org/10.1121/1.381603
29. Daigle, G. A., Embleton, T. F. W., and Piercy, J. E., "Some Comments on the Literature of Propagation near Boundaries of Finite Acoustical Impedance," *Journal of the Acoustical Society of America*, Vol. 66, No. 3, 1979, pp. 918–919. https://doi.org/10.1121/1.383207
30. van Maercke, D., and Defrance, J., "Development of an Analytical Model for Outdoor Sound Propagation Within the Harmonoise Project," *Acta Acustica united with Acustica*, Vol. 93, No. 2, 2007, pp. 201–212.
31. Ostashev, V. E., and Wilson, D. K., *Acoustics in Moving Inhomogeneous Media*, 2nd ed., CRC Press, Boca Raton, FL, 2015. https://doi.org/10.1201/b18922
32. Plovsing, B., "Nord2000. Comprehensive Outdoor Sound Propagation Model. Part 1: Propagation in an Atmosphere without Significant Refraction," DELTA Acoustics & Vibration Report AV 1849/00 (revised), Hørsholm, Denmark, 2006.
33. "Ground-Plane Microphone Configuration for Propeller-Driven Light-Aircraft Noise Measurement," SAE ARP4055A, SAE International, Warrendale, PA, 2020.
34. "Commission Directive (EU) 2015/996 of 19 May 2015 Establishing Common Noise Assessment Methods According to Directive 2002/49/EC of the European Parliament and of the Council," *Official Journal of the European Union*, L 168, 1 July 2015, pp. 1–823.
35. Kephalopoulos, S., Paviotti, M., and Anfosso-Lédée, F., "Common Noise Assessment Methods in Europe (CNOSSOS-EU)," JRC Reference Report EUR 25379 EN, Publications Office of the European Union, Luxembourg, 2012. https://doi.org/10.2788/31776
36. Olsen, H., Tuinstra, M., and van Oosten, N., "D1.5d Rotorcraft Noise Modeling Guidance," Research Project NOISE, EASA.2020.FC.06, Royal Netherlands Aerospace Center (NLR), for the European Union Aviation Safety Agency, Cologne, January 2024.
37. "Commission Delegated Directive (EU) 2021/1226 of 21 December 2020 Amending, for the Purposes of Adapting to Scientific and Technical Progress, Annex II to Directive 2002/49/EC of the European Parliament and of the Council as Regards Common Noise Assessment Methods," *Official Journal of the European Union*, L 269, 28 July 2021, pp. 65–142.
38. Kok, A., and van Beek, A., "Amendments for CNOSSOS-EU: Description of Issues and Proposed Solutions," RIVM Letter Report 2019-0023, National Institute for Public Health and the Environment, Bilthoven, Netherlands, 2019. https://doi.org/10.21945/RIVM-2019-0023
39. "Propagation by Diffraction," Recommendation ITU-R P.526-16, International Telecommunication Union, Geneva, November 2025.
40. Olver, F. W. J., Olde Daalhuis, A. B., Lozier, D. W., et al. (eds.), "NIST Digital Library of Mathematical Functions," Release 1.2.8, National Institute of Standards and Technology, 15 September 2026. URL: https://dlmf.nist.gov/ [retrieved 8 October 2026].
41. Press, W. H., Teukolsky, S. A., Vetterling, W. T., and Flannery, B. P., *Numerical Recipes in C: The Art of Scientific Computing*, 2nd ed., Cambridge University Press, Cambridge, 1992, Sec. 6.9.
42. Sommerfeld, A., "Mathematische Theorie der Diffraction," *Mathematische Annalen*, Vol. 47, Nos. 2–3, 1896, pp. 317–374. https://doi.org/10.1007/BF01447273
43. Li, K. M., and Lai, C. Y. C., "A Note on Noise Propagation in Street Canyons," *Journal of the Acoustical Society of America*, Vol. 126, No. 2, 2009, pp. 644–655. https://doi.org/10.1121/1.3158599
44. Kouyoumjian, R. G., and Pathak, P. H., "A Uniform Geometrical Theory of Diffraction for an Edge in a Perfectly Conducting Surface," *Proceedings of the IEEE*, Vol. 62, No. 11, 1974, pp. 1448–1461. https://doi.org/10.1109/PROC.1974.9651
45. Keller, J. B., "Geometrical Theory of Diffraction," *Journal of the Optical Society of America*, Vol. 52, No. 2, 1962, pp. 116–130. https://doi.org/10.1364/JOSA.52.000116
46. Bowman, J. J., Senior, T. B. A., and Uslenghi, P. L. E. (eds.), *Electromagnetic and Acoustic Scattering by Simple Shapes*, North-Holland, Amsterdam, 1969, Ch. 6.
47. Pierce, A. D., *Acoustics: An Introduction to Its Physical Principles and Applications*, 3rd ed., ASA Press/Springer, Cham, Switzerland, 2019. https://doi.org/10.1007/978-3-030-11214-1
48. Filon, L. N. G., "On a Quadrature Formula for Trigonometric Integrals," *Proceedings of the Royal Society of Edinburgh*, Vol. 49, 1930, pp. 38–47. https://doi.org/10.1017/S0370164600026262
49. Svensson, U. P., Fred, R. I., and Vanderkooy, J., "An Analytic Secondary Source Model of Edge Diffraction Impulse Responses," *Journal of the Acoustical Society of America*, Vol. 106, No. 5, 1999, pp. 2331–2344.
50. Svensson, U. P., Calamia, P. T., and Nakanishi, S., "Frequency-Domain Edge Diffraction for Finite and Infinite Edges," *Acta Acustica united with Acustica*, Vol. 95, No. 3, 2009, pp. 568–572.
51. Biot, M. A., and Tolstoy, I., "Formulation of Wave Propagation in Infinite Media by Normal Coordinates with an Application to Diffraction," *Journal of the Acoustical Society of America*, Vol. 29, No. 3, 1957, pp. 381–391.
52. Huybrechs, D., and Vandewalle, S., "On the Evaluation of Highly Oscillatory Integrals by Analytic Continuation," *SIAM Journal on Numerical Analysis*, Vol. 44, No. 3, 2006, pp. 1026–1048. https://doi.org/10.1137/050636814
53. Collins, M. D., "A Split-Step Padé Solution for the Parabolic Equation Method," *Journal of the Acoustical Society of America*, Vol. 93, No. 4, 1993, pp. 1736–1742. https://doi.org/10.1121/1.406739
54. Forssén, J., Hornikx, M., Botteldooren, D., Wei, W., Van Renterghem, T., and Ögren, M., "A Model of Sound Scattering by Atmospheric Turbulence for Use in Noise Mapping Calculations," *Acta Acustica united with Acustica*, Vol. 100, No. 5, 2014, pp. 810–815. https://doi.org/10.3813/AAA.918760
55. Salomons, E. M., *Computational Atmospheric Acoustics*, Kluwer Academic Publishers, Dordrecht, 2001. https://doi.org/10.1007/978-94-010-0660-6
56. Stull, R. B., *An Introduction to Boundary Layer Meteorology*, Kluwer Academic Publishers, Dordrecht, 1988. https://doi.org/10.1007/978-94-009-3027-8
57. Wieringa, J., "Updating the Davenport Roughness Classification," *Journal of Wind Engineering and Industrial Aerodynamics*, Vol. 41, Nos. 1–3, 1992, pp. 357–368. https://doi.org/10.1016/0167-6105(92)90434-C
58. "Guide to Instruments and Methods of Observation," WMO-No. 8, 2024 ed., World Meteorological Organization, Geneva, 2024.
59. "Erste Allgemeine Verwaltungsvorschrift zum Bundes-Immissionsschutzgesetz (Technische Anleitung zur Reinhaltung der Luft — TA Luft)," 27 February 1986, *Gemeinsames Ministerialblatt*, No. 7, 28 February 1986, p. 95.
60. "Meteorological Monitoring Programs for Nuclear Power Plants," Regulatory Guide 1.23, Rev. 1, U.S. Nuclear Regulatory Commission, Office of Nuclear Regulatory Research, Washington, DC, March 2007.
61. Wieringa, J., "Representative Roughness Parameters for Homogeneous Terrain," *Boundary-Layer Meteorology*, Vol. 63, No. 4, 1993, pp. 323–363. https://doi.org/10.1007/BF00705357
62. Efron, B., and Tibshirani, R. J., *An Introduction to the Bootstrap*, Chapman & Hall, New York, 1993. https://doi.org/10.1201/9780429246593
63. Salomons, E., van Maercke, D., Defrance, J., and de Roo, F., "The Harmonoise Sound Propagation Model," *Acta Acustica united with Acustica*, Vol. 97, No. 1, 2011, pp. 62–74. https://doi.org/10.3813/AAA.918387
64. Plovsing, B., "Nord2000. Comprehensive Outdoor Sound Propagation Model. Part 2: Propagation in an Atmosphere with Refraction," DELTA Acoustics & Vibration Report AV 1851/00 (revised), Hørsholm, Denmark, 2006.
65. Fock, V. A., *Electromagnetic Diffraction and Propagation Problems*, International Series of Monographs on Electromagnetic Waves, Vol. 1, Pergamon Press, Oxford, 1965.
66. van Maercke, D., and Salomons, E., "The Harmonoise Sound Propagation Model: Further Developments and Comparison with Other Models," *Proceedings of NAG/DAGA 2009 International Conference on Acoustics*, Deutsche Gesellschaft für Akustik, Berlin, 2009, pp. 1622–1625.
67. Collins, M. D., "A Self-Starter for the Parabolic Equation Method," *Journal of the Acoustical Society of America*, Vol. 92, No. 4, 1992, pp. 2069–2074. https://doi.org/10.1121/1.405258
68. Gilbert, K. E., Raspet, R., and Di, X., "Calculation of Turbulence Effects in an Upward-Refracting Atmosphere," *Journal of the Acoustical Society of America*, Vol. 87, No. 6, 1990, pp. 2428–2437. https://doi.org/10.1121/1.399088
69. Attenborough, K., Taherzadeh, S., Bass, H. E., Di, X., Raspet, R., Becker, G. R., Güdesen, A., Chrestman, A., Daigle, G. A., L'Espérance, A., Gabillet, Y., Gilbert, K. E., Li, Y. L., White, M. J., Naz, P., Noble, J. M., and van Hoof, H. A. J. M., "Benchmark Cases for Outdoor Sound Propagation Models," *Journal of the Acoustical Society of America*, Vol. 97, No. 1, 1995, pp. 173–191. https://doi.org/10.1121/1.412302
70. Yee, K. S., "Numerical Solution of Initial Boundary Value Problems Involving Maxwell's Equations in Isotropic Media," *IEEE Transactions on Antennas and Propagation*, Vol. 14, No. 3, 1966, pp. 302–307. https://doi.org/10.1109/TAP.1966.1138693
71. Roden, J. A., and Gedney, S. D., "Convolution PML (CPML): An Efficient FDTD Implementation of the CFS–PML for Arbitrary Media," *Microwave and Optical Technology Letters*, Vol. 27, No. 5, 2000, pp. 334–339.
72. Mommertz, E., "Determination of Scattering Coefficients from the Reflection Directivity of Architectural Surfaces," *Applied Acoustics*, Vol. 60, No. 2, 2000, pp. 201–203.
73. "Electroacoustics — Sound Level Meters — Part 1: Specifications," IEC 61672-1:2013, Ed. 2.0, International Electrotechnical Commission, Geneva, 2013.
74. "Airport Noise Compatibility Planning," Title 14, Code of Federal Regulations, Part 150, Appendix A, "Noise Exposure Maps." URL: https://www.ecfr.gov/current/title-14/part-150 [retrieved 8 October 2026].
75. "Directive 2002/49/EC of the European Parliament and of the Council of 25 June 2002 Relating to the Assessment and Management of Environmental Noise," *Official Journal of the European Communities*, L 189, 18 July 2002, pp. 12–25.
76. "Noise Standards: Definitions," California Code of Regulations, Title 21, Sec. 5001.
77. "Environmental Protection, Volume I — Aircraft Noise," Annex 16 to the Convention on International Civil Aviation, 8th ed., International Civil Aviation Organization, Montréal, July 2017.
78. "Noise Standards: Aircraft Type and Airworthiness Certification," Advisory Circular AC 36-4D, Federal Aviation Administration, Washington, DC, 12 October 2017.
79. Valente, V. T., "Multiple Rotor Acoustic Control," Ph.D. Dissertation, Department of Aerospace Engineering, The Pennsylvania State University, University Park, PA, 2024.
80. Atkinson, F. V., "On Sommerfeld's Radiation Condition," *Philosophical Magazine*, Series 7, Vol. 40, No. 305, 1949, pp. 645–651.
81. Wilcox, C. H., "A Generalization of Theorems of Rellich and Atkinson," *Proceedings of the American Mathematical Society*, Vol. 7, No. 2, 1956, pp. 271–276.
82. Shirey, J. S., Brentner, K. S., and Chen, H.-N., "A Validation Study of the PSU-WOPWOP Rotor Noise Prediction System," AIAA Paper 2007-1240, 45th AIAA Aerospace Sciences Meeting, Reno, NV, January 2007.
83. Johnson, W., "Model for Vortex Ring State Influence on Rotorcraft Flight Dynamics," NASA/TP-2005-213477, December 2005.
84. Leishman, J. G., *Principles of Helicopter Aerodynamics*, 2nd ed., Cambridge University Press, 2006.
85. Fradenburgh, E. A., "A Simple Autorotative Flare Index," *Journal of the American Helicopter Society*, Vol. 29, No. 3, 1984, pp. 73–74.
86. Scaramuzzino, P. F., et al., "Effects of Autorotative Flare Index Variation on Helicopter Flight Dynamics in Autorotation," 45th European Rotorcraft Forum, Warsaw, 2019.
87. European Union Aviation Safety Agency, Type-Certificate Data Sheets R.008 (AS350, EC130), IM.R.113 (S-76), IM.R.121 (R44), IM.R.507 (R66) and IM.R.512 (Bell 206L, 407).
88. Prouty, R. W., *Helicopter Performance, Stability, and Control*, Krieger, 1995.
89. Johnson, W., *Helicopter Theory*, Princeton University Press, 1980.
90. Hansen, N., "The CMA Evolution Strategy: A Tutorial," arXiv:1604.00772, 2016.
91. Storn, R., and Price, K., "Differential Evolution – A Simple and Efficient Heuristic for Global Optimization over Continuous Spaces," *Journal of Global Optimization*, Vol. 11, No. 4, 1997, pp. 341–359. https://doi.org/10.1023/A:1008202821328
92. Audet, C., and Dennis, J. E., Jr., "Mesh Adaptive Direct Search Algorithms for Constrained Optimization," *SIAM Journal on Optimization*, Vol. 17, No. 1, 2006, pp. 188–217. https://doi.org/10.1137/040603371
93. Abramson, M. A., Audet, C., Dennis, J. E., Jr., and Le Digabel, S., "OrthoMADS: A Deterministic MADS Instance with Orthogonal Directions," *SIAM Journal on Optimization*, Vol. 20, No. 2, 2009, pp. 948–966. https://doi.org/10.1137/080716980
94. Jones, D. R., Schonlau, M., and Welch, W. J., "Efficient Global Optimization of Expensive Black-Box Functions," *Journal of Global Optimization*, Vol. 13, No. 4, 1998, pp. 455–492. https://doi.org/10.1023/A:1008306431147
95. Gardner, J. R., Kusner, M. J., Xu, Z., Weinberger, K. Q., and Cunningham, J. P., "Bayesian Optimization with Inequality Constraints," *Proceedings of the 31st International Conference on Machine Learning*, PMLR 32(2), 2014, pp. 937–945.
96. Arthur, D., and Vassilvitskii, S., "k-means++: The Advantages of Careful Seeding," *Proceedings of the 18th Annual ACM-SIAM Symposium on Discrete Algorithms*, New Orleans, LA, 2007, pp. 1027–1035.
97. Lloyd, S. P., "Least Squares Quantization in PCM," *IEEE Transactions on Information Theory*, Vol. 28, No. 2, 1982, pp. 129–137. https://doi.org/10.1109/TIT.1982.1056489
