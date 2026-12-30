#pragma once

// Port of sphere_database.d.  Loads a netCDF noise database (.nod): one group
// per operating condition (mu advance ratio, gamma flight path angle, CT
// thrust coefficient), each holding scattered (phi, theta) channels of dBA
// level and EAA excess-attenuation factor.  eval() computes ground level:
// geometry -> sphere angles (lookup_angles), barycentric interpolation between
// operating conditions, periodic bilinear interpolation on the sphere grid,
// then spherical spreading and excess attenuation, EAA * (range - r_sphere) /
// 1000 -- EAA being the total A-weighted attenuation over the 1000 m reference
// distance the database was built at.  No ground effect: see --ground_effect,
// which is on the spectral path.  Only same_grid == true databases are
// supported (interpolation path is unimplemented).

#include <array>
#include <cstdint>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <complex>

#include "ground_effect.hpp"
#include "plate_receiver.hpp"
#include "propagation.hpp"
#include "source_coherence.hpp"
#include "util/constants.hpp"
#include "vec3.hpp"

#include "condition_selection.hpp"
#include "interpolator.hpp"

namespace niceops {

// Which velocity a database's flight conditions -- mu, the path angle and the
// sphere's azimuth reference -- were taken from: the aircraft's over the
// ground, or its through the air.  Recorded at the root of the database as the
// text attribute speed_reference; see Database::speed_reference().
enum class SpeedReference
{
    ground,
    air,
};

// "ground" or "air"; nullopt for anything else.
std::optional<SpeedReference> parse_speed_reference(const std::string& name);
const char* to_string(SpeedReference reference);

// What a database's sphere azimuth is measured from: the flight track -- the
// velocity its flight conditions take (see SpeedReference), projected into the
// tip-path plane -- or the nose's heading, which in a crosswind sits a crab
// angle off it.  Recorded at the root as the text attribute azimuth_reference;
// see Database::azimuth_reference().  It sets which nose a run defaults to
// (--nose).
enum class AzimuthReference
{
    track,
    heading,
};

// "track" or "heading"; nullopt for anything else.
std::optional<AzimuthReference> parse_azimuth_reference(const std::string& name);
const char* to_string(AzimuthReference reference);

// Which flight path angle a database's spheres are filed at, and which axes they
// are in: `effective`, the velocity's angle to the plane normal to the mean
// acceleration plus gravity's reaction, with that plane's axes -- a state's own
// under --qsam (THEORY 2.1 and 2.4); or `geometric`, the angle to the horizontal
// in level axes.  They differ only where the aircraft that made a sphere was
// accelerating.  Recorded at the root as the text attribute
// flight_path_angle_reference; see Database::path_angle_reference().
enum class PathAngleReference
{
    geometric,
    effective,
};

// "geometric" or "effective"; nullopt for anything else.
std::optional<PathAngleReference> parse_path_angle_reference(const std::string& name);
const char* to_string(PathAngleReference reference);

// Where a sphere's operating condition came from, as panam records it in each
// group's text attribute condition_origin: measured in flight, extended to a
// steeper or shallower flight path angle than any measured one, or a hover
// synthesized from a sphere outside the build.  A group without the attribute
// is taken as measured, which every database written before panam recorded it
// is.
enum class ConditionOrigin : unsigned char
{
    measured,
    extended_flight_path_angle,
    synthesized_hover,
};
inline constexpr std::size_t condition_origin_count = 3;

// panam's names for them; nullopt for anything else.
std::optional<ConditionOrigin> parse_condition_origin(const std::string& name);
const char* to_string(ConditionOrigin origin);

// The frame a database's spheres are written in (root attribute sphere_frame;
// absent means level).  Level is NICEOPS's, PANAM's and NORAH2's: theta from
// the velocity projected into the tip-path plane, which is horizontal in steady
// flight.  Flight path is AAM's and WOPWOP's: theta from the velocity itself,
// with the sphere's up perpendicular to it in the plane of the velocity and the
// tip-path plane normal, so a climbing sphere is pitched nose-up by its flight
// path angle.  See flight_path_sphere_frame.
enum class SphereFrameKind
{
    level,
    flight_path,
};

// "level" or "flight_path"; nullopt for anything else.
std::optional<SphereFrameKind> parse_sphere_frame(const std::string& name);

// Whether the database file at `path` records its vehicle at the root (it
// records air_density_kg_m3, which panam writes with the rotor and the weight),
// read without loading it: what a run given no -v takes in place of the default
// vehicle file (database_vehicle, state_condition.hpp, which refuses a record
// that is not whole), for the manifest before any database is loaded.
bool database_records_vehicle(const std::string& path);
const char* to_string(SphereFrameKind frame);

// Whether a database's band spectrum (and dBA) already holds its pure tones
// (root attribute band_content; absent means total, as every database before
// format 2), or holds only the broadband the tones were separated from.
enum class BandContent
{
    total,
    broadband,
};

std::optional<BandContent> parse_band_content(const std::string& name);
const char* to_string(BandContent content);

// The axes a database's operating conditions are given in (root attribute
// condition_axes; absent means helicopter).  A helicopter's are advance ratio,
// flight path angle and thrust coefficient.  A multirotor's are momentum
// similarity's (THEORY 2.1): the in-plane and axial air speed over the hover
// induced velocity, x and z, and the hover tip Mach number M_h.  Database keeps
// either in the same three slots: condition(i)[0..2] is (mu, gamma, C_T) or
// (x, z, M_h).
enum class ConditionAxes
{
    helicopter,
    multirotor,
};

// Which density a database's thrust coefficient axis was formed with (root
// attribute thrust_coefficient_density; absent means vehicle): the vehicle
// file's, or each run's own air (--condition_density atmosphere).
enum class ThrustCoefficientDensity
{
    vehicle,
    run,
};

std::optional<ThrustCoefficientDensity> parse_thrust_coefficient_density(const std::string& name);
const char* to_string(ThrustCoefficientDensity density);

// How a pure-tone source's phase is referenced (each source subgroup's
// attribute phase_reference, format 2): to its rotor's azimuth, the stored
// value being A e^(-i m psi_ref), so sources on one shaft rate combine
// coherently; between directions only, up to one constant per tone; or not at
// all (amplitudes only).
enum class PhaseReference
{
    rotor_azimuth,
    relative,
    none,
};

std::optional<PhaseReference> parse_phase_reference(const std::string& name);
const char* to_string(PhaseReference reference);


// Bilinear interpolation on the sphere grid.  A cell whose knots come in
// decreasing order wraps the seam of a periodic axis: with `x_period` set, its
// upper knot is one period past x2 and x is read into the cell.  Without a
// period the knots are simply swapped, as before.
double periodic_bilinear_interp(double q11, double q12, double q21, double q22,
        double x1, double x2, double y1, double y2, double x, double y,
        double x_period = 0.0);

// Find the pair of grid indices bracketing val (wrapping around the ends)
std::array<std::size_t, 2> bracket(const std::vector<double>& a, double val);

// One axis of the sphere grid: the sorted unique angles, plus the spacing when
// the axis turns out to be uniform (every shipped database's is).  Knowing the
// spacing turns bracket() into a multiply and a compare rather than a binary
// search -- eval brackets twice, so a default run does that ~190 million times,
// and the searches were around a third of the evaluation loop.
class GridAxis
{
public:
    void reset(std::vector<double> values);

    // Make the axis periodic (phi: 360 degrees).  The cell across the seam then
    // runs from the last knot up to the first knot one period on, and a value
    // past either end is read into the axis before it is located.  Without a
    // period the seam is never crossed.
    void set_period(double period);

    const std::vector<double>& values() const
    {
        return values_;
    }

    std::size_t size() const
    {
        return values_.size();
    }

    double operator[](std::size_t i) const
    {
        return values_[i];
    }

    // Identical in every case to bracket(values(), val).
    std::array<std::size_t, 2> bracket(double val) const;

    // Where `val` sits on the axis: the same bracketing pair bracket() returns,
    // plus how far along the cell it lies.  `fraction` is the weight the
    // bilinear interpolation puts on `hi`, so the weight on `lo` is 1 -
    // fraction; that is exactly what periodic_bilinear_interp() derives from
    // the two knot values, wrap-around included, and
    // tests/test_sphere_database.cpp sweeps the two against each other.
    //
    // It exists because eval() wants the weights, not the knots: on a uniform
    // axis both indices and the fraction fall out of one multiply, where going
    // through bracket() meant four more loads from values_, four subtractions
    // and a divide by the cell area.
    struct Cell
    {
        std::size_t lo;
        std::size_t hi;
        double fraction;
    };

    Cell locate(double val) const;

private:
    std::vector<double> values_;
    double first_ = 0.0;
    // Period of a periodic axis, or 0 when the axis does not wrap.
    double period_ = 0.0;
    // Reciprocal of the uniform spacing, or 0 when the axis is not uniform and
    // the binary search has to be used after all.
    double inv_step_ = 0.0;
    // Set only when every knot sits within a few ULP of where a perfectly
    // uniform axis would put it -- tighter than inv_step_'s tolerance, because
    // locate() derives the interpolation weight from the spacing rather than
    // from the knots and so has no chance to correct for a knot that is merely
    // close.  Every shipped database's axes are exact multiples of 10 and 5
    // degrees and take this path.
    bool exactly_uniform_ = false;
};

double clamp01(double x);

// acos with its argument clamped into [-1, 1], so round-off just past the ends
// does not produce NaN.
double acosc(double x);

// The sphere's orientation at one instant: the unit TPP normal, the "nose"
// (velocity projected into the TPP) and starboard; in a flight-path frame
// (flight_path_sphere_frame) the nose is the velocity itself and `normal` the
// TPP normal's part perpendicular to it.  None of it depends on where the
// observer is, so it is built once per trajectory state and reused across the
// whole observer grid.
struct SphereFrame
{
    Vec3 normal;    // n, unit TPP normal
    Vec3 nose;      // vn, velocity projected into the TPP, unit
    Vec3 starboard; // pn = vn x n
};

SphereFrame sphere_frame(const Vec3& velocity, const Vec3& normal);

// Orthonormal complex spherical harmonics Y_l^k(polar, azimuth) with the
// Condon-Shortley phase, l <= degree <= 17, into out[l (l + 1) + k] for k = -l..l
// (a lower degree's are a prefix): the rotating modes' basis (THEORY 4.4).
void spherical_harmonics(int degree, double polar, double azimuth, std::complex<double>* out);

// The frame of a flight-path sphere (SphereFrameKind::flight_path): the nose is
// the velocity itself, climb included, and the sphere's up (`normal`) the TPP
// normal's part perpendicular to it.  In level flight with a level TPP that is
// sphere_frame's frame.  With no velocity, or one along the TPP normal (a
// vertical climb), it is sphere_frame's, which falls back the same way; a run's
// nose at hover is already the heading (nose_direction).
SphereFrame flight_path_sphere_frame(const Vec3& velocity, const Vec3& normal);

// Sphere angles (phi, theta in degrees) of an already-normalized propagation
// direction.  phi runs over the whole circle: a direction above the tip-path
// plane reads the database's upper half.  `fold_upper` reads the mirror image
// instead, for a database that stores no upper half (see
// Database::upper_hemisphere_measured()).
std::array<double, 2> lookup_angles(const SphereFrame& frame, const Vec3& direction,
        bool fold_upper = false);

// Sphere angles (phi, theta in degrees) of the propagation direction
std::array<double, 2> lookup_angles(const Vec3& source,
        const Vec3& velocity, const Vec3& normal,
        const Vec3& observer);

// Repair the azimuth labels of a sphere written by a pre-versioned builder
// (database_version < 1), whose upper surface was completed with `-phi` instead
// of `180 - phi`.  Rewrites the mirrored half of `phis_scattered` in place and
// returns true if the sphere needed repair.  Leaves anything that does not match
// the broken shape untouched.
bool repair_legacy_hover_directivity(std::vector<double>& phis_scattered);

// Faithful port of D's std.math.approxEqual(value, reference, maxRelDiff,
// maxAbsDiff): relative term is against `reference`, defaults 1e-2 / 1e-5.
bool approx_equal(double value, double reference, double max_rel_diff = 1e-2,
        double max_abs_diff = 1e-5);

// An upper bound on the ground level a trajectory state can produce at an
// observer, good enough to prove that the state cannot hold the peak of that
// observer's time history -- without evaluating it.
//
// This is what lets the observer loop find the peak and then the 10-dB-down
// interval without evaluating every emission time.  The interval runs from the
// first to the last sample within 10 dB of the peak (ten_db_down_interval), so
// the bound serves twice: to be sure the peak found is the real one, and to
// skip states it proves are below the threshold while scanning in from either
// end for the interval's first and last samples.
//
// The bound is `max sphere level in this direction - spherical spreading`.
// Dropping the excess attenuation is what makes it an upper bound, and that is
// only true when no excess attenuation factor in the database is negative --
// `usable` is false when one is, and the caller must then evaluate everything.
//
// Binning by direction is what makes it tight enough to be worth having.  The
// whole-sphere maximum is 11.4 dB above the level actually seen, at the median,
// which is *wider than the 10 dB window*: the peak search would then reach
// outside the window and there would be nothing to save.  Splitting the sphere
// into bins of (theta, azimuth) brings the median slack to 8.6 dB, under the
// window, and the peak search collapses inside it.
class DirectionBounds
{
public:
    // Bins along the sphere's theta axis, and azimuth sectors across it.
    static constexpr int theta_bins = 16;
    static constexpr int azimuth_bins = 8;
    static constexpr int bin_count = theta_bins * azimuth_bins;

    // Which bin a propagation direction falls in, from the *unnormalized* dot
    // products with the sphere frame and the squared range.
    //
    // Deliberately free of both a square root and any inverse trig: a state
    // this rejects is never evaluated, so everything spent here is overhead on
    // the rejection.  The azimuth test is scale-free already, and the theta bin
    // uses along^2/r^2, which needs one divide where the angle would need a
    // root and an acos.
    static int bin(double along, double up, double across, double squared_range);

    // The narrowest theta bin and the azimuth sector width, both in degrees --
    // what Database::direction_bounds pads the stencil by.  They live here with
    // bin() so that changing the binning scheme is one edit rather than three.
    static double narrowest_theta_bin_degrees();

    static constexpr double azimuth_bin_degrees()
    {
        return 180.0 / azimuth_bins;
    }

    bool usable() const
    {
        return usable_;
    }

    // 10^(bound/10) * r_sphere^2 for the state's blend in this direction, so
    // the test "bound >= level" is "numerator >= 10^(level/10) * range^2" and
    // the hot path needs no logarithm.
    double numerator(std::size_t state, int bin_index) const
    {
        return numerators_[blend_of_state_[state] * bin_count + bin_index] * state_scale_[state];
    }

private:
    friend class Database;
    std::vector<double> numerators_;
    std::vector<std::size_t> blend_of_state_;
    // 10^(level_correction_db/10) per state.  The fixed_load_factor correction
    // shifts every direction and band alike, so it factors out of the table;
    // keeping it in the grouping key made nearly every state its own group,
    // since it varies continuously with CT.
    std::vector<double> state_scale_;
    bool usable_ = false;
};

// What Database::spectral_direction_bounds keeps between trajectories scored against one database
// (a route search's): for one set of band gains, each condition's weighted spectrum levels and each
// blend's bound row, which depend on nothing else.  New gains start it afresh.  Not thread safe.
struct DirectionBoundsCache
{
    std::vector<double> gains;
    std::vector<std::array<int, 2>> home;
    std::vector<double> spectrum_level;
    std::vector<char> spectrum_has_empty, condition_done;
    std::map<std::vector<std::size_t>, std::vector<double>> rows; // by blend indices, numerators
};

namespace detail {

// tan of each azimuth sector edge, so the sector test in bin() is a multiply
// and a compare rather than an atan2.  An inline variable rather than a
// function-local static: bin() runs ~94 million times a run and a function
// static would test its guard on every one of them.
inline const std::array<double, DirectionBounds::azimuth_bins / 2 - 1> azimuth_edge_tangents = [] {
    std::array<double, DirectionBounds::azimuth_bins / 2 - 1> edges {};
    for (std::size_t k = 0; k < edges.size(); k++)
        edges[k] = std::tan(pi * static_cast<double>(k + 1) / DirectionBounds::azimuth_bins);
    return edges;
}();

} // namespace detail

// Defined here rather than in the .cpp because the observer loop calls it ~94
// million times from another translation unit: out of line it inlines only when
// NICEOPS_LTO is on and the toolchain supports it, and it is fifteen
// instructions that should never depend on a build option.
inline int DirectionBounds::bin(double along, double up, double across, double squared_range)
{
    // Theta: uniform in along^2, which is the square of the cosine, so no root.
    // The sign of `along` picks the hemisphere.
    constexpr int half_theta = theta_bins / 2;
    int theta_index = static_cast<int>((along * along / squared_range) * half_theta);
    if (theta_index > half_theta - 1)
        theta_index = half_theta - 1;
    theta_index = along >= 0.0 ? half_theta + theta_index : half_theta - 1 - theta_index;

    // Azimuth: |across| against |up| scaled by tan of each sector edge, which
    // needs neither the angle nor a normalized direction.
    constexpr int half_azimuth = azimuth_bins / 2;
    const double magnitude = std::fabs(across);
    const double reference = std::fabs(up);
    int sector = 0;
    while (sector < half_azimuth - 1
            && magnitude > reference * detail::azimuth_edge_tangents[sector])
        sector++;
    return theta_index * azimuth_bins
            + (across >= 0.0 ? half_azimuth + sector : half_azimuth - 1 - sector);
}

// How a format 2 database's tones blend between operating conditions
// (--tone_blend; THEORY 4.4): complex amplitudes, mean-square pressure or dB;
// `database` (an option only, resolved per tone at load) is complex for a tone
// locked to its rotor and resolved, unless the database's
// tone_phase_across_conditions is independent, else energy.
enum class ToneBlend
{
    database,
    db,
    complex,
    energy,
};

std::optional<ToneBlend> parse_tone_blend(const std::string& name);
const char* to_string(ToneBlend blend);

// What the loader does with the cells its screen finds suspect (see
// Database::screen_suspect_cells).  At namespace scope for the reason
// BlendOptions is: a nested struct with member initializers cannot be a
// defaulted argument of its enclosing class's constructor.
struct DatabaseLoadOptions
{
    // Write every suspect entry to this CSV (empty: none).
    std::string screen_file;
    // Drop the suspect entries, as gating drops a direction, instead of only
    // warning about them.
    bool mask_suspect_cells = false;
    // Whether the caller evaluates a format 2 database's pure tones (niceops's
    // run does, tones.hpp).  For one that does not, a database whose tones are not
    // in its band spectrum (band_content broadband) is refused, and one whose are
    // (total) warns that it runs on its bands alone.
    bool tones_evaluated = false;
    // Whether to precompute each tone's first-order near-field term, Lap[D A] on
    // the grid (ToneSource::near_field; THEORY 4.4): --tone_near_field on.
    bool tone_near_field = false;
    // How a tone's conditions blend (--tone_blend; THEORY 4.4): by the tone
    // (ToneSource::blend), or one blend forced.
    ToneBlend tone_blend = ToneBlend::database;
    // Read a phased tone between the grid's nodes from rotating modes fitted to
    // it (--tone_interpolation modes); false keeps the grid's interpolation.
    bool tone_modes = true;
    // --source_radius, m: Database::source_radius (0: the sphere radius).
    double source_radius = 0.0;
};

// One pure-tone source of a format 2 database (a rotor): a subgroup of every
// condition group, named by its tag, holding its shaft-order tones over the
// database's (phi, theta) grid.
struct ToneSource
{
    std::string tag;
    // Sources held at a fixed phase to each other share a group; empty is a
    // free-running source, which adds in energy with every other.
    std::string sync_group;
    PhaseReference phase_reference = PhaseReference::none;
    // Each tone's shaft order m, the same at every condition.
    std::vector<int> harmonics;
    // Per condition: the hub (m, in the sphere frame: forward, starboard, up)
    // and the shaft rate (rad/s, signed by the sense of rotation).
    std::vector<std::array<double, 3>> centers;
    std::vector<double> shaft_rates;
    // Per condition, the rotor azimuth (degrees, in its own sense of rotation)
    // its phases were locked to (the source's optional azimuth), NaN where the
    // file does not say: the default of --rotor_azimuth, so that a database
    // evaluated as it stands keeps the phasing its rotors were predicted with.
    std::vector<double> azimuths_deg;
    // The tones' emission-frame frequencies, Hz: [condition * tones + tone].
    std::vector<double> frequencies;
    // The complex pressure amplitude of each tone in each grid cell, relative to
    // the reference pressure at the sphere radius: 10^(dB/20) e^(i phase), zero
    // where the file holds no level.  [(condition * cells + cell) * tones +
    // tone], cell = i_phi * n_theta + i_theta over the database's sorted grid.
    std::vector<std::complex<float>> amplitudes;
    // Per tone, 1 where the grid does not resolve its phase (a step of more than
    // 90 degrees between neighboring cells within 20 dB of its peak, at any
    // condition): such a tone is to be summed in energy.
    std::vector<char> energy_only;
    // Per tone, the order n its phase is unwound by before it is interpolated:
    // the stored amplitude times exp(-i n alpha), alpha the grid direction's
    // azimuth about the sphere frame's up axis toward starboard, and the result
    // times exp(+i n alpha) at the direction evaluated.  n = sign(shaft rate) m,
    // a shaft-order tone's winding about its own shaft, or 0 where the wound
    // phase is the smoother of the two on this grid (Database::load_tone_sources).
    std::vector<int> unwind_order;
    // Per condition, a multirotor database's |shaft rate| over the hover tip
    // speed's shaft rate Omega_h at that condition (speed_ratio); empty for a
    // helicopter database.
    std::vector<double> speed_ratios;
    // With DatabaseLoadOptions::tone_near_field, each tone's first-order
    // near-field term Lap[D A] (THEORY 4.4), laid out as `amplitudes` and in its
    // units, D = 1 - M.n for the condition's flight Mach number M: the field at
    // range R is A + (i / (2 k R)) times it.  Empty otherwise, and zero for a
    // tone without a phase (phase_reference none, or energy_only).
    std::vector<std::complex<float>> near_field;
    // Per condition and tone, [condition * tones + tone], its largest |A| over
    // the grid: what the near-field term is capped at twice.
    std::vector<float> peak_amplitude;
    // With DatabaseLoadOptions::tone_modes, each phased tone as rotating modes:
    // spherical harmonics in the sphere frame's shaft axes (polar angle from up,
    // azimuth about up toward starboard), fitted to the grid at every condition
    // (Database::fit_tone_modes; THEORY 4.4).  mode_degree[tone] is the fit's
    // degree L, 0 where the tone keeps the grid's interpolation; coefficients
    // [(condition * tones + tone) * mode_stride + l (l + 1) + k], mode_stride
    // (L_max + 1)^2 over the source's tones.
    std::vector<int> mode_degree;
    std::size_t mode_stride = 0;
    std::vector<std::complex<double>> modes;
    // The rotating modes the file stores beside the grid (its optional
    // directivity_real and directivity_imag, the fitted directivity the grid was
    // evaluated from), converted to `modes`' convention and units, laid out as
    // `modes` with stride (stored_degree + 1)^2; stored_degree 0 where it holds
    // none.  Where present they are the tone's modes, in place of a fit.
    int stored_degree = 0;
    std::vector<std::complex<double>> stored_modes;
    // Per condition and tone, [condition * tones + tone], whether the modes there
    // hold the tone (its grid has it in some cell): a condition without it drops
    // out of the blend and the rest renormalize, as an empty grid entry does.
    std::vector<char> mode_present;
    // With the near-field term, each mode-read tone's Lap[D A] as modes of one
    // degree more (exact: D A is band-limited), laid out as `modes` with stride
    // near_stride; empty otherwise.
    std::size_t near_stride = 0;
    std::vector<std::complex<double>> near_modes;
    // Whether the source's grid, modes and hub are in the vehicle's body axes
    // (the file's frame = body: forward, starboard and up fixed to the
    // airframe), read in the body frame a run's --attitude gives at each state;
    // otherwise in the database's sphere frame.
    bool body_frame = false;
    // Per tone, how its conditions blend (complex, energy or db: never
    // database), resolved at load from DatabaseLoadOptions::tone_blend.
    std::vector<ToneBlend> blend;
    // Each tone's part without a stable phase (the file's optional
    // incoherent_amplitude): its rms level at the sphere radius, dB re 20 uPa, laid
    // out as `amplitudes`, -inf where it has none; added in energy, each source
    // alone (THEORY 4.4).  Empty where the source carries none.
    bool has_incoherent = false;
    std::vector<float> incoherent_db;

    std::size_t tone_count() const
    {
        return harmonics.size();
    }
};

class Database
{
public:
    // The four database spheres bracketing one operating condition, and the
    // barycentric weights that blend them.  Computing this is by far the most
    // expensive part of an evaluation -- it is a Delaunay locate() walk --
    // and it depends only on (mu, gamma, CT), so it is hoisted out of any loop
    // that holds the operating condition fixed.
    //
    // A database built with panam's load_factors=None stores only the LF=1
    // reference condition at each (mu, gamma): CT carries no information (it
    // is the same constant on every stored sphere), so the triangulation this
    // blends against is 2D, over (mu, gamma) alone; weights[3]/indices[3] is
    // then padding (weight 0, matching the existing convention for a
    // degenerate blend), and level_correction_db carries what CT alone would
    // have contributed -- see the fixed_load_factor handling in the .cpp.
    struct Blend
    {
        std::array<double, condition_dims + 1> weights;
        std::array<std::size_t, condition_dims + 1> indices;
        // Additive dB correction for a query load factor away from what the
        // database stores, from panam's own scaling law (dBA, and every band
        // of a spectral database, are exactly linear in 20*log10(load_factor)
        // -- see add_sphere_group in panam's flight_acoustics.py).  Zero for
        // an ordinary database.  Under the default one-sided correction it is
        // also zero for a query at or below the reference, and only ever adds
        // level, matching panam's own convention of leaving load factors at
        // or below 1 g unscaled from the stored reference; under
        // LoadFactorCorrection::two_sided it is negative there, down to the
        // floor BlendOptions::min_load_factor sets.  Either way it is one
        // uniform shift of every level, which is what keeps the bounds exact.
        double level_correction_db = 0.0;
        // Queries outside the stored axis ranges are clamped before blending.
        // These flags describe axis coverage, not coverage of the convex hull
        // or the measured angular directions.
        bool advance_ratio_clamped = false;
        bool flight_path_angle_clamped = false;
        bool thrust_coefficient_clamped = false;
        // A multirotor database's hover shaft rate Omega_h at the state, rad/s,
        // which turns the conditions' speed ratios into the state's rotor speeds
        // (tone_shaft_rate); NaN for a helicopter database.  Set by the caller
        // from the state's weight and air (multirotor_condition), since the
        // blend itself sees only the normalized axes.
        double hover_rotor_speed = std::numeric_limits<double>::quiet_NaN();
    };

    // Everything about one trajectory state that every observer shares: where
    // the aircraft is, how its sphere is oriented, and which database spheres
    // to blend.
    struct SourceState
    {
        Vec3 position;
        SphereFrame frame;
        Blend blend;
    };

    // How blend_at() picks and weights its spheres, and how it applies a
    // fixed_load_factor database's law (condition_selection.hpp).  Declared
    // there, at namespace scope: a nested struct with member initializers
    // cannot be a defaulted argument of its enclosing class's members.
    using BlendOptions = niceops::BlendOptions;

    explicit Database(const std::string& datafile_path, const DatabaseLoadOptions& load = {});

    // The load-time screen's margins.  On the shipped databases without such
    // defects, no cell sits more than 29 dB from the median of its sphere, and
    // no band more than 36 dB above the median of its own cell's spectrum; the
    // defects the screen exists for sit 46-1360 dB and 45-100 dB out
    // (internals/database.md).
    static constexpr double suspect_cell_margin_db = 40.0;
    static constexpr double suspect_band_margin_db = 45.0;
    // A sphere's stored operating condition: advance ratio, flight path angle
    // (deg) and thrust coefficient, as the file holds them.
    const std::array<double, 3>& condition(std::size_t sphere) const
    {
        return conditions_[sphere];
    }
    std::size_t condition_count() const
    {
        return conditions_.size();
    }
    // Whether every group records where its condition came from
    // (condition_origin); without it each counts as measured.
    bool records_origins() const
    {
        return std::find(origin_recorded_.begin(), origin_recorded_.end(), 0) == origin_recorded_.end();
    }
    // Where a sphere's condition came from (its group's condition_origin).
    ConditionOrigin origin(std::size_t sphere) const
    {
        return origins_[sphere];
    }
    // A blend's weight on spheres of each origin, in ConditionOrigin order; the
    // three sum to one.
    std::array<double, condition_origin_count> origin_weights(const Blend& blend) const
    {
        return origin_weights(blend, origins_);
    }
    static std::array<double, condition_origin_count> origin_weights(const Blend& blend,
            const std::vector<ConditionOrigin>& origins)
    {
        std::array<double, condition_origin_count> out {};
        for (std::size_t k = 0; k < blend.weights.size(); k++)
            out[static_cast<std::size_t>(origins[blend.indices[k]])] += blend.weights[k];
        return out;
    }
    // Every sphere's origin, those a group does not record guessed from the
    // conditions, for a warning and nothing else: the copies a builder carries
    // to steeper and shallower path angles share an end of the range exactly, as
    // flown spheres never do, and its hover stands at an advance ratio of 0.  Of a
    // database on a grid, whose inner angles are shared too, nothing is guessed.
    std::vector<ConditionOrigin> likely_origins() const;
    // The file's root attributes and scalar variables, as text, for --manifest.
    const std::map<std::string, std::string>& root_attributes() const
    {
        return root_attributes_;
    }
    // Entries the screen found: dBA cells, then spectral bands.
    std::size_t suspect_cells() const
    {
        return suspect_cells_;
    }
    std::size_t suspect_bands() const
    {
        return suspect_bands_;
    }

    Blend blend_at(double advance_ratio, double flight_path_angle,
            double thrust_coefficient, const BlendOptions& options = {}) const;

    SourceState source_state(const Vec3& source, const Vec3& velocity,
            const Vec3& normal, double advance_ratio, double flight_path_angle,
            double thrust_coefficient, const BlendOptions& options = {}) const;

    double eval(double range, double phi, double theta, const Blend& blend) const;

    double eval(double range, double phi, double theta, double advance_ratio,
            double flight_path_angle, double thrust_coefficient) const;

    double level_at_observer(const Vec3& observer, const SourceState& state) const;

    // Ground level from geometry that has already been formed: the squared
    // range, and the three *unnormalized* dot products of the displacement with
    // the sphere frame.  The observer loop's bound test computes exactly these,
    // so sharing them is what makes skipping states pay -- a state that
    // survives the test costs no more than it would have without one.
    double level_from_geometry(double squared_range, double along, double up, double across,
            const Blend& blend) const;

    // Whether every condition group records which channels the builder
    // measured: a `coverage` variable, 1 for a measured channel and 0 for one
    // the gate zeroed or that was filled from elsewhere.  The share below is
    // only defined when it does.
    bool has_coverage() const
    {
        return has_coverage_;
    }

    // The share of a direction's blended level that comes from what the
    // builder did not measure: the bilinear weight on each corner, times the
    // blend's weight on each condition, times the unmeasured share of that
    // cell (with spectra, of its A-weighted band energy at the sphere; with
    // channel coverage, all or nothing).  `angles` are (phi, theta) in
    // degrees, as lookup_angles() gives them.
    double unmeasured_share(const std::array<double, 2>& angles, const Blend& blend) const;

    // The share of a direction's blend weight that sits on empty cells: spheres
    // with no data there at all, whose weight eval() hands to the others.
    double empty_share(const std::array<double, 2>& angles, const Blend& blend) const;

    double level_at_observer(const Vec3& observer,
            const Vec3& source, const Vec3& velocity,
            const Vec3& normal, double advance_ratio,
            double flight_path_angle, double thrust_coefficient) const;

    // ---- Spectral propagation -------------------------------------------
    //
    // The path above carries one broadband dBA from the sphere to the ground
    // and attenuates it with the database's own EAA factor, which was fitted
    // for whatever spectrum the source had.  These carry the spectrum itself:
    // each band is spread and absorbed at its own rate, and only then summed
    // into a metric.  The two answer different questions and will not agree --
    // see SpectralSetup in weighting.hpp for what the difference is made of.
    //
    // Both require has_spectra(); a database without spectra cannot use this
    // path at all.

    // Per-band ground levels in dB at one direction, written into `levels`,
    // which must have room for band_count() entries.  `absorption` is the
    // dB/m coefficient for each band, from absorption_coefficients(), or the
    // mean over the heights the path spans (LayeredAbsorption).
    //
    // `packed`, when given, is pack_spectra(blend.indices, ...): the same
    // values gathered per blend.  The result is identical to the bit; it only
    // changes where they are read, and lets a stencil with nothing empty take
    // a branch-free loop across the bands.
    struct PackedSpectra;
    void eval_spectrum(double range, double phi, double theta, const Blend& blend,
            const double* absorption, double* levels, std::size_t first_band = 0,
            std::size_t last_band = static_cast<std::size_t>(-1),
            const PackedSpectra* packed = nullptr) const;
    // The same, with spreading taken over `range` and absorption over
    // `path_length - r_sphere`: a curved ray's tube and its arc (RayPath).  The
    // form above is this one with the two equal.
    void eval_spectrum(double range, double path_length, double phi, double theta,
            const Blend& blend, const double* absorption, double* levels,
            std::size_t first_band = 0, std::size_t last_band = static_cast<std::size_t>(-1),
            const PackedSpectra* packed = nullptr) const;

    // One blend's spectra, laid out [cell][k][band] for the k-th of its four
    // indices, with a bit mask per (cell, k) of the bands in [first_band,
    // last_band) that are empty there (databases with more than 64 bands
    // skip the fast path).  spectra_ interleaves every condition, so a
    // blend's four values for one (cell, band) sit on four cache lines of a
    // table tens of MB long; here each (cell, k) is one contiguous run of
    // bands, which is what the vectorized loop in eval_spectrum reads.
    // Size: cells * 4 * bands doubles.
    struct PackedSpectra
    {
        std::vector<double> values;
        std::vector<std::uint64_t> empty_bands;
        std::size_t first_band = 0;
        std::size_t last_band = 0;
    };
    PackedSpectra pack_spectra(const std::array<std::size_t, condition_dims + 1>& indices,
            std::size_t first_band = 0,
            std::size_t last_band = static_cast<std::size_t>(-1)) const;

    // A-weighted, band-limited ground level at an observer, propagated per
    // band.  With `plate` (which needs `ground` and `impedance`), the observer
    // is a flush microphone on a ground plate whose offset points along
    // `plate_mic_azimuth` (radians in the local frame, from +x toward +y), and
    // the plate's level replaces the point-receiver ground effect.  `gains` comes from a_weighting_gains() and must match the band
    // count.  Returns -infinity when no band is inside the limits.
    double spectral_level_at_observer(const Vec3& observer, const SourceState& state,
            const double* absorption, const std::vector<double>& gains,
            const GroundModel* ground = nullptr,
            const std::vector<std::complex<double>>* impedance = nullptr,
            double sound_speed = 343.2, std::size_t first_band = 0,
            std::size_t last_band = static_cast<std::size_t>(-1),
            const PackedSpectra* packed = nullptr, const PlateReceiver* plate = nullptr,
            double plate_mic_azimuth = 0.0, const GroundTable* ground_table = nullptr,
            double* band_levels = nullptr) const;

    // The same along a path the caller has already formed (propagation.hpp):
    // spectral_level_at_observer is this with straight_ray().  `extra_loss`,
    // when given, is dB per band taken off after propagation -- the shadow
    // zone's, under --refraction.  `ground_weight`, when given, scales the
    // ground effect per band in dB (0 drops it): ShadowTransition hands the
    // ground over to its own field near a shadow boundary.
    //
    // `band_levels`, when given, receives each band's unweighted level at the
    // observer, dB re 20 uPa, with every term the metric sums: spreading,
    // absorption, `extra_loss` and the ground or plate.  Only bands in
    // [first_band, last_band) are written (--band_history).
    double spectral_level_along(const RayPath& path, const SourceState& state,
            const double* absorption, const std::vector<double>& gains,
            const GroundModel* ground = nullptr,
            const std::vector<std::complex<double>>* impedance = nullptr,
            double sound_speed = 343.2, std::size_t first_band = 0,
            std::size_t last_band = static_cast<std::size_t>(-1),
            const PackedSpectra* packed = nullptr, const PlateReceiver* plate = nullptr,
            double plate_mic_azimuth = 0.0, const GroundTable* ground_table = nullptr,
            const double* extra_loss = nullptr, const double* ground_weight = nullptr,
            double* band_levels = nullptr) const;

    // The sphere's band levels at its own radius along `direction`, the unit
    // vector leaving the source: what a ray launched that way carries before
    // its spreading and absorption (--buildings, urban_point.hpp).  Only bands
    // in [first_band, last_band) are written; `levels` holds band_count().
    void spectrum_along(const SourceState& state, const Vec3& direction, double* levels, std::size_t first_band = 0,
            std::size_t last_band = static_cast<std::size_t>(-1), const PackedSpectra* packed = nullptr) const;

    // Band centers carried by the database, empty when it has no spectra.
    const std::vector<double>& band_centers() const
    {
        return frequencies_;
    }

    void self_test(const std::string& datafile_path);

    // The dBA level and EAA excess-attenuation factor of one (phi, theta) grid
    // cell at one operating condition.  Kept adjacent because eval always reads
    // the pair, so one cache line serves both.
    struct Sample
    {
        double dBA;
        double EAA;
    };

    // A whole noise sphere at one operating condition: the grid axes and the
    // blended level and excess attenuation at every cell.  This is the same
    // blend eval() applies at a single direction, carried out over the entire
    // grid at once.
    struct Sphere
    {
        double advance_ratio = 0.0;
        double flight_path_angle = 0.0;
        double thrust_coefficient = 0.0;
        double radius = 0.0; // dimensional, meters
        // Mechanical shaft power for this condition, when the database carries
        // it.  NaN means the database has none.
        double shaft_power = std::numeric_limits<double>::quiet_NaN();
        // What the database records at its root and the loader interprets, carried
        // so an exported sphere reloads as what it was cut from: its flight
        // conditions' reference (air or ground), and the rotor it was built for.
        // NaN where the source had none.
        SpeedReference speed_reference = SpeedReference::ground;
        // Unset where the source recorded none, so the export does not claim one.
        std::optional<AzimuthReference> azimuth_reference;
        // Likewise unset where the source recorded none.
        std::optional<PathAngleReference> path_angle_reference;
        double tip_speed = std::numeric_limits<double>::quiet_NaN();
        double rotor_radius = std::numeric_limits<double>::quiet_NaN();
        double vehicle_weight_newtons = std::numeric_limits<double>::quiet_NaN();
        // The air density the weight coefficient was formed with (root
        // air_density_kg_m3), so an export reloads to the same vehicle.
        double air_density = std::numeric_limits<double>::quiet_NaN();
        // The main rotor's speed, which the coherence model's rotor delay
        // takes; unset where the source recorded none.
        std::optional<double> rotor_rpm;
        CoherenceRecord coherence;
        std::vector<double> phis;
        std::vector<double> thetas;
        // Row-major over (phi, theta): cells[i_phi * thetas.size() + i_theta].
        std::vector<Sample> cells;
        // Band centers, and the per-band level at every cell laid out as
        // amplitudes[cell * frequencies.size() + band].  Both empty when the
        // database carries no spectra.
        std::vector<double> frequencies;
        std::vector<double> amplitudes;
        // The frame the sphere is written in and whether its levels are the
        // source's without absorption to the sphere (the database's root
        // attributes sphere_frame and sphere_levels_lossless), carried so an
        // export reloads as it was.
        SphereFrameKind sphere_frame = SphereFrameKind::level;
        bool levels_lossless = false;
        // Which density the condition's C_T was formed with.
        ThrustCoefficientDensity thrust_coefficient_density = ThrustCoefficientDensity::vehicle;
    };

    // Main rotor tip speed in m/s as recorded at the root of the database, or
    // NaN when the file does not carry it.  It turns a non-dimensional advance
    // ratio back into an airspeed without needing a matching vehicle file.
    double tip_speed() const
    {
        return tip_speed_;
    }

    // The rotor radius (m) and the weight (N) the database was built for, from
    // the root variables main_rotor_radius_meters and vehicle_weight_newtons, or
    // NaN when the file does not carry them.  With the tip speed these are what
    // the vehicle file has to agree with for mu and CT to index the right
    // conditions; only the tip speed used to be compared.
    double rotor_radius() const
    {
        return rotor_radius_;
    }
    double vehicle_weight() const
    {
        return vehicle_weight_newtons_;
    }
    // The air density (kg/m^3) the weight coefficient was formed with, from the
    // root variable air_density_kg_m3, or NaN.  With the three above it is the
    // whole vehicle a run needs (database_vehicle, state_condition.hpp).
    double air_density() const
    {
        return air_density_;
    }

    // Which velocity the flight conditions were taken from, as the root
    // attribute speed_reference records it.  Absent means the ground, which is
    // what every database built before the attribute existed used.
    // True when every condition group stores channels above the tip-path
    // plane (|phi| > 90 degrees).  Then a direction above the plane reads that
    // stored half; otherwise it reads the mirror image, as before.
    bool upper_hemisphere_measured() const
    {
        return upper_hemisphere_measured_;
    }

    // The atmosphere the broadband EAA was built in, and the rotor speed the
    // spheres were built at, when the builder recorded them (panam does; older
    // databases carry neither).  Absent means the database says nothing.
    struct BuildAtmosphere
    {
        double temperature_kelvin;
        double pressure_kpa;
        double relative_humidity_percent;
    };
    const std::optional<BuildAtmosphere>& build_atmosphere() const
    {
        return build_atmosphere_;
    }
    // The build temperature (K) and pressure (kPa) each on its own, recorded
    // or not, whether or not the humidity was (database_vehicle).
    const std::optional<double>& build_temperature() const
    {
        return build_temperature_;
    }
    const std::optional<double>& build_pressure() const
    {
        return build_pressure_;
    }
    // Whether the root records air_density_kg_m3 at all (its value may be NaN).
    bool air_density_recorded() const
    {
        return air_density_recorded_;
    }
    const std::optional<double>& rotor_rpm() const
    {
        return rotor_rpm_;
    }
    // What the file records of the vehicle's coherence between emission
    // directions (source_coherence.hpp); empty for a file that says nothing.
    const CoherenceRecord& coherence_record() const
    {
        return coherence_record_;
    }

    SpeedReference speed_reference() const
    {
        return speed_reference_;
    }

    // What the sphere azimuth is measured from, as the root attribute
    // azimuth_reference records it.  Absent means the track, which is how every
    // database before the attribute was built; recorded_azimuth_reference()
    // tells the two apart, so a run can say whether --nose overrides the file or
    // only a default.
    AzimuthReference azimuth_reference() const
    {
        return azimuth_reference_.value_or(AzimuthReference::track);
    }
    const std::optional<AzimuthReference>& recorded_azimuth_reference() const
    {
        return azimuth_reference_;
    }

    // Which flight path angle the spheres are filed at, as the root attribute
    // flight_path_angle_reference records it.  Absent means geometric, which is
    // how every database before the attribute was built.
    PathAngleReference path_angle_reference() const
    {
        return path_angle_reference_.value_or(PathAngleReference::geometric);
    }

    // Whether the database carries per-band spectra alongside the overall level.
    bool has_spectra() const
    {
        return !frequencies_.empty();
    }

    // The root database_version: 0 (absent) for files before the versioned
    // builder, 1, or 2 (pure-tone sources beside the spheres).
    int database_version() const
    {
        return database_version_;
    }
    // The frame the spheres are in (root attribute sphere_frame), which
    // source_state builds each state's frame for.
    SphereFrameKind sphere_frame_kind() const
    {
        return sphere_frame_kind_;
    }
    // Whether the spheres' levels are the source's with no absorption to the
    // sphere radius (root attribute sphere_levels_lossless = 1, which predicted
    // spheres carry): absorption then runs from the hub, over the whole range,
    // rather than from the sphere's surface.
    bool sphere_levels_lossless() const
    {
        return levels_lossless_;
    }
    BandContent band_content() const
    {
        return band_content_;
    }
    // The axes the conditions are given in, and a multirotor database's
    // momentum constants: its rotor count N, rotor radius R (m) and hover
    // thrust coefficient C_T,h (per rotor, T / (rho pi R^2 (Omega R)^2)).  NaN
    // or 0 for a helicopter database.
    ConditionAxes condition_axes() const
    {
        return condition_axes_;
    }
    bool multirotor() const
    {
        return condition_axes_ == ConditionAxes::multirotor;
    }
    int rotor_count() const
    {
        return rotor_count_;
    }
    double multirotor_rotor_radius() const
    {
        return multirotor_radius_;
    }
    double hover_thrust_coefficient() const
    {
        return hover_thrust_coefficient_;
    }
    // Which of the three condition slots vary across the database and so take
    // part in the triangulation (a multirotor database drops a constant axis).
    const std::array<bool, 3>& active_condition_axes() const
    {
        return active_axes_;
    }
    ThrustCoefficientDensity thrust_coefficient_density() const
    {
        return thrust_coefficient_density_;
    }
    // A format 2 database's pure-tone sources, in the order of the root
    // attribute sources; empty otherwise.
    const std::vector<ToneSource>& tone_sources() const
    {
        return tone_sources_;
    }
    bool has_tones() const
    {
        return !tone_sources_.empty();
    }
    // One tone of a source along a direction, as the run evaluates it: its level
    // at the sphere radius, dB re 20 uPa, blended in dB over the grid cell and the
    // conditions with the band spectrum's weights (empty entries dropped as
    // there), the blend's load-factor correction included; and its phase, rad,
    // the argument of the same weighted sum of the complex amplitudes (zero for a
    // source without phase).  The level is no_energy_floor_db where every
    // weighted entry is empty.
    struct ToneLookup
    {
        double level_db;
        double phase;
        // The first-order near-field term Lap[D A] at the direction, interpolated
        // as the amplitude is (its units, the load-factor correction included);
        // zero where the database holds none.  And the tone's largest |A| over the
        // grid, blended over the conditions.
        std::complex<double> near_field {0.0, 0.0};
        double peak_amplitude = 0.0;
        // The tone's incoherent part (ToneSource::incoherent_db), blended as the
        // level is; no_energy_floor_db where it has none.
        double incoherent_db = no_energy_floor_db;
    };
    // Every tone of `source` along `direction` (the unit vector leaving its hub,
    // in the run's frame), into `out` (tone_count() entries).  The cell and its
    // weights are eval_spectrum()'s at the same angles.
    // `frame`, where given, is read in place of the state's sphere frame: the
    // airframe's axes for a source in body axes (ToneSource::body_frame).
    void tone_directivity(std::size_t source, const SourceState& state, const Vec3& direction,
            ToneLookup* out, const SphereFrame* frame = nullptr) const;
    // A source's hub (m, sphere frame: forward, starboard, up), shaft rate (rad/s,
    // signed) and emission-frame frequencies (Hz, into `frequencies`, one per tone)
    // at a blend: each the blend-weighted mean of its conditions'.
    std::array<double, 3> tone_center(std::size_t source, const Blend& blend) const;
    double tone_shaft_rate(std::size_t source, const Blend& blend) const;
    // The power of a rotor's rate its tones' pressure follows (the root's
    // tone_speed_exponent; 0, no scaling, where the database gives none).
    double tone_speed_exponent() const
    {
        return tone_speed_exponent_;
    }
    void tone_frequencies(std::size_t source, const Blend& blend, double* frequencies) const;
    // Where absorption starts along a path, m: the sphere radius, or 0 for
    // lossless spheres (sphere_levels_lossless).
    double absorption_start() const
    {
        return absorption_start_;
    }

    // Whether this is a fixed_load_factor build, and the thrust coefficient of
    // its reference condition (load factor 1).  Together they fix the analytic
    // load-factor law, 20 lg(C_T / C_T,ref).
    bool fixed_load_factor() const
    {
        return fixed_load_factor_;
    }
    double reference_thrust_coefficient() const
    {
        return reference_thrust_coefficient_;
    }

    // Whether the database carries a per-condition shaft power.
    bool has_shaft_power() const
    {
        return !shaft_power_.empty();
    }

    // Shaft power at a blended operating condition, or NaN when the database
    // has none.  Blended with the same barycentric weights as the levels.
    double shaft_power(const Blend& blend) const;

    // Blend the database down to one operating condition over the whole grid.
    Sphere interpolate_sphere(double advance_ratio, double flight_path_angle,
            double thrust_coefficient, const BlendOptions& options = {}) const;

    // How many thrust-coefficient layers BlendPolicy::aam searches: one on a
    // fixed_load_factor database (the law carries C_T), otherwise one per
    // distinct stored C_T, and a state takes the nearest layer.
    std::size_t aam_layer_count() const
    {
        return aam_layers_.size();
    }
    // How many of those layers hold a single sphere.  A state nearest such a
    // layer's C_T takes that sphere whatever its speed and path angle, which
    // is what a database whose C_T is scattered sphere by sphere, rather than
    // layered, would give every state; the run warns.
    std::size_t aam_single_sphere_layers() const
    {
        std::size_t count = 0;
        for (const auto& layer : aam_layers_)
            count += layer.spheres == 1;
        return count;
    }

    // Range beyond which a source at this operating condition provably falls
    // below `cutoff` dBA, or infinity when no such bound can be established.
    double cull_range(const Blend& blend, double cutoff) const;

    // Directional level bounds for a trajectory's states.  One table per
    // *distinct* blend rather than per state -- a shipped track resolves to a
    // few dozen tetrahedra over thousands of states -- so the whole thing is a
    // few tens of kilobytes and stays in cache under the observer loop.
    DirectionBounds direction_bounds(const std::vector<SourceState>& states) const;

    // The same tables for the spectral path's A-weighted, band-limited level
    // (spectral_level_at_observer with these `gains` and no ground effect),
    // under the same contract: numerator >= 10^(L/10) r^2 outside the sphere.
    // Dropping the per-band absorption is what makes it a bound, and ISO 9613-1
    // absorption is never negative, so unlike direction_bounds() it does not
    // depend on the EAA factors.  The ground effect can add up to ~6 dB and is
    // not covered: a caller propagating with it must not use these.
    // With a cache, what it holds for these gains is reused and what is built is kept: the same
    // bounds to the bit.
    DirectionBounds spectral_direction_bounds(const std::vector<SourceState>& states,
            const std::vector<double>& gains, DirectionBoundsCache* cache = nullptr) const;

    double sphere_radius() const
    {
        return sphere_radius_;
    }

    // The range inside which a level is held (--source_radius): spreading and
    // absorption are taken from the sphere's surface down to it, so inside the
    // sphere radius they are a gain, and below it the level is its own.  By
    // default the sphere radius: inside the sphere is the source's own volume.
    double source_radius() const
    {
        return source_radius_ > 0.0 ? source_radius_ : sphere_radius_;
    }
    // Set it, 0 < radius <= the sphere radius (refused otherwise).
    void set_source_radius(double radius);

    // dBA of -inf legitimately means "no energy in this direction" (ambient
    // gating emptied it), but a zero barycentric weight against -inf is a
    // NaN under IEEE 754 that poisons an entire blended sum regardless of
    // weight -- see the constructor's grid-fill comment. Every non-finite
    // dBA (and spectral band) read from a file is floored to this value once,
    // at load time, so self_test() must apply the same floor to the raw value
    // it re-reads before comparing it against eval().  The blends treat an
    // entry at the floor as "not measured" and leave it out (blend_present in
    // sphere_database.cpp), so it only comes back where every entry is empty.
    // Public so those file-local blends can name it.
    static constexpr double no_energy_floor_db = -1000.0;

private:

    // What spectral_level_at_observer and spectral_level_along share; see the
    // definition for why it is forced inline.
    double spectral_level_impl(const RayPath& path, const SourceState& state,
            const double* absorption, const std::vector<double>& gains,
            const GroundModel* ground, const std::vector<std::complex<double>>* impedance,
            double sound_speed, std::size_t first_band, std::size_t last_band,
            const PackedSpectra* packed, const PlateReceiver* plate, double plate_mic_azimuth,
            const GroundTable* ground_table, const double* extra_loss,
            const double* ground_weight = nullptr, double* band_levels = nullptr) const;

    // Group states by the conditions they blend, filling the bounds' per-state
    // group and load-factor scale.  Both direction_bounds() and
    // spectral_direction_bounds() build one table per group.
    void group_blends(const std::vector<SourceState>& states, DirectionBounds& bounds,
            std::vector<std::array<std::size_t, condition_dims + 1>>& blends) const;

    // The DirectionBounds bin a grid cell's center direction falls in, and how
    // far a bilinear stencil reading that cell can reach in bins either way.
    int home_bin(std::size_t i_phi, std::size_t i_theta) const;

    // The bins a cell is filed under before padding: its home bin, as {first,
    // count} of consecutive bins -- one, except at the poles.  A pole cell's center
    // direction has no azimuth (up = across = 0), so home_bin gives it an
    // arbitrary one, while a query a degree off the axis can arrive from any
    // azimuth and weights the pole cells at up to 0.9.  Filing the cell under
    // every azimuth bin of its theta bin is what keeps the bound a bound there.
    std::array<int, 2> home_bins(std::size_t i_phi, std::size_t i_theta) const;
    std::array<int, 2> bin_padding() const;

    // Blend the four bracketing operating conditions at one grid cell.
    Sample blend_cell(std::size_t i_phi, std::size_t i_theta, const Blend& blend) const;
    // BlendPolicy::aam's selection into `blend` (weights and indices only).
    void blend_aam(double advance_ratio, double flight_path_angle, double thrust_coefficient,
            const BlendOptions& options, Blend& blend) const;

    GridAxis phis;
    GridAxis thetas;
    // Flat (phi, theta, condition) grid, indexed
    // (i_phi * thetas.size() + i_theta) * n_conditions + condition.  This was a
    // vector<vector<vector<double>>>, which put two dependent pointer loads in
    // front of every one of the 32 reads an eval makes -- the largest single
    // cost of a run once the Delaunay locate had been hoisted out of the loop.
    std::vector<Sample> grid;
    std::size_t n_conditions = 0;
    double sphere_radius_ = 0.0;
    // 1 / sphere_radius_, so eval's spherical spreading term is a multiply.
    double inv_sphere_radius_ = 0.0;
    // source_radius(), or 0 for the sphere radius (the default).
    double source_radius_ = 0.0;

    // Whether dropping the excess attenuation term bounds a level from above.
    // A level is sphere_level - 20*log10(r/r0) - EAA*(r - r0)/1000, so dropping
    // that term is conservative only if no excess factor in the database is
    // negative.  The D original took abs() of the factor precisely because it
    // could be.  Both cull_range() and direction_bounds() rest on this, so it
    // is asked in one place.
    bool excess_attenuation_is_a_loss() const
    {
        return min_excess_factor_ >= 0.0;
    }

    double advance_ratio_min = 0.0, advance_ratio_max = 0.0;
    double flight_path_angle_min = 0.0, flight_path_angle_max = 0.0;
    double thrust_coefficient_min = 0.0, thrust_coefficient_max = 0.0;
    // From the root `fixed_load_factor` flag (absent or false in every
    // database predating panam's load_factors=None): every stored sphere is
    // the same LF=1 reference condition, so CT is constant across them
    // rather than a real axis, and thrust_coefficient_min/max above are not
    // used for it -- normalizing against them would divide by zero.  The
    // triangulation is then built over (mu, gamma) alone (dims 2, not
    // condition_dims), and blend_at() derives Blend::level_correction_db
    // from the query CT against reference_thrust_coefficient_ analytically
    // instead.
    bool fixed_load_factor_ = false;
    double reference_thrust_coefficient_ = 0.0;
    std::size_t active_condition_dims_ = condition_dims;
    // The triangulation over this database's own operating conditions.  Owning
    // it makes several Databases independent; it used to be a file-scope global,
    // so constructing a second one re-armed the interpolator under the first.
    ConditionInterpolator interpolator_;
    // The conditions as the triangulation sees them -- normalized, row-major,
    // active_condition_dims_ to a row -- for BlendPolicy::nearest.
    std::vector<double> normalized_conditions_;
    // BlendPolicy::aam's search: one AamSelector per stored thrust coefficient
    // (one in all on a fixed_load_factor database), over raw advance ratio and
    // flight path angle.
    struct AamLayer
    {
        double thrust_coefficient;
        AamSelector selector;
        std::size_t spheres = 0;
    };
    std::vector<AamLayer> aam_layers_;
    double max_level_ = 0.0;
    // Highest dBA on each operating condition's sphere, and the lowest excess
    // attenuation factor anywhere in the database.  Together they bound how
    // loud a blended state can be at a given range.
    std::vector<double> sphere_max_;
    std::vector<std::array<double, 3>> conditions_;
    std::vector<ConditionOrigin> origins_;
    std::vector<char> origin_recorded_; // per condition
    std::map<std::string, std::string> root_attributes_;
    std::size_t suspect_cells_ = 0;
    std::size_t suspect_bands_ = 0;
    // The constructor's last pass over the grid and spectra: see the definition.
    void screen_suspect_cells(const std::string& datafile_path, const DatabaseLoadOptions& load,
            const std::vector<char>& reached);
    // Band centers shared by every sphere, and the per-band levels laid out as
    // spectra_[(cell * frequencies_.size() + band) * n_conditions + condition].
    //
    // Condition innermost, matching grid above and for the same reason: the
    // observer loop blends four conditions at one (cell, band), so they want to
    // be on one cache line.  The netCDF file stores them the other way round and
    // the loader transposes once.  Both empty unless the database carries
    // spectra.
    double tip_speed_ = std::numeric_limits<double>::quiet_NaN();
    double rotor_radius_ = std::numeric_limits<double>::quiet_NaN();
    double vehicle_weight_newtons_ = std::numeric_limits<double>::quiet_NaN();
    double air_density_ = std::numeric_limits<double>::quiet_NaN();
    SpeedReference speed_reference_ = SpeedReference::ground;
    std::optional<AzimuthReference> azimuth_reference_;
    std::optional<PathAngleReference> path_angle_reference_;
    bool upper_hemisphere_measured_ = false;
    std::optional<BuildAtmosphere> build_atmosphere_;
    std::optional<double> build_temperature_, build_pressure_;
    bool air_density_recorded_ = false;
    std::optional<double> rotor_rpm_;
    CoherenceRecord coherence_record_;
    // Per grid cell and condition, parallel to grid, the share of the cell
    // that was measured: with spectra, of its A-weighted band energy at the
    // sphere; with channel coverage, 1 or 0.  Empty without coverage.
    std::vector<float> measured_;
    bool has_coverage_ = false;
    std::vector<double> frequencies_;
    std::vector<double> spectra_;

    // Per-condition shaft power, empty when the database does not carry it.
    // Shaft power is a property of the flight condition, not of a direction on
    // the sphere, so it is one value per sphere rather than per channel.
    std::vector<double> shaft_power_;
    double min_excess_factor_ = 0.0;

    int database_version_ = 0;
    SphereFrameKind sphere_frame_kind_ = SphereFrameKind::level;
    bool levels_lossless_ = false;
    // Where absorption starts along a path, m: the sphere radius, or 0 for
    // lossless spheres, whose levels carry no absorption to the radius.
    double absorption_start_ = 0.0;
    BandContent band_content_ = BandContent::total;
    ThrustCoefficientDensity thrust_coefficient_density_ = ThrustCoefficientDensity::vehicle;
    ConditionAxes condition_axes_ = ConditionAxes::helicopter;
    double tone_speed_exponent_ = 0.0;
    int rotor_count_ = 0;
    double multirotor_radius_ = std::numeric_limits<double>::quiet_NaN();
    double hover_thrust_coefficient_ = std::numeric_limits<double>::quiet_NaN();
    std::array<bool, 3> active_axes_ {true, true, true};
    // Per grid cell, its azimuth about the sphere frame's up axis toward
    // starboard (rad): what a tone's phase is unwound by (ToneSource::unwind_order).
    std::vector<double> cell_shaft_azimuth_;
    std::vector<ToneSource> tone_sources_;
    // Per condition group of a format 2 file: the sorted cell of each of its
    // channel rows (the remap the band amplitude takes), which its tones take too.
    std::vector<std::vector<std::size_t>> tone_cell_of_;
    bool tone_near_field_ = false;
    // Each phased tone that `blend` (database, or complex) reads as complex
    // amplitudes fitted with rotating modes (ToneSource::modes).
    void fit_tone_modes(ToneBlend blend);
    // Per condition, the flight speed (m/s) and climb angle (rad) a multirotor
    // condition group records (airspeed, climb_rate), NaN where it does not: the
    // near-field term's flight Mach number.
    std::vector<double> condition_airspeed_, condition_climb_;
    // Each tone's near-field term over the grid (ToneSource::near_field), and
    // the flight Mach vector it takes per condition (sphere frame: forward,
    // starboard, up), kept for the modes'.
    void compute_tone_near_fields(const std::string& datafile_path);
    std::vector<std::array<double, 3>> tone_mach_;
    // Each mode-read tone's near-field term as modes (ToneSource::near_modes).
    void compute_mode_near_fields();
    // The constructor's reading of a format 2 database's source subgroups.
    // `blend` is --tone_blend, database already made energy where the database's
    // conditions' phases are independent; `modes` fits rotating modes.
    void load_tone_sources(int file_ncid, const std::vector<int>& group_ids, const std::string& datafile_path,
            ToneBlend blend, bool modes);
};

// Write a single interpolated sphere as a one-group .nod database, the same
// format Database reads, so an exported sphere can be loaded straight back.
void write_sphere(const Database::Sphere& sphere, const std::string& path);

// Write an interpolated sphere in the AAM/RNM hemisphere format -- the format
// the source spheres themselves arrive in.  Requires spectra: the format's
// payload is AMPLITUDE(PHI, THETA, FREQUENCY), and there is nothing meaningful
// to put there when all the database holds is an overall A-weighted level.
// The sphere type is BB where aam_third_octave_bands, else NB.
// AMPLITUDE is in AAM's frame, pitched nose-up by the flight path angle from
// NICEOPS's level one (root attribute sphere_frame = "flight_path"), so a deck
// flown with AOA 0 orients it as NICEOPS does.  A sphere from a flight-path
// database is in that frame already and is written as it is.
// `absorption` (dB/m per band): the air's, which a lossless sphere's levels
// (Sphere::levels_lossless) take out to the sphere radius, as AAM's carry it;
// required for one, unused otherwise.
void write_aam_sphere(const Database::Sphere& sphere, const std::string& path, double tip_speed,
        const std::vector<double>* absorption = nullptr);

// The one-third octave band number n (center 10^(n/10) Hz) of each band center, in
// order, where every center is a distinct band (nominal, base-10 or base-2 centers);
// empty otherwise.
std::vector<long> third_octave_band_numbers(const std::vector<double>& frequencies);

// Whether every band center is a distinct one-third octave band of AAM's, numbers
// 10 to 40 (10 Hz to 10 kHz).  AAM's BB sphere type is these bands (TR Table 4-37).
// write_aam_sphere exports a third-octave set that reaches past them as BB with the
// bands outside left out (and says so); any other band set is NB.
bool aam_third_octave_bands(const std::vector<double>& frequencies);

} // namespace niceops
