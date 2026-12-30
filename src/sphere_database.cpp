#include "sphere_database.hpp"
#include "sphere_laplacian.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <future>
#include <limits>
#include <cstdint>
#include <numeric>
#include <set>
#include <sstream>
#include <system_error>
#include <thread>
#include <type_traits>
#include <utility>

#include <netcdf.h>

#include "manifest.hpp"
#include "propagation.hpp"
#include "util/lanes.hpp"
#include "util/lanes_math.hpp"
#include "util/logger.hpp"
#include "weighting.hpp"
#include "util/netcdf.hpp"
#include "util/paths.hpp"
#include "util/constants.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// RAII replacement for D's scope(exit) nc_close.  Note: intentionally does not
// run on fatal() paths (fatal aborts the process).
struct NcGuard
{
    int id;
    explicit NcGuard(int i) : id(i) {}
    ~NcGuard()
    {
        if (id >= 0)
            nc_close(id);
    }
    // Closes now, and says how it went: with HDF5's buffering a failed write
    // (a full disk, a quota) surfaces only here, so a writer has to look.
    int close()
    {
        const int status = id >= 0 ? nc_close(id) : NC_NOERR;
        id = -1;
        return status;
    }
};

std::vector<int> get_group_ids(int ncid)
{
    // Get number of groups (spheres) in database
    int numgroups;
    if (NC_NOERR != nc_inq_grps(ncid, &numgroups, nullptr))
    {
        input_error("Can't inquire netCDF groups.");
    }
    // Get the group ids
    std::vector<int> group_ids(numgroups);
    if (NC_NOERR != nc_inq_grps(ncid, &numgroups, group_ids.data()))
    {
        input_error("Cannot get number of netCDF groups.");
    }
    info("There are ", numgroups, " groups.");
    return group_ids;
}

// Length of an optional dimension.  Returns the netCDF status rather than
// aborting, so a caller can treat "absent" as a normal answer.
int nc_inq_dimid_len(int group_id, const char* dimname, std::size_t* length)
{
    int dimid = 0;
    const int status = nc_inq_dimid(group_id, dimname, &dimid);
    if (status != NC_NOERR)
        return status;
    return nc_inq_dimlen(group_id, dimid, length);
}

std::size_t get_dim_length(const std::string& dimname, int group_id)
{
    // Get number of channels
    int dim_id;
    if (NC_NOERR != nc_inq_dimid(group_id, dimname.c_str(), &dim_id))
    {
        input_error("Unable to find ", dimname, "  dimension.");
    }
    std::size_t dim_length;
    if (NC_NOERR != nc_inq_dimlen(group_id, dim_id, &dim_length))
    {
        input_error("Unable to find length of ", dimname, "  dimension.");
    }
    return dim_length;
}

// `optional`: the variable may well be absent, so say nothing -- a database
// with 1312 groups and no ShaftPower otherwise wrote 1312 identical lines, 97%
// of a run's log, and buried the few that mattered.
template <typename T>
int get_scalar(int ncid, const std::string& variable_name, T* value, bool optional = false)
{
    int varid;
    auto status = nc_inq_varid(ncid, variable_name.c_str(), &varid);
    if (NC_NOERR != status)
    {
        if (!optional)
            log("Could not find variable ", variable_name, " in ncid ", ncid, ".");
    }
    else
    {
        // As double, whatever the file stores (nc_get_var copies the external
        // type's bytes unconverted: a float32 file loaded as garbage, and the
        // exit status was 0), and element 0 only (it read the whole variable, so
        // a "scalar" with a longer dimension overran the one double it was
        // handed).
        static_assert(std::is_same_v<T, double>, "scalars are read as double");
        const std::size_t first[NC_MAX_VAR_DIMS] = {};
        status = nc_get_var1_double(ncid, varid, first, value);
        if (NC_NOERR != status)
        {
            input_error("Found but could not read variable ", variable_name, " in ncid ", ncid, ".");
        }
    }
    return status;
}

// A root attribute holding one number, if the file carries it.  panam writes its
// build atmosphere and rotor speed this way; older databases carry neither.
std::optional<double> read_double_attribute(int ncid, const char* name)
{
    double value = 0.0;
    switch (netcdf::single_value(ncid, NC_GLOBAL, name, value))
    {
    case netcdf::Single::missing:
        return std::nullopt;
    case netcdf::Single::not_one_number:
        input_error("Found but could not read the database attribute ", name, " as one number.");
    case netcdf::Single::ok:
        break;
    }
    return value;
}

// A group's coverage, if it carries one: 1 where the builder measured the bin,
// 0 where the gate zeroed it or it was filled from elsewhere.  It is flattened
// in its own dimension order -- along the channels when the group has no
// spectra (as dBA is), or (phi, theta, frequency) when it does (as amplitude
// is) -- and the caller decides which it is by the length.
bool read_coverage(int group_id, std::vector<int>& coverage)
{
    int varid = 0;
    if (NC_NOERR != nc_inq_varid(group_id, "coverage", &varid))
        return false;
    const auto total = netcdf::element_count(group_id, varid);
    if (!total)
        input_error("Found but could not read the dimensions of the variable coverage.");
    coverage.resize(*total);
    if (NC_NOERR != nc_get_var_int(group_id, varid, coverage.data()))
        input_error("Found but could not read the variable coverage.");
    return true;
}

// A root text attribute (or a group's, given the group's id), or nullopt when
// there is none.  panam writes them with netCDF4-python, whose str attributes
// are NC_CHAR; NC_STRING is accepted too.  Anything else is refused by name
// rather than read as absent.
std::optional<std::string> read_root_text(int ncid, const char* name)
{
    nc_type type = NC_NAT;
    std::size_t length = 0;
    if (NC_NOERR != nc_inq_att(ncid, NC_GLOBAL, name, &type, &length))
        return std::nullopt;
    std::string text;
    if (type == NC_CHAR)
    {
        text.resize(length);
        if (NC_NOERR != nc_get_att_text(ncid, NC_GLOBAL, name, text.data()))
            input_error("Found but could not read the database attribute ", name, ".");
    }
    else if (type == NC_STRING && length == 1)
    {
        char* value = nullptr;
        if (NC_NOERR != nc_get_att_string(ncid, NC_GLOBAL, name, &value))
            input_error("Found but could not read the database attribute ", name, ".");
        text = value == nullptr ? "" : value;
        nc_free_string(1, &value);
    }
    else
    {
        input_error("The database attribute ", name, " is not text.");
    }
    // Fixed-width writers pad with NULs or blanks.
    text.erase(text.find_last_not_of(std::string(" \0", 2)) + 1);
    return text;
}

// The root attributes of a CoherenceRecord, each checked as it is read: a
// fit's scale comes with its exponent, numbers are positive, the tonal
// fraction within [0, 1] (its length is checked against the bands later).
CoherenceRecord read_coherence_record(int ncid)
{
    CoherenceRecord r;
    auto positive = [&](const char* name) -> std::optional<double> {
        const auto v = read_double_attribute(ncid, name);
        if (v && !(*v > 0.0 && std::isfinite(*v)))
            input_error("The database attribute ", name, " is ", *v, "; it must be positive.");
        return v;
    };
    r.blades = positive("main_rotor_blades");
    if (const auto text = read_root_text(ncid, "main_rotor_rotation"))
    {
        r.rotation_sense = parse_rotation_sense(*text);
        if (!r.rotation_sense)
            input_error("The database attribute main_rotor_rotation is '", *text,
                    "'; expected 'counterclockwise' or 'clockwise', seen from above.");
    }
    r.rotation_limit = positive("coherence_rotation_limit_Hz");
    r.scale = positive("coherence_scale_Hz_deg");
    r.exponent = positive("coherence_exponent");
    r.spread_scale = positive("coherence_spread_scale_Hz_deg");
    r.spread_exponent = positive("coherence_spread_exponent");
    if (r.scale.has_value() != r.exponent.has_value())
        input_error("The database gives one of coherence_scale_Hz_deg and coherence_exponent without the other.");
    if (r.spread_scale.has_value() != r.spread_exponent.has_value())
        input_error("The database gives one of coherence_spread_scale_Hz_deg and coherence_spread_exponent "
                    "without the other.");
    switch (netcdf::attribute_values(ncid, NC_GLOBAL, "coherence_tonal_fraction", r.tonal_fraction))
    {
    case netcdf::Values::missing:
        r.tonal_fraction.clear();
        break;
    case netcdf::Values::not_numbers:
        input_error("Found but could not read the database attribute coherence_tonal_fraction as numbers.");
    case netcdf::Values::ok:
        for (double v : r.tonal_fraction)
            if (!(v >= 0.0 && v <= 1.0))
                input_error("The database attribute coherence_tonal_fraction holds ", v,
                        "; a fraction is within [0, 1].");
        break;
    }
    if (const auto text = read_root_text(ncid, "coherence_source"))
        r.source = *text;
    return r;
}

// The root attribute speed_reference.  Absent is the ground.
SpeedReference read_speed_reference(int ncid)
{
    const auto text = read_root_text(ncid, "speed_reference");
    if (!text)
        return SpeedReference::ground;
    const auto reference = parse_speed_reference(*text);
    if (!reference)
    {
        input_error("The database attribute speed_reference is '", *text,
                "'; expected 'ground' or 'air'.");
    }
    return *reference;
}

// The root attribute flight_path_angle_reference, nullopt when absent (which
// the Database reads as geometric).
std::optional<PathAngleReference> read_path_angle_reference(int ncid)
{
    const auto text = read_root_text(ncid, "flight_path_angle_reference");
    if (!text)
        return std::nullopt;
    const auto reference = parse_path_angle_reference(*text);
    if (!reference)
    {
        input_error("The database attribute flight_path_angle_reference is '", *text,
                "'; expected 'geometric' or 'effective'.");
    }
    return reference;
}

// The root attribute azimuth_reference, nullopt when absent (which the
// Database reads as the track).
std::optional<AzimuthReference> read_azimuth_reference(int ncid)
{
    const auto text = read_root_text(ncid, "azimuth_reference");
    if (!text)
        return std::nullopt;
    const auto reference = parse_azimuth_reference(*text);
    if (!reference)
    {
        input_error("The database attribute azimuth_reference is '", *text,
                "'; expected 'track' or 'heading'.");
    }
    return reference;
}

// Read an integer-valued scalar, converting from whatever numeric type the
// file actually uses.  nc_get_var() reads the EXTERNAL type with no conversion,
// so reading a byte or short variable through it into an int reads the wrong
// width; nc_get_var_int() converts.  This matters because "same_grid" is stored
// as short in older databases and as byte in newer ones.  Returns `fallback`
// when the variable is absent.
int get_int_scalar(int ncid, const std::string& variable_name, int fallback)
{
    int varid;
    if (NC_NOERR != nc_inq_varid(ncid, variable_name.c_str(), &varid))
    {
        return fallback;
    }
    // Element 0 only, as get_scalar reads: nc_get_var_int would write every
    // value the variable holds.
    int value = fallback;
    const std::size_t first[NC_MAX_VAR_DIMS] = {};
    if (NC_NOERR != nc_get_var1_int(ncid, varid, first, &value))
    {
        input_error("Found but could not read variable ", variable_name, " in ncid ", ncid, ".");
    }
    return value;
}

template <typename T>
void require_scalar(int ncid, const std::string& variable_name, T* value)
{
    if (NC_NOERR != get_scalar(ncid, variable_name, value))
    {
        input_error(variable_name, " required but not found.");
    }
}

template <typename T>
int get_array(int ncid, const std::string& variable_name, std::size_t countp, std::vector<T>& values)
{
    int varid;
    auto status = nc_inq_varid(ncid, variable_name.c_str(), &varid);
    if (NC_NOERR != status)
    {
        info("Could not find variable ", variable_name, " in ncid ", ncid, ".");
    }
    else
    {
        // A 1-D variable: nc_get_vara reads one start and count per dimension.
        int ndims = 0;
        if (NC_NOERR != nc_inq_varndims(ncid, varid, &ndims) || ndims != 1)
            input_error("Variable ", variable_name, " in ncid ", ncid, " must be 1-D.");
        std::size_t startp = 0;
        values.resize(countp);
        static_assert(std::is_same_v<T, double>, "arrays are read as double");
        status = nc_get_vara_double(ncid, varid, &startp, &countp, values.data());
        if (NC_NOERR != status)
        {
            input_error("Found but could not read variable ", variable_name, " in ncid ", ncid, ".");
        }
    }
    return status;
}

template <typename T>
void require_array(int ncid, const std::string& variable_name, std::size_t countp, std::vector<T>& values)
{
    if (NC_NOERR != get_array(ncid, variable_name, countp, values))
    {
        input_error(variable_name, " required but not found.");
    }
}

// Open a database, or say why it could not be opened.  "Can't open" alone
// leaves no way to tell a missing file from a corrupt one or a permissions
// problem.  Shared by the loader and the self test, which must agree on how the
// file is read.
int open_database(const std::string& datafile_path)
{
    int file_ncid = 0;
    info("Opening netCDF file: ", datafile_path);
    const int open_status = nc_open(datafile_path.c_str(), NC_NOWRITE, &file_ncid);
    if (NC_NOERR != open_status)
    {
        input_error("Can't open netCDF file at ", datafile_path, ": ", nc_strerror(open_status));
    }
    return file_ncid;
}

// The half-open sub-range of the sorted grid axis `a` whose entries are
// approx_equal to `value`.  approx_equal accepts exactly
// |x - value| <= max(1e-2*|value|, 1e-5), so the accepted entries are
// contiguous; the binary search is given a slightly wider bound and every
// surviving candidate is then re-tested with approx_equal itself, so the
// accepted set is identical to what a full scan of the axis would give.
std::array<std::size_t, 2> approx_equal_range(const std::vector<double>& a, double value)
{
    const double tol = std::max(1e-2 * std::fabs(value), 1e-5) * 1.001 + 1e-9;
    auto lo = std::lower_bound(a.begin(), a.end(), value - tol);
    auto hi = std::upper_bound(a.begin(), a.end(), value + tol);
    while (lo != hi && !approx_equal(*lo, value))
        ++lo;
    while (hi != lo && !approx_equal(*(hi - 1), value))
        --hi;
    return {static_cast<std::size_t>(lo - a.begin()), static_cast<std::size_t>(hi - a.begin())};
}

} // namespace

// These are declared in sphere_database.hpp inside namespace niceops, so they
// must be defined there too -- defining them at global scope instead leaves
// niceops::acosc & co. undefined (breaking the unit tests at link time) and
// makes unqualified calls here ambiguous against the using-directive above.
namespace niceops {

std::optional<SpeedReference> parse_speed_reference(const std::string& name)
{
    if (name == "ground")
        return SpeedReference::ground;
    if (name == "air")
        return SpeedReference::air;
    return std::nullopt;
}

const char* to_string(SpeedReference reference)
{
    return reference == SpeedReference::air ? "air" : "ground";
}

std::optional<AzimuthReference> parse_azimuth_reference(const std::string& name)
{
    if (name == "track")
        return AzimuthReference::track;
    if (name == "heading")
        return AzimuthReference::heading;
    return std::nullopt;
}

const char* to_string(AzimuthReference reference)
{
    return reference == AzimuthReference::heading ? "heading" : "track";
}

std::optional<PathAngleReference> parse_path_angle_reference(const std::string& name)
{
    if (name == "geometric")
        return PathAngleReference::geometric;
    if (name == "effective")
        return PathAngleReference::effective;
    return std::nullopt;
}

const char* to_string(PathAngleReference reference)
{
    return reference == PathAngleReference::effective ? "effective" : "geometric";
}

std::optional<ConditionOrigin> parse_condition_origin(const std::string& name)
{
    if (name == "measured")
        return ConditionOrigin::measured;
    if (name == "extended_flight_path_angle")
        return ConditionOrigin::extended_flight_path_angle;
    if (name == "synthesized_hover")
        return ConditionOrigin::synthesized_hover;
    return std::nullopt;
}

const char* to_string(ConditionOrigin origin)
{
    switch (origin)
    {
    case ConditionOrigin::extended_flight_path_angle:
        return "extended_flight_path_angle";
    case ConditionOrigin::synthesized_hover:
        return "synthesized_hover";
    case ConditionOrigin::measured:
        break;
    }
    return "measured";
}

bool database_records_vehicle(const std::string& path)
{
    int ncid = 0;
    if (nc_open(path.c_str(), NC_NOWRITE, &ncid) != NC_NOERR)
        return false;
    int varid = 0;
    const bool recorded = nc_inq_varid(ncid, "air_density_kg_m3", &varid) == NC_NOERR;
    nc_close(ncid);
    return recorded;
}

std::optional<SphereFrameKind> parse_sphere_frame(const std::string& name)
{
    if (name == "level")
        return SphereFrameKind::level;
    if (name == "flight_path")
        return SphereFrameKind::flight_path;
    return std::nullopt;
}

const char* to_string(SphereFrameKind frame)
{
    return frame == SphereFrameKind::flight_path ? "flight_path" : "level";
}

std::optional<BandContent> parse_band_content(const std::string& name)
{
    if (name == "total")
        return BandContent::total;
    if (name == "broadband")
        return BandContent::broadband;
    return std::nullopt;
}

const char* to_string(BandContent content)
{
    return content == BandContent::broadband ? "broadband" : "total";
}

std::optional<ThrustCoefficientDensity> parse_thrust_coefficient_density(const std::string& name)
{
    if (name == "vehicle")
        return ThrustCoefficientDensity::vehicle;
    if (name == "run")
        return ThrustCoefficientDensity::run;
    return std::nullopt;
}

const char* to_string(ThrustCoefficientDensity density)
{
    return density == ThrustCoefficientDensity::run ? "run" : "vehicle";
}

std::optional<PhaseReference> parse_phase_reference(const std::string& name)
{
    if (name == "rotor_azimuth")
        return PhaseReference::rotor_azimuth;
    if (name == "relative")
        return PhaseReference::relative;
    if (name == "none")
        return PhaseReference::none;
    return std::nullopt;
}

const char* to_string(PhaseReference reference)
{
    switch (reference)
    {
    case PhaseReference::rotor_azimuth:
        return "rotor_azimuth";
    case PhaseReference::relative:
        return "relative";
    case PhaseReference::none:
        break;
    }
    return "none";
}

std::optional<ToneBlend> parse_tone_blend(const std::string& name)
{
    for (const ToneBlend blend : {ToneBlend::database, ToneBlend::db, ToneBlend::complex, ToneBlend::energy})
        if (name == to_string(blend))
            return blend;
    return std::nullopt;
}

const char* to_string(ToneBlend blend)
{
    switch (blend)
    {
    case ToneBlend::db:
        return "db";
    case ToneBlend::complex:
        return "complex";
    case ToneBlend::energy:
        return "energy";
    case ToneBlend::database:
        break;
    }
    return "database";
}

// Repair the azimuth labels of a sphere written by a pre-versioned builder.
//
// Source spheres cover only the lower half of the roll circle, phi in [-90, 90]
// with phi = 0 straight down; the upper half is the reflection through the
// horizontal plane, phi -> 180 - phi.  Older builders completed the sphere with
// `concatenate((phi, -phi))` instead.  Negation is a left/right flip *within*
// the lower half and, because the source range is symmetric about zero, maps
// [-90, 90] onto itself -- so the second half of the channels is a copy of the
// lower hemisphere wearing lower-hemisphere labels, and the upper surface is
// missing.  Forward-flight spheres in these files were completed correctly; only
// the hover spheres are affected.
//
// The acoustic data is fine -- only the labels are wrong -- so this is
// recoverable.  For a mirrored channel the file stores phi = -phi_source, hence
//     phi_correct = wrap(180 - phi_source) = wrap(180 + phi_stored).
// Returns true if the sphere was repaired.
bool repair_legacy_hover_directivity(std::vector<double>& phis_scattered)
{
    const std::size_t n = phis_scattered.size();
    // A correctly completed sphere spans the full circle.  One confined to
    // [-90, 90] never received its upper surface.
    for (auto phi : phis_scattered)
    {
        if (phi < -90.0 - 1e-9 || phi > 90.0 + 1e-9)
        {
            return false;
        }
    }
    // The broken form emits [source, -source], so the halves must mirror.
    // Refuse to touch anything that does not match that shape.
    if (n < 2 || n % 2 != 0)
    {
        log("Sphere azimuths confined to [-90, 90] but channel count is odd; "
            "leaving directivity untouched.");
        return false;
    }
    const std::size_t half = n / 2;
    for (std::size_t c = 0; c < half; c++)
    {
        if (std::fabs(phis_scattered[half + c] + phis_scattered[c]) > 1e-9)
        {
            log("Sphere azimuths confined to [-90, 90] but halves are not "
                "mirrored; leaving directivity untouched.");
            return false;
        }
    }
    for (std::size_t c = half; c < n; c++)
    {
        double corrected = 180.0 + phis_scattered[c];
        // Wrap into [-180, 180) to match the convention used elsewhere.
        corrected = std::fmod(corrected + 180.0, 360.0);
        if (corrected < 0.0)
        {
            corrected += 360.0;
        }
        phis_scattered[c] = corrected - 180.0;
    }
    return true;
}

namespace {

// One (dBA, EAA) pair in a single two-lane vector.  Sample is exactly this in
// memory, and every step of an evaluation -- blending the four operating
// conditions, then the four bilinear corners -- applies the same weight to both
// metrics, so carrying them together halves the instruction count of the whole
// interpolation.  Neither the arithmetic nor its order changes.
//
// Both compilers this builds under spell a two-double vector this way (clang
// defines __GNUC__ too, so the one test covers both); the fallback is exactly
// what the code said before and keeps it portable.  Either spelling indexes
// with [], so everything below this block is written once.
#if defined(__GNUC__)

typedef double Pair __attribute__((vector_size(2 * sizeof(double))));

#else

struct Pair
{
    double v[2];

    double operator[](std::size_t lane) const
    {
        return v[lane];
    }
};

inline Pair operator*(Pair p, double scale)
{
    return Pair {{p.v[0] * scale, p.v[1] * scale}};
}

inline Pair& operator+=(Pair& a, Pair b)
{
    a.v[0] += b.v[0];
    a.v[1] += b.v[1];
    return a;
}

#endif

inline Pair load_pair(const Database::Sample& s)
{
    return Pair {s.dBA, s.EAA};
}

// A level at or below this carries no energy: the load-time floor
// (no_energy_floor_db) is what -inf -- a direction ambient gating emptied, or a
// band it masked -- is stored as.
constexpr double empty_level_db = Database::no_energy_floor_db + 1.0;

// A multirotor condition axis whose conditions span no more than this is constant
// for blending (x and z, multiples of the hover induced velocity; M_h): see
// Database's load, where active_axes_ is set.
constexpr double multirotor_axis_tolerance[3] = {0.02, 0.02, 0.005};

inline bool is_empty(double level, double weight)
{
    return weight != 0.0 && level <= empty_level_db;
}

// A group panam never finished writing holds the netCDF fill value (9.97e36)
// in every entry.  It is finite, so the non-finite floor passes it, and it
// read as a 1e37 dB level: the September 2026 AS350, EC130, RO-44 and RO-66
// files gave an infinite SEL wherever a state reached their last condition.
// No level, attenuation factor or band amplitude is within 1e30 of it.
void refuse_fill_values(const std::string& path, std::size_t sphere, const char* variable,
        const std::vector<double>& values)
{
    const auto unwritten = std::count_if(values.begin(), values.end(),
            [](double v) { return std::isfinite(v) && std::fabs(v) > 1e30; });
    if (unwritten > 0)
        input_error("Database ", path, ": sphere ", sphere, " holds the netCDF fill value in ",
                unwritten, " of ", values.size(), " ", variable, " entries, so that group was never "
                "written. Rebuild the database (panam c53588f or later writes every group).");
}

// The median of `values`, reordering them; the mean of the middle two for an
// even count.
double median_of(std::vector<double>& values)
{
    assert(!values.empty());
    const auto middle = values.begin() + static_cast<std::ptrdiff_t>(values.size() / 2);
    std::nth_element(values.begin(), middle, values.end());
    if (values.size() % 2 == 1)
        return *middle;
    return 0.5 * (*middle + *std::max_element(values.begin(), middle));
}

// Blending in dB is linear in the level, so one empty entry at the floor pulls
// the whole blend toward it in proportion to its weight: a 20% weight on
// -1000 dB costs 200 dB.  Where a sphere simply has no measurement in a
// direction, that turned a neighboring measured value into silence -- the
// narrow-strip footprints and 10-25 dB holes seen against the 2017 approach
// data, worst where QSAM or sparse coverage pulls in a condition with large
// gated regions.  "Not measured" is not "silent", so empty entries drop out
// and the remaining weights are renormalized.  Only when every entry with a
// weight is empty is the result empty.
//
// When nothing is empty -- the common case -- callers take the original
// arithmetic in its original order, so every result that did not involve an
// empty entry is unchanged to the bit.
inline Pair blend_present(const Pair* p, const double* w)
{
    Pair sum {0.0, 0.0};
    double total = 0.0;
    for (std::size_t k = 0; k < 4; k++)
    {
        if (w[k] != 0.0 && p[k][0] > empty_level_db)
        {
            sum += p[k] * w[k];
            total += w[k];
        }
    }
    if (!(total > 0.0))
        return Pair {Database::no_energy_floor_db, 0.0};
    return sum * (1.0 / total);
}

// Scalar form for the spectral paths, which blend one band at a time.
inline double blend_present(const double* v, const double* w)
{
    double sum = 0.0, total = 0.0;
    for (std::size_t k = 0; k < 4; k++)
    {
        if (w[k] != 0.0 && v[k] > empty_level_db)
        {
            sum += v[k] * w[k];
            total += w[k];
        }
    }
    return total > 0.0 ? sum / total : Database::no_energy_floor_db;
}

// Four levels (dB) blended in dB: the weighted sum where no entry with a weight
// is empty, blend_present otherwise.
inline double blend_db(const double* v, const double* w)
{
    if (is_empty(v[0], w[0]) || is_empty(v[1], w[1]) || is_empty(v[2], w[2]) || is_empty(v[3], w[3]))
        return blend_present(v, w);
    return w[0] * v[0] + w[1] * v[1] + w[2] * v[2] + w[3] * v[3];
}

// Four levels (dB) blended in mean-square pressure, empty entries dropped and
// the remaining weights renormalized (a tone's part without a phase).
inline double blend_energy(const double* v, const double* w)
{
    double power = 0.0, total = 0.0;
    for (std::size_t k = 0; k < 4; k++)
        if (w[k] != 0.0 && v[k] > empty_level_db)
        {
            power += w[k] * std::pow(10.0, v[k] / 10.0);
            total += w[k];
        }
    return total > 0.0 && power > 0.0 ? 10.0 * std::log10(power / total) : Database::no_energy_floor_db;
}

// The four bracketing operating conditions of one grid cell, blended by their
// barycentric weights.  `cell` points at that cell's run of conditions, which
// the flat grid layout keeps contiguous.
inline Pair blend_conditions(const Database::Sample* cell, const Database::Blend& blend)
{
    const Pair p[4] = {load_pair(cell[blend.indices[0]]), load_pair(cell[blend.indices[1]]),
            load_pair(cell[blend.indices[2]]), load_pair(cell[blend.indices[3]])};
    const double* w = blend.weights.data();
    if (is_empty(p[0][0], w[0]) || is_empty(p[1][0], w[1]) || is_empty(p[2][0], w[2])
            || is_empty(p[3][0], w[3]))
        return blend_present(p, w);
    Pair blended = p[0] * w[0];
    blended += p[1] * w[1];
    blended += p[2] * w[2];
    blended += p[3] * w[3];
    return blended;
}

// eval_spectrum's blends, of two bands' entries `a` under weights `b`.  With
// `slots` 3 the fourth weight is 0, which adds nothing, and its entries are not
// read.
template <int slots>
inline Lanes weighted_sum(const Lanes* a, const Lanes* b)
{
    const Lanes sum = b[0] * a[0] + b[1] * a[1] + b[2] * a[2];
    if constexpr (slots == 4)
        return sum + b[3] * a[3];
    else
        return sum;
}

// The same, but blend_present's where an entry with a weight is empty.
template <int slots>
inline Lanes weighted_sum_present(const Lanes* a, const Lanes* b)
{
    const Lanes empty = both(empty_level_db), zero = both(0.0);
    LaneBits hole = differ(zero, zero);
    Lanes sum = zero, total = zero;
    for (int k = 0; k < slots; k++)
    {
        const LaneBits present = greater(a[k], empty);
        const Lanes weight = select(present, b[k], zero);
        hole = hole | (differ(b[k], zero) & ~present);
        sum += a[k] * weight;
        total += weight;
    }
    const Lanes thinned = select(greater(total, zero), sum / total, both(Database::no_energy_floor_db));
    return select(hole, thinned, weighted_sum<slots>(a, b));
}

// The four corners of a sphere grid cell and the bilinear weight on each, in
// the fixed order (lo,lo), (lo,hi), (hi,lo), (hi,hi).  `corner` is the flat
// (phi, theta) cell index; eval() scales it by n_conditions to reach the grid
// and eval_spectrum() by n_bands to reach the spectra.
//
// Both paths derive their stencil here rather than each spelling it out.  The
// spectral path has to land on the identical geometry -- that is what makes a
// disagreement between the two the physics and never the interpolation -- and
// sharing GridAxis::locate() only got them the same cell, not the same weights.
struct CellStencil
{
    std::size_t corner[4];
    double weight[4];
};

inline CellStencil cell_stencil(const GridAxis::Cell& phi_cell, const GridAxis::Cell& theta_cell,
        std::size_t n_thetas)
{
    // The four corner weights are the products of the two axes' own, and they
    // sum to one, so the divide by the cell area that periodic_bilinear_interp()
    // ends with is already done.
    const double fp = phi_cell.fraction;
    const double ft = theta_cell.fraction;
    return {{phi_cell.lo * n_thetas + theta_cell.lo, phi_cell.lo * n_thetas + theta_cell.hi,
                    phi_cell.hi * n_thetas + theta_cell.lo,
                    phi_cell.hi * n_thetas + theta_cell.hi},
            {(1.0 - fp) * (1.0 - ft), (1.0 - fp) * ft, fp * (1.0 - ft), fp * ft}};
}

} // namespace

// The reference bilinear interpolation.  eval() no longer goes through it --
// it takes its weights from GridAxis::locate(), which is arithmetic rather than
// four knot lookups and a divide -- so this is now the *definition* the locate
// path is checked against, swept cell by cell in tests/test_sphere_database.cpp.
//
// It used to be split into a cell-deriving half and a corner-applying half so
// eval() could derive the cell once and apply it to dBA and EAA separately.
// Nothing needs that split now, so it is one function again.
double periodic_bilinear_interp(double q11, double q12, double q21, double q22, double x1, double x2,
        double y1, double y2, double x, double y, double x_period)
{
    // A cell across the seam of a periodic axis: its lower knot is x1 and its
    // upper knot is x2 one period on, so x is read into [x1, x2 + period).
    // Swapping the knots instead would interpolate the whole circle between
    // the two seam knots and extrapolate beyond them -- which is what this
    // function did before the phi seam was exercised at all.
    if (x_period > 0.0 && x1 > x2)
    {
        x2 += x_period;
        if (x < x1)
            x += x_period;
    }
    // Check if points "wrap around" sphere, and swap inputs to bilinear
    // interpolation if necessary
    else if (x1 > x2)
    {
        std::swap(x1, x2);
        std::swap(q11, q21);
        std::swap(q12, q22);
    }
    if (y1 > y2)
    {
        std::swap(y1, y2);
        std::swap(q11, q12);
        std::swap(q21, q22);
    }

    auto x2x1 = x2 - x1;
    auto y2y1 = y2 - y1;
    auto x2x = x2 - x;
    auto y2y = y2 - y;
    auto yy1 = y - y1;
    auto xx1 = x - x1;
    assert(x2x1 >= 0.0 && y2y1 >= 0.0);

    // A degenerate axis (both knots the same point) has no direction to
    // interpolate along, so weight its two corners equally.
    if (x2x1 < 10 * std::numeric_limits<double>::epsilon())
    {
        x2x1 = 2.0;
        x2x = 1.0;
        xx1 = 1.0;
    }
    else if (y2y1 < 10 * std::numeric_limits<double>::epsilon())
    {
        y2y1 = 2.0;
        y2y = 1.0;
        yy1 = 1.0;
    }

    return (q11 * x2x * y2y + q21 * xx1 * y2y + q12 * x2x * yy1 + q22 * xx1 * yy1)
            / (x2x1 * y2y1);
}

namespace {

// Turn an upper_bound-style index (the last entry not greater than the target,
// or -1) into the bracketing pair, wrapping around the ends.
std::array<std::size_t, 2> wrap_bracket(long index, std::size_t n)
{
    if (index < 0 || index >= static_cast<long>(n) - 1)
        return {n - 1, 0};
    return {static_cast<std::size_t>(index), static_cast<std::size_t>(index) + 1};
}

} // namespace

std::array<std::size_t, 2> bracket(const std::vector<double>& a, double val)
{
    // Grab the range up to target value (first element strictly greater than val)
    auto it = std::upper_bound(a.begin(), a.end(), val);
    // Index is one less the length of this range
    return wrap_bracket(static_cast<long>(it - a.begin()) - 1, a.size());
}

void GridAxis::set_period(double period)
{
    period_ = period;
}

void GridAxis::reset(std::vector<double> values)
{
    values_ = std::move(values);
    first_ = values_.empty() ? 0.0 : values_.front();
    inv_step_ = 0.0;
    exactly_uniform_ = false;
    if (values_.size() < 2)
        return;
    const double step = (values_.back() - first_) / static_cast<double>(values_.size() - 1);
    if (!(step > 0.0))
        return;
    // Take the shortcut only if every entry sits within a tenth of a step of
    // where a perfectly uniform axis would put it, so the fix-up in bracket()
    // never has to walk more than one cell.  Track the worst deviation as well:
    // locate() reads the interpolation weight straight off the spacing and so
    // needs the knots to be where the spacing says, not merely near.
    double worst = 0.0;
    for (std::size_t i = 0; i < values_.size(); i++)
    {
        const double slip = std::fabs(values_[i] - (first_ + step * static_cast<double>(i)));
        if (slip > 0.1 * step)
            return;
        if (slip > worst)
            worst = slip;
    }
    inv_step_ = 1.0 / step;
    // A few ULP of the axis span.  Exact multiples of 10 and 5 degrees, which
    // is what every shipped database's axes are, reconstruct to zero slip.
    exactly_uniform_ = worst <= 8.0 * std::numeric_limits<double>::epsilon()
                    * std::fabs(values_.back() - first_);
}

std::array<std::size_t, 2> GridAxis::bracket(double val) const
{
    if (inv_step_ == 0.0)
        return niceops::bracket(values_, val);

    const long n = static_cast<long>(values_.size());
    // Jump straight at the cell the uniform spacing implies...
    const double estimate = (val - first_) * inv_step_;
    long index;
    if (!(estimate >= 0.0)) // also catches NaN, which upper_bound leaves at the low end
        index = -1;
    else if (estimate >= static_cast<double>(n))
        index = n - 1;
    else
        index = static_cast<long>(estimate);
    // ...then restore upper_bound's exact invariant.  Rounding in the estimate,
    // or an axis that is uniform only to within the tolerance above, can leave
    // it one cell out; otherwise neither loop runs.
    while (index >= 0 && values_[index] > val)
        --index;
    while (index + 1 < n && values_[index + 1] <= val)
        ++index;
    return wrap_bracket(index, values_.size());
}

GridAxis::Cell GridAxis::locate(double val) const
{
    const std::size_t n = values_.size();
    if (exactly_uniform_)
    {
        // One multiply gives both the cell and the position within it.  The
        // correction loops bracket() runs are not needed here: they only ever
        // move the index when round-off puts the estimate a hair on the wrong
        // side of a knot, and at a knot the two cells agree -- the fraction is
        // 1 at the top of one and 0 at the bottom of the next, so either
        // answer interpolates to the same value.
        const double estimate = (val - first_) * inv_step_;
        if (estimate >= 0.0 && estimate < static_cast<double>(n - 1))
        {
            const double index = std::floor(estimate);
            return {static_cast<std::size_t>(index), static_cast<std::size_t>(index) + 1,
                    estimate - index};
        }
        // Past either end: the wrap-around cell, below.
    }

    if (period_ > 0.0 && n >= 2)
    {
        // Bring the value into [first, first + period), then look at the seam:
        // the cell from the last knot up to the first knot one period on.
        const double first = values_.front();
        double u = val;
        if (!(u >= first && u < first + period_))
        {
            u = first + std::fmod(u - first, period_);
            if (u < first)
                u += period_;
        }
        if (u >= values_.back())
        {
            const double width = first + period_ - values_.back();
            return {n - 1, 0, (u - values_.back()) / width};
        }
        val = u;
    }

    const auto pair = bracket(val);
    const double lo = values_[pair[0]];
    const double hi = values_[pair[1]];
    // Past an end of an axis without a period, the pair is (last, first): hold
    // the end node.  The D original (periodic_bilinear_interp) extrapolated
    // through the two, whose weights lie outside [0, 1]; where a corner is empty
    // the rest can then sum to nearly nothing, and a band's level to infinity.
    // At the last node itself, a full theta axis's 180 degrees, the two agree.
    if (hi < lo)
        return {pair[0], pair[1], val < hi ? 1.0 : 0.0};
    const double span = hi - lo;
    if (span < 10 * std::numeric_limits<double>::epsilon())
        return {pair[0], pair[1], 0.5};
    return {pair[0], pair[1], (val - lo) / span};
}

// The narrowest theta bin, in degrees.  The bins are uniform in the square of
// the cosine, which makes them widest at the pole *and* at the equator and
// narrowest near 45 degrees -- so this is a scan, not "the last bin".  Taking
// the last bin would return 20.7 degrees against the true 7.2 and under-pad the
// stencil, which is the one thing the exact-skip scheme cannot survive.
double DirectionBounds::narrowest_theta_bin_degrees()
{
    constexpr int half = theta_bins / 2;
    double narrowest = 180.0;
    double previous = 90.0;
    for (int k = 1; k <= half; k++)
    {
        const double edge = std::acos(std::sqrt(static_cast<double>(k) / half)) * 180.0 / pi;
        narrowest = std::min(narrowest, previous - edge);
        previous = edge;
    }
    return narrowest;
}

namespace {

// (x - low) / (high - low), or 0 on an axis that does not vary, where it was 0/0.
// The expression is the one that was written inline, so every axis that does
// vary scales to the same bits as before.
double unit_interval(double x, double low, double high)
{
    const double span = high - low;
    return span > 0.0 ? (x - low) / span : 0.0;
}

// Widest gap between adjacent knots of an axis, in degrees.
double grid_spacing(const GridAxis& axis)
{
    double widest = 0.0;
    for (std::size_t i = 1; i < axis.size(); i++)
        widest = std::max(widest, std::fabs(axis[i] - axis[i - 1]));
    return widest;
}

} // namespace

double clamp01(double x)
{
    return std::clamp(x, 0.0, 1.0);
}

double acosc(double x)
{
    // Clamp first: round-off can push a dot product of unit vectors a hair
    // past +/-1, where acos would return NaN.
    return std::acos(std::clamp(x, -1.0, 1.0));
}

SphereFrame sphere_frame(const Vec3& velocity, const Vec3& normal)
{
    SphereFrame frame;
    frame.normal = normal.normalized();
    // Project velocity vector onto TPP to get a "nose" vector
    const Vec3 v = velocity.normalized();
    frame.nose = v - v.dot(frame.normal) * frame.normal;
    if (!(frame.nose.norm() > 1e-9))
    {
        // No velocity, or one along the thrust axis (hover without a heading, a
        // pure climb): there is no direction to project, and a zero nose made both
        // frame vectors zero, so every observer was looked up at (phi 0, theta
        // 90) -- the same point of the sphere from every side.  Any direction in
        // the plane will do; take +x's projection (or +y's if the thrust axis is
        // along x), so the frame is a proper one and the same each time.
        const Vec3 axis = std::fabs(frame.normal.x) < 0.9 ? Vec3(1.0, 0.0, 0.0) : Vec3(0.0, 1.0, 0.0);
        frame.nose = axis - axis.dot(frame.normal) * frame.normal;
    }
    frame.nose.normalize();
    // Define starboard as the cross product of the "nose" and the TPP normal
    frame.starboard = frame.nose.cross(frame.normal);
    return frame;
}

namespace {

// Sphere phi, in degrees, from the propagation direction's components along the
// TPP normal and starboard.  The frame is orthonormal, so these two components
// *are* the direction's projection into the plane normal to the nose, up to a
// common positive scale the angle does not depend on -- which is why neither
// caller normalizes anything, and why this takes the raw components rather than
// a vector.
//
// What the projection used to compute is acos(|up| / hypot(up, across)),
// negated when `across` is, and that is exactly atan2(across, |up|) -- without
// the normalization, and with one inverse trig call rather than a magnitude and
// a sign test.  Written as atan of the ratio rather than atan2, which costs
// twice as much for quadrant and sign handling that a non-negative second
// argument does not need: the ratio overflows to an infinity of the right sign
// when up is zero, and atan takes that to the right half of pi.
//
// Shared by lookup_angles and Database::level_from_geometry, which differ only
// in how they get their components; the 0/0 guard is delicate enough that one
// copy of it is the point.
// Above the plane (up > 0) the angle comes round the far side of the circle,
// copysign(pi, across) - atan(across / up): the same value as atan2(across,
// -up), with the one atan the rest of the function already pays for.  Below the
// plane, or when the upper half is folded onto the lower, it stays
// atan(across / |up|), so every lower-half direction takes the same arithmetic
// as before the upper half was read.
inline double phi_degrees(double up, double across, bool fold_upper)
{
    const double phi = up > 0.0 && !fold_upper
            ? std::copysign(pi, across) - std::atan(across / up)
            : std::atan(across / std::fabs(up));
    if (up == 0.0 && across == 0.0)
    {
        // Straight along the nose: the projection degenerates and phi is
        // undefined -- and 0/0 is a NaN, which has to be caught here rather
        // than propagated into the grid lookup.  normalized() leaves the zero
        // vector alone, so the projection form landed on acos(0).
        return 0.5 * pi * (180.0 / pi);
    }
    return phi * (180.0 / pi);
}

} // namespace

std::array<double, 2> lookup_angles(const SphereFrame& frame, const Vec3& direction,
        bool fold_upper)
{
    // Sphere theta angle is relative to projection of velocity onto TPP
    const double along = frame.nose.dot(direction);
    const double theta = acosc(along);
    return {phi_degrees(frame.normal.dot(direction), frame.starboard.dot(direction), fold_upper),
            theta * (180.0 / pi)};
}

SphereFrame flight_path_sphere_frame(const Vec3& velocity, const Vec3& normal)
{
    const Vec3 nose = velocity.normalized();
    const Vec3 thrust = normal.normalized();
    Vec3 up = thrust - thrust.dot(nose) * nose;
    if (!(nose.norm() > 1e-9) || !(up.norm() > 1e-9))
    {
        // No direction to fly along, or one along the TPP normal: the level
        // frame, whose own fallback makes a proper frame of either.
        return sphere_frame(velocity, normal);
    }
    up.normalize();
    SphereFrame frame;
    frame.normal = up;
    frame.nose = nose;
    frame.starboard = nose.cross(up);
    return frame;
}

std::array<double, 2> lookup_angles(const Vec3& source, const Vec3& velocity,
        const Vec3& normal, const Vec3& observer)
{
    return lookup_angles(sphere_frame(velocity, normal), (observer - source).normalized());
}

bool approx_equal(double value, double reference, double max_rel_diff, double max_abs_diff)
{
    // Faithful port of D's std.math.approxEqual: the relative term is taken
    // against `reference` (the second argument) rather than symmetrically, and
    // the defaults are maxRelDiff=1e-2 / maxAbsDiff=1e-5.  Both matter -- the
    // database grid fill in Database::Database matches scattered channel
    // angles with this, and a tighter tolerance silently drops channels,
    // lowering dba_max and corrupting every interpolated level downstream.
    if (reference == 0.0)
        return std::fabs(value) <= max_abs_diff;
    return std::fabs((value - reference) / reference) <= max_rel_diff
            || std::fabs(value - reference) <= max_abs_diff;
}

Database::Database(const std::string& datafile_path, const DatabaseLoadOptions& load)
{
    const int file_ncid = open_database(datafile_path);
    NcGuard guard(file_ncid);
    root_attributes_ = netcdf_root_attributes(file_ncid);

    // Database format version.  Absent (or 0) means the file predates the
    // versioned builder, and its hover spheres may carry the broken directivity
    // described in repair_legacy_hover_directivity().
    const int database_version = get_int_scalar(file_ncid, "database_version", 0);
    info("Database format version: ", database_version);
    // Format 2 adds pure-tone sources beside the spheres (load_tone_sources),
    // and format 3 lets a source be in body axes (frame = body), which a reader
    // of format 2 would ignore; a later one may change what an existing variable
    // means, so it is refused rather than read as this one.
    if (database_version > 3)
        input_error("Database ", datafile_path, " has database_version ", database_version,
                "; this NICEOPS reads formats up to 3. Use a newer NICEOPS or rebuild it.");
    database_version_ = database_version;

    // Check for "same_grid" flag to determine if interpolation is required.
    // Missing is fatal rather than silently undefined -- it used to be read
    // into an uninitialized int, so an older or hand-made file could take
    // either branch at random.
    const int same_grid_flag = get_int_scalar(file_ncid, "same_grid", -1);
    if (same_grid_flag < 0)
    {
        input_error("Database error: required variable same_grid is missing.");
    }
    const bool same_grid = same_grid_flag != 0;
    info("same_grid is set to: ", same_grid);

    // TODO: Enable interpolation when same_grid == false
    if (!same_grid)
        input_error("same_grid == false not supported");

    // Optional, absent or false in every database predating panam's
    // load_factors=None: whether every stored sphere is the same LF=1
    // reference condition, scaled to other load factors analytically rather
    // than stored.  See the member comment on fixed_load_factor_.
    fixed_load_factor_ = get_int_scalar(file_ncid, "fixed_load_factor", 0) != 0;
    info("fixed_load_factor is set to: ", fixed_load_factor_);

    // Optional, absent or false in every database predating panam's grid/band
    // deduplication: whether phi, theta and (if present) frequency are the
    // same on every sphere, in which case the builder wrote them once at the
    // root instead of once per group.  Normally true -- panam completes every
    // sphere onto a common grid and reduces every condition to the same
    // frequency bands -- but not guaranteed (mixed microphone layouts, or
    // per-file frequency resolution), so it is a flag panam checked at write
    // time, not an assumption made here.
    const bool shared_grid_and_frequency =
            get_int_scalar(file_ncid, "shared_grid_and_frequency", 0) != 0;
    info("shared_grid_and_frequency is set to: ", shared_grid_and_frequency);
    std::vector<double> shared_phis_scattered, shared_thetas_scattered;
    std::vector<double> shared_bands;
    if (shared_grid_and_frequency)
    {
        const auto shared_nchannels = get_dim_length("channels", file_ncid);
        shared_phis_scattered.resize(shared_nchannels);
        shared_thetas_scattered.resize(shared_nchannels);
        require_array(file_ncid, "phi", shared_nchannels, shared_phis_scattered);
        require_array(file_ncid, "theta", shared_nchannels, shared_thetas_scattered);
        info("Shared grid contains ", shared_nchannels, " channels.");
        std::size_t shared_n_bands = 0;
        if (NC_NOERR == nc_inq_dimid_len(file_ncid, "frequency", &shared_n_bands))
        {
            shared_bands.resize(shared_n_bands);
            require_array(file_ncid, "frequency", shared_n_bands, shared_bands);
            info("Shared frequency axis carries ", shared_n_bands, " bands from ",
                    shared_bands.front(), " to ", shared_bands.back(), " Hz.");
        }
    }

    // Optional: builders since the versioned format record the rotor scale at
    // the root, which is enough to redimensionalize without a vehicle file.
    double tip_speed_value = 0.0;
    if (NC_NOERR == get_scalar(file_ncid, "main_rotor_tip_speed_meters_per_sec", &tip_speed_value))
    {
        tip_speed_ = tip_speed_value;
        info("Database records a main rotor tip speed of ", tip_speed_, " m/s.");
    }
    double root_value = 0.0;
    if (NC_NOERR == get_scalar(file_ncid, "main_rotor_radius_meters", &root_value))
        rotor_radius_ = root_value;
    if (NC_NOERR == get_scalar(file_ncid, "vehicle_weight_newtons", &root_value))
        vehicle_weight_newtons_ = root_value;
    // Recorded, whatever its value: a recorded density says the root holds the
    // vehicle (database_vehicle), so a NaN there is refused, not passed over.
    air_density_recorded_ = NC_NOERR == get_scalar(file_ncid, "air_density_kg_m3", &root_value, true);
    if (air_density_recorded_)
        air_density_ = root_value;
    speed_reference_ = read_speed_reference(file_ncid);
    azimuth_reference_ = read_azimuth_reference(file_ncid);
    path_angle_reference_ = read_path_angle_reference(file_ncid);
    // The frame the spheres are in.  NICEOPS's, PANAM's and NORAH2's is level:
    // theta from the nose projected into the tip-path plane, which is horizontal
    // in steady flight.  AAM's and WOPWOP's is the flight path's, pitched by the
    // flight path angle; panam rotates measured spheres to level, but a predicted
    // pure-tone sphere is kept in its own frame (rotating it would re-interpolate
    // its phase), and each state's frame is built for it instead
    // (flight_path_sphere_frame).  Anything else is refused, not read a flight
    // path angle off.
    if (const auto frame = read_root_text(file_ncid, "sphere_frame"))
    {
        const auto kind = parse_sphere_frame(*frame);
        if (!kind)
            input_error("Database ", datafile_path, " records sphere_frame '", *frame,
                    "'; expected level or flight_path.");
        sphere_frame_kind_ = *kind;
    }
    info("Database spheres are in the ", to_string(sphere_frame_kind_), " frame.");
    // Predicted spheres are written without absorption from the hub to the
    // sphere (WOPWOP's far field), so absorption runs over the whole range;
    // measured ones are depropagated to the sphere and absorb from its surface.
    if (const auto lossless = read_double_attribute(file_ncid, "sphere_levels_lossless"))
    {
        if (*lossless != 0.0 && *lossless != 1.0)
            input_error("Database ", datafile_path, " has sphere_levels_lossless ", *lossless, "; expected 0 or 1.");
        levels_lossless_ = *lossless == 1.0;
    }
    if (levels_lossless_)
        info("Database sphere levels are lossless: absorption runs from the hub.");
    // How a tone's amplitude follows its rotor's speed: pressure as the rate to
    // this power (3 for the sound level as RPM^6), against the rate the database
    // records for the source.  Absent: no scaling.
    if (const auto exponent = read_double_attribute(file_ncid, "tone_speed_exponent"))
    {
        if (!std::isfinite(*exponent) || *exponent < 0.0)
            input_error("Database ", datafile_path, " has tone_speed_exponent ", *exponent,
                    "; it must be a finite number, 0 or more.");
        tone_speed_exponent_ = *exponent;
        info("Database tones scale with their rotor's speed: pressure as the rate to the power ", *exponent, ".");
    }
    // Which density the thrust coefficient axis was formed with
    // (--condition_density checks a run against it).
    if (const auto text = read_root_text(file_ncid, "thrust_coefficient_density"))
    {
        const auto density = parse_thrust_coefficient_density(*text);
        if (!density)
            input_error("Database ", datafile_path, " has thrust_coefficient_density '", *text,
                    "'; expected vehicle or run.");
        thrust_coefficient_density_ = *density;
    }
    if (const auto text = read_root_text(file_ncid, "band_content"))
    {
        const auto content = parse_band_content(*text);
        if (!content)
            input_error("Database ", datafile_path, " has band_content '", *text, "'; expected total or broadband.");
        band_content_ = *content;
    }
    // The axes the conditions are given in: a helicopter's (mu, gamma, C_T), or
    // a multirotor's momentum similarity (x, z, M_h; THEORY 2.1), which needs
    // the rotors' count, radius and hover thrust coefficient to place a state.
    if (const auto axes = read_root_text(file_ncid, "condition_axes"); axes && *axes != "helicopter")
    {
        if (*axes != "multirotor")
            input_error("Database ", datafile_path, " has condition_axes '", *axes,
                    "'; expected helicopter or multirotor.");
        condition_axes_ = ConditionAxes::multirotor;
        const auto count = read_double_attribute(file_ncid, "rotor_count");
        const auto radius = read_double_attribute(file_ncid, "rotor_radius_m");
        const auto hover_ct = read_double_attribute(file_ncid, "hover_thrust_coefficient");
        if (!count || !radius || !hover_ct)
            input_error("Database ", datafile_path, " gives its conditions in multirotor axes but lacks the root "
                    "attribute", !count ? " rotor_count" : "", !radius ? " rotor_radius_m" : "",
                    !hover_ct ? " hover_thrust_coefficient" : "", ": a state's speed ratios and hover tip Mach "
                    "number need the rotors' count, radius and hover thrust coefficient.");
        if (!(*count >= 1.0) || *count != std::round(*count) || *count > 1000.0)
            input_error("Database ", datafile_path, " has rotor_count ", *count, "; expected a whole number of rotors.");
        if (!(*radius > 0.0) || !std::isfinite(*radius))
            input_error("Database ", datafile_path, " has rotor_radius_m ", *radius, "; expected a positive radius.");
        if (!(*hover_ct > 0.0) || !std::isfinite(*hover_ct))
            input_error("Database ", datafile_path, " has hover_thrust_coefficient ", *hover_ct,
                    "; expected a positive thrust coefficient.");
        rotor_count_ = static_cast<int>(*count);
        multirotor_radius_ = *radius;
        hover_thrust_coefficient_ = *hover_ct;
        if (fixed_load_factor_)
            input_error("Database ", datafile_path, " is fixed_load_factor in multirotor axes: its load-factor law "
                    "is in C_T, which a multirotor's axes do not carry.");
        // Multirotor axes scale by each condition's own air (v_h and M_h follow
        // the density), so a database must say it was built that way.
        if (thrust_coefficient_density_ != ThrustCoefficientDensity::run)
            input_error("Database ", datafile_path, " gives its conditions in multirotor axes but its "
                    "thrust_coefficient_density is not 'run'", read_root_text(file_ncid, "thrust_coefficient_density")
                    ? "" : " (it has none)", ": multirotor axes are formed with each condition's own air density, "
                    "and the database must record that (thrust_coefficient_density = run).");
        info("Database conditions are in multirotor axes: ", rotor_count_, " rotors of radius ", multirotor_radius_,
                " m, hover thrust coefficient ", hover_thrust_coefficient_, ".");
    }
    // panam records the bands the spheres were built from.  The weighting,
    // absorption and EPNL here take one-third octaves; a database of 1/12-octave,
    // narrowband or pure-tone spheres is refused, not read as one.  Absent: one-
    // third octaves, as every database built before it.  A format 2 database
    // that lists pure-tone sources (tones.hpp) carries them beside its band
    // spheres, so pure_tone passes there; a file of tone spheres alone does not.
    if (const auto bands = read_root_text(file_ncid, "band_type"); bands && *bands != "third_octave"
            && !(database_version >= 2 && *bands == "pure_tone" && read_root_text(file_ncid, "sources")))
    {
        input_error("Database ", datafile_path, " records band_type '", *bands,
                "'; NICEOPS reads one-third-octave databases only. Build it from BB spheres "
                "(panam's sphere_type 'BB').");
    }
    // The atmosphere the broadband EAA was built in, when the builder recorded
    // all three of its values; the rotor speed the spheres were built at.
    const auto build_temperature = read_double_attribute(file_ncid, "build_temperature_K");
    const auto build_pressure = read_double_attribute(file_ncid, "build_pressure_kPa");
    const auto build_humidity = read_double_attribute(file_ncid, "build_relative_humidity_percent");
    if (build_temperature && build_pressure && build_humidity)
        build_atmosphere_ = BuildAtmosphere{*build_temperature, *build_pressure, *build_humidity};
    build_temperature_ = build_temperature;
    build_pressure_ = build_pressure;
    rotor_rpm_ = read_double_attribute(file_ncid, "rotor_rpm");
    coherence_record_ = read_coherence_record(file_ncid);
    if (!coherence_record_.empty())
        info("Database records its vehicle's coherence between emission directions",
                coherence_record_.source.empty() ? std::string(".") : " (" + coherence_record_.source + ").");
    if (build_atmosphere_)
        info("Built at ", build_atmosphere_->temperature_kelvin, " K, ",
                build_atmosphere_->pressure_kpa, " kPa, ",
                build_atmosphere_->relative_humidity_percent, " % RH.");
    info("Database flight conditions are referred to the ", to_string(speed_reference_), ".");
    info("Database sphere azimuth is measured from the ", to_string(azimuth_reference()),
            azimuth_reference_ ? "." : " (the file does not say; the track is the default).");
    // A multirotor's axes have no path angle: its climb ratio is along the thrust always.
    if (condition_axes_ != ConditionAxes::multirotor)
        info("Database flight path angles are ", to_string(path_angle_reference()),
                path_angle_reference_ ? "." : " (the file does not say; geometric is the default).");

    auto group_ids = get_group_ids(file_ncid);
    // Every field below is filled from the loop over these groups.  With none,
    // the loop never runs and the tail of this function read an uninitialized
    // sphere radius and dereferenced max_element's end() on empty condition
    // lists -- a segfault, with nothing on stderr because the log had already
    // recorded a plausible-looking load.  Say what is wrong instead.
    if (group_ids.empty())
    {
        input_error("Database ", datafile_path, " holds no operating-condition groups; "
                "a .nod file needs one group per sphere.");
    }

    // Allocate storage for operating conditions
    std::vector<double> advance_ratios, flight_path_angles, thrust_coefficients;
    advance_ratios.reserve(group_ids.size());
    flight_path_angles.reserve(group_ids.size());
    thrust_coefficients.reserve(group_ids.size());

    // Local operating parameters
    double advance_ratio, flight_path_angle, thrust_coefficient, radius, scale;
    double dimensional_radius = 0.0; // the first sphere's; the rest must match it
    std::vector<double> phis_scattered, thetas_scattered, dBAs_scattered, EAAs_scattered;
    std::size_t nchannels0;
    auto dba_max = -std::numeric_limits<double>::infinity();
    auto eaa_min = std::numeric_limits<double>::infinity();
    sphere_max_.assign(group_ids.size(), -std::numeric_limits<double>::infinity());
    std::size_t repaired_spheres = 0;
    std::size_t groups_with_upper = 0;
    std::size_t groups_with_coverage = 0;
    bool any_coverage_variable = false;
    std::vector<int> coverage_scattered;
    // A-weighting per band, for the grid-shaped coverage's energy shares.
    std::vector<double> coverage_gains;
    // Which grid cells each channel falls in.  It depends only on the channels'
    // angle labels, and every sphere shares one layout but the legacy hover
    // spheres, so it is derived once and again only when the labels change:
    // 1312 spheres x 1406 channels x 2 searches was most of what the fill cost.
    struct ChannelCells
    {
        std::array<std::size_t, 2> phi, theta;
    };
    std::vector<ChannelCells> placement;
    std::vector<double> placed_phis, placed_thetas;
    bool placed = false;
    std::size_t layout_warnings = 0;
    // Which grid entries a channel filled; the rest hold the {0, 0} the grid
    // starts at (the layout warning reports them), which the suspect-cell
    // screen must not take for a measured 0 dBA.
    std::vector<char> reached_cells;
    // The spectral amplitude layout is a function of the same labels.
    std::vector<std::size_t> cached_cell_of;
    bool cached_cell_of_valid = false;
    // Cycle through sphere groups and load data
    // The Doppler convention of the spheres: 0 received, the frame the
    // builders write and the goldens use; 1 de-Dopplerized, stationary-frame
    // spheres that need a frequency shift before absorption and weighting.
    // Absent (-1) is what every database written so far carries.
    int doppler_removed = -1;
    for (std::size_t i = 0; i < group_ids.size(); i++)
    {
        auto group_id = group_ids[i];
        if (condition_axes_ == ConditionAxes::multirotor)
        {
            // The same three slots, holding (x, z, M_h).
            require_scalar(group_id, "inplane_speed_ratio", &advance_ratio);
            require_scalar(group_id, "axial_speed_ratio", &flight_path_angle);
            require_scalar(group_id, "hover_tip_mach", &thrust_coefficient);
            if (!(advance_ratio >= 0.0) || !std::isfinite(advance_ratio) || !std::isfinite(flight_path_angle)
                    || !(thrust_coefficient > 0.0) || !std::isfinite(thrust_coefficient))
                input_error("Database error: sphere ", i, " has inplane_speed_ratio ", advance_ratio,
                        ", axial_speed_ratio ", flight_path_angle, ", hover_tip_mach ", thrust_coefficient,
                        "; expected x >= 0, a finite z and M_h > 0.");
        }
        else
        {
            require_scalar(group_id, "advance_ratio", &advance_ratio);
            require_scalar(group_id, "flight_path_angle", &flight_path_angle);
            require_scalar(group_id, "thrust_coefficient", &thrust_coefficient);
        }
        require_scalar(group_id, "radius", &radius);
        require_scalar(group_id, "rotor_scale", &scale);
        const int group_doppler = get_int_scalar(group_id, "DOPPLER_SHIFT_REMOVED", -1);
        if (i == 0)
            doppler_removed = group_doppler;
        else if (group_doppler != doppler_removed)
            input_error("Database error: sphere ", group_id, " has DOPPLER_SHIFT_REMOVED ",
                    group_doppler, " but the first has ", doppler_removed, ". Spheres in one "
                    "database must share a Doppler convention.");
        advance_ratios.push_back(advance_ratio);
        flight_path_angles.push_back(flight_path_angle);
        thrust_coefficients.push_back(thrust_coefficient);
        // A group without condition_origin is measured; one panam does not name
        // is refused, not guessed at.
        const auto origin_text = read_root_text(group_id, "condition_origin");
        if (origin_text)
        {
            const auto origin = parse_condition_origin(*origin_text);
            if (!origin)
                input_error("Database error: sphere ", i, " has condition_origin '", *origin_text,
                        "'; expected measured, extended_flight_path_angle or synthesized_hover.");
            origins_.push_back(*origin);
        }
        else
        {
            origins_.push_back(ConditionOrigin::measured);
        }
        origin_recorded_.push_back(origin_text.has_value());
        trace("Sphere ", group_id, " loaded with \t μ = ", advance_ratios[i],
                ",\t γ = ", flight_path_angles[i], ",\t CT = ", thrust_coefficients[i],
                ",\t scale = ", scale, ",\t radius = ", radius);
        if (i == 0)
        {
            dimensional_radius = radius * scale;
        }
        else if (!approx_equal(radius * scale, dimensional_radius))
        {
            input_error("Database error: sphere radius*scale not constant.");
        }
        // Shaft power, when the builder wrote it.  Optional: no shipped database
        // carries it, and a database without it simply has the feature off.
        // The D original (DRZ_edits) made it required, which would refuse every
        // database in this repository.
        double shaft_power_value = 0.0;
        if (NC_NOERR == get_scalar(group_id, "ShaftPower", &shaft_power_value, true))
        {
            if (i != 0 && shaft_power_.size() != i)
                input_error("Database error: ShaftPower present on some spheres but not others.");
            shaft_power_.push_back(shaft_power_value);
        }
        else if (!shaft_power_.empty())
        {
            input_error("Database error: ShaftPower present on some spheres but not others.");
        }

        std::size_t nchannels;
        if (shared_grid_and_frequency)
        {
            // Already read once at the root; every sphere shares it verbatim,
            // so there is nothing here to re-read or repair.
            nchannels = shared_phis_scattered.size();
            phis_scattered = shared_phis_scattered;
            thetas_scattered = shared_thetas_scattered;
        }
        else
        {
            nchannels = get_dim_length("channels", group_id);
            // Read THIS sphere's own channel angles.  They are not identical
            // across spheres: in a pre-versioned database the hover spheres
            // label their mirrored half differently from the forward-flight
            // ones, so reusing sphere 0's arrays files their levels into the
            // wrong grid cells.
            phis_scattered.resize(nchannels);
            thetas_scattered.resize(nchannels);
            require_array(group_id, "phi", phis_scattered.size(), phis_scattered);
            trace("The original phi values are:\n", phis_scattered);
            require_array(group_id, "theta", thetas_scattered.size(), thetas_scattered);
            trace("The original theta values are:\n", thetas_scattered);
            if (database_version < 1 && repair_legacy_hover_directivity(phis_scattered))
            {
                repaired_spheres++;
            }
        }
        if (std::any_of(phis_scattered.begin(), phis_scattered.end(),
                    [](double phi) { return std::fabs(phi) > 90.0; }))
            groups_with_upper++;
        // Channel-shaped coverage is placed with the channels below.  Grid-shaped
        // coverage (with spectra) is read in the spectral block, which knows the
        // cell order it has to follow, and counts there.
        const bool group_has_coverage = read_coverage(group_id, coverage_scattered);
        const bool channel_coverage = group_has_coverage && coverage_scattered.size() == nchannels;
        any_coverage_variable = any_coverage_variable || group_has_coverage;
        if (channel_coverage)
            groups_with_coverage++;
        if (i == 0)
        {
            // Record number of channels to check for changes
            nchannels0 = nchannels;
            info("First sphere contains ", nchannels, " channels.");
        }
        else if (nchannels != nchannels0)
        {
            input_error("Database error: number of channels is not constant.");
        }
        if (i == 0)
        {
            // Sort and identify unique elements.  D does
            //   phis = phis_scattered.dup.sort().uniq().array();
            // i.e. on a COPY.  phis_scattered/thetas_scattered must keep all
            // `nchannels` per-channel values, because the grid fill below
            // pairs them index-wise with dBAs_scattered/EAAs_scattered.
            // Sorting them in place collapsed them to the unique values, so
            // the match loop ran over 36 entries instead of 1406, left most
            // grid cells at 0, and indexed dBAs_scattered with the wrong c.
            auto unique_sorted = [](std::vector<double> v) {
                std::sort(v.begin(), v.end());
                v.erase(std::unique(v.begin(), v.end()), v.end());
                return v;
            };
            phis.reset(unique_sorted(phis_scattered));
            phis.set_period(360.0);
            thetas.reset(unique_sorted(thetas_scattered));
            info("The ", phis.size(), " unique phi values are:\n", phis.values());
            info("The ", thetas.size(), " unique theta values are:\n", thetas.values());
            // Allocate the noise level grid
            n_conditions = group_ids.size();
            grid.assign(phis.size() * thetas.size() * n_conditions, Sample {0.0, 0.0});
            reached_cells.assign(grid.size(), 0);
            measured_.assign(grid.size(), 0.0F);
        }
        if (!placed || placed_phis != phis_scattered || placed_thetas != thetas_scattered)
        {
            placement.resize(phis_scattered.size());
            for (std::size_t c = 0; c < phis_scattered.size(); c++)
            {
                placement[c].phi = approx_equal_range(phis.values(), phis_scattered[c]);
                placement[c].theta = approx_equal_range(thetas.values(), thetas_scattered[c]);
            }
            placed_phis = phis_scattered;
            placed_thetas = thetas_scattered;
            placed = true;
            cached_cell_of_valid = false;
            // Whether this layout fills the grid.  A cell no channel reaches stays
            // 0 dBA, which blends read as a real level; a channel that matches no
            // grid angle (the axes come from sphere 0 alone) is dropped.  Neither
            // used to be mentioned anywhere.
            std::size_t dropped = 0;
            std::vector<char> reached(phis.size() * thetas.size(), 0);
            for (const auto& channel : placement)
            {
                if (channel.phi[0] == channel.phi[1] || channel.theta[0] == channel.theta[1])
                {
                    dropped++;
                    continue;
                }
                for (std::size_t m = channel.phi[0]; m < channel.phi[1]; m++)
                    for (std::size_t n = channel.theta[0]; n < channel.theta[1]; n++)
                        reached[m * thetas.size() + n] = 1;
            }
            const std::size_t unreached = static_cast<std::size_t>(std::count(reached.begin(), reached.end(), 0));
            if (dropped > 0 || unreached > 0)
            {
                if (++layout_warnings <= 3)
                {
                    warn("Database ", datafile_path, ": sphere ", i, " leaves ", unreached, " of ", reached.size(),
                            " (phi, theta) cells without a channel, which read as 0 dBA, and drops ", dropped,
                            " of ", placement.size(), " channels that match no angle of the grid (taken from "
                            "sphere 0).");
                }
            }
        }
        // Fetch scattered acoustic data for each sphere
        dBAs_scattered.resize(nchannels);
        EAAs_scattered.resize(nchannels);
        require_array(group_id, "dBA", dBAs_scattered.size(), dBAs_scattered);
        require_array(group_id, "EAA", EAAs_scattered.size(), EAAs_scattered);
        refuse_fill_values(datafile_path, i, "dBA", dBAs_scattered);
        refuse_fill_values(datafile_path, i, "EAA", EAAs_scattered);
        // Optional per-band spectra, written gridded over the sorted unique
        // angles.  Absent from every database built before the builder learned
        // to carry them, so its absence is not an error -- but a database that
        // has them on some spheres and not others is malformed.
        std::size_t n_bands = 0;
        bool has_spectrum;
        if (shared_grid_and_frequency && !shared_bands.empty())
        {
            // Already read once at the root; every sphere shares it verbatim.
            has_spectrum = true;
            n_bands = shared_bands.size();
            if (i == 0)
            {
                frequencies_ = shared_bands;
                spectra_.assign(phis.size() * thetas.size() * group_ids.size() * n_bands, 0.0);
            }
        }
        else
        {
            has_spectrum = NC_NOERR == nc_inq_dimid_len(group_id, "frequency", &n_bands);
            if (has_spectrum)
            {
                std::vector<double> bands(n_bands);
                require_array(group_id, "frequency", n_bands, bands);
                if (i == 0)
                {
                    frequencies_ = bands;
                    spectra_.assign(phis.size() * thetas.size() * group_ids.size() * n_bands, 0.0);
                    info("Database carries ", n_bands, " frequency bands from ", bands.front(),
                            " to ", bands.back(), " Hz.");
                }
                else if (bands != frequencies_)
                {
                    input_error("Database error: frequency bands differ between spheres.");
                }
            }
        }
        if (has_spectrum)
        {
            int amplitude_id = 0;
            if (NC_NOERR != nc_inq_varid(group_id, "amplitude", &amplitude_id))
                input_error("Database error: sphere has a frequency dimension but no amplitude.");
            // netCDF stores amplitude(phi, theta, frequency), so it arrives
            // cell-major with the bands innermost.  Read it as it lies, then
            // scatter into the condition-innermost layout the observer loop
            // wants -- see the note on spectra_ in the header.  This costs one
            // pass over the sphere at load time and saves a cache miss per
            // condition per band on every one of ~94M evaluations.
            std::vector<double> sphere_amplitudes(phis.size() * thetas.size() * n_bands);
            // nc_get_var reads every value the variable holds, so it must hold
            // exactly this many.
            if (netcdf::element_count(group_id, amplitude_id) != sphere_amplitudes.size())
                input_error("Database error: amplitude for sphere ", i, " does not hold ", phis.size(), " x ",
                        thetas.size(), " x ", n_bands, " values (phi, theta, frequency).");
            if (NC_NOERR
                    != nc_get_var_double(group_id, amplitude_id, sphere_amplitudes.data()))
                input_error("Database error: could not read amplitude for sphere ", i, ".");
            refuse_fill_values(datafile_path, i, "amplitude", sphere_amplitudes);
            const std::size_t n_conditions_total = group_ids.size();
            // Which sorted (phi, theta) cell each row and column of the array
            // is.  The format means amplitude to be gridded over the sorted
            // unique angles, but panam before 2026-09-25 wrote its rows in the
            // order it completed the sphere (-90..90, then the mirrored upper
            // surface), which read as sorted put every spectrum in the wrong
            // direction.  When the channels are a full row-major grid -- channel
            // r * n_theta + j is row r, column j, as both writers lay them out --
            // their own angles say which cell each row is, and for a sorted file
            // that is the identity.  Otherwise keep the sorted reading.
            const std::size_t n_phi = phis.size(), n_theta = thetas.size();
            std::vector<std::size_t>& cell_of = cached_cell_of;
            if (!cached_cell_of_valid)
            {
                cell_of.resize(n_phi * n_theta);
                std::iota(cell_of.begin(), cell_of.end(), std::size_t {0});
                if (phis_scattered.size() == n_phi * n_theta)
                {
                    std::vector<std::size_t> mapped(n_phi * n_theta);
                    std::vector<bool> taken(n_phi * n_theta, false);
                    bool grid_layout = true;
                    for (std::size_t r = 0; r < n_phi && grid_layout; r++)
                    {
                        for (std::size_t j = 0; j < n_theta && grid_layout; j++)
                        {
                            const std::size_t c = r * n_theta + j;
                            const auto& pm = placement[c].phi;
                            const auto& tm = placement[c].theta;
                            if (pm[0] == pm[1] || tm[0] == tm[1]
                                    || !approx_equal(phis_scattered[c], phis_scattered[r * n_theta]))
                            {
                                grid_layout = false;
                                break;
                            }
                            const std::size_t cell = pm[0] * n_theta + tm[0];
                            if (taken[cell])
                                grid_layout = false;
                            taken[cell] = true;
                            mapped[c] = cell;
                        }
                    }
                    if (grid_layout)
                        cell_of = mapped;
                    else if (i == 0)
                        log("Sphere channels are not a full row-major grid; reading amplitude as "
                            "gridded over the sorted angles.");
                }
                cached_cell_of_valid = true;
            }
            // A format 2 file's tones are laid out over the same rows as its
            // amplitude, so they take the same remap (load_tone_sources).
            if (database_version_ >= 2)
                tone_cell_of_.push_back(cell_of);
            // Grid-shaped coverage, laid out as amplitude is, so the same cell_of
            // permutation applies.  A cell takes the share of its own A-weighted
            // band energy, at the sphere, that the builder measured: a band the
            // SNR gate dropped counts by what it carries, not as the whole cell.
            // Counting any unmeasured band as the whole cell put B407 down as
            // 70-80% unmeasured on the demo grid, for 5-10 kHz bands the gate
            // drops in about half its measured cells; by energy 99.6% of its
            // lower hemisphere is measured.  A cell with no energy in any band
            // contributes nothing to a level and takes all or nothing.
            if (group_has_coverage && !channel_coverage)
            {
                if (coverage_scattered.size() != n_phi * n_theta * n_bands)
                    input_error("Database error: sphere ", i, " has a coverage variable that matches "
                            "neither its channels nor its spectral grid.");
                if (coverage_gains.size() != n_bands)
                    coverage_gains = a_weighting_gains(frequencies_, BandLimits {});
                for (std::size_t slot = 0; slot < n_phi * n_theta; slot++)
                {
                    double total = 0.0;
                    double measured = 0.0;
                    bool every_band = true;
                    for (std::size_t band = 0; band < n_bands; band++)
                    {
                        const bool band_measured = coverage_scattered[slot * n_bands + band] != 0;
                        every_band = every_band && band_measured;
                        const double a = sphere_amplitudes[slot * n_bands + band];
                        if (!std::isfinite(a))
                            continue;
                        const double energy = coverage_gains[band] * std::pow(10.0, 0.1 * a);
                        total += energy;
                        if (band_measured)
                            measured += energy;
                    }
                    measured_[cell_of[slot] * n_conditions + i] = static_cast<float>(
                            total > 0.0 ? measured / total : (every_band ? 1.0 : 0.0));
                }
                groups_with_coverage++;
            }
            for (std::size_t slot = 0; slot < n_phi * n_theta; slot++)
            {
                for (std::size_t band = 0; band < n_bands; band++)
                {
                    // A band ambient gating masked arrives as -inf (or NaN):
                    // floor it, exactly as dBA is floored above, so the blends
                    // can tell "not measured" and no NaN reaches a level.
                    const double a = sphere_amplitudes[slot * n_bands + band];
                    spectra_[(cell_of[slot] * n_bands + band) * n_conditions_total + i]
                            = std::isfinite(a) ? a : no_energy_floor_db;
                }
            }
        }
        else if (!frequencies_.empty())
        {
            input_error("Database error: spectra present on some spheres but not others.");
        }

        // Place each channel into the grid cells it matches, rather than
        // scanning every channel for every cell.  The original nesting cost
        // n_phi * n_theta * n_channels approx_equal probes per sphere -- 2.5
        // billion over the shipped database, most of the load time -- while
        // each channel in practice lands in exactly one cell.  The acceptance
        // test is unchanged; the search only skips candidates approx_equal
        // could not accept.  Two semantics carry over: a later channel
        // overwrites an earlier one in a shared cell (channels are still
        // visited in file order), and dba_max covers matched channels only.
        for (std::size_t c = 0; c < phis_scattered.size(); c++)
        {
            const auto& phi_match = placement[c].phi;
            if (phi_match[0] == phi_match[1])
                continue;
            const auto& theta_match = placement[c].theta;
            if (theta_match[0] == theta_match[1])
                continue;
            if (dBAs_scattered[c] > dba_max)
            {
                dba_max = dBAs_scattered[c];
            }
            if (dBAs_scattered[c] > sphere_max_[i])
            {
                sphere_max_[i] = dBAs_scattered[c];
            }
            if (EAAs_scattered[c] < eaa_min)
            {
                eaa_min = EAAs_scattered[c];
            }
            for (std::size_t m = phi_match[0]; m < phi_match[1]; m++)
            {
                for (std::size_t n = theta_match[0]; n < theta_match[1]; n++)
                {
                    // Load sphere data into grid.  dBA of -inf legitimately
                    // means "no energy in this direction" (ambient gating
                    // emptied it) and blend_conditions() must still be able
                    // to read it under a zero barycentric weight -- which a
                    // sparse, coarse triangulation hits routinely, e.g. any
                    // query that lands exactly on a condition's own gamma or
                    // mu.  IEEE 754 makes 0 * -inf a NaN that poisons the
                    // whole blended sum regardless of weight, so floor it to
                    // a level far below anything physical; panam already
                    // established that swapping -inf for a very negative
                    // finite floor changes nothing where the weight is
                    // nonzero (byte-identical footprints), so this is free
                    // everywhere it matters and fixes it everywhere it does.
                    const double dBA =
                            std::isfinite(dBAs_scattered[c]) ? dBAs_scattered[c] : no_energy_floor_db;
                    const double EAA = std::isfinite(EAAs_scattered[c]) ? EAAs_scattered[c] : 0.0;
                    grid[(m * thetas.size() + n) * n_conditions + i] = {dBA, EAA};
                    reached_cells[(m * thetas.size() + n) * n_conditions + i] = 1;
                    if (channel_coverage)
                        measured_[(m * thetas.size() + n) * n_conditions + i] =
                                coverage_scattered[c] != 0 ? 1.0F : 0.0F;
                }
            }
        }
    }
    if (layout_warnings > 3)
        warn("Database ", datafile_path, ": ", layout_warnings - 3, " more sphere layouts leave cells unfilled or drop channels.");
    info("ShaftPower ", shaft_power_.empty() ? "is not in this database." : "is in this database.");
    if (repaired_spheres > 0)
    {
        log("Repaired legacy hover directivity on ", repaired_spheres, " of ", group_ids.size(),
            " spheres.  Regenerate this database with a versioned builder to avoid the fix-up.");
    }
    if (doppler_removed == 1)
        input_error("Database ", datafile_path, " has DOPPLER_SHIFT_REMOVED = 1: its spheres are "
                "stationary-frame, and NICEOPS does not yet shift them to the observer's frequencies. "
                "Propagating them unshifted would be wrong by up to about 2 dB in tonal bands; refused.");
    has_coverage_ = !group_ids.empty() && groups_with_coverage == group_ids.size();
    if (!has_coverage_)
    {
        measured_.clear();
        if (any_coverage_variable)
            warn("Database ", datafile_path, " has a coverage variable that is not used: it must "
                    "be in every group, along its channels or along its spectral grid.");
    }
    upper_hemisphere_measured_ = !group_ids.empty() && groups_with_upper == group_ids.size();
    if (!upper_hemisphere_measured_)
        info("Not every sphere stores its upper half: directions above the plane read the mirror image.");
    max_level_ = dba_max;
    min_excess_factor_ = eaa_min;
    conditions_.resize(advance_ratios.size());
    for (std::size_t i = 0; i < conditions_.size(); i++)
        conditions_[i] = {advance_ratios[i], flight_path_angles[i], thrust_coefficients[i]};
    // A format 2 database's pure-tone sources (subgroups of each condition).
    if (database_version_ >= 2)
    {
        tone_near_field_ = load.tone_near_field;
        // How a tone's conditions blend (THEORY 4.4, ToneSource::blend): as complex amplitudes where its phase is
        // locked to its rotor, unless the database says its conditions' phases are on independent references
        // (tone_phase_across_conditions = independent: a measured build whose runs' timing offsets fall in separate
        // sets); in mean-square pressure where it has no usable phase; --tone_blend overrides.
        const auto across = read_root_text(file_ncid, "tone_phase_across_conditions");
        if (across && *across != "shared" && *across != "independent")
            input_error("Database ", datafile_path, " gives tone_phase_across_conditions '", *across,
                    "'; expected shared or independent.");
        const bool independent = across && *across == "independent";
        const ToneBlend blend = load.tone_blend == ToneBlend::database && independent ? ToneBlend::energy
                                                                                      : load.tone_blend;
        if (load.tone_blend != ToneBlend::database)
            info("Pure tones blend between conditions by --tone_blend ", to_string(blend), ".");
        else
            info("Pure tones blend between conditions ",
                    independent ? "in mean-square pressure: the database's conditions' phases are on independent "
                                  "references."
                                : "as complex amplitudes where a tone's phase is locked to its rotor, else in "
                                  "mean-square pressure.");
        load_tone_sources(file_ncid, group_ids, datafile_path, blend, load.tone_modes);
    }
    else if (read_root_text(file_ncid, "sources"))
        input_error("Database ", datafile_path, " lists pure-tone sources but has database_version ",
                database_version_, "; a database with sources is format 2 or 3.");
    // A caller that does not evaluate the tones (every tool but niceops's run,
    // tones.hpp): a band spectrum without them would run a footprint that leaves
    // them out, so that is refused; one that holds them runs on its bands, as any
    // database before format 2, and says so.
    if (has_tones() && !load.tones_evaluated)
    {
        if (band_content_ == BandContent::broadband)
            input_error("Database ", datafile_path, " carries ", tone_sources_.size(), " pure-tone sources beside a "
                    "band spectrum that leaves them out (band_content broadband), and this caller does not evaluate "
                    "pure tones: its bands alone would leave the rotor tones out of every level. Refused.");
        warn("Database ", datafile_path, " carries ", tone_sources_.size(), " pure-tone sources, which this caller "
                "does not evaluate: it uses the band spectrum and dBA, which hold the tones "
                "(band_content total), with no rotor phase.");
    }
    screen_suspect_cells(datafile_path, load, reached_cells);
    info("Max level found in database is: ", max_level_);
    info("Lowest excess attenuation factor is: ", min_excess_factor_);
    // Set sphere_radius to dimensional_radius
    sphere_radius_ = dimensional_radius;
    inv_sphere_radius_ = 1.0 / sphere_radius_;
    absorption_start_ = levels_lossless_ ? 0.0 : sphere_radius_;
    info("Sphere radius set to ", sphere_radius_);
    if (load.source_radius > 0.0)
        set_source_radius(load.source_radius);
    // Find range of conditions
    advance_ratio_max = *std::max_element(advance_ratios.begin(), advance_ratios.end());
    advance_ratio_min = *std::min_element(advance_ratios.begin(), advance_ratios.end());
    flight_path_angle_max = *std::max_element(flight_path_angles.begin(), flight_path_angles.end());
    flight_path_angle_min = *std::min_element(flight_path_angles.begin(), flight_path_angles.end());
    thrust_coefficient_max = *std::max_element(thrust_coefficients.begin(), thrust_coefficients.end());
    thrust_coefficient_min = *std::min_element(thrust_coefficients.begin(), thrust_coefficients.end());
    if (condition_axes_ == ConditionAxes::multirotor)
        info("Operating condition ranges are:\n", "x   = [", advance_ratio_min, " , ", advance_ratio_max, "]\n",
                "z   = [", flight_path_angle_min, " , ", flight_path_angle_max, "]\n", "M_h = [",
                thrust_coefficient_min, " , ", thrust_coefficient_max, "]\n");
    else
        info("Operating condition ranges are:\n", "μ  = [", advance_ratio_min, " , ",
                advance_ratio_max, "]\n", "γ  = [", flight_path_angle_min, " , ", flight_path_angle_max,
                "]\n", "CT = [", thrust_coefficient_min, " , ", thrust_coefficient_max, "]\n");

    // A fixed_load_factor database's CT is the same constant on every stored
    // sphere by construction (panam writes only the LF=1 reference), which
    // min/max_element already confirms: unlike same_grid, this is not
    // trusted blindly, because the whole point of the flag is that every
    // condition's thrust_coefficient is discarded from the triangulation --
    // if the file lied, load factor scaling would silently stop working
    // rather than fail loudly, so it is checked here instead.
    if (fixed_load_factor_ && !approx_equal(thrust_coefficient_min, thrust_coefficient_max))
    {
        input_error("Database error: fixed_load_factor is set but thrust_coefficient is not "
                "constant across spheres (", thrust_coefficient_min, " to ", thrust_coefficient_max,
                ").");
    }
    reference_thrust_coefficient_ = thrust_coefficient_min;
    active_condition_dims_ = fixed_load_factor_ ? 2 : condition_dims;
    active_axes_ = {true, true, !fixed_load_factor_};
    if (condition_axes_ == ConditionAxes::multirotor)
    {
        // A multirotor database blends over the axes it varies: one built at a
        // single weight and air holds one M_h, and its triangulation is then
        // over (x, z) alone, as a fixed_load_factor one is over (mu, gamma).  A
        // single condition varies none and takes the nearest-condition path.
        //
        // An axis varies only beyond multirotor_axis_tolerance.  Measured
        // conditions are means, so level flight's z and one weight's M_h differ
        // between conditions by noise (z 3.6e-5, M_h 4e-5 in a June 2023
        // hexacopter build); an axis normalized by that span put a hover
        // drifting 2 cm/s a hundred spans outside it, and nearly every state was
        // clamped onto one condition outright: a hover read the 10 mph sphere
        // (FIDELITY, Multirotor axes that vary only by noise).  The tolerances are the
        // differences that do not matter: about 0.1 m/s of a 5 m/s induced
        // velocity, and 2 % of a hover tip Mach number.  Unless dropping the
        // axes would merge conditions: then each varying axis is kept, as before.
        const double spans[3] = {advance_ratio_max - advance_ratio_min, flight_path_angle_max - flight_path_angle_min,
                thrust_coefficient_max - thrust_coefficient_min};
        const std::vector<double>* values[3] = {&advance_ratios, &flight_path_angles, &thrust_coefficients};
        std::array<bool, 3> beyond {};
        for (std::size_t a = 0; a < 3; a++)
            beyond[a] = spans[a] > multirotor_axis_tolerance[a];
        bool merged = false;
        for (std::size_t i = 0; i < advance_ratios.size() && !merged; i++)
            for (std::size_t j = i + 1; j < advance_ratios.size() && !merged; j++)
            {
                bool apart = false;
                for (std::size_t a = 0; a < 3; a++)
                    apart = apart
                            || (beyond[a] && std::fabs((*values[a])[i] - (*values[a])[j]) > multirotor_axis_tolerance[a]);
                merged = !apart;
            }
        if (merged && advance_ratios.size() >= 2)
            warn("Database ", datafile_path, ": some of its multirotor conditions differ only by less than x, z ",
                    multirotor_axis_tolerance[0], " or M_h ", multirotor_axis_tolerance[2],
                    "; every axis that varies at all is blended over, so states near them may be clamped.");
        active_axes_ = merged ? std::array<bool, 3> {spans[0] > 0.0, spans[1] > 0.0, spans[2] > 0.0} : beyond;
        for (std::size_t a = 0; a < 3; a++)
            if (!active_axes_[a] && spans[a] > 0.0)
                info("Multirotor condition axis ", a == 0 ? "x" : a == 1 ? "z" : "M_h", " spans only ", spans[a],
                        " across the conditions, within ", multirotor_axis_tolerance[a], ": treated as constant.");
        active_condition_dims_ = static_cast<std::size_t>(active_axes_[0]) + static_cast<std::size_t>(active_axes_[1])
                + static_cast<std::size_t>(active_axes_[2]);
        if (active_condition_dims_ == 0)
        {
            if (advance_ratios.size() >= 2)
                input_error("Database ", datafile_path, ": its ", advance_ratios.size(), " spheres are all at one "
                        "multirotor condition (x ", advance_ratio_min, ", z ", flight_path_angle_min, ", M_h ",
                        thrust_coefficient_min, "); there is nothing to interpolate between.");
            active_axes_ = {true, false, false};
            active_condition_dims_ = 1;
        }
        info("Multirotor conditions blend over", active_axes_[0] ? " x" : "", active_axes_[1] ? " z" : "",
                active_axes_[2] ? " M_h" : "", ".");
    }

    // An axis that does not vary cannot be scaled to [0, 1]: (x - min) / 0 is 0/0,
    // NaN, and a triangulation built on NaN answered every query with one
    // arbitrary sphere, silently (a level-flight-only build gave 114.0 dB at four
    // conditions whose true levels were 100 to 112). The triangulation needs every
    // axis it uses to vary, so a database of several spheres that does not is
    // refused here, naming the axis; a single sphere has nothing to triangulate
    // and takes the nearest-condition path, whatever its axes do.
    if (advance_ratios.size() >= 2 && condition_axes_ == ConditionAxes::helicopter)
    {
        const auto require_varying = [&](const char* axis, double low, double high) {
            if (!(high > low))
            {
                input_error("Database ", datafile_path, ": the ", axis, " is ", low,
                        " in all ", advance_ratios.size(), " spheres, so the operating conditions "
                        "cannot be interpolated over it. The triangulation needs the advance "
                        "ratio and the flight path angle to vary (and the thrust coefficient too, "
                        "unless the database is fixed_load_factor).");
            }
        };
        require_varying("advance ratio", advance_ratio_min, advance_ratio_max);
        require_varying("flight path angle", flight_path_angle_min, flight_path_angle_max);
        if (!fixed_load_factor_)
            require_varying("thrust coefficient", thrust_coefficient_min, thrust_coefficient_max);
    }
    // BlendPolicy::aam's search, over the raw conditions (it brackets in speed
    // and flight path angle, not in the normalized space).  AAM has no thrust
    // axis.  On a fixed_load_factor database the law carries C_T and every
    // sphere is in the one layer; otherwise the spheres are grouped by their
    // stored C_T (a database built over load factors stores a few distinct
    // values), and a state searches the layer nearest its own.  A multirotor's
    // axes are not AAM's, and --blend aam is refused for them.
    if (condition_axes_ == ConditionAxes::helicopter)
    {
        std::vector<std::size_t> order(advance_ratios.size());
        std::iota(order.begin(), order.end(), std::size_t {0});
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return thrust_coefficients[a] < thrust_coefficients[b];
        });
        const auto same_layer = [](double a, double b) {
            return std::fabs(a - b) <= 1e-9 * std::max(std::fabs(a), std::fabs(b));
        };
        std::vector<std::vector<std::size_t>> members;
        std::vector<double> layer_ct;
        for (const std::size_t i : order)
        {
            if (members.empty() || (!fixed_load_factor_ && !same_layer(layer_ct.back(), thrust_coefficients[i])))
            {
                members.emplace_back();
                layer_ct.push_back(thrust_coefficients[i]);
            }
            members.back().push_back(i);
        }
        aam_layers_.clear();
        for (std::size_t l = 0; l < members.size(); l++)
        {
            std::sort(members[l].begin(), members[l].end());
            std::vector<double> mu, gamma;
            for (const std::size_t i : members[l])
            {
                mu.push_back(advance_ratios[i]);
                gamma.push_back(flight_path_angles[i]);
            }
            AamLayer layer {layer_ct[l], {}, members[l].size()};
            layer.selector.build(mu, gamma, members[l]);
            aam_layers_.push_back(std::move(layer));
        }
    }

    // Normalize operating conditions: each axis the triangulation uses to [0, 1]
    // (active_axes_: a helicopter's mu and gamma, and C_T unless the database is
    // fixed_load_factor, whose C_T is one constant; a multirotor's varying axes).
    {
        std::vector<double>* slots[3] = {&advance_ratios, &flight_path_angles, &thrust_coefficients};
        const double lows[3] = {advance_ratio_min, flight_path_angle_min, thrust_coefficient_min};
        const double highs[3] = {advance_ratio_max, flight_path_angle_max, thrust_coefficient_max};
        for (std::size_t a = 0; a < 3; a++)
            if (active_axes_[a])
                for (auto& x : *slots[a])
                    x = unit_interval(x, lows[a], highs[a]);
        trace("Normalized conditions = ", advance_ratios, ", ", flight_path_angles, ", ", thrust_coefficients);
    }

    // Pack the normalized axes into the row-major point array the
    // interpolator takes -- (mu, gamma, CT) ordinarily, (mu, gamma) alone for
    // a fixed_load_factor database, where CT carries no information and
    // including it as a third, constant coordinate would make every point
    // coplanar and the 3D triangulation degenerate.  A fourth operating
    // parameter would be another column here and nothing else -- the
    // interpolator's dimension is a constructor argument, not a fixed three.
    if (!coherence_record_.tonal_fraction.empty() && coherence_record_.tonal_fraction.size() != frequencies_.size())
        input_error("The database attribute coherence_tonal_fraction holds ", coherence_record_.tonal_fraction.size(),
                " values; it needs one per band of the database's spectra, ", frequencies_.size(), ".");
    std::vector<double> conditions(advance_ratios.size() * active_condition_dims_);
    for (std::size_t i = 0; i < advance_ratios.size(); i++)
    {
        const double values[3] = {advance_ratios[i], flight_path_angles[i], thrust_coefficients[i]};
        std::size_t column = 0;
        for (std::size_t a = 0; a < 3; a++)
            if (active_axes_[a])
                conditions[i * active_condition_dims_ + column++] = values[a];
    }
    normalized_conditions_ = conditions;
    // The triangulation touches no netCDF state, and nc_close takes about as long:
    // it tears down the metadata netCDF-4 read for every group at nc_open, about
    // 0.1 s for the shipped file's 1312.  So they run at once.
    auto build = [&] { interpolator_.build(active_condition_dims_, advance_ratios.size(), conditions.data()); };
    std::future<void> triangulation;
    try
    {
        triangulation = std::async(std::launch::async, build);
    }
    catch (const std::system_error&)
    {
        // No thread to be had: do them one after the other.
        guard.close();
        build();
        return;
    }
    guard.close();
    triangulation.get();
}

namespace {

// Per tone of `source`, the widest phase step (rad) between neighboring cells
// (along phi, across the seam where phi spans the circle, and along theta) that
// are both within 20 dB of the tone's peak, at any condition: past 90 degrees
// the grid does not resolve the phase, and interpolating it across a cell is a
// guess.  With `azimuth` and `orders`, each amplitude is first unwound by
// exp(-i orders[k] azimuth[cell]), as the lookup interpolates it.
std::vector<double> widest_phase_steps(const ToneSource& source, const GridAxis& phis, const GridAxis& thetas,
        std::size_t n_conditions, const std::vector<double>* azimuth, const std::vector<int>* orders)
{
    const std::size_t n_phi = phis.size(), n_theta = thetas.size(), n_cells = n_phi * n_theta;
    const std::size_t n_tones = source.tone_count();
    std::vector<double> widest_step(n_tones, 0.0);
    double widest = 0.0;
    for (std::size_t m = 1; m < n_phi; m++)
        widest = std::max(widest, phis[m] - phis[m - 1]);
    const bool full_circle = n_phi > 2 && phis[0] + 360.0 - phis[n_phi - 1] <= widest + 1e-9;
    // 20 dB below the peak, as a pressure ratio.
    constexpr float within = 0.1F;
    std::vector<std::complex<double>> values(n_cells);
    for (std::size_t c = 0; c < n_conditions; c++)
    {
        for (std::size_t k = 0; k < n_tones; k++)
        {
            float peak = 0.0F;
            for (std::size_t cell = 0; cell < n_cells; cell++)
            {
                const auto a = source.amplitudes[(c * n_cells + cell) * n_tones + k];
                peak = std::max(peak, std::abs(a));
                values[cell] = std::complex<double>(a.real(), a.imag());
                if (azimuth && (*orders)[k] != 0)
                    values[cell] *= std::polar(1.0, -(*orders)[k] * (*azimuth)[cell]);
            }
            if (!(peak > 0.0F))
                continue;
            const double floor = static_cast<double>(peak * within);
            double& step = widest_step[k];
            const auto steps = [&](std::size_t a, std::size_t b) {
                const auto pa = values[a], pb = values[b];
                if (std::abs(pa) < floor || std::abs(pb) < floor)
                    return;
                step = std::max(step, std::fabs(std::arg(pb * std::conj(pa))));
            };
            for (std::size_t m = 0; m < n_phi; m++)
            {
                for (std::size_t n = 0; n < n_theta; n++)
                {
                    const std::size_t cell = m * n_theta + n;
                    if (m + 1 < n_phi)
                        steps(cell, cell + n_theta);
                    if (full_circle && m + 1 == n_phi)
                        steps(cell, n);
                    if (n + 1 < n_theta)
                        steps(cell, cell + 1);
                }
            }
        }
    }
    return widest_step;
}

// A sphere direction's azimuth about the frame's up axis, toward starboard
// (rad): phi and theta (deg) as lookup_angles gives them, theta from the nose
// and phi about it, 0 straight down and +90 to starboard.
double shaft_azimuth(double phi_deg, double theta_deg)
{
    const double phi = phi_deg * (pi / 180.0), theta = theta_deg * (pi / 180.0);
    return std::atan2(std::sin(theta) * std::sin(phi), std::cos(theta));
}

// A sphere direction's polar angle from the frame's up axis (rad): the shaft
// axes a rotor's rotating modes are written in (shaft_azimuth the azimuth).
double shaft_polar(double phi_deg, double theta_deg)
{
    return std::acos(std::clamp(grid_direction(phi_deg, theta_deg).up, -1.0, 1.0));
}

// The largest degree of a tone's rotating modes (Database::fit_tone_modes).
constexpr int max_mode_degree = 16;

// The fully normalized associated Legendre recurrences' factors to
// max_mode_degree, computed once.
struct LegendreFactors
{
    // One degree beyond the modes': their near-field term's (compute_mode_near_fields).
    static constexpr int n = max_mode_degree + 2;
    double diagonal[n] {}, next[n] {}, a[n][n] {}, b[n][n] {};
};

const LegendreFactors& legendre_factors()
{
    static const LegendreFactors f = [] {
        LegendreFactors t;
        for (int m = 1; m < LegendreFactors::n; m++)
            t.diagonal[m] = -std::sqrt((2.0 * m + 1.0) / (2.0 * m));
        for (int m = 0; m < LegendreFactors::n; m++)
            t.next[m] = std::sqrt(2.0 * m + 3.0);
        for (int m = 0; m < LegendreFactors::n; m++)
            for (int l = m + 2; l < LegendreFactors::n; l++)
            {
                const double mm = static_cast<double>(m) * m;
                t.a[l][m] = std::sqrt((4.0 * l * l - 1.0) / (static_cast<double>(l) * l - mm));
                t.b[l][m] = std::sqrt(((l - 1.0) * (l - 1.0) - mm) / (4.0 * (l - 1.0) * (l - 1.0) - 1.0));
            }
        return t;
    }();
    return f;
}

} // namespace

// Orthonormal spherical harmonics Y_l^k(polar, azimuth), l <= degree <=
// max_mode_degree + 1, at index l (l + 1) + k: the fully normalized associated
// Legendre functions (with the Condon-Shortley phase) by the standard stable
// recurrences, times e^(i k azimuth), and Y_l^-k = (-1)^k conj(Y_l^k).  The
// index does not depend on `degree`, so a lower degree's are a prefix.
void spherical_harmonics(int degree, double polar, double azimuth, std::complex<double>* out)
{
    assert(degree >= 0 && degree <= max_mode_degree + 1);
    const LegendreFactors& f = legendre_factors();
    const double x = std::cos(polar), sine = std::sin(polar);
    double p[LegendreFactors::n][LegendreFactors::n];
    p[0][0] = std::sqrt(1.0 / (4.0 * pi));
    for (int m = 1; m <= degree; m++)
        p[m][m] = f.diagonal[m] * sine * p[m - 1][m - 1];
    for (int m = 0; m < degree; m++)
        p[m + 1][m] = f.next[m] * x * p[m][m];
    for (int m = 0; m <= degree; m++)
        for (int l = m + 2; l <= degree; l++)
            p[l][m] = f.a[l][m] * (x * p[l - 1][m] - f.b[l][m] * p[l - 2][m]);
    const std::complex<double> turn = std::polar(1.0, azimuth);
    std::complex<double> winding(1.0, 0.0);
    for (int m = 0; m <= degree; m++, winding *= turn)
        for (int l = m; l <= degree; l++)
        {
            const std::complex<double> y = p[l][m] * winding;
            out[l * (l + 1) + m] = y;
            if (m > 0)
                out[l * (l + 1) - m] = (m % 2 == 0 ? 1.0 : -1.0) * std::conj(y);
        }
}

namespace {

// Adds sign * conj(row) row^T to the lower triangle of the n x n Hermitian
// `gram` (row-major).
void add_outer(const std::complex<double>* row, std::size_t n, double sign, std::complex<double>* gram)
{
    for (std::size_t i = 0; i < n; i++)
    {
        const std::complex<double> left = sign * std::conj(row[i]);
        for (std::size_t j = 0; j <= i; j++)
            gram[i * n + j] += left * row[j];
    }
}

// Factors the Hermitian A (its lower triangle, row-major, stride wide) in place
// as L L^H, as far as it is positive definite: returns the rows factored (n
// where it all is).  The factor's leading m x m block is that of A's leading
// block, so one factorization serves every m up to the count.
std::size_t cholesky(std::complex<double>* a, std::size_t stride, std::size_t n)
{
    for (std::size_t i = 0; i < n; i++)
        for (std::size_t j = 0; j <= i; j++)
        {
            std::complex<double> sum = a[i * stride + j];
            for (std::size_t k = 0; k < j; k++)
                sum -= a[i * stride + k] * std::conj(a[j * stride + k]);
            if (i == j)
            {
                if (!(sum.real() > 0.0))
                    return i;
                a[i * stride + i] = std::sqrt(sum.real());
            }
            else
                a[i * stride + j] = sum / a[j * stride + j].real();
        }
    return n;
}

// Solves A x = b with the leading n x n block of cholesky's factor of A.
void cholesky_solve(const std::complex<double>* l, std::size_t stride, std::size_t n, const std::complex<double>* b,
        std::complex<double>* x)
{
    for (std::size_t i = 0; i < n; i++)
    {
        std::complex<double> sum = b[i];
        for (std::size_t k = 0; k < i; k++)
            sum -= l[i * stride + k] * x[k];
        x[i] = sum / l[i * stride + i].real();
    }
    for (std::size_t i = n; i-- > 0;)
    {
        std::complex<double> sum = x[i];
        for (std::size_t k = i + 1; k < n; k++)
            sum -= std::conj(l[k * stride + i]) * x[k];
        x[i] = sum / l[i * stride + i].real();
    }
}

// A root attribute's list of names, split at commas and blanks.
std::vector<std::string> split_names(const std::string& text)
{
    std::vector<std::string> names;
    std::string name;
    for (const char ch : text + ",")
    {
        if (ch == ',' || ch == ' ' || ch == '\t')
        {
            if (!name.empty())
                names.push_back(name);
            name.clear();
        }
        else
        {
            name += ch;
        }
    }
    return names;
}

// A variable's values as double, whatever its shape, holding exactly `count`
// of them; `what` names its owner for the refusals.
std::vector<double> read_exact(int ncid, const char* name, std::size_t count, const std::string& what)
{
    int varid = 0;
    if (NC_NOERR != nc_inq_varid(ncid, name, &varid))
        input_error(what, " has no variable ", name, ".");
    if (netcdf::element_count(ncid, varid) != count)
        input_error(what, "'s ", name, " does not hold ", count, " values.");
    std::vector<double> values(count);
    if (NC_NOERR != nc_get_var_double(ncid, varid, values.data()))
        input_error("Could not read ", what, "'s ", name, ".");
    return values;
}

} // namespace

void Database::load_tone_sources(int file_ncid, const std::vector<int>& group_ids, const std::string& datafile_path,
        ToneBlend blend, bool modes)
{
    // A format 2 database may hold spheres alone; its sources are listed at the
    // root, each a subgroup of every condition group.
    const auto listed = read_root_text(file_ncid, "sources");
    if (!listed)
        return;
    const std::vector<std::string> tags = split_names(*listed);
    if (tags.empty())
        input_error("Database ", datafile_path, " has an empty sources attribute.");
    const std::set<std::string> tag_set(tags.begin(), tags.end());
    if (tag_set.size() != tags.size())
        input_error("Database ", datafile_path, " lists a source twice in sources '", *listed, "'.");
    // Tones beside bands are counted once only if the file says whether the
    // bands already hold them.
    if (!read_root_text(file_ncid, "band_content"))
        input_error("Database ", datafile_path, " carries pure-tone sources but no band_content: it must say "
                "whether its band spectrum holds the tones (total) or leaves them out (broadband).");
    const std::size_t n_cells = phis.size() * thetas.size();
    tone_sources_.assign(tags.size(), {});
    for (std::size_t s = 0; s < tags.size(); s++)
        tone_sources_[s].tag = tags[s];
    condition_airspeed_.assign(group_ids.size(), std::numeric_limits<double>::quiet_NaN());
    condition_climb_.assign(group_ids.size(), std::numeric_limits<double>::quiet_NaN());
    for (std::size_t i = 0; i < group_ids.size(); i++)
    {
        const int group_id = group_ids[i];
        // A multirotor condition's flight speed and climb rate, informative but for
        // the near-field term's flight Mach number.
        if (int id = 0; NC_NOERR == nc_inq_varid(group_id, "airspeed", &id))
            require_scalar(group_id, "airspeed", &condition_airspeed_[i]);
        if (int id = 0; NC_NOERR == nc_inq_varid(group_id, "climb_rate", &id))
            require_scalar(group_id, "climb_rate", &condition_climb_[i]);
        // Exactly the listed sources: blending conditions needs every source at
        // every one of them.
        int n_sub = 0;
        if (NC_NOERR != nc_inq_grps(group_id, &n_sub, nullptr))
            input_error("Database ", datafile_path, ": cannot list the subgroups of sphere ", i, ".");
        std::vector<int> sub_ids(static_cast<std::size_t>(n_sub));
        if (n_sub > 0 && NC_NOERR != nc_inq_grps(group_id, &n_sub, sub_ids.data()))
            input_error("Database ", datafile_path, ": cannot list the subgroups of sphere ", i, ".");
        std::set<std::string> present;
        for (const int id : sub_ids)
        {
            char name[NC_MAX_NAME + 1] = {};
            if (NC_NOERR == nc_inq_grpname(id, name))
                present.insert(name);
        }
        if (present != tag_set)
        {
            std::ostringstream have, want;
            for (const auto& name : present)
                have << (have.tellp() > 0 ? ", " : "") << name;
            for (const auto& name : tags)
                want << (want.tellp() > 0 ? ", " : "") << name;
            input_error("Database ", datafile_path, ": sphere ", i, " holds the sources {", have.str(),
                    "} but the root lists {", want.str(), "}: every condition must carry the same sources.");
        }
        for (std::size_t s = 0; s < tags.size(); s++)
        {
            ToneSource& source = tone_sources_[s];
            int sid = 0;
            if (NC_NOERR != nc_inq_grp_ncid(group_id, tags[s].c_str(), &sid))
                input_error("Database ", datafile_path, ": cannot open source ", tags[s], " of sphere ", i, ".");
            const std::string what = "Database " + datafile_path + ": source " + tags[s] + " of sphere "
                    + std::to_string(i);
            const auto reference_text = read_root_text(sid, "phase_reference");
            if (!reference_text)
                input_error(what, " has no phase_reference: it must say whether its phases are tied to the rotor "
                        "azimuth (rotor_azimuth), known only between directions (relative), or absent (none).");
            const auto reference = parse_phase_reference(*reference_text);
            if (!reference)
                input_error(what, " has phase_reference '", *reference_text, "'; expected rotor_azimuth, relative or "
                        "none.");
            const std::string sync_group = read_root_text(sid, "sync_group").value_or("");
            const auto center = read_exact(sid, "center", 3, what);
            double shaft_rate = 0.0;
            require_scalar(sid, "shaft_rate", &shaft_rate);
            if (!std::isfinite(shaft_rate) || shaft_rate == 0.0)
                input_error(what, " has shaft_rate ", shaft_rate, " rad/s; a rotor's tones need a turning shaft.");
            int harmonic_id = 0;
            if (NC_NOERR != nc_inq_varid(sid, "harmonic", &harmonic_id))
                input_error(what, " has no variable harmonic.");
            const auto n_tones = netcdf::element_count(sid, harmonic_id);
            if (!n_tones || *n_tones == 0)
                input_error(what, " has no tones (harmonic is empty).");
            const auto orders = read_exact(sid, "harmonic", *n_tones, what);
            std::vector<int> harmonics;
            for (const double m : orders)
            {
                if (!(m >= 1.0) || m != std::round(m) || m > 1e6)
                    input_error(what, " has harmonic ", m, ": a tone's shaft order must be a whole number from 1.");
                harmonics.push_back(static_cast<int>(m));
            }
            const auto frequencies = read_exact(sid, "frequency", *n_tones, what);
            for (std::size_t k = 0; k < *n_tones; k++)
            {
                const double expected = harmonics[k] * std::fabs(shaft_rate) / (2.0 * pi);
                if (!(std::fabs(frequencies[k] - expected) <= 1e-5 * expected))
                    input_error(what, ": tone ", k, " at ", frequencies[k], " Hz is not shaft order ", harmonics[k],
                            " of its shaft rate ", shaft_rate, " rad/s (", expected, " Hz): each tone must be an "
                            "integer order of the shaft rate.");
            }
            if (i == 0)
            {
                source.phase_reference = *reference;
                source.sync_group = sync_group;
                source.harmonics = harmonics;
            }
            else if (*reference != source.phase_reference || sync_group != source.sync_group
                    || harmonics != source.harmonics)
            {
                input_error(what, " differs from sphere 0's in its phase_reference, sync_group or harmonics; a source "
                        "keeps them at every condition.");
            }
            const std::size_t tones = harmonics.size();
            // The file's rows are its sphere's channels; cell_of puts each in its
            // sorted cell, as the band amplitude beside it is.
            const std::vector<std::size_t>* cell_of = i < tone_cell_of_.size() ? &tone_cell_of_[i] : nullptr;
            const auto amplitude = read_exact(sid, "amplitude", n_cells * tones, what);
            refuse_fill_values(datafile_path, i, ("amplitude of source " + tags[s]).c_str(), amplitude);
            std::vector<double> phase(n_cells * tones, 0.0);
            if (*reference != PhaseReference::none)
            {
                phase = read_exact(sid, "phase", n_cells * tones, what);
                refuse_fill_values(datafile_path, i, ("phase of source " + tags[s]).c_str(), phase);
            }
            if (!source.shaft_rates.empty() && (shaft_rate > 0.0) != (source.shaft_rates.front() > 0.0))
                input_error(what, " turns the other way (shaft_rate ", shaft_rate, " rad/s) from sphere 0's (",
                        source.shaft_rates.front(), " rad/s); a rotor keeps its sense of rotation.");
            if (condition_axes_ == ConditionAxes::multirotor)
            {
                // Its speed at this condition over the hover tip speed's shaft
                // rate there: what scales with the state's own Omega_h.
                double ratio = 0.0;
                require_scalar(sid, "speed_ratio", &ratio);
                if (!(ratio > 0.0) || !std::isfinite(ratio))
                    input_error(what, " has speed_ratio ", ratio, "; a rotor's speed over the hover shaft rate must "
                            "be positive.");
                source.speed_ratios.push_back(ratio);
            }
            source.centers.push_back({center[0], center[1], center[2]});
            source.shaft_rates.push_back(shaft_rate);
            double azimuth = std::numeric_limits<double>::quiet_NaN();
            if (int azimuth_id = 0; NC_NOERR == nc_inq_varid(sid, "azimuth", &azimuth_id))
            {
                require_scalar(sid, "azimuth", &azimuth);
                if (!std::isfinite(azimuth))
                    input_error(what, " has azimuth ", azimuth, "; the rotor azimuth its phases were locked to must "
                            "be a finite number of degrees.");
            }
            source.azimuths_deg.push_back(azimuth);
            source.frequencies.insert(source.frequencies.end(), frequencies.begin(), frequencies.end());
            // Gridded over the sorted unique angles, as a band amplitude is; an
            // empty (non-finite) level is no pressure.
            const std::size_t offset = source.amplitudes.size();
            source.amplitudes.resize(offset + n_cells * tones, std::complex<float>(0.0F, 0.0F));
            for (std::size_t row = 0; row < n_cells; row++)
            {
                const std::size_t cell = cell_of != nullptr && cell_of->size() == n_cells ? (*cell_of)[row] : row;
                for (std::size_t k = 0; k < tones; k++)
                {
                    const std::size_t slot = row * tones + k;
                    const double level = amplitude[slot];
                    if (!std::isfinite(level))
                        continue;
                    if (!std::isfinite(phase[slot]))
                        input_error(what, " has a non-finite phase where its amplitude is finite.");
                    source.amplitudes[offset + cell * tones + k] = std::polar(
                            static_cast<float>(std::pow(10.0, level / 20.0)), static_cast<float>(phase[slot] * pi / 180.0));
                }
            }
            // The source's axes: the database's sphere frame, or the airframe's.
            {
                const std::string frame = read_root_text(sid, "frame").value_or("sphere");
                if (frame != "sphere" && frame != "body")
                    input_error(what, " has frame '", frame, "'; expected sphere (the database's sphere frame) or "
                            "body (the airframe's axes).");
                // Format 3 is what stops a reader without body axes, which would
                // take the source as level; the file has to say so.
                if (frame == "body" && database_version_ < 3)
                    input_error(what, " is in body axes (frame = body) in a database of database_version ",
                            database_version_, "; body axes need format 3, which a NICEOPS that does not know them "
                            "refuses. Rebuild it with a panam that writes it.");
                if (i == 0)
                    source.body_frame = frame == "body";
                else if (source.body_frame != (frame == "body"))
                    input_error(what, " has frame ", frame, ", unlike sphere 0; a source keeps its axes at every "
                            "condition.");
            }
            // The fitted directivity the grid was evaluated from (optional): complex
            // peak pressure (Pa) at the sphere radius as orthonormal spherical
            // harmonics, polar angle from the down axis, azimuth from the nose toward
            // starboard, l <= degree and k = -l..l in that order.  Converted to the
            // modes' convention (polar from up: Y_l^k(pi - b, a) = (-1)^(l + k)
            // Y_l^k(b, a)) and units (rms over 20 uPa).
            int stored_id = 0;
            const bool stored = NC_NOERR == nc_inq_varid(sid, "directivity_real", &stored_id);
            if (i == 0)
                source.stored_degree = stored ? -1 : 0;
            else if (stored != (source.stored_degree != 0))
                input_error(what, stored ? " has" : " has no", " directivity_real, unlike sphere 0; a source "
                        "stores its fitted directivity at every condition or at none.");
            if (stored)
            {
                // Read as a number, whole and bounded before any arithmetic on it; a
                // degree past what the run evaluates (max_mode_degree) is read, and
                // falls back to a fit.
                double degree_value = std::numeric_limits<double>::quiet_NaN();
                if (netcdf::single_value(sid, stored_id, "degree", degree_value) != netcdf::Single::ok
                        || !(degree_value >= 0.0) || degree_value != std::floor(degree_value))
                    input_error(what, ": directivity_real needs its expansion's degree (an attribute degree, a "
                            "whole number from 0), and has ", degree_value, ".");
                if (degree_value > 1000.0)
                    input_error(what, ": directivity_real has degree ", degree_value, "; an expansion's degree is at "
                            "most 1000.");
                const int degree = static_cast<int>(degree_value);
                if (source.stored_degree > 0 && degree != source.stored_degree)
                    input_error(what, ": directivity_real has degree ", degree, ", unlike sphere 0's ",
                            source.stored_degree, "; a source's fitted directivity keeps its degree.");
                if (degree == 0)
                    input_error(what, ": directivity_real has degree 0, which carries no directivity.");
                const auto n = static_cast<std::size_t>((degree + 1) * (degree + 1));
                const auto re = read_exact(sid, "directivity_real", tones * n, what);
                const auto im = read_exact(sid, "directivity_imag", tones * n, what);
                source.stored_degree = degree;
                const double scale = 1.0 / (std::sqrt(2.0) * 20e-6);
                for (std::size_t k = 0; k < tones; k++)
                    for (int l = 0; l <= degree; l++)
                        for (int q = -l; q <= l; q++)
                        {
                            const std::size_t j = static_cast<std::size_t>(l * (l + 1) + q);
                            const double x = re[k * n + j], y = im[k * n + j];
                            if (!std::isfinite(x) || !std::isfinite(y))
                                input_error(what, ": directivity_real or directivity_imag holds a non-finite "
                                        "coefficient.");
                            const double sign = (l + q) % 2 == 0 ? 1.0 : -1.0;
                            source.stored_modes.push_back(sign * scale * std::complex<double>(x, y));
                        }
            }
            // The tones' parts without a stable phase (optional): level only, added in
            // energy (THEORY 4.4).  A source carries them at every condition or none.
            int incoherent_id = 0;
            const bool incoherent = NC_NOERR == nc_inq_varid(sid, "incoherent_amplitude", &incoherent_id);
            if (i == 0)
                source.has_incoherent = incoherent;
            else if (incoherent != source.has_incoherent)
                input_error(what, incoherent ? " has" : " has no", " incoherent_amplitude, unlike sphere 0; a source "
                        "carries its tones' incoherent parts at every condition or at none.");
            if (incoherent)
            {
                const auto levels = read_exact(sid, "incoherent_amplitude", n_cells * tones, what);
                refuse_fill_values(datafile_path, i, ("incoherent_amplitude of source " + tags[s]).c_str(), levels);
                const std::size_t at = source.incoherent_db.size();
                source.incoherent_db.resize(at + n_cells * tones, -std::numeric_limits<float>::infinity());
                for (std::size_t row = 0; row < n_cells; row++)
                {
                    const std::size_t cell = cell_of != nullptr && cell_of->size() == n_cells ? (*cell_of)[row] : row;
                    for (std::size_t k = 0; k < tones; k++)
                    {
                        const double level = levels[row * tones + k];
                        if (std::isnan(level) || level == std::numeric_limits<double>::infinity())
                            input_error(what, " has incoherent_amplitude ", level, "; a level is finite, or -inf "
                                    "where the tone has no incoherent part.");
                        source.incoherent_db[at + cell * tones + k] = static_cast<float>(level);
                    }
                }
            }
        }
    }
    // Each cell's azimuth about the sphere frame's up axis, toward starboard: a
    // shaft-order tone's phase winds as exp(+i sign(shaft rate) m alpha) about
    // its rotor's shaft (THEORY 4.4), which is what makes it step between cells.
    {
        const std::size_t n_phi = phis.size(), n_theta = thetas.size();
        cell_shaft_azimuth_.assign(n_phi * n_theta, 0.0);
        for (std::size_t m = 0; m < n_phi; m++)
            for (std::size_t n = 0; n < n_theta; n++)
                cell_shaft_azimuth_[m * n_theta + n] = shaft_azimuth(phis[m], thetas[n]);
    }
    for (auto& source : tone_sources_)
    {
        // Per tone, the unwound phase where it is the smoother on this grid (its
        // widest step between neighboring cells within 20 dB of the peak), the
        // stored one otherwise; the resolution check then judges what is
        // interpolated.
        const int sense = source.shaft_rates.front() > 0.0 ? 1 : -1;
        const auto wound = widest_phase_steps(source, phis, thetas, group_ids.size(), nullptr, nullptr);
        std::vector<int> orders(source.tone_count());
        for (std::size_t k = 0; k < orders.size(); k++)
            orders[k] = sense * source.harmonics[k];
        const auto unwound = widest_phase_steps(source, phis, thetas, group_ids.size(), &cell_shaft_azimuth_,
                &orders);
        source.unwind_order.assign(source.tone_count(), 0);
        std::vector<double> widest(source.tone_count());
        std::size_t chosen = 0, resolved_wound = 0;
        for (std::size_t k = 0; k < source.tone_count(); k++)
        {
            source.unwind_order[k] = unwound[k] < wound[k] ? orders[k] : 0;
            widest[k] = std::min(unwound[k], wound[k]);
            chosen += source.unwind_order[k] != 0;
            resolved_wound += wound[k] <= 0.5 * pi;
        }
        source.energy_only = std::vector<char>(source.tone_count(), 0);
        if (source.phase_reference == PhaseReference::none)
            source.energy_only.assign(source.tone_count(), 1);
        else
            for (std::size_t k = 0; k < source.tone_count(); k++)
                source.energy_only[k] = widest[k] > 0.5 * pi;
        if (source.phase_reference != PhaseReference::none)
            info("Database source ", source.tag, ": ", chosen, " of ", source.tone_count(), " tones are interpolated "
                    "with their phase unwound about the shaft; ",
                    std::count(source.energy_only.begin(), source.energy_only.end(), 0), " resolved (",
                    resolved_wound, " without unwinding).");
        info("Database source ", source.tag, ": ", source.tone_count(), " tones, phase_reference ",
                to_string(source.phase_reference), source.sync_group.empty() ? ", free-running" : ", sync group ",
                source.sync_group, ".");
    }
    // The near-field terms first, from the grid, for the tones it resolves; then
    // the rotating modes, which may resolve more (their near-field term stays 0).
    if (tone_near_field_)
        compute_tone_near_fields(datafile_path);
    if (modes)
        fit_tone_modes(blend);
    if (modes && tone_near_field_)
        compute_mode_near_fields();
    for (auto& source : tone_sources_)
    {
        const std::size_t tones = source.tone_count();
        source.blend.resize(tones);
        for (std::size_t k = 0; k < tones; k++)
            source.blend[k] = blend != ToneBlend::database ? blend
                    : source.phase_reference == PhaseReference::rotor_azimuth && !source.energy_only[k]
                    ? ToneBlend::complex
                    : ToneBlend::energy;
        const auto unresolved = static_cast<std::size_t>(std::count(source.energy_only.begin(), source.energy_only.end(), 1));
        if (source.phase_reference != PhaseReference::none && unresolved > 0)
        {
            std::ostringstream orders;
            for (std::size_t k = 0; k < tones; k++)
                if (source.energy_only[k])
                    orders << (orders.tellp() > 0 ? ", " : "") << source.harmonics[k];
            warn("Database ", datafile_path, ": source ", source.tag, " has ", unresolved, " of ", tones,
                    " tones (shaft orders ", orders.str(), ") whose phase steps more than 90 degrees between "
                    "neighboring cells within 20 dB of their peak: the grid does not resolve them, and they will be "
                    "summed in energy.");
        }
    }
}

void Database::fit_tone_modes(ToneBlend blend)
{
    // The degree the grid can carry (about 0.8 x 180 deg over its widest step:
    // 14 on a 10 deg grid, 9 on 15 deg), at most max_mode_degree.  Each tone read
    // as complex amplitudes takes the smallest even degree from 4 whose fit leaves
    // at most 1 % rms (relative, over the cells within 30 dB of its peak) at every
    // condition, else the degree with the least residual where that is at most
    // 5 %, else none (the grid's interpolation).  The fit is least squares over the
    // cells that hold the tone, with the smoothness penalty lambda N l (l + 1)
    // |c|^2 (lambda 1e-6, N the cells): PSU-WOPWOP spheres subsampled to 10 deg are
    // read back at 5 deg to 0.05 dB rms this way, against 0.78 for the bilinear dB
    // (THEORY 4.4).  The degrees are nested (spherical_harmonics), so one Cholesky
    // factorization per condition at the largest serves them all.
    const double step = std::max(grid_spacing(phis), grid_spacing(thetas));
    const int l_max = std::min(max_mode_degree, static_cast<int>(std::floor(0.8 * 180.0 / step)));
    // The sources whose tones are read as complex amplitudes, given a phase.
    const auto fitted_source = [blend](const ToneSource& s) {
        return blend == ToneBlend::complex ? s.phase_reference != PhaseReference::none
                                           : blend == ToneBlend::database && s.phase_reference == PhaseReference::rotor_azimuth;
    };
    const std::size_t n_theta = thetas.size(), n_cells = phis.size() * n_theta;
    const std::size_t conditions = conditions_.size();
    // A source that stores the directivity its grid was evaluated from is read
    // from it as it stands: the expansion itself, at its own degree, exact
    // between the nodes where a fit to the grid stops at the first degree within
    // 1 %.  It must reproduce the grid, or the two are not one field.
    for (auto& source : tone_sources_)
    {
        if (source.stored_degree <= 0 || !fitted_source(source))
            continue;
        const int degree = source.stored_degree;
        if (degree > max_mode_degree)
        {
            warn("Database source ", source.tag, " stores its directivity to degree ", degree, ", beyond the ",
                    max_mode_degree, " the run evaluates: its tones are fitted to the grid instead.");
            source.stored_degree = 0;
            continue;
        }
        const std::size_t tones = source.tone_count();
        const auto n = static_cast<std::size_t>((degree + 1) * (degree + 1));
        source.mode_stride = n;
        source.modes = source.stored_modes;
        source.mode_degree.assign(tones, 0);
        source.mode_present.assign(conditions * tones, 0);
        std::vector<std::complex<double>> y(n);
        std::ostringstream residuals;
        for (std::size_t k = 0; k < tones; k++)
        {
            double worst = 0.0;
            bool any = false;
            for (std::size_t c = 0; c < conditions; c++)
            {
                const auto* coef = &source.modes[(c * tones + k) * n];
                double peak = 0.0;
                for (std::size_t cell = 0; cell < n_cells; cell++)
                    peak = std::max(peak,
                            static_cast<double>(std::abs(source.amplitudes[(c * n_cells + cell) * tones + k])));
                if (!(peak > 0.0))
                {
                    // No tone at this condition: its coefficients say so too, or
                    // the two are not one field.
                    if (std::any_of(coef, coef + n, [](const auto& x) { return x != 0.0; }))
                        input_error("Database source ", source.tag, ": sphere ", c, "'s grid holds nothing at shaft "
                                "order ", source.harmonics[k], ", and its stored directivity (directivity_real, "
                                "directivity_imag) is not zero there; the grid must be the directivity evaluated.");
                    continue;
                }
                any = true;
                source.mode_present[c * tones + k] = 1;
                double err = 0.0, norm = 0.0;
                for (std::size_t cell = 0; cell < n_cells; cell++)
                {
                    const auto a = source.amplitudes[(c * n_cells + cell) * tones + k];
                    const std::complex<double> truth(a.real(), a.imag());
                    // Every cell with data, however quiet: a directivity loud where
                    // the grid is quiet is the same disagreement.  An empty cell is
                    // no data, not silence.
                    if (truth == 0.0)
                        continue;
                    spherical_harmonics(degree, shaft_polar(phis[cell / n_theta], thetas[cell % n_theta]),
                            cell_shaft_azimuth_[cell], y.data());
                    std::complex<double> v(0.0, 0.0);
                    for (std::size_t j = 0; j < n; j++)
                        v += coef[j] * y[j];
                    err += std::norm(v - truth);
                    norm += std::norm(truth);
                }
                worst = std::max(worst, std::sqrt(err / norm));
            }
            if (!any)
                continue;
            if (worst > 1e-3)
                input_error("Database source ", source.tag, ": its stored directivity (directivity_real, "
                        "directivity_imag) differs from its grid by ", 100.0 * worst, " % rms at shaft order ",
                        source.harmonics[k], "; the grid must be the directivity "
                        "evaluated, in the same frame and units.");
            source.mode_degree[k] = degree;
            source.energy_only[k] = 0;
            residuals << (k ? ", " : "") << source.harmonics[k] << ": " << std::setprecision(2) << 100.0 * worst
                      << " %";
        }
        info("Database source ", source.tag, ": rotating modes as stored, degree ", degree,
                " (their rms against the grid by shaft order: ", residuals.str(), ").");
    }
    const auto fitted_here = [&](const ToneSource& s) { return fitted_source(s) && s.stored_degree <= 0; };
    if (l_max < 4 || std::none_of(tone_sources_.begin(), tone_sources_.end(), fitted_here))
        return;
    const auto stride = static_cast<std::size_t>((l_max + 1) * (l_max + 1));
    std::vector<std::complex<double>> y(n_cells * stride);
    for (std::size_t cell = 0; cell < n_cells; cell++)
        spherical_harmonics(l_max, shaft_polar(phis[cell / n_theta], thetas[cell % n_theta]),
                cell_shaft_azimuth_[cell], &y[cell * stride]);
    // Every cell's contribution to the normal equations, summed once (lower triangle).
    std::vector<std::complex<double>> gram_all(stride * stride, 0.0);
    for (std::size_t cell = 0; cell < n_cells; cell++)
        add_outer(&y[cell * stride], stride, 1.0, gram_all.data());
    std::vector<int> degrees;
    for (int l = 4; l <= l_max; l += 2)
        degrees.push_back(l);
    if (degrees.back() != l_max)
        degrees.push_back(l_max);
    constexpr double lambda = 1e-6, tolerance = 0.01, acceptable = 0.05;
    // Per tone: each degree's coefficients at every condition, whether it solved
    // everywhere, and its worst residual.
    std::vector<std::complex<double>> work(stride * stride), rhs(stride), coefs(degrees.size() * conditions * stride);
    std::vector<char> solved(degrees.size());
    std::vector<double> worst(degrees.size());
    std::vector<std::size_t> loud;
    // The normal equations depend only on which cells hold the tone, which is often the same set
    // for many tones and conditions (all of them, in a prediction), so each set is factored once:
    // the last few sets' factors are kept, 0.8 MB each at degree 14.
    struct Factored
    {
        std::vector<char> holds; // by cell
        std::vector<std::complex<double>> factor;
        std::size_t rank = 0;
    };
    constexpr std::size_t factors_kept = 40;
    std::vector<Factored> factored;
    std::size_t factorizations = 0;
    std::vector<char> holds(n_cells);
    std::size_t fitted = 0, total = 0;
    for (auto& source : tone_sources_)
    {
        if (!fitted_here(source))
            continue;
        const std::size_t tones = source.tone_count();
        source.mode_degree.assign(tones, 0);
        source.mode_present.assign(conditions * tones, 1);
        source.mode_stride = stride;
        source.modes.assign(conditions * tones * stride, 0.0);
        std::ostringstream degrees_used;
        for (std::size_t k = 0; k < tones; k++)
        {
            total++;
            const auto amplitude = [&](std::size_t c, std::size_t cell) {
                const auto a = source.amplitudes[(c * n_cells + cell) * tones + k];
                return std::complex<double>(a.real(), a.imag());
            };
            std::fill(solved.begin(), solved.end(), 1);
            std::fill(worst.begin(), worst.end(), 0.0);
            bool usable = true;
            for (std::size_t c = 0; c < conditions && usable; c++)
            {
                // The normal equations over the cells that hold the tone: from
                // those, or every cell's less the rest, whichever are fewer.
                std::size_t present = 0;
                double peak = 0.0;
                for (std::size_t cell = 0; cell < n_cells; cell++)
                {
                    const double magnitude = std::abs(amplitude(c, cell));
                    holds[cell] = magnitude > 0.0;
                    present += magnitude > 0.0;
                    peak = std::max(peak, magnitude);
                }
                usable = present >= 16;
                if (!usable)
                    break;
                const auto known = std::find_if(factored.begin(), factored.end(),
                        [&](const Factored& f) { return f.holds == holds; });
                const bool form = known == factored.end();
                const bool from_present = 2 * present <= n_cells;
                if (form && from_present)
                    std::fill(work.begin(), work.end(), 0.0);
                else if (form)
                    work = gram_all;
                std::fill(rhs.begin(), rhs.end(), 0.0);
                loud.clear();
                for (std::size_t cell = 0; cell < n_cells; cell++)
                {
                    const auto a = amplitude(c, cell);
                    const double magnitude = std::abs(a);
                    const auto* row = &y[cell * stride];
                    if (!(magnitude > 0.0))
                    {
                        if (form && !from_present)
                            add_outer(row, stride, -1.0, work.data());
                        continue;
                    }
                    if (form && from_present)
                        add_outer(row, stride, 1.0, work.data());
                    if (magnitude >= peak * 0.0316227766)   // within 30 dB
                        loud.push_back(cell);
                    for (std::size_t i = 0; i < stride; i++)
                        rhs[i] += std::conj(row[i]) * a;
                }
                auto slot = static_cast<std::size_t>(known - factored.begin());
                if (form)
                {
                    const double n = static_cast<double>(present);
                    for (std::size_t i = 0; i < stride; i++)
                    {
                        const double l = std::floor(std::sqrt(static_cast<double>(i)));
                        work[i * stride + i] += lambda * n * l * (l + 1.0);
                    }
                    const std::size_t rank = cholesky(work.data(), stride, stride);
                    slot = factorizations++ % factors_kept; // the oldest, once there are that many
                    if (slot == factored.size())
                        factored.emplace_back();
                    factored[slot] = {holds, work, rank};
                }
                const std::complex<double>* factor = factored[slot].factor.data();
                const std::size_t rank = factored[slot].rank;
                for (std::size_t d = 0; d < degrees.size(); d++)
                {
                    const auto m = static_cast<std::size_t>((degrees[d] + 1) * (degrees[d] + 1));
                    if (!solved[d] || m > rank || present < m / 2)
                    {
                        solved[d] = 0;
                        continue;
                    }
                    auto* x = &coefs[(d * conditions + c) * stride];
                    cholesky_solve(factor, stride, m, rhs.data(), x);
                    double err = 0.0, norm = 0.0;
                    for (const std::size_t cell : loud)
                    {
                        std::complex<double> fit(0.0, 0.0);
                        for (std::size_t j = 0; j < m; j++)
                            fit += x[j] * y[cell * stride + j];
                        const auto truth = amplitude(c, cell);
                        err += std::norm(fit - truth);
                        norm += std::norm(truth);
                    }
                    worst[d] = std::max(worst[d], norm > 0.0 ? std::sqrt(err / norm) : 0.0);
                }
                // A residual only grows from condition to condition: once no degree can be
                // accepted, the conditions left decide nothing.
                bool open = false;
                for (std::size_t d = 0; d < degrees.size(); d++)
                    open = open || (solved[d] && worst[d] <= acceptable);
                if (!open)
                    break;
            }
            if (!usable)
                continue;
            std::size_t best = degrees.size();
            double best_residual = std::numeric_limits<double>::infinity();
            for (std::size_t d = 0; d < degrees.size(); d++)
            {
                if (!solved[d])
                    continue;
                if (worst[d] < best_residual)
                {
                    best_residual = worst[d];
                    best = d;
                }
                if (worst[d] <= tolerance)
                    break;
            }
            degrees_used << (k ? ", " : "") << source.harmonics[k] << ": ";
            if (!(best_residual <= acceptable))
            {
                // At least this much: the fit stops at the condition that rejects it.
                degrees_used << "grid (";
                if (std::isfinite(best_residual))
                    degrees_used << "over " << std::setprecision(2) << 100.0 * best_residual << " %)";
                else
                    degrees_used << "too few cells)";
                continue;
            }
            degrees_used << "L " << degrees[best] << " (" << std::setprecision(2) << 100.0 * best_residual << " %)";
            source.mode_degree[k] = degrees[best];
            // The modes resolve its phase, whatever the grid's steps between cells.
            source.energy_only[k] = 0;
            const auto m = static_cast<std::ptrdiff_t>((degrees[best] + 1) * (degrees[best] + 1));
            for (std::size_t c = 0; c < conditions; c++)
            {
                const auto from = coefs.begin() + static_cast<std::ptrdiff_t>((best * conditions + c) * stride);
                std::copy(from, from + m,
                        source.modes.begin() + static_cast<std::ptrdiff_t>((c * tones + k) * stride));
            }
            fitted++;
        }
        info("Database source ", source.tag, ": rotating modes by shaft order (the fit's rms at the nodes): ",
                degrees_used.str(), ".");
    }
    info("Pure tones read between the grid's nodes as rotating modes (degree up to ", l_max, "): ", fitted, " of ",
            total, " phased tones; the rest by the grid's interpolation.");
}

void Database::compute_tone_near_fields(const std::string& datafile_path)
{
    // The flight Mach vector of each condition in the sphere frame (forward,
    // starboard, up): along the nose in the flight-path frame, else climbing at
    // the condition's flight path angle. Its speed is the condition's airspeed
    // (multirotor), or its advance ratio times the database's tip speed
    // (helicopter); the sound speed is the standard atmosphere's, the term's
    // flight factor D = 1 - M.n depending on it only to second order.
    constexpr double sound_speed = 340.29;
    const std::size_t n_conditions = conditions_.size();
    const std::size_t n_phi = phis.size(), n_theta = thetas.size(), n_cells = n_phi * n_theta;
    std::vector<std::array<double, 3>> mach(n_conditions, {0.0, 0.0, 0.0});
    bool speed_unknown = false;
    for (std::size_t i = 0; i < n_conditions; i++)
    {
        double speed = 0.0, climb = 0.0;
        if (condition_axes_ == ConditionAxes::multirotor)
        {
            if (std::isfinite(condition_airspeed_[i]))
            {
                speed = condition_airspeed_[i];
                if (std::isfinite(condition_climb_[i]) && speed > 0.0)
                    climb = std::asin(std::clamp(condition_climb_[i] / speed, -1.0, 1.0));
            }
            else if (conditions_[i][0] != 0.0 || conditions_[i][1] != 0.0)
            {
                speed_unknown = true;
            }
        }
        else
        {
            if (std::isfinite(tip_speed_))
                speed = conditions_[i][0] * tip_speed_;
            else if (conditions_[i][0] != 0.0)
                speed_unknown = true;
            climb = conditions_[i][1] * (pi / 180.0);
        }
        const double m = speed / sound_speed;
        if (sphere_frame_kind_ == SphereFrameKind::flight_path)
            mach[i] = {m, 0.0, 0.0};
        else
            mach[i] = {m * std::cos(climb), 0.0, m * std::sin(climb)};
    }
    if (speed_unknown)
        warn("Database ", datafile_path, ": the near-field term takes its conditions' flight speed from ",
                condition_axes_ == ConditionAxes::multirotor ? "each condition's airspeed"
                                                             : "the root's main_rotor_tip_speed_meters_per_sec",
                ", which it lacks; it is taken as zero (D = 1), as in hover.");
    tone_mach_ = mach;
    std::vector<GridDirection> dirs(n_cells);
    for (std::size_t m = 0; m < n_phi; m++)
        for (std::size_t n = 0; n < n_theta; n++)
            dirs[m * n_theta + n] = grid_direction(phis[m], thetas[n]);
    const std::vector<double>& phi_values = phis.values();
    const std::vector<double>& theta_values = thetas.values();
    std::vector<std::complex<double>> field(n_cells);
    for (auto& source : tone_sources_)
    {
        const std::size_t tones = source.tone_count();
        source.near_field.assign(source.amplitudes.size(), std::complex<float>(0.0F, 0.0F));
        source.peak_amplitude.assign(n_conditions * tones, 0.0F);
        const int sense = source.shaft_rates.front() > 0.0 ? 1 : -1;
        for (std::size_t i = 0; i < n_conditions; i++)
            for (std::size_t k = 0; k < tones; k++)
            {
                float peak = 0.0F;
                for (std::size_t cell = 0; cell < n_cells; cell++)
                {
                    const auto a = source.amplitudes[(i * n_cells + cell) * tones + k];
                    peak = std::max(peak, std::abs(a));
                    const double d = 1.0 - (mach[i][0] * dirs[cell].forward + mach[i][1] * dirs[cell].starboard
                                                   + mach[i][2] * dirs[cell].up);
                    field[cell] = d * std::complex<double>(a.real(), a.imag());
                }
                source.peak_amplitude[i * tones + k] = peak;
                // A tone without a phase on this grid has no Laplacian to take.
                if (source.phase_reference == PhaseReference::none || source.energy_only[k] || !(peak > 0.0F))
                    continue;
                const auto lap = sphere_laplacian(phi_values, theta_values, field, sense * source.harmonics[k]);
                for (std::size_t cell = 0; cell < n_cells; cell++)
                    source.near_field[(i * n_cells + cell) * tones + k] = std::complex<float>(lap[cell]);
            }
        info("Database source ", source.tag, ": the first-order near-field term Lap[D A] is precomputed for its ",
                std::count(source.energy_only.begin(), source.energy_only.end(), 0), " resolved tones.");
    }
}

namespace {

// Gauss-Legendre's n nodes and weights on [-1, 1], by Newton's iteration on
// P_n from Chebyshev's guesses.
void gauss_legendre(std::size_t n, std::vector<double>& nodes, std::vector<double>& weights)
{
    nodes.assign(n, 0.0);
    weights.assign(n, 0.0);
    for (std::size_t i = 0; i < n; i++)
    {
        double x = std::cos(pi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        double derivative = 1.0;
        for (int iteration = 0; iteration < 100; iteration++)
        {
            double p0 = 1.0, p1 = x;
            for (std::size_t l = 2; l <= n; l++)
            {
                const double p2 = ((2.0 * l - 1.0) * x * p1 - (l - 1.0) * p0) / static_cast<double>(l);
                p0 = p1;
                p1 = p2;
            }
            derivative = static_cast<double>(n) * (x * p1 - p0) / (x * x - 1.0);
            const double step = p1 / derivative;
            x -= step;
            if (std::fabs(step) < 1e-16)
                break;
        }
        nodes[i] = x;
        weights[i] = 2.0 / ((1.0 - x * x) * derivative * derivative);
    }
}

} // namespace

void Database::compute_mode_near_fields()
{
    // Lap[D A] for a tone read from its modes, D = 1 - M.n: D A is a series of
    // degree L + 1 (n is degree 1), so projecting it onto the harmonics by a
    // quadrature exact to degree 2 L + 2 (Gauss-Legendre in cos(polar), uniform
    // in azimuth) and taking each degree's eigenvalue -l (l + 1) gives the term
    // exactly, where the grid's differences carry the grid's error and are zero
    // for a tone only the modes resolve (THEORY 4.4).
    for (auto& source : tone_sources_)
    {
        if (source.mode_degree.empty() || source.near_field.empty())
            continue;
        const int degree = *std::max_element(source.mode_degree.begin(), source.mode_degree.end());
        if (degree <= 0)
            continue;
        const int out_degree = degree + 1;
        // A tone's coefficients sit `mode_stride` apart (a fitted source's stride is
        // the grid's largest degree), and only its own degree's are summed: the
        // harmonics here run to the largest chosen degree plus one.
        const auto stride = source.mode_stride;
        const auto n_out = static_cast<std::size_t>((out_degree + 1) * (out_degree + 1));
        const std::size_t tones = source.tone_count(), conditions = conditions_.size();
        std::vector<double> nodes, weights;
        gauss_legendre(static_cast<std::size_t>(out_degree + 1), nodes, weights);
        const std::size_t n_azimuth = static_cast<std::size_t>(2 * out_degree + 2);
        // The harmonics at every quadrature point, to the output degree (the
        // input's are their prefix), with each point's weight and direction.
        const std::size_t points = nodes.size() * n_azimuth;
        std::vector<std::complex<double>> y(points * n_out);
        std::vector<double> w(points);
        std::vector<std::array<double, 3>> n(points);
        for (std::size_t i = 0; i < nodes.size(); i++)
            for (std::size_t j = 0; j < n_azimuth; j++)
            {
                const std::size_t p = i * n_azimuth + j;
                const double polar = std::acos(nodes[i]);
                const double azimuth = 2.0 * pi * static_cast<double>(j) / static_cast<double>(n_azimuth);
                spherical_harmonics(out_degree, polar, azimuth, &y[p * n_out]);
                w[p] = weights[i] * 2.0 * pi / static_cast<double>(n_azimuth);
                const double sine = std::sqrt(std::max(0.0, 1.0 - nodes[i] * nodes[i]));
                n[p] = {sine * std::cos(azimuth), sine * std::sin(azimuth), nodes[i]};
            }
        source.near_stride = n_out;
        source.near_modes.assign(conditions * tones * n_out, 0.0);
        for (std::size_t c = 0; c < conditions; c++)
        {
            const auto& m = tone_mach_[c];
            for (std::size_t k = 0; k < tones; k++)
            {
                if (source.mode_degree[k] <= 0)
                    continue;
                const auto* coef = &source.modes[(c * tones + k) * stride];
                const auto n_in = static_cast<std::size_t>((source.mode_degree[k] + 1) * (source.mode_degree[k] + 1));
                assert(n_in <= stride && n_in < n_out);
                auto* out = &source.near_modes[(c * tones + k) * n_out];
                for (std::size_t p = 0; p < points; p++)
                {
                    std::complex<double> a(0.0, 0.0);
                    for (std::size_t j = 0; j < n_in; j++)
                        a += coef[j] * y[p * n_out + j];
                    const double d = 1.0 - (m[0] * n[p][0] + m[1] * n[p][1] + m[2] * n[p][2]);
                    const std::complex<double> f = w[p] * d * a;
                    for (std::size_t j = 0; j < n_out; j++)
                        out[j] += f * std::conj(y[p * n_out + j]);
                }
                for (int l = 0; l <= out_degree; l++)
                    for (int q = -l; q <= l; q++)
                        out[static_cast<std::size_t>(l * (l + 1) + q)] *= -static_cast<double>(l * (l + 1));
            }
        }
    }
}

Database::Blend Database::blend_at(double advance_ratio, double flight_path_angle,
        double thrust_coefficient, const BlendOptions& options) const
{
    // One path for both kinds of axes: a helicopter's (mu, gamma, C_T) and a
    // multirotor's (x, z, M_h) in the same three slots.  Each axis the
    // triangulation uses (active_axes_) is normalized and clamped into its range;
    // the rest stay out.  The raw query C_T is kept for the analytic load-factor
    // correction, which compares it with reference_thrust_coefficient_ in
    // physical units.
    const bool multirotor = condition_axes_ == ConditionAxes::multirotor;
    const double raw_thrust_coefficient = thrust_coefficient;
    Blend blend;
    const double query[3] = {advance_ratio, flight_path_angle, thrust_coefficient};
    const double lows[3] = {advance_ratio_min, flight_path_angle_min, thrust_coefficient_min};
    const double highs[3] = {advance_ratio_max, flight_path_angle_max, thrust_coefficient_max};
    // A helicopter's clamp is strict and leaves a fixed_load_factor C_T out (its
    // law carries it); a multirotor's allows rounding, and reports a query off a
    // constant axis too, since the spheres say nothing else there.
    const double slack = multirotor ? 1e-12 : 0.0;
    bool clamped[3];
    for (std::size_t a = 0; a < 3; a++)
    {
        // An axis a multirotor database treats as constant (multirotor_axis_tolerance)
        // reports only a query beyond its tolerance.
        const double tolerance = multirotor && !active_axes_[a] ? multirotor_axis_tolerance[a] : 0.0;
        clamped[a] = (multirotor || active_axes_[a])
                && (query[a] < lows[a] * (1.0 - slack) - slack - tolerance
                        || query[a] > highs[a] * (1.0 + slack) + slack + tolerance);
    }
    blend.advance_ratio_clamped = clamped[0];
    blend.flight_path_angle_clamped = clamped[1];
    blend.thrust_coefficient_clamped = clamped[2];

    if (options.policy == BlendPolicy::aam)
    {
        if (multirotor)
            input_error("--blend aam brackets in airspeed and flight path angle, and this database's conditions are "
                    "in multirotor axes (x, z, M_h). Refused.");
        blend_aam(advance_ratio, flight_path_angle, thrust_coefficient, options, blend);
    }
    else
    {
        double normalized[condition_dims] = {0.0, 0.0, 0.0};
        std::size_t column = 0;
        for (std::size_t a = 0; a < 3; a++)
            if (active_axes_[a])
                normalized[column++] = clamp01(unit_interval(query[a], lows[a], highs[a]));
        trace("Normalized operating condition: ", normalized[0], ", ", normalized[1], ", ", normalized[2]);

        // A multirotor database of one condition has no triangulation to ask.
        if (options.policy == BlendPolicy::nearest || (multirotor && n_conditions == 1))
        {
            // The stored condition nearest the state in the space the
            // triangulation is built in, taken whole.  The padding repeats it,
            // rather than pointing at sphere 0 as a degenerate barycentric
            // blend does, so the bounds group it with itself alone.
            const std::size_t count = normalized_conditions_.size() / active_condition_dims_;
            const std::size_t nearest = nearest_point(active_condition_dims_, count,
                    normalized_conditions_.data(), normalized);
            blend.weights.fill(0.0);
            blend.weights[0] = 1.0;
            blend.indices.fill(nearest);
        }
        else
        {
            interpolator_.barycentric(normalized, blend.weights.data(), blend.indices.data());
            // The interpolator writes active_condition_dims_ + 1 entries; the
            // rest is padding, weight 0 on the first sphere, the convention for
            // a degenerate blend (see cull_range's comment on "Skip the padding").
            for (std::size_t k = active_condition_dims_ + 1; k < blend.weights.size(); k++)
            {
                blend.weights[k] = 0.0;
                blend.indices[k] = blend.indices[0];
            }
        }
        trace("Barycentric weights: ", blend.weights, " and indicies ", blend.indices);
    }

    if (fixed_load_factor_)
    {
        // One-sided, the correction only ever adds level: panam's own
        // convention leaves load factors at or below 1 g unscaled from the
        // stored reference rather than extrapolating them down (a descent or
        // a light-thrust condition is not assumed to follow the same simple
        // scaling law a maneuvering pull-up does), and the caller holds the
        // top at --max_load_factor.  Two-sided, the same law runs below the
        // reference too, held at min_load_factor so that a state near zero g
        // (or below it) is not taken tens of dB down a logarithm.
        if (options.load_factor_correction == LoadFactorCorrection::two_sided)
        {
            const double floor = options.min_load_factor * reference_thrust_coefficient_;
            blend.level_correction_db = 20.0 * std::log10(
                    std::max(raw_thrust_coefficient, floor) / reference_thrust_coefficient_);
        }
        else
        {
            blend.level_correction_db = raw_thrust_coefficient > reference_thrust_coefficient_
                    ? 20.0 * std::log10(raw_thrust_coefficient / reference_thrust_coefficient_)
                    : 0.0;
        }
        trace("Load factor correction (dB): ", blend.level_correction_db);
    }
    return blend;
}

void Database::blend_aam(double advance_ratio, double flight_path_angle, double thrust_coefficient,
        const BlendOptions& options, Blend& blend) const
{
    // AAM's 20 kt gate in the database's own speed unit, advance ratio: the
    // spheres' mu were formed with the database's tip speed, so that is the
    // one to convert with; the caller's stands in for a database without one.
    const double tip_speed = std::isfinite(tip_speed_) ? tip_speed_ : options.tip_speed;
    if (!(tip_speed > 0.0) || !std::isfinite(tip_speed))
    {
        input_error("--blend aam needs the rotor tip speed to turn its 20 kt speed gate into advance "
                "ratio, and neither the database nor the vehicle gives one.");
    }
    const double speed_gate = options.aam_limits.speed_kt * knot / tip_speed;

    // The thrust layer nearest the state (the only one on a fixed_load_factor
    // database); a state exactly between two takes the higher thrust, as the
    // speed search takes the faster sphere.
    std::size_t layer = 0;
    for (std::size_t l = 1; l < aam_layers_.size(); l++)
    {
        const double here = std::fabs(aam_layers_[l].thrust_coefficient - thrust_coefficient);
        const double best = std::fabs(aam_layers_[layer].thrust_coefficient - thrust_coefficient);
        if (here <= best)
            layer = l;
    }
    std::array<double, 4> weights {};
    std::array<std::size_t, 4> ids {};
    const std::size_t filled = aam_layers_[layer].selector.select(advance_ratio, flight_path_angle,
            speed_gate, options.aam_limits, weights, ids);
    for (std::size_t k = 0; k < blend.weights.size(); k++)
    {
        // Unused slots repeat the first sphere at weight 0, so the bounds see
        // only the spheres actually blended.
        blend.weights[k] = k < filled ? weights[k] : 0.0;
        blend.indices[k] = k < filled ? ids[k] : ids[0];
    }
    trace("AAM weights: ", blend.weights, " and indices ", blend.indices);
}

Database::SourceState Database::source_state(const Vec3& source,
        const Vec3& velocity, const Vec3& normal, double advance_ratio,
        double flight_path_angle, double thrust_coefficient, const BlendOptions& options) const
{
    return {source,
            sphere_frame_kind_ == SphereFrameKind::flight_path ? flight_path_sphere_frame(velocity, normal)
                                                               : sphere_frame(velocity, normal),
            blend_at(advance_ratio, flight_path_angle, thrust_coefficient, options)};
}

double Database::eval(double range, double phi, double theta, double advance_ratio,
        double flight_path_angle, double thrust_coefficient) const
{
    return eval(range, phi, theta, blend_at(advance_ratio, flight_path_angle, thrust_coefficient));
}

Database::Sample Database::blend_cell(std::size_t i_phi, std::size_t i_theta,
        const Blend& blend) const
{
    const Pair blended = blend_conditions(
            grid.data() + (i_phi * thetas.size() + i_theta) * n_conditions, blend);
    return {blended[0], blended[1]};
}

double Database::eval(double range, double phi, double theta, const Blend& blend) const
{
    // Spreading and absorption are taken from the sphere's surface outward, and
    // the level inside it is the surface's: spherical spreading extrapolated
    // inward grows as 1/r, which put 28 of the demo's observers up to 4.4 dB above
    // the sphere-surface level and diverged at r = 0 (+inf in the CSV, an abort
    // with the asserts live).  The sphere is the source's own volume, so there is
    // no propagation to account for in it.  A source much smaller than its sphere
    // (a multirotor on a 100 ft sphere) sets --source_radius: spreading and
    // absorption then run on inward to it, as the build depropagated microphones
    // inside the radius outward.  Clamped once, so the spreading and the excess
    // attenuation below agree on the range; a no-op beyond the sphere.
    range = std::max(range, source_radius());
    // Find the sphere grid cell containing the desired phi, theta, and where in
    // it they sit.  locate() gives the bracketing indices and the interpolation
    // weight together, so nothing below has to read the knot arrays back.
    const auto phi_cell = phis.locate(phi);
    const auto theta_cell = thetas.locate(theta);
    trace("Found phi (", phi, ") in range ", phis[phi_cell.lo], " -- ", phis[phi_cell.hi]);
    trace("Found theta (", theta, ") in range ", thetas[theta_cell.lo], " -- ",
            thetas[theta_cell.hi]);

    // Barycentric interpolation between conditions at each gridpoint, bilinear
    // interpolation between gridpoints.  Blend the operating conditions at each
    // of the four bracketing grid points, then bilinearly interpolate between
    // them.  Both metrics travel together: they are read from the same cells,
    // so splitting them would touch every cache line twice.
    const auto stencil = cell_stencil(phi_cell, theta_cell, thetas.size());
    const Sample* base = grid.data();
    const Pair corners[4] = {blend_conditions(base + stencil.corner[0] * n_conditions, blend),
            blend_conditions(base + stencil.corner[1] * n_conditions, blend),
            blend_conditions(base + stencil.corner[2] * n_conditions, blend),
            blend_conditions(base + stencil.corner[3] * n_conditions, blend)};
    // The same rule across the four grid corners as across the four conditions
    // (see blend_present): a corner with no measurement drops out rather than
    // dragging its neighbors toward silence, so coverage ends at the edge of
    // the last measured cell instead of fading to nothing across it.
    Pair corner;
    if (is_empty(corners[0][0], stencil.weight[0]) || is_empty(corners[1][0], stencil.weight[1])
            || is_empty(corners[2][0], stencil.weight[2]) || is_empty(corners[3][0], stencil.weight[3]))
    {
        corner = blend_present(corners, stencil.weight);
    }
    else
    {
        corner = corners[0] * stencil.weight[0];
        corner += corners[1] * stencil.weight[1];
        corner += corners[2] * stencil.weight[2];
        corner += corners[3] * stencil.weight[3];
    }
    const auto sphere_level = corner[0];
    const auto excess_factor = corner[1];
    trace("Sphere level (dB): ", sphere_level, "\tExcess Factor (dB/km): ", excess_factor);
    // Apply spherical spreading and excess atmospheric absorption to surface level.
    //
    // EAA is the total A-weighted attenuation over the 1000 m reference distance
    // the database was built at: panam writes it as SPLA - SPLAa, the level at
    // the sphere less the level after 1000 m of ISO 9613-1 absorption, and
    // consumes it as EAA / distance * (slant_range - radius).  This is that
    // formula.
    //
    // The D original multiplied it by a further 4.0 under a "TODO Add ground
    // effects" (c74bab3).  That is not a ground effect: it is a fourfold
    // overstatement of atmospheric absorption, unbounded in range -- 168 dB at
    // 6 km where the physical value is 14 -- where a real ground effect is
    // bounded by the surface impedance and roughly range-independent.  Measured
    // against the model it was standing in for, soft ground costs 2 to 4 dB
    // across the whole footprint while the factor removed 7 dB at 250 m rising
    // to 38 dB at 2 km.  See --ground_effect for the real thing.
    // Both scalings are multiplications by a stored reciprocal rather than
    // divisions: eval runs about 100 million times a run, and a double divide
    // is four times the cost of a multiply on every core this targets.  The
    // reciprocal of 1000 is not exact, so this moves the result by an ULP.
    // Lossless spheres (sphere_levels_lossless) absorb from the hub, so the
    // whole range; absorption_start_ is otherwise the sphere radius.
    auto excess_attenuation = excess_factor * (range - absorption_start_) * 1e-3;
    auto spreading_loss = 20.0 * std::log10(range * inv_sphere_radius_);
    trace("Spreading Loss (dB): ", spreading_loss, "\tExcess Attenuation (dB): ", excess_attenuation);
    assert(std::isfinite(sphere_level));
    assert(std::isfinite(excess_factor));
    assert(std::isfinite(excess_attenuation));
    assert(std::isfinite(spreading_loss));
    // level_correction_db is 0 except on a fixed_load_factor database queried
    // above its reference load factor -- see blend_at().  It is a level, not
    // a loss like the two terms above it, so it adds rather than subtracts.
    auto ground_level = sphere_level - spreading_loss - excess_attenuation + blend.level_correction_db;
    trace("Ground level: ", ground_level);
    return ground_level;
}

Database::PackedSpectra Database::pack_spectra(
        const std::array<std::size_t, condition_dims + 1>& indices, std::size_t first_band,
        std::size_t last_band) const
{
    const std::size_t n_bands = frequencies_.size();
    const std::size_t n_cells = phis.size() * thetas.size();
    constexpr std::size_t n_slots = condition_dims + 1;
    PackedSpectra packed;
    packed.first_band = first_band;
    packed.last_band = std::min(last_band, n_bands);
    packed.values.resize(n_cells * n_slots * n_bands);
    packed.empty_bands.assign(n_cells * n_slots, 0);
    for (std::size_t c = 0; c < n_cells; c++)
    {
        for (std::size_t k = 0; k < n_slots; k++)
        {
            double* bands = packed.values.data() + (c * n_slots + k) * n_bands;
            for (std::size_t band = 0; band < n_bands; band++)
            {
                const double v = spectra_[(c * n_bands + band) * n_conditions + indices[k]];
                bands[band] = v;
                // The mask holds 64 bands; eval_spectrum takes the general path past that.
                if (band >= packed.first_band && band < packed.last_band && band < 64 && v <= empty_level_db)
                    packed.empty_bands[c * n_slots + k] |= std::uint64_t {1} << band;
            }
        }
    }
    return packed;
}

void Database::eval_spectrum(double range, double phi, double theta, const Blend& blend,
        const double* absorption, double* levels, std::size_t first_band,
        std::size_t last_band, const PackedSpectra* packed) const
{
    eval_spectrum(range, range, phi, theta, blend, absorption, levels, first_band, last_band,
            packed);
}

void Database::eval_spectrum(double range, double absorbed_range, double phi, double theta,
        const Blend& blend, const double* absorption, double* levels, std::size_t first_band,
        std::size_t last_band, const PackedSpectra* packed) const
{
    const std::size_t n_bands = frequencies_.size();
    assert(n_bands > 0);
    // Bands the metric excludes are never read; skip them rather than blend and
    // propagate values that weighted_level will multiply by a zero gain.
    if (last_band > n_bands)
        last_band = n_bands;

    // The same cell and the same weights as eval(): the spectral path must land
    // on the identical geometry, or a disagreement between the two could be the
    // interpolation rather than the physics.  Both derive the stencil with
    // cell_stencil(), which is what keeps them identical -- sharing locate()
    // alone would only have given them the same cell.
    const auto stencil = cell_stencil(phis.locate(phi), thetas.locate(theta), thetas.size());

    // Spreading is geometry, so it is the same for every band; absorption is
    // not, which is the whole point of propagating the spectrum.
    // Capped at the source radius as eval() does (by default the sphere's
    // surface): no spreading gain inside the source's own volume.  Absorption
    // runs from absorption_start_ (the hub for a lossless sphere, else its
    // surface) to the range, held at the source radius inside it: with
    // --source_radius inside a measured sphere a gain, undoing the absorption
    // its depropagation added.  At the default both are exactly as they were
    // (max(a, R) - R is max(a - R, 0), and max(a, R) - 0 is max(a - 0, R)).
    const double inner = source_radius();
    const double spreading_loss = 20.0 * std::log10(std::max(range, inner) / sphere_radius());
    const double path_length = std::max(absorbed_range, inner) - absorption_start_;
    const double* w = blend.weights.data();
    const double* sw = stencil.weight;
    constexpr std::size_t n_slots = condition_dims + 1;

    // Two bands' levels at the observer from their entries (corner, k) of the
    // sphere, their absorption coefficients and whether no weighted entry is empty.
    // Every path below comes here, so that they agree to the bit: a compiler that
    // fuses multiply-adds need not fuse a scalar form of this alike.
    const Lanes blend_weight[4] = {both(w[0]), both(w[1]), both(w[2]), both(w[3])};
    const Lanes corner_weight[4] = {both(sw[0]), both(sw[1]), both(sw[2]), both(sw[3])};
    const auto level_of = [&](auto weighted_slots, const auto& entry, Lanes coefficients, bool nothing_empty) {
        constexpr int slots = decltype(weighted_slots)::value;
        Lanes corner_level[4];
        for (std::size_t corner = 0; corner < 4; corner++)
        {
            Lanes entries[slots];
            for (std::size_t k = 0; k < static_cast<std::size_t>(slots); k++)
                entries[k] = entry(corner, k);
            corner_level[corner] = nothing_empty ? weighted_sum<slots>(entries, blend_weight)
                                                 : weighted_sum_present<slots>(entries, blend_weight);
        }
        const Lanes sphere_level = nothing_empty ? weighted_sum<4>(corner_level, corner_weight)
                                                 : weighted_sum_present<4>(corner_level, corner_weight);
        // The offset is eval()'s, applied identically to every band: panam's
        // load_factors=None scaling shifts the whole spectrum together, not its
        // shape (see blend_at()).
        return sphere_level - both(spreading_loss) - coefficients * both(path_length) + both(blend.level_correction_db);
    };
    constexpr std::integral_constant<int, 3> three_slots {};
    constexpr std::integral_constant<int, 4> four_slots {};

    if (packed != nullptr && n_bands <= 64 && first_band >= packed->first_band
            && last_band <= packed->last_band)
    {
        const double* v[4][n_slots];
        // The bands where some weighted entry is empty.  Only entries with a
        // weight count: on a fixed_load_factor database one of the four slots
        // never has any.  An empty corner level can only come from empty
        // entries, so these masks also cover the second (stencil) stage.
        std::uint64_t gated = 0;
        for (std::size_t corner = 0; corner < 4; corner++)
            for (std::size_t k = 0; k < n_slots; k++)
            {
                const std::size_t run = stencil.corner[corner] * n_slots + k;
                v[corner][k] = packed->values.data() + run * n_bands;
                gated |= w[k] != 0.0 ? packed->empty_bands[run] : 0;
            }
        // Gating empties a weighted entry in most evaluations (94 to 99% of them
        // on the B407, Be206L3, AS350, EC130 and S-76D databases, in 2 to 7 bands
        // of 28), so the form is chosen band pair by band pair, not once.
        std::size_t band = first_band;
        const auto band_pairs = [&](auto weighted_slots) {
            for (; band + 2 <= last_band; band += 2)
            {
                const Lanes level = level_of(weighted_slots,
                        [&](std::size_t corner, std::size_t k) { return load_lanes(v[corner][k] + band); },
                        load_lanes(absorption + band), ((gated >> band) & 3) == 0);
                std::memcpy(levels + band, &level, sizeof level);
            }
        };
        if (w[3] == 0.0)
            band_pairs(three_slots);
        else
            band_pairs(four_slots);
        if (band < last_band)
            levels[band] = level_of(four_slots, [&](std::size_t corner, std::size_t k) { return both(v[corner][k][band]); },
                    both(absorption[band]), ((gated >> band) & 1) == 0)[0];
        return;
    }

    // Not packed, a band at a time: across spectra_'s condition axis.
    for (std::size_t band = first_band; band < last_band; band++)
    {
        const auto entry = [&](std::size_t corner, std::size_t k) {
            return both(spectra_[(stencil.corner[corner] * n_bands + band) * n_conditions + blend.indices[k]]);
        };
        levels[band] = level_of(four_slots, entry, both(absorption[band]), false)[0];
        assert(std::isfinite(levels[band]));
    }
}

void Database::spectrum_along(const SourceState& state, const Vec3& direction, double* levels,
        std::size_t first_band, std::size_t last_band, const PackedSpectra* packed) const
{
    const auto angles = lookup_angles(state.frame, direction, !upper_hemisphere_measured_);
    assert(std::isfinite(angles[0]) && std::isfinite(angles[1]));
    // At the sphere's radius nothing spreads and nothing is absorbed, so the
    // coefficients are never read; zeros keep them defined.
    thread_local std::vector<double> none;
    none.assign(frequencies_.size(), 0.0);
    eval_spectrum(sphere_radius_, sphere_radius_, angles[0], angles[1], state.blend, none.data(), levels, first_band,
            last_band, packed);
}

namespace {

// sum_j (sum_c weights[c] coefficients[c][j]) harmonics[j], j < count: a tone's rotating modes at
// one direction, its conditions blended.  Each complex number is a (real, imaginary) lane pair, and
// four sums run side by side, so that no addition waits on the one before it: term after term,
// this was half of a run with tones.
template <std::size_t conditions>
std::complex<double> mode_sum(const std::complex<double>* const* coefficients, const double* weights,
        const std::complex<double>* harmonics, std::size_t count)
{
    // The blended coefficients times the harmonics' real parts, and times their imaginary parts.
    Lanes by_real[4] = {both(0.0), both(0.0), both(0.0), both(0.0)};
    Lanes by_imag[4] = {both(0.0), both(0.0), both(0.0), both(0.0)};
    const auto add = [&](std::size_t j, std::size_t sum) {
        // A std::complex<double> is its two doubles in this order ([complex.numbers]).
        const auto coefficient = [&](std::size_t c) {
            return both(weights[c]) * load_lanes(reinterpret_cast<const double*>(coefficients[c] + j));
        };
        Lanes blended = coefficient(0);
        for (std::size_t c = 1; c < conditions; c++)
            blended += coefficient(c);
        by_real[sum] += blended * both(harmonics[j].real());
        by_imag[sum] += blended * both(harmonics[j].imag());
    };
    std::size_t j = 0;
    for (; j + 4 <= count; j += 4)
    {
        add(j, 0);
        add(j + 1, 1);
        add(j + 2, 2);
        add(j + 3, 3);
    }
    for (; j < count; j++)
        add(j, 0);
    const Lanes real = (by_real[0] + by_real[1]) + (by_real[2] + by_real[3]);
    const Lanes imag = (by_imag[0] + by_imag[1]) + (by_imag[2] + by_imag[3]);
    return {real[0] - imag[1], real[1] + imag[0]};
}

} // namespace

void Database::tone_directivity(std::size_t source, const SourceState& state, const Vec3& direction,
        ToneLookup* out, const SphereFrame* frame) const
{
    assert(source < tone_sources_.size());
    const ToneSource& s = tone_sources_[source];
    const std::size_t tones = s.tone_count();
    const auto angles = lookup_angles(frame != nullptr ? *frame : state.frame, direction,
            !upper_hemisphere_measured_);
    assert(std::isfinite(angles[0]) && std::isfinite(angles[1]));
    // eval_spectrum()'s cell and weights, so a tone and the bands beside it are
    // read at the same point of the sphere.
    const auto stencil = cell_stencil(phis.locate(angles[0]), thetas.locate(angles[1]), thetas.size());
    const std::size_t n_cells = phis.size() * thetas.size();
    const Blend& blend = state.blend;
    const double* w = blend.weights.data();
    const double* sw = stencil.weight;
    // The direction's own azimuth about the shaft, for a tone interpolated
    // unwound (ToneSource::unwind_order).
    const double alpha = shaft_azimuth(angles[0], angles[1]);
    // Rotating modes (fit_tone_modes) at the direction, to the source's largest
    // degree (a lower degree's are a prefix), taken when a tone first needs them.
    thread_local std::vector<std::complex<double>> harmonics;
    bool have_harmonics = false;
    for (std::size_t k = 0; k < tones; k++)
    {
        const int order = s.unwind_order.empty() ? 0 : s.unwind_order[k];
        // Each corner's conditions blended, empty entries dropped and the
        // remaining weights renormalized (THEORY 4.4), by ToneSource::blend: as
        // complex amplitudes where the tone's phase is locked to its rotor and the
        // database's conditions share that reference (a rotor's field is linear in
        // its loading: a tone growing from nearly nothing in one condition to tens
        // of dB in the next is blended exactly, where in dB the blend fell 6-14 dB
        // short); in mean-square pressure where it has no usable phase; in dB only
        // when --tone_blend db asks.  Then the corners by their bilinear weights in
        // dB.  The phase is the argument of the complex amplitudes under the same
        // weights, which needs no unwrapping and does not dip where neighbors'
        // phases differ.  An entry is empty where its amplitude is 0: a float's
        // smallest is far above empty_level_db.
        const ToneBlend mode = s.blend[k];
        double corner_level[4];
        std::complex<double> sum(0.0, 0.0), near_sum(0.0, 0.0);
        const bool near = !s.near_field.empty();
        for (std::size_t corner = 0; corner < 4; corner++)
        {
            double v[4];
            std::complex<double> corner_sum(0.0, 0.0), corner_near(0.0, 0.0);
            double present_weight = 0.0, power = 0.0;
            for (std::size_t c = 0; c < 4; c++)
            {
                const std::size_t slot = (blend.indices[c] * n_cells + stencil.corner[corner]) * tones + k;
                const std::complex<float> a = s.amplitudes[slot];
                const std::complex<double> ad(a.real(), a.imag());
                corner_sum += w[c] * ad;
                if (mode == ToneBlend::db)
                {
                    const double magnitude = std::abs(ad);
                    v[c] = magnitude > 0.0 ? 20.0 * std::log10(magnitude) : no_energy_floor_db;
                }
                if (w[c] != 0.0 && ad != 0.0)
                {
                    if (mode == ToneBlend::energy)
                    {
                        const double magnitude = std::abs(ad);
                        power += w[c] * magnitude * magnitude;
                    }
                    present_weight += w[c];
                }
                if (near)
                {
                    const std::complex<float> b = s.near_field[slot];
                    corner_near += w[c] * std::complex<double>(b.real(), b.imag());
                }
            }
            if (mode == ToneBlend::complex)
            {
                const double m = present_weight > 0.0 ? std::abs(corner_sum) / present_weight : 0.0;
                corner_level[corner] = m > 0.0 ? 20.0 * std::log10(m) : no_energy_floor_db;
            }
            else if (mode == ToneBlend::energy)
                corner_level[corner] = present_weight > 0.0 && power > 0.0
                        ? 10.0 * std::log10(power / present_weight)
                        : no_energy_floor_db;
            else
                corner_level[corner] = blend_db(v, w);
            if (order != 0)
            {
                const auto unwind = std::polar(1.0, -order * cell_shaft_azimuth_[stencil.corner[corner]]);
                corner_sum *= unwind;
                corner_near *= unwind;
            }
            sum += sw[corner] * corner_sum;
            // Renormalized over the conditions that hold the tone, as its level is.
            if (present_weight > 0.0)
                near_sum += sw[corner] * corner_near / present_weight;
        }
        const double level = blend_db(corner_level, sw);
        out[k].level_db = no_energy_floor_db;
        out[k].phase = 0.0;
        // A tone read from its modes takes its near-field term from theirs
        // (ToneSource::near_modes), where they are.
        bool mode_near = false;
        std::complex<double> mode_near_sum(0.0, 0.0);
        if (level <= empty_level_db)
            ;
        else if (!s.mode_degree.empty() && s.mode_degree[k] > 0)
        {
            // A tone fitted with rotating modes is read from them, its conditions
            // blended as complex coefficients, wherever the grid holds it at all.
            assert(mode == ToneBlend::complex);
            if (!have_harmonics)
            {
                const int degree = *std::max_element(s.mode_degree.begin(), s.mode_degree.end())
                        + (s.near_modes.empty() ? 0 : 1);
                harmonics.resize(static_cast<std::size_t>((degree + 1) * (degree + 1)));
                spherical_harmonics(degree, shaft_polar(angles[0], angles[1]), alpha, harmonics.data());
                have_harmonics = true;
            }
            const auto m = static_cast<std::size_t>((s.mode_degree[k] + 1) * (s.mode_degree[k] + 1));
            const std::complex<double>* coefficients[4];
            double weights[4];
            std::size_t present = 0;
            const std::complex<double>* near_coefficients[4];
            double present_weight = 0.0;
            const bool with_near = near && !s.near_modes.empty();
            for (std::size_t c = 0; c < 4; c++)
            {
                // A condition without the tone drops out, and the rest renormalize.
                if (w[c] == 0.0 || !s.mode_present[blend.indices[c] * tones + k])
                    continue;
                coefficients[present] = &s.modes[(blend.indices[c] * tones + k) * s.mode_stride];
                if (with_near)
                    near_coefficients[present] = &s.near_modes[(blend.indices[c] * tones + k) * s.near_stride];
                present_weight += w[c];
                weights[present++] = w[c];
            }
            assert(present > 0);
            // A condition without the tone has dropped out: the rest renormalize.
            for (std::size_t c = 0; c < present; c++)
                weights[c] /= present_weight;
            const auto blended = [&](const std::complex<double>* const* of, std::size_t count) {
                return present == 4 ? mode_sum<4>(of, weights, harmonics.data(), count)
                        : present == 3 ? mode_sum<3>(of, weights, harmonics.data(), count)
                        : present == 2 ? mode_sum<2>(of, weights, harmonics.data(), count)
                                       : mode_sum<1>(of, weights, harmonics.data(), count);
            };
            const std::complex<double> a = blended(coefficients, m);
            mode_near = with_near;
            if (with_near)
                mode_near_sum = blended(near_coefficients,
                        static_cast<std::size_t>((s.mode_degree[k] + 2) * (s.mode_degree[k] + 2)));
            const double magnitude = std::abs(a);
            if (magnitude > 0.0)
            {
                out[k].level_db = 20.0 * std::log10(magnitude) + blend.level_correction_db;
                out[k].phase = std::arg(a);
            }
        }
        else
        {
            out[k].level_db = level + blend.level_correction_db;
            if (order != 0)
                sum *= std::polar(1.0, order * alpha);
            if (s.phase_reference != PhaseReference::none && std::abs(sum) != 0.0)
                out[k].phase = std::arg(sum);
        }
        if (order != 0)
            near_sum *= std::polar(1.0, order * alpha);
        if (mode_near)
            near_sum = mode_near_sum;
        out[k].incoherent_db = no_energy_floor_db;
        if (s.has_incoherent)
        {
            // It has no phase: its conditions blend in mean-square pressure, or in dB
            // under --tone_blend db; then the corners in dB.
            double corner_incoherent[4];
            for (std::size_t corner = 0; corner < 4; corner++)
            {
                double v[4];
                for (std::size_t c = 0; c < 4; c++)
                {
                    const float x = s.incoherent_db[(blend.indices[c] * n_cells + stencil.corner[corner]) * tones + k];
                    v[c] = std::isfinite(x) ? static_cast<double>(x) : no_energy_floor_db;
                }
                corner_incoherent[corner] = mode == ToneBlend::db ? blend_db(v, w) : blend_energy(v, w);
            }
            const double incoherent = blend_db(corner_incoherent, sw);
            if (incoherent > empty_level_db)
                out[k].incoherent_db = incoherent + blend.level_correction_db;
        }
        if (near)
        {
            // In the amplitude's units, the blend's load-factor correction with it.
            const double scale = std::pow(10.0, blend.level_correction_db / 20.0);
            out[k].near_field = near_sum * scale;
            // Its cap's peak, over the conditions that hold the tone, as the level is.
            double peak = 0.0, present_weight = 0.0;
            for (std::size_t c = 0; c < 4; c++)
            {
                const double p = s.peak_amplitude[blend.indices[c] * tones + k];
                if (w[c] == 0.0 || !(p > 0.0))
                    continue;
                peak += w[c] * p;
                present_weight += w[c];
            }
            out[k].peak_amplitude = present_weight > 0.0 ? peak / present_weight * scale : 0.0;
        }
        else
        {
            out[k].near_field = {0.0, 0.0};
            out[k].peak_amplitude = 0.0;
        }
    }
}

std::array<double, 3> Database::tone_center(std::size_t source, const Blend& blend) const
{
    const ToneSource& s = tone_sources_[source];
    std::array<double, 3> c {0.0, 0.0, 0.0};
    for (std::size_t k = 0; k < blend.weights.size(); k++)
        for (std::size_t j = 0; j < 3; j++)
            c[j] += blend.weights[k] * s.centers[blend.indices[k]][j];
    return c;
}

double Database::tone_shaft_rate(std::size_t source, const Blend& blend) const
{
    const ToneSource& s = tone_sources_[source];
    if (condition_axes_ == ConditionAxes::multirotor)
    {
        // The conditions' speed ratios blended, times the state's own hover
        // shaft rate, in the rotor's sense of rotation (THEORY 2.1).
        assert(std::isfinite(blend.hover_rotor_speed));
        double ratio = 0.0;
        for (std::size_t k = 0; k < blend.weights.size(); k++)
            ratio += blend.weights[k] * s.speed_ratios[blend.indices[k]];
        return std::copysign(ratio * blend.hover_rotor_speed, s.shaft_rates.front());
    }
    double rate = 0.0;
    for (std::size_t k = 0; k < blend.weights.size(); k++)
        rate += blend.weights[k] * s.shaft_rates[blend.indices[k]];
    return rate;
}

void Database::tone_frequencies(std::size_t source, const Blend& blend, double* frequencies) const
{
    const ToneSource& s = tone_sources_[source];
    const std::size_t tones = s.tone_count();
    if (condition_axes_ == ConditionAxes::multirotor)
    {
        // Shaft orders of the state's own rotor speed.
        const double rate = std::fabs(tone_shaft_rate(source, blend));
        for (std::size_t t = 0; t < tones; t++)
            frequencies[t] = s.harmonics[t] * rate / (2.0 * pi);
        return;
    }
    for (std::size_t t = 0; t < tones; t++)
    {
        double f = 0.0;
        for (std::size_t k = 0; k < blend.weights.size(); k++)
            f += blend.weights[k] * s.frequencies[blend.indices[k] * tones + t];
        frequencies[t] = f;
    }
}

// The body both spectral_level_at_observer and spectral_level_along share,
// forced inline into each.  As an ordinary call from the first -- the one the
// straight-ray observer loop takes -- it cost 4% of the acoustic loop, measured
// against the body written out in place.
#if defined(__GNUC__) || defined(__clang__)
[[gnu::always_inline]]
#endif
inline double Database::spectral_level_impl(const RayPath& path, const SourceState& state,
        const double* absorption, const std::vector<double>& gains, const GroundModel* ground,
        const std::vector<std::complex<double>>* impedance, double sound_speed,
        std::size_t first_band, std::size_t last_band, const PackedSpectra* packed,
        const PlateReceiver* plate, double plate_mic_azimuth, const GroundTable* ground_table,
        const double* extra_loss, const double* ground_weight, double* band_levels) const
{
    // Reused across calls: this runs once per observer per trajectory state,
    // and the band count is fixed for the life of the database.
    thread_local std::vector<double> levels;
    levels.resize(frequencies_.size());

    // Everything the level takes from the path (propagation.hpp).
    const auto angles = lookup_angles(state.frame, path.direction, !upper_hemisphere_measured_);
    assert(std::isfinite(angles[0]) && std::isfinite(angles[1]));

    eval_spectrum(path.range, path.path_length, angles[0], angles[1], state.blend, absorption,
            levels.data(), first_band, last_band, packed);
    if (extra_loss != nullptr)
    {
        for (std::size_t band = first_band; band < std::min(last_band, levels.size()); band++)
            levels[band] -= extra_loss[band];
    }

    if (ground != nullptr)
    {
        // The ground effect is interference between the direct ray and the one
        // reflected off the surface, so it needs the geometry in the vertical
        // plane -- source height and horizontal separation -- not the slant
        // range the rest of the propagation works in.
        //
        // Scratch, like levels above: this is the innermost loop of the whole
        // run and returning a vector here allocated 94 million times.
        thread_local std::vector<double> correction;
        correction.resize(frequencies_.size());
        if (plate != nullptr)
        {
            // The propagation direction, source to microphone, in the plate's
            // frame, where the microphone is offset along +y.  This is the
            // bearing between the two, which a ray in a stratified atmosphere
            // keeps unless a crosswind deflects it.
            const double azimuth = plate_frame_azimuth(path.separation, plate_mic_azimuth);
            plate->power_ratio(path.source_height, path.ground_distance, azimuth,
                    correction.data(), first_band, last_band);
        }
        else if (!std::isnan(path.receiver_height) && path.receiver_height != ground->receiver_height)
        {
            // Over terrain (terrain_ray) the microphone's height above each
            // path's mean ground line is its own, and a GroundTable holds one
            // height, so the model is evaluated exactly at this one.
            GroundModel here = *ground;
            here.receiver_height = path.receiver_height;
            excess_ground_attenuation(here, *impedance, path.source_height,
                    path.ground_distance, sound_speed, frequencies_, correction.data(),
                    first_band, last_band, true);
        }
        else if (ground_table != nullptr)
        {
            ground_table->power_ratio(path.source_height, path.ground_distance,
                    correction.data());
        }
        else
        {
            excess_ground_attenuation(*ground, *impedance, path.source_height,
                    path.ground_distance, sound_speed, frequencies_, correction.data(),
                    first_band, last_band, true);
        }
        if (ground_weight != nullptr)
        {
            // A weight scales the correction in dB, so the power ratio's power.
            for (std::size_t band = first_band; band < std::min(last_band, correction.size()); band++)
            {
                const double w = ground_weight[band];
                if (w == 0.0)
                    correction[band] = 1.0;
                else if (w != 1.0)
                    correction[band] = std::pow(correction[band], w);
            }
        }
        if (band_levels != nullptr)
        {
            // Two bands at a time; the odd last one alone.
            const std::size_t end = std::min(last_band, levels.size());
            std::size_t band = first_band;
            for (; band + 2 <= end; band += 2)
            {
                const Lanes corrected = load_lanes(&levels[band]) + level_of_power(load_lanes(&correction[band]));
                std::memcpy(band_levels + band, &corrected, sizeof corrected);
            }
            if (band < end)
                band_levels[band] = levels[band] + level_of_power(both(correction[band]))[0];
        }
        // As power ratios multiplied into the band sum: the same as adding the
        // correction in dB, without a log and an exp per band.  Only bands in
        // [first_band, last_band) have non-zero gains, so only they are read.
        return weighted_level(levels.data(), gains, correction.data());
    }

    if (band_levels != nullptr)
    {
        for (std::size_t band = first_band; band < std::min(last_band, levels.size()); band++)
            band_levels[band] = levels[band];
    }
    return weighted_level(levels.data(), gains);
}

double Database::spectral_level_at_observer(const Vec3& observer, const SourceState& state,
        const double* absorption, const std::vector<double>& gains, const GroundModel* ground,
        const std::vector<std::complex<double>>* impedance, double sound_speed,
        std::size_t first_band, std::size_t last_band, const PackedSpectra* packed,
        const PlateReceiver* plate, double plate_mic_azimuth, const GroundTable* ground_table,
        double* band_levels) const
{
    return spectral_level_impl(straight_ray(state.position, observer), state, absorption, gains,
            ground, impedance, sound_speed, first_band, last_band, packed, plate,
            plate_mic_azimuth, ground_table, nullptr, nullptr, band_levels);
}

double Database::spectral_level_along(const RayPath& path, const SourceState& state,
        const double* absorption, const std::vector<double>& gains, const GroundModel* ground,
        const std::vector<std::complex<double>>* impedance, double sound_speed,
        std::size_t first_band, std::size_t last_band, const PackedSpectra* packed,
        const PlateReceiver* plate, double plate_mic_azimuth, const GroundTable* ground_table,
        const double* extra_loss, const double* ground_weight, double* band_levels) const
{
    return spectral_level_impl(path, state, absorption, gains, ground, impedance, sound_speed,
            first_band, last_band, packed, plate, plate_mic_azimuth, ground_table, extra_loss,
            ground_weight, band_levels);
}

double Database::shaft_power(const Blend& blend) const
{
    if (shaft_power_.empty())
        return std::numeric_limits<double>::quiet_NaN();
    const auto& w = blend.weights;
    const auto& i = blend.indices;
    return w[0] * shaft_power_[i[0]] + w[1] * shaft_power_[i[1]] + w[2] * shaft_power_[i[2]]
            + w[3] * shaft_power_[i[3]];
}

Database::Sphere Database::interpolate_sphere(double advance_ratio, double flight_path_angle,
        double thrust_coefficient, const BlendOptions& options) const
{
    Sphere sphere;
    sphere.advance_ratio = advance_ratio;
    sphere.flight_path_angle = flight_path_angle;
    sphere.thrust_coefficient = thrust_coefficient;
    sphere.radius = sphere_radius_;
    sphere.speed_reference = speed_reference_;
    sphere.azimuth_reference = azimuth_reference_;
    sphere.path_angle_reference = path_angle_reference_;
    sphere.tip_speed = tip_speed_;
    sphere.coherence = coherence_record_;
    sphere.rotor_rpm = rotor_rpm_;
    sphere.rotor_radius = rotor_radius_;
    sphere.vehicle_weight_newtons = vehicle_weight_newtons_;
    sphere.air_density = air_density_;
    sphere.sphere_frame = sphere_frame_kind_;
    sphere.levels_lossless = levels_lossless_;
    sphere.thrust_coefficient_density = thrust_coefficient_density_;
    sphere.phis = phis.values();
    sphere.thetas = thetas.values();
    // blend_at() clamps the condition into the database's envelope, so a request
    // outside it (a 3 for a 0.3) gets the edge sphere while the file says what
    // was asked for.  Say so.
    {
        const bool inside = advance_ratio >= advance_ratio_min && advance_ratio <= advance_ratio_max
                && flight_path_angle >= flight_path_angle_min && flight_path_angle <= flight_path_angle_max
                && (fixed_load_factor_ || (thrust_coefficient >= thrust_coefficient_min
                        && thrust_coefficient <= thrust_coefficient_max));
        if (!inside)
        {
            warn("The requested condition (mu ", advance_ratio, ", gamma ", flight_path_angle, ", CT ",
                    thrust_coefficient, ") lies outside the database's envelope (mu ", advance_ratio_min, " to ",
                    advance_ratio_max, ", gamma ", flight_path_angle_min, " to ", flight_path_angle_max,
                    fixed_load_factor_ ? "" : ", CT ", fixed_load_factor_ ? "" : std::to_string(thrust_coefficient_min),
                    fixed_load_factor_ ? "" : " to ", fixed_load_factor_ ? "" : std::to_string(thrust_coefficient_max),
                    "): the sphere is the nearest one in it, labeled with the condition asked for.");
        }
    }

    // Same blend eval() applies at one direction, carried out at every cell, so
    // a sphere exported at an operating condition the database already holds
    // comes back bit-for-bit as that sphere's own data.  Resolving it is a
    // Delaunay locate walk, so it is done once and shared with the power lookup.
    const auto blend = blend_at(advance_ratio, flight_path_angle, thrust_coefficient, options);
    sphere.shaft_power = shaft_power(blend);
    sphere.cells.resize(phis.size() * thetas.size());
    for (std::size_t m = 0; m < phis.size(); m++)
    {
        for (std::size_t n = 0; n < thetas.size(); n++)
        {
            sphere.cells[m * thetas.size() + n] = blend_cell(m, n, blend);
            // Same correction as eval(): 0 unless this is a fixed_load_factor
            // database queried above its reference load factor.  EAA is an
            // attenuation-rate factor, not a level, so it is untouched.  An
            // empty cell stays at the floor, as an empty band does below: raised
            // off it, the exported file's reader would take it for a level.
            double& level = sphere.cells[m * thetas.size() + n].dBA;
            if (level > empty_level_db)
                level += blend.level_correction_db;
        }
    }
    if (!frequencies_.empty())
    {
        // Blend the bands with the same weights as the level, in dB, which is
        // how the level itself is blended.
        sphere.frequencies = frequencies_;
        const std::size_t n_bands = frequencies_.size();
        const std::size_t cells = sphere.cells.size();
        sphere.amplitudes.assign(cells * n_bands, 0.0);
        const auto& w = blend.weights;
        for (std::size_t cell = 0; cell < sphere.cells.size(); cell++)
        {
            for (std::size_t band = 0; band < n_bands; band++)
            {
                const double* conditions = spectra_.data() + (cell * n_bands + band) * n_conditions;
                const double v[4] = {conditions[blend.indices[0]], conditions[blend.indices[1]],
                        conditions[blend.indices[2]], conditions[blend.indices[3]]};
                double value;
                if (is_empty(v[0], w[0]) || is_empty(v[1], w[1]) || is_empty(v[2], w[2])
                        || is_empty(v[3], w[3]))
                {
                    // Empty entries drop out, as in eval() -- see blend_present.
                    // An entry empty in every condition stays at the floor,
                    // which AAM readers take as masked.
                    value = blend_present(v, w.data());
                    if (value <= empty_level_db)
                    {
                        sphere.amplitudes[cell * n_bands + band] = no_energy_floor_db;
                        continue;
                    }
                }
                else
                {
                    value = 0.0;
                    for (std::size_t k = 0; k < 4; k++)
                        value += w[k] * v[k];
                }
                sphere.amplitudes[cell * n_bands + band] = value + blend.level_correction_db;
            }
        }
    }
    info("Interpolated sphere at \u03bc = ", advance_ratio, ", \u03b3 = ", flight_path_angle,
            ", CT = ", thrust_coefficient, " over ", sphere.cells.size(), " cells.");
    return sphere;
}

double Database::cull_range(const Blend& blend, double cutoff) const
{
    const double unbounded = std::numeric_limits<double>::infinity();
    if (std::isnan(cutoff))
        return unbounded;
    // If this database's excess attenuation can be a gain, decline to bound.
    if (!excess_attenuation_is_a_loss())
        return unbounded;

    // The blended sphere cannot exceed the loudest of the spheres it blends:
    // the barycentric weights are a convex combination, and so are the bilinear
    // weights applied on top of them.
    double blended_max = -unbounded;
    for (std::size_t k = 0; k < blend.weights.size(); k++)
    {
        // Skip the padding in a degenerate blend, where all the weight sits on
        // one vertex and the other three indices are left at zero.
        if (blend.weights[k] > 0.0)
            blended_max = std::max(blended_max, sphere_max_[blend.indices[k]]);
    }
    if (!std::isfinite(blended_max))
        return unbounded;
    // blend.level_correction_db is 0 except on a fixed_load_factor database
    // queried away from its reference load factor, where it shifts every level
    // of the blend by the same number of dB (see blend_at()) -- so adding it
    // here keeps this a valid upper bound rather than an approximate one,
    // whichever sign it has.
    blended_max += blend.level_correction_db;

    // Spherical spreading alone takes that peak below the cutoff at this range,
    // and excess attenuation only takes it further down.  Inside the sphere, with
    // --source_radius, absorption is a gain this does not know, so the range is
    // never put inside the sphere then (beyond it, nothing changed).
    const double range = sphere_radius_ * std::pow(10.0, 0.05 * (blended_max - cutoff));
    return source_radius() < sphere_radius_ ? std::max(range, sphere_radius_) : range;
}

void Database::set_source_radius(double radius)
{
    if (!(radius > 0.0) || radius > sphere_radius_)
        input_error("--source_radius must be above 0 and at most the database's sphere radius (", sphere_radius_,
                " m), got ", radius, " m.");
    source_radius_ = radius;
    info("Source radius set to ", radius, " m: spreading and absorption run inside the ", sphere_radius_,
            " m sphere down to it.");
}

void Database::group_blends(const std::vector<SourceState>& states, DirectionBounds& bounds,
        std::vector<std::array<std::size_t, condition_dims + 1>>& blends) const
{
    // Group the states by their blend.  The tetrahedra a trajectory visits are
    // far fewer than its states, and a table per tetrahedron is what keeps this
    // small enough to stay in cache.
    //
    // On a fixed_load_factor database the triangulation is 2D (mu, gamma only
    // -- see blend_at()), so two states can share indices while querying
    // different load factors.  Their correction is a uniform shift in dB, so
    // it goes into a per-state scale rather than the key: keyed on it, every
    // state was its own group (it varies continuously with CT), and building
    // the tables took a quarter of a broadband run.
    bounds.blend_of_state_.assign(states.size(), 0);
    bounds.state_scale_.assign(states.size(), 1.0);
    blends.clear();
    std::size_t last = 0;
    for (std::size_t i = 0; i < states.size(); i++)
    {
        const auto& indices = states[i].blend.indices;
        // Consecutive states nearly always share a tetrahedron.
        std::size_t found = blends.size();
        if (last < blends.size() && blends[last] == indices)
            found = last;
        for (std::size_t b = 0; found == blends.size() && b < blends.size(); b++)
        {
            if (blends[b] == indices)
                found = b;
        }
        if (found == blends.size())
            blends.push_back(indices);
        bounds.blend_of_state_[i] = last = found;
        const double correction = states[i].blend.level_correction_db;
        if (correction != 0.0)
            bounds.state_scale_[i] = std::pow(10.0, 0.1 * correction);
    }
}

int Database::home_bin(std::size_t i_phi, std::size_t i_theta) const
{
    const double theta = thetas[i_theta] * pi / 180.0;
    const double phi = phis[i_phi] * pi / 180.0;
    return DirectionBounds::bin(std::cos(theta), std::sin(theta) * std::cos(phi),
            std::sin(theta) * std::sin(phi), 1.0);
}

std::array<int, 2> Database::home_bins(std::size_t i_phi, std::size_t i_theta) const
{
    const int here = home_bin(i_phi, i_theta);
    // sin(180 degrees) is 1.2e-16, not 0, so the tail pole's row kept a
    // meaningful azimuth by accident; a tolerance treats both poles the same
    // rather than relying on that.
    if (std::fabs(std::sin(thetas[i_theta] * pi / 180.0)) < 1e-9)
        return {(here / DirectionBounds::azimuth_bins) * DirectionBounds::azimuth_bins,
                DirectionBounds::azimuth_bins};
    return {here, 1};
}

std::array<int, 2> Database::bin_padding() const
{
    // How many bins a single grid cell can straddle.  The bins are coarser than
    // the grid on every shipped database, but widening by the computed number
    // rather than by one keeps the bound valid whatever grid a database brings.
    return {static_cast<int>(std::ceil(
                    grid_spacing(thetas) / DirectionBounds::narrowest_theta_bin_degrees())) + 1,
            static_cast<int>(std::ceil(
                    grid_spacing(phis) / DirectionBounds::azimuth_bin_degrees())) + 1};
}

// A screen for entries no sound database holds, run once the grid and spectra
// are filled.  Two kinds of fault reach this far as finite levels the blends
// take as real: a dBA cell far above or below the rest of its sphere (the S-76D
// M4 and fixed_load_factor files' 150-1450 dBA channels, the September files'
// near-silent cells, B407_M3's written zeros), and a band far above the rest
// of its own cell's spectrum (NASA's R44 spheres' 135-170 dB at 8-10 kHz).
//
// - A dBA cell is compared with the median of its sphere's measured cells
//   (unreached cells, which hold the grid's initial 0, left out).  Comparing
//   it with its grid neighbors instead flagged sound cells along a strip of
//   zeros, whose neighbors were half zeros, and could not see a strip wider
//   than half a neighborhood, which is its own median.  A sphere more than
//   half defective has a defective median, and is beyond any such screen.
// - A band is compared with the median of its cell's non-empty bands, and
//   needs five.  Comparing a band with the same band in neighboring cells
//   does not separate: sound spectra jump 100 dB and more between cells where
//   gating thins a band.  Only an excess is suspect; a band far below its
//   cell's median is what gating leaves.
//
// It only warns unless asked to mask, so the default path is unchanged.
// Masking floors an entry to no_energy_floor_db, which the blends read as
// gated (a dBA cell with every band of its spectrum), and so only removes
// energy: the bounds, built from the grid on
// demand, stay valid.
void Database::screen_suspect_cells(const std::string& datafile_path, const DatabaseLoadOptions& load,
        const std::vector<char>& reached)
{
    struct Suspect
    {
        std::size_t condition, cell;
        std::size_t band; // n_bands for a dBA cell
        double level, reference;
    };
    const std::size_t n_phi = phis.size(), n_theta = thetas.size();
    const std::size_t n_bands = frequencies_.size();
    const std::size_t n_cond = conditions_.size();
    assert(reached.size() == grid.size());
    // Each condition is screened on its own, so they are spread over a few
    // threads (the band medians are most of a load's screen time) and joined
    // in condition order, which the warning and the CSV list them in.
    std::vector<std::vector<Suspect>> per_condition(n_cond);
    const auto screen_condition = [&](std::size_t i, std::vector<double>& around) {
        auto& found = per_condition[i];
        around.clear();
        for (std::size_t cell = 0; cell < n_phi * n_theta; cell++)
        {
            const std::size_t at = cell * n_cond + i;
            if (reached[at] != 0 && grid[at].dBA > empty_level_db)
                around.push_back(grid[at].dBA);
        }
        if (around.size() >= 3)
        {
            const double reference = median_of(around);
            for (std::size_t cell = 0; cell < n_phi * n_theta; cell++)
            {
                const std::size_t at = cell * n_cond + i;
                if (reached[at] != 0 && grid[at].dBA > empty_level_db
                        && std::fabs(grid[at].dBA - reference) > suspect_cell_margin_db)
                    found.push_back({i, cell, n_bands, grid[at].dBA, reference});
            }
        }
        if (n_bands < 5)
            return;
        for (std::size_t cell = 0; cell < n_phi * n_theta; cell++)
        {
            around.clear();
            for (std::size_t band = 0; band < n_bands; band++)
            {
                const double v = spectra_[(cell * n_bands + band) * n_cond + i];
                if (v > empty_level_db)
                    around.push_back(v);
            }
            if (around.size() < 5)
                continue;
            // Where most bands lie within the margin of the largest, so does their
            // median, and no band can stand the margin above it: nearly every cell,
            // without the selection a median takes.
            const double largest = *std::max_element(around.begin(), around.end());
            const auto near = static_cast<std::size_t>(std::count_if(around.begin(), around.end(),
                    [&](double v) { return largest - v <= suspect_band_margin_db; }));
            if (2 * near > around.size())
                continue;
            const double reference = median_of(around);
            for (std::size_t band = 0; band < n_bands; band++)
            {
                const double v = spectra_[(cell * n_bands + band) * n_cond + i];
                if (v > empty_level_db && v - reference > suspect_band_margin_db)
                    found.push_back({i, cell, band, v, reference});
            }
        }
    };
    const std::size_t workers = std::max<std::size_t>(1,
            std::min<std::size_t>({n_cond, 8, std::thread::hardware_concurrency()}));
    std::vector<std::future<void>> jobs;
    for (std::size_t w = 0; w < workers; w++)
    {
        jobs.push_back(std::async(std::launch::async, [&, w] {
            std::vector<double> around;
            around.reserve(std::max<std::size_t>(8, n_bands));
            for (std::size_t i = w; i < n_cond; i += workers)
                screen_condition(i, around);
        }));
    }
    for (auto& job : jobs)
        job.get();
    std::vector<Suspect> found;
    for (const auto& list : per_condition)
        found.insert(found.end(), list.begin(), list.end());

    suspect_cells_ = static_cast<std::size_t>(std::count_if(found.begin(), found.end(),
            [&](const Suspect& s) { return s.band == n_bands; }));
    suspect_bands_ = found.size() - suspect_cells_;

    const auto describe = [&](const Suspect& s) {
        std::ostringstream text;
        text << "sphere " << s.condition << " (mu " << conditions_[s.condition][0] << ", gamma "
             << conditions_[s.condition][1] << ", C_T " << conditions_[s.condition][2]
             << ") at phi " << phis[s.cell / n_theta] << ", theta " << thetas[s.cell % n_theta];
        if (s.band < n_bands)
            text << ", " << frequencies_[s.band] << " Hz";
        text << ": " << s.level << " dB against " << s.reference;
        return text.str();
    };
    const auto report = [&](bool bands, const char* one, const char* many, double margin) {
        std::size_t count = 0;
        std::vector<bool> sphere_hit(n_cond, false);
        const Suspect* worst = nullptr;
        for (const auto& s : found)
        {
            if ((s.band < n_bands) != bands)
                continue;
            count++;
            sphere_hit[s.condition] = true;
            if (!worst || std::fabs(s.level - s.reference) > std::fabs(worst->level - worst->reference))
                worst = &s;
        }
        if (count == 0)
            return;
        const auto spheres = std::count(sphere_hit.begin(), sphere_hit.end(), true);
        warn("Database ", datafile_path, ": ", count, " ", count == 1 ? one : many, " in ", spheres,
                " of ", n_cond, " spheres ", count == 1 ? "lies" : "lie", " more than ", margin, " dB from ",
                count == 1 ? "the median of its " : "the median of their ",
                bands ? "cell's spectrum" : "sphere",
                ", which no sound database does; the worst is ", describe(*worst), ". ",
                load.mask_suspect_cells ? "Dropped (--mask_suspect_cells)."
                                        : "Blended as real levels; --screen_database lists them "
                                          "and --mask_suspect_cells drops them.");
    };
    report(false, "dBA cell", "dBA cells", suspect_cell_margin_db);
    report(true, "spectral band", "spectral bands", suspect_band_margin_db);

    if (!load.screen_file.empty())
    {
        ensure_parent_directory(load.screen_file);
        std::ofstream out(load.screen_file);
        if (!out)
            input_error("Cannot write --screen_database file ", load.screen_file, ".");
        out << "# Suspect entries in " << datafile_path << ": dBA cells more than "
            << suspect_cell_margin_db << " dB from the median of their sphere, and bands more than "
            << suspect_band_margin_db << " dB above the median of their cell's spectrum.\n";
        out << "sphere,advance_ratio,flight_path_angle,thrust_coefficient,phi,theta,band_hz,"
               "level_db,reference_db,masked\n";
        out.precision(10);
        for (const auto& s : found)
        {
            out << s.condition << ',' << conditions_[s.condition][0] << ','
                << conditions_[s.condition][1] << ',' << conditions_[s.condition][2] << ','
                << phis[s.cell / n_theta] << ',' << thetas[s.cell % n_theta] << ',';
            if (s.band < n_bands)
                out << frequencies_[s.band];
            out << ',' << s.level << ',' << s.reference << ',' << (load.mask_suspect_cells ? 1 : 0)
                << '\n';
        }
        if (!out.flush())
            input_error("Could not finish writing --screen_database file ", load.screen_file, ".");
        log("Wrote ", found.size(), found.size() == 1 ? " suspect entry to " : " suspect entries to ",
                load.screen_file, ".");
    }

    if (!load.mask_suspect_cells || found.empty())
        return;
    for (const auto& s : found)
    {
        if (s.band < n_bands)
        {
            spectra_[(s.cell * n_bands + s.band) * n_cond + s.condition] = no_energy_floor_db;
            continue;
        }
        // The spectral path reads only the bands, so a dropped cell drops them
        // too: a spectrum raised or lowered as a whole has no band out of line
        // with its own cell, and would otherwise still be blended.
        grid[s.cell * n_cond + s.condition].dBA = no_energy_floor_db;
        for (std::size_t band = 0; band < n_bands; band++)
            spectra_[(s.cell * n_bands + band) * n_cond + s.condition] = no_energy_floor_db;
    }
    if (suspect_cells_ == 0)
        return;
    // The per-sphere maxima bound a blended state's level (cull_range,
    // condition_bounds); a masked cell must leave them, or a 1450 dBA spike
    // keeps every observer in range.
    max_level_ = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < n_cond; i++)
    {
        sphere_max_[i] = -std::numeric_limits<double>::infinity();
        for (std::size_t cell = 0; cell < n_phi * n_theta; cell++)
        {
            const double v = grid[cell * n_cond + i].dBA;
            if (v > empty_level_db)
                sphere_max_[i] = std::max(sphere_max_[i], v);
        }
        max_level_ = std::max(max_level_, sphere_max_[i]);
    }
}

DirectionBounds Database::direction_bounds(const std::vector<SourceState>& states) const
{
    DirectionBounds bounds;
    // The bound drops the excess attenuation term, so it rests on the same
    // condition cull_range does.  Returning early leaves `bounds` unusable,
    // which is what the caller checks; nothing below it is worth allocating.
    if (!excess_attenuation_is_a_loss() || states.empty())
        return bounds;
    std::vector<std::array<std::size_t, condition_dims + 1>> blends;
    group_blends(states, bounds, blends);

    const auto [theta_pad, azimuth_pad] = bin_padding();
    const std::size_t n_thetas = thetas.size();
    bounds.numerators_.assign(blends.size() * DirectionBounds::bin_count,
            -std::numeric_limits<double>::infinity());

    for (std::size_t b = 0; b < blends.size(); b++)
    {
        double* row = bounds.numerators_.data() + b * DirectionBounds::bin_count;
        for (std::size_t m = 0; m < phis.size(); m++)
        {
            for (std::size_t n = 0; n < n_thetas; n++)
            {
                // The largest level the four blended conditions can give at
                // this cell.  Taking the maximum over the conditions rather
                // than any particular convex combination of them is what makes
                // one table serve every state on the tetrahedron.
                const Sample* cell = grid.data() + (m * n_thetas + n) * n_conditions;
                double top = -std::numeric_limits<double>::infinity();
                for (std::size_t k = 0; k < blends[b].size(); k++)
                    top = std::max(top, cell[blends[b][k]].dBA);

                const auto [first_home, home_count] = home_bins(m, n);
                for (int home_index = 0; home_index < home_count; home_index++)
                {
                    const int here = first_home + home_index;
                    const int theta_index = here / DirectionBounds::azimuth_bins;
                    const int azimuth_index = here % DirectionBounds::azimuth_bins;
                    // A direction reads this cell through a bilinear stencil that
                    // reaches a grid step either way, so every bin that stencil
                    // can be queried from has to carry the cell's value.
                    for (int dt = -theta_pad; dt <= theta_pad; dt++)
                    {
                        const int t = std::min(DirectionBounds::theta_bins - 1,
                                std::max(0, theta_index + dt));
                        for (int da = -azimuth_pad; da <= azimuth_pad; da++)
                        {
                            const int a = std::min(DirectionBounds::azimuth_bins - 1,
                                    std::max(0, azimuth_index + da));
                            double& slot = row[t * DirectionBounds::azimuth_bins + a];
                            slot = std::max(slot, top);
                        }
                    }
                }
            }
        }
    }

    // Fold the level into the energy domain, with the sphere radius, so the hot
    // path compares numerator >= energy * range^2 and needs no logarithm.
    for (double& value : bounds.numerators_)
        value = std::pow(10.0, 0.1 * value) * sphere_radius_ * sphere_radius_;
    bounds.usable_ = true;
    return bounds;
}

DirectionBounds Database::spectral_direction_bounds(const std::vector<SourceState>& states,
        const std::vector<double>& gains, DirectionBoundsCache* cache) const
{
    // What is being bounded: eval_spectrum's per-band level S_b, less
    // spreading and absorption, summed as L = 10 log10 sum_b g_b 10^(S_b/10).
    // Absorption only lowers each band, so dropping it leaves an upper bound,
    // and spreading is the numerator's r^2, as on the broadband path.  That
    // leaves bounding the blended spectrum's weighted level, two ways:
    //
    //   per band -- each blended S_b is a convex combination of the stored
    //   values it reads (empty entries dropped and the rest renormalized, which
    //   is still a convex combination of what remains), so it is at most their
    //   maximum, and L is increasing in every S_b.  Taking that maximum band by
    //   band over the bin can pair a tone from one cell with a tone from
    //   another, which is loose, but it holds whatever is empty.
    //
    //   per spectrum -- where nothing read is empty, the blend is one convex
    //   combination of whole stored spectra with the same weights in every
    //   band, and L, a log-sum-exp, is convex in the spectrum, so it is at most
    //   the largest L of any one stored spectrum.  Much tighter, but it needs
    //   every band the metric reads to be present in every spectrum of the
    //   bin; an empty band renormalizes that band alone and breaks the "one
    //   combination" premise.
    //
    // Each bin takes the smaller of the two it is entitled to.
    DirectionBounds bounds;
    const std::size_t n_bands = frequencies_.size();
    if (states.empty() || n_bands == 0 || gains.size() != n_bands)
        return bounds;
    std::vector<std::size_t> active;
    for (std::size_t band = 0; band < n_bands; band++)
    {
        if (gains[band] > 0.0)
            active.push_back(band);
    }
    if (active.empty())
        return bounds;
    const std::size_t n_active = active.size();

    std::vector<std::array<std::size_t, condition_dims + 1>> blends;
    group_blends(states, bounds, blends);

    const std::size_t n_thetas = thetas.size();
    const std::size_t n_cells = phis.size() * n_thetas;
    DirectionBoundsCache local;
    DirectionBoundsCache& kept = cache != nullptr ? *cache : local;
    if (kept.gains != gains || kept.home.size() != n_cells)
    {
        kept = DirectionBoundsCache {};
        kept.gains = gains;
        kept.home.resize(n_cells);
        for (std::size_t m = 0; m < phis.size(); m++)
            for (std::size_t n = 0; n < n_thetas; n++)
                kept.home[m * n_thetas + n] = home_bins(m, n);
        // Weighted level of each stored spectrum, and whether it has an empty band
        // the metric reads.  Per condition, not per group: groups share conditions,
        // and only the conditions some group uses are ever computed.
        kept.spectrum_level.assign(n_cells * n_conditions, 0.0);
        kept.spectrum_has_empty.assign(n_cells * n_conditions, 0);
        kept.condition_done.assign(n_conditions, 0);
    }
    const std::vector<std::array<int, 2>>& home = kept.home;
    std::vector<double>& spectrum_level = kept.spectrum_level;
    std::vector<char>& spectrum_has_empty = kept.spectrum_has_empty;
    std::vector<char>& condition_done = kept.condition_done;
    constexpr double ln10_over_10 = 0.23025850929940456840;
    auto prepare_condition = [&](std::size_t k) {
        if (condition_done[k])
            return;
        condition_done[k] = 1;
        for (std::size_t c = 0; c < n_cells; c++)
        {
            double total = 0.0;
            bool empty = false;
            for (const std::size_t band : active)
            {
                const double v = spectra_[(c * n_bands + band) * n_conditions + k];
                empty = empty || v <= empty_level_db;
                total += gains[band] * std::exp(v * ln10_over_10);
            }
            spectrum_level[c * n_conditions + k] = 10.0 * std::log10(total);
            spectrum_has_empty[c * n_conditions + k] = empty;
        }
    };

    const auto [theta_pad, azimuth_pad] = bin_padding();
    constexpr int bins = DirectionBounds::bin_count;
    const double lowest = -std::numeric_limits<double>::infinity();
    // Per home bin (no padding yet): the band-by-band maximum, the largest
    // single-spectrum level, and whether any spectrum there had an empty band.
    std::vector<double> band_max(bins * n_active);
    std::vector<double> spectrum_max(bins);
    std::vector<char> has_empty(bins);
    std::vector<double> reach(n_active);
    bounds.numerators_.assign(blends.size() * bins, lowest);

    for (std::size_t b = 0; b < blends.size(); b++)
    {
        const std::vector<std::size_t> key(blends[b].begin(), blends[b].end());
        const auto known = kept.rows.find(key);
        if (known != kept.rows.end())
        {
            std::copy(known->second.begin(), known->second.end(), bounds.numerators_.begin() + b * bins);
            continue;
        }
        for (const std::size_t k : blends[b])
            prepare_condition(k);
        std::fill(band_max.begin(), band_max.end(), lowest);
        std::fill(spectrum_max.begin(), spectrum_max.end(), lowest);
        std::fill(has_empty.begin(), has_empty.end(), 0);
        for (std::size_t c = 0; c < n_cells; c++)
        {
            // One bin, or at a pole all the azimuth bins of its theta bin.
            for (int home_index = 0; home_index < home[c][1]; home_index++)
            {
                const int h = home[c][0] + home_index;
                double* maxima = band_max.data() + h * n_active;
                for (const std::size_t k : blends[b])
                {
                    spectrum_max[h] = std::max(spectrum_max[h], spectrum_level[c * n_conditions + k]);
                    has_empty[h] = has_empty[h] || spectrum_has_empty[c * n_conditions + k];
                    for (std::size_t j = 0; j < n_active; j++)
                    {
                        // Raw values, the floor included: a band empty in every
                        // entry blends to the floor, not to nothing.
                        maxima[j] = std::max(maxima[j],
                                spectra_[(c * n_bands + active[j]) * n_conditions + k]);
                    }
                }
            }
        }

        // Spread each home bin over the bins its stencil can be queried from --
        // the same reach direction_bounds() gives each cell, applied per bin.
        double* row = bounds.numerators_.data() + b * bins;
        for (int t = 0; t < DirectionBounds::theta_bins; t++)
        {
            for (int a = 0; a < DirectionBounds::azimuth_bins; a++)
            {
                std::fill(reach.begin(), reach.end(), lowest);
                double whole = lowest;
                bool empty = false;
                for (int st = std::max(0, t - theta_pad);
                        st <= std::min(DirectionBounds::theta_bins - 1, t + theta_pad); st++)
                {
                    for (int sa = std::max(0, a - azimuth_pad);
                            sa <= std::min(DirectionBounds::azimuth_bins - 1, a + azimuth_pad);
                            sa++)
                    {
                        const int h = st * DirectionBounds::azimuth_bins + sa;
                        whole = std::max(whole, spectrum_max[h]);
                        empty = empty || has_empty[h];
                        const double* maxima = band_max.data() + h * n_active;
                        for (std::size_t j = 0; j < n_active; j++)
                            reach[j] = std::max(reach[j], maxima[j]);
                    }
                }
                double total = 0.0;
                for (std::size_t j = 0; j < n_active; j++)
                    total += gains[active[j]] * std::exp(reach[j] * ln10_over_10);
                double bound = total > 0.0 ? 10.0 * std::log10(total) : lowest;
                if (!empty)
                    bound = std::min(bound, whole);
                row[t * DirectionBounds::azimuth_bins + a] = bound;
            }
        }
        // The energy form, as direction_bounds().  The factor covers the rounding
        // between this log-sum-exp and weighted_level's: the bound can be exact
        // (a cell center, all weight on one condition), and a state then evaluates
        // to it within an ulp or two.
        for (int i = 0; i < bins; i++)
            row[i] = std::pow(10.0, 0.1 * row[i]) * sphere_radius_ * sphere_radius_ * (1.0 + 1e-9);
        kept.rows.emplace(key, std::vector<double>(row, row + bins));
    }
    bounds.usable_ = true;
    return bounds;
}

double Database::unmeasured_share(const std::array<double, 2>& angles, const Blend& blend) const
{
    if (!has_coverage_)
        return 0.0;
    // The four corners and their bilinear weights, exactly as eval() takes
    // them, each read at the blended conditions.  The blend's own weights are
    // normalized so the share is a fraction whatever the rounding in them.
    const auto stencil = cell_stencil(phis.locate(angles[0]), thetas.locate(angles[1]), thetas.size());
    double total = 0.0;
    for (const double weight : blend.weights)
        total += weight;
    if (!(total > 0.0))
        return 0.0;
    double share = 0.0;
    for (std::size_t corner = 0; corner < 4; corner++)
    {
        double unmeasured = 0.0;
        for (std::size_t j = 0; j < blend.weights.size(); j++)
        {
            if (blend.weights[j] != 0.0)
                unmeasured += blend.weights[j]
                        * (1.0 - measured_[stencil.corner[corner] * n_conditions + blend.indices[j]]);
        }
        share += stencil.weight[corner] * unmeasured / total;
    }
    return share;
}

std::vector<ConditionOrigin> Database::likely_origins() const
{
    std::vector<ConditionOrigin> origins = origins_;
    if (records_origins() || multirotor())
        return origins;
    std::map<double, std::size_t> at_angle; // ascending
    for (const auto& condition : conditions_)
        at_angle[condition[1]]++;
    // A database computed on a grid of angles shares its inner ones as well, and its
    // ends, or a hover, are no more made up than the rest of it.  Flown spheres share
    // an angle only over the loads one flight was scaled to, far fewer than the copies.
    std::size_t inner = 0;
    for (auto angle = at_angle.begin(); angle != at_angle.end(); ++angle)
        if (angle != at_angle.begin() && std::next(angle) != at_angle.end())
            inner = std::max(inner, angle->second);
    const std::size_t copies = std::max<std::size_t>(3, 2 * inner + 1);
    const bool extended = at_angle.size() > 2
            && std::max(at_angle.begin()->second, std::prev(at_angle.end())->second) >= copies;
    const bool gridded = inner >= 3 && !extended;
    for (std::size_t s = 0; s < origins.size(); s++)
    {
        if (origin_recorded_[s] || gridded)
            continue;
        const auto here = at_angle.find(conditions_[s][1]);
        const bool at_an_end = here == at_angle.begin() || std::next(here) == at_angle.end();
        if (conditions_[s][0] == 0.0)
            origins[s] = ConditionOrigin::synthesized_hover;
        else if (extended && at_an_end && here->second >= copies)
            origins[s] = ConditionOrigin::extended_flight_path_angle;
    }
    return origins;
}

double Database::empty_share(const std::array<double, 2>& angles, const Blend& blend) const
{
    const auto stencil = cell_stencil(phis.locate(angles[0]), thetas.locate(angles[1]), thetas.size());
    double share = 0.0;
    double total = 0.0;
    for (std::size_t corner = 0; corner < 4; corner++)
        for (std::size_t j = 0; j < blend.weights.size(); j++)
        {
            const double weight = stencil.weight[corner] * blend.weights[j];
            total += weight;
            if (is_empty(grid[stencil.corner[corner] * n_conditions + blend.indices[j]].dBA, weight))
                share += weight;
        }
    return total > 0.0 ? share / total : 0.0;
}

double Database::level_from_geometry(double squared_range, double along, double up,
        double across, const Blend& blend) const
{
    const double range = std::sqrt(squared_range);
    trace("R = ", range);
    // The frame is orthonormal, so `along`, `up` and `across` are the
    // displacement's components in it.  Only theta needs the direction
    // normalized; phi is an angle between two of the components and does not
    // care about their common scale.
    const double inverse = range > 0.0 ? 1.0 / range : 0.0;
    const double theta = acosc(along * inverse) * (180.0 / pi);
    const double phi = phi_degrees(up, across, !upper_hemisphere_measured_);
    trace("Looked up [phi,theta] = ", phi, ", ", theta);
    assert(std::isfinite(phi) && std::isfinite(theta));
    const auto level = eval(range, phi, theta, blend);
    assert(std::isfinite(level));
    return level;
}

double Database::level_at_observer(const Vec3& observer, const SourceState& state) const
{
    const Vec3 delta = observer - state.position;
    return level_from_geometry(delta.squaredNorm(), state.frame.nose.dot(delta),
            state.frame.normal.dot(delta), state.frame.starboard.dot(delta), state.blend);
}

double Database::level_at_observer(const Vec3& observer, const Vec3& source,
        const Vec3& velocity, const Vec3& normal, double advance_ratio,
        double flight_path_angle, double thrust_coefficient) const
{
    return level_at_observer(observer,
            source_state(source, velocity, normal, advance_ratio, flight_path_angle,
                    thrust_coefficient));
}

namespace {

// Small wrappers so the writer below reads as a list of what it writes rather
// than a wall of status checks.
void nc_check(int status, const std::string& what)
{
    if (status != NC_NOERR)
        input_error("netCDF error while ", what, ": ", nc_strerror(status));
}

int define_scalar(int group, const char* name, int dimid)
{
    int varid = 0;
    nc_check(nc_def_var(group, name, NC_DOUBLE, 1, &dimid, &varid), std::string("defining ") + name);
    return varid;
}


// The record's root attributes, in define mode.
// A root attribute of one number, where there is one; in define mode.
void write_root_number(int file, const char* name, const std::optional<double>& v)
{
    if (v)
        nc_check(nc_put_att_double(file, NC_GLOBAL, name, NC_DOUBLE, 1, &*v), std::string("writing ") + name);
}

void write_coherence_record(int file, const CoherenceRecord& r)
{
    auto number = [&](const char* name, const std::optional<double>& v) { write_root_number(file, name, v); };
    auto text = [&](const char* name, const std::string& v) {
        if (!v.empty())
            nc_check(nc_put_att_text(file, NC_GLOBAL, name, v.size(), v.c_str()), std::string("writing ") + name);
    };
    number("main_rotor_blades", r.blades);
    if (r.rotation_sense)
        text("main_rotor_rotation", *r.rotation_sense > 0 ? "counterclockwise" : "clockwise");
    number("coherence_rotation_limit_Hz", r.rotation_limit);
    number("coherence_scale_Hz_deg", r.scale);
    number("coherence_exponent", r.exponent);
    number("coherence_spread_scale_Hz_deg", r.spread_scale);
    number("coherence_spread_exponent", r.spread_exponent);
    if (!r.tonal_fraction.empty())
        nc_check(nc_put_att_double(file, NC_GLOBAL, "coherence_tonal_fraction", NC_DOUBLE, r.tonal_fraction.size(),
                         r.tonal_fraction.data()),
                "writing coherence_tonal_fraction");
    text("coherence_source", r.source);
}

// The band levels of a level sphere on its own (phi, theta) grid, but in AAM's
// frame: AAM's sphere is fixed to the body, whose pitch is the angle of attack
// plus the flight path angle, so with AOA 0 (the deck AAM's own spheres assume)
// its nose is the velocity.  Each grid direction is taken from that frame,
// pitched nose-up by the sphere's flight path angle, into the level one and read
// with eval's stencil: bilinear in dB, empty corners dropping out.  AAM pitches
// it back by the track's angle, so it hears what NICEOPS hears.  Laid out as
// Sphere::amplitudes; a level condition comes back as it is, to the bit.
std::vector<double> flight_path_frame_amplitudes(const Database::Sphere& sphere)
{
    const double gamma = sphere.flight_path_angle * (pi / 180.0);
    if (gamma == 0.0)
        return sphere.amplitudes;
    GridAxis phi_axis, theta_axis;
    phi_axis.reset(sphere.phis);
    phi_axis.set_period(360.0);
    theta_axis.reset(sphere.thetas);
    // A database that stores no upper half reads its mirror image above the
    // plane, as eval does.
    const bool fold_upper = std::none_of(sphere.phis.begin(), sphere.phis.end(),
            [](double phi) { return std::fabs(phi) > 90.0 + 1e-9; });
    // The level frame in a z-up world: nose along x, starboard nose x normal.
    const SphereFrame level {Vec3(0.0, 0.0, 1.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, -1.0, 0.0)};
    const double cos_gamma = std::cos(gamma), sin_gamma = std::sin(gamma);
    const std::size_t n_theta = sphere.thetas.size(), n_bands = sphere.frequencies.size();
    std::vector<double> rotated(sphere.amplitudes.size());
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
    {
        for (std::size_t n = 0; n < n_theta; n++)
        {
            // The direction in the flight-path frame (forward, starboard, down),
            // then in the level one: its forward axis is (cos, 0, -sin) gamma.
            const double phi = sphere.phis[m] * (pi / 180.0), theta = sphere.thetas[n] * (pi / 180.0);
            const double forward = std::cos(theta), starboard = std::sin(theta) * std::sin(phi),
                         down = std::sin(theta) * std::cos(phi);
            const double level_forward = cos_gamma * forward + sin_gamma * down;
            const double level_down = -sin_gamma * forward + cos_gamma * down;
            const auto angles = lookup_angles(level, Vec3(level_forward, -starboard, -level_down), fold_upper);
            const auto p = phi_axis.locate(angles[0]);
            const auto t = theta_axis.locate(angles[1]);
            const std::size_t corner[4] = {p.lo * n_theta + t.lo, p.lo * n_theta + t.hi,
                    p.hi * n_theta + t.lo, p.hi * n_theta + t.hi};
            const double w[4] = {(1.0 - p.fraction) * (1.0 - t.fraction), (1.0 - p.fraction) * t.fraction,
                    p.fraction * (1.0 - t.fraction), p.fraction * t.fraction};
            for (std::size_t band = 0; band < n_bands; band++)
            {
                double v[4];
                bool any_empty = false;
                for (std::size_t k = 0; k < 4; k++)
                {
                    v[k] = sphere.amplitudes[corner[k] * n_bands + band];
                    any_empty = any_empty || is_empty(v[k], w[k]);
                }
                double value = 0.0;
                if (any_empty)
                {
                    value = blend_present(v, w);
                    if (value <= empty_level_db)
                        value = Database::no_energy_floor_db;
                }
                else
                {
                    for (std::size_t k = 0; k < 4; k++)
                        value += w[k] * v[k];
                }
                rotated[(m * n_theta + n) * n_bands + band] = value;
            }
        }
    }
    return rotated;
}

} // namespace

void write_sphere(const Database::Sphere& sphere, const std::string& path)
{
    ensure_parent_directory(path);

    int file = 0;
    nc_check(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file), "creating " + path);
    NcGuard guard(file);

    // Root: the flags Database's loader looks for.  Version 1 says the sphere
    // was written by a versioned builder, so the legacy hover repair is not
    // applied to it -- correct here, since the grid it came from was already
    // repaired on load if it needed to be.
    int scalar_dim = 0;
    nc_check(nc_def_dim(file, "scalar", 1, &scalar_dim), "defining scalar dimension");
    int same_grid_var = 0;
    nc_check(nc_def_var(file, "same_grid", NC_SHORT, 1, &scalar_dim, &same_grid_var),
            "defining same_grid");
    int version_var = 0;
    nc_check(nc_def_var(file, "database_version", NC_INT, 1, &scalar_dim, &version_var),
            "defining database_version");
    // The rest of the root the loader reads, where the source had it: the
    // sphere reloads with the same speed reference and rotor, and so the same
    // wind requirement, nose and vehicle-file checks, as the database it came from.
    struct RootScalar
    {
        const char* name;
        double value;
        int var;
    };
    RootScalar root_scalars[] = {{"main_rotor_tip_speed_meters_per_sec", sphere.tip_speed, 0},
            {"main_rotor_radius_meters", sphere.rotor_radius, 0},
            {"vehicle_weight_newtons", sphere.vehicle_weight_newtons, 0},
            {"air_density_kg_m3", sphere.air_density, 0}};
    for (auto& scalar : root_scalars)
    {
        if (std::isfinite(scalar.value))
            nc_check(nc_def_var(file, scalar.name, NC_DOUBLE, 1, &scalar_dim, &scalar.var),
                    std::string("defining ") + scalar.name);
    }
    const std::string reference = to_string(sphere.speed_reference);
    nc_check(nc_put_att_text(file, NC_GLOBAL, "speed_reference", reference.size(), reference.c_str()),
            "writing speed_reference");
    if (sphere.azimuth_reference)
    {
        const std::string azimuth = to_string(*sphere.azimuth_reference);
        nc_check(nc_put_att_text(file, NC_GLOBAL, "azimuth_reference", azimuth.size(),
                         azimuth.c_str()),
                "writing azimuth_reference");
    }
    if (sphere.path_angle_reference)
    {
        const std::string angle = to_string(*sphere.path_angle_reference);
        nc_check(nc_put_att_text(file, NC_GLOBAL, "flight_path_angle_reference", angle.size(), angle.c_str()),
                "writing flight_path_angle_reference");
    }
    // The frame the sphere is in, as it came from its database, and whether its
    // levels absorb from the hub: an export reloads as its source would read.
    const std::string frame = to_string(sphere.sphere_frame);
    nc_check(nc_put_att_text(file, NC_GLOBAL, "sphere_frame", frame.size(), frame.c_str()),
            "writing sphere_frame");
    if (sphere.levels_lossless)
    {
        const int lossless = 1;
        nc_check(nc_put_att_int(file, NC_GLOBAL, "sphere_levels_lossless", NC_INT, 1, &lossless),
                "writing sphere_levels_lossless");
    }
    if (sphere.thrust_coefficient_density == ThrustCoefficientDensity::run)
    {
        const std::string density = to_string(sphere.thrust_coefficient_density);
        nc_check(nc_put_att_text(file, NC_GLOBAL, "thrust_coefficient_density", density.size(), density.c_str()),
                "writing thrust_coefficient_density");
    }

    write_coherence_record(file, sphere.coherence);
    write_root_number(file, "rotor_rpm", sphere.rotor_rpm);

    int group = 0;
    nc_check(nc_def_grp(file, "sphere0", &group), "defining group sphere0");

    const std::size_t n_channels = sphere.cells.size();
    int radii_dim = 0, condition_dim = 0, channel_dim = 0;
    nc_check(nc_def_dim(group, "radii", 1, &radii_dim), "defining radii dimension");
    nc_check(nc_def_dim(group, "condition", 1, &condition_dim), "defining condition dimension");
    nc_check(nc_def_dim(group, "channels", n_channels, &channel_dim), "defining channels dimension");

    const int radius_var = define_scalar(group, "radius", radii_dim);
    const int scale_var = define_scalar(group, "rotor_scale", condition_dim);
    const int mu_var = define_scalar(group, "advance_ratio", condition_dim);
    const int gamma_var = define_scalar(group, "flight_path_angle", condition_dim);
    const int ct_var = define_scalar(group, "thrust_coefficient", condition_dim);
    const int phi_var = define_scalar(group, "phi", channel_dim);
    const int theta_var = define_scalar(group, "theta", channel_dim);
    const int dba_var = define_scalar(group, "dBA", channel_dim);
    const int eaa_var = define_scalar(group, "EAA", channel_dim);
    const bool has_spectra = !sphere.frequencies.empty();
    int band_dim = 0, band_var = 0, amplitude_var = 0;
    if (has_spectra)
    {
        nc_check(nc_def_dim(group, "frequency", sphere.frequencies.size(), &band_dim),
                "defining frequency dimension");
        band_var = define_scalar(group, "frequency", band_dim);
        int phi_dim = 0, theta_dim = 0;
        nc_check(nc_def_dim(group, "phi_grid", sphere.phis.size(), &phi_dim),
                "defining phi_grid dimension");
        nc_check(nc_def_dim(group, "theta_grid", sphere.thetas.size(), &theta_dim),
                "defining theta_grid dimension");
        const int dims[3] = {phi_dim, theta_dim, band_dim};
        nc_check(nc_def_var(group, "amplitude", NC_DOUBLE, 3, dims, &amplitude_var),
                "defining amplitude");
    }
    const bool has_power = !std::isnan(sphere.shaft_power);
    const int power_var = has_power ? define_scalar(group, "ShaftPower", condition_dim) : -1;

    nc_check(nc_enddef(file), "ending define mode");

    const short same_grid = 1;
    const int version = 1;
    nc_check(nc_put_var_short(file, same_grid_var, &same_grid), "writing same_grid");
    nc_check(nc_put_var_int(file, version_var, &version), "writing database_version");
    for (const auto& scalar : root_scalars)
    {
        if (scalar.var != 0)
            nc_check(nc_put_var_double(file, scalar.var, &scalar.value), std::string("writing ") + scalar.name);
    }

    // The loader multiplies radius by rotor_scale, so put the whole dimensional
    // radius in the first and leave the second at unity.
    const double scale = 1.0;
    nc_check(nc_put_var_double(group, radius_var, &sphere.radius), "writing radius");
    nc_check(nc_put_var_double(group, scale_var, &scale), "writing rotor_scale");
    nc_check(nc_put_var_double(group, mu_var, &sphere.advance_ratio), "writing advance_ratio");
    nc_check(nc_put_var_double(group, gamma_var, &sphere.flight_path_angle),
            "writing flight_path_angle");
    nc_check(nc_put_var_double(group, ct_var, &sphere.thrust_coefficient),
            "writing thrust_coefficient");

    // Flatten the grid back into the format's scattered channel lists.
    std::vector<double> phi_channel(n_channels), theta_channel(n_channels);
    std::vector<double> dba(n_channels), eaa(n_channels);
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
    {
        for (std::size_t n = 0; n < sphere.thetas.size(); n++)
        {
            const std::size_t c = m * sphere.thetas.size() + n;
            phi_channel[c] = sphere.phis[m];
            theta_channel[c] = sphere.thetas[n];
            dba[c] = sphere.cells[c].dBA;
            eaa[c] = sphere.cells[c].EAA;
        }
    }
    nc_check(nc_put_var_double(group, phi_var, phi_channel.data()), "writing phi");
    nc_check(nc_put_var_double(group, theta_var, theta_channel.data()), "writing theta");
    nc_check(nc_put_var_double(group, dba_var, dba.data()), "writing dBA");
    nc_check(nc_put_var_double(group, eaa_var, eaa.data()), "writing EAA");
    if (has_power)
    {
        nc_check(nc_put_var_double(group, power_var, &sphere.shaft_power), "writing ShaftPower");
    }
    if (has_spectra)
    {
        nc_check(nc_put_var_double(group, band_var, sphere.frequencies.data()),
                "writing frequency");
        nc_check(nc_put_var_double(group, amplitude_var, sphere.amplitudes.data()),
                "writing amplitude");
    }

    nc_check(guard.close(), "closing " + path);
    log("Wrote interpolated sphere to ", path, " (", n_channels, " channels).");
}

std::vector<long> third_octave_band_numbers(const std::vector<double>& frequencies)
{
    // Band n is centered at 10^(n/10) Hz.  The nominal centers sit within 0.041 of n
    // in 10 lg f (16, 160, 1600 Hz) and the base-2 ones 1000 * 2^((n - 30)/3) within
    // 0.069 (9.84 Hz, band 10; the offset grows away from 1 kHz), while a 1/12-octave
    // set's off-band members are 0.25 or more away: 0.1 lies between.
    std::vector<long> numbers;
    for (const double f : frequencies)
    {
        if (!(f > 0.0) || !std::isfinite(f))
            return {};
        const double index = 10.0 * std::log10(f);
        const long n = std::lround(index);
        if (std::fabs(index - static_cast<double>(n)) > 0.1
                || std::find(numbers.begin(), numbers.end(), n) != numbers.end())
            return {};
        numbers.push_back(n);
    }
    return numbers;
}

bool aam_third_octave_bands(const std::vector<double>& frequencies)
{
    const auto numbers = third_octave_band_numbers(frequencies);
    return !numbers.empty()
            && std::all_of(numbers.begin(), numbers.end(), [](long n) { return n >= 10 && n <= 40; });
}

void write_aam_sphere(const Database::Sphere& sphere, const std::string& path, double tip_speed,
        const std::vector<double>* absorption)
{
    if (sphere.frequencies.empty())
    {
        input_error("Cannot write ", path,
                " in AAM format: the database carries no spectra, and AMPLITUDE(PHI, THETA, "
                "FREQUENCY) is the whole payload of the format.");
    }
    // AAM's spheres are lower hemispheres, PHI -90 to 90 (TR Table 4-37); the
    // database's grid runs the whole circle.  The rows kept, in order.
    std::vector<std::size_t> rows;
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
    {
        if (std::fabs(sphere.phis[m]) <= 90.0 + 1e-9)
            rows.push_back(m);
    }
    if (rows.size() < 2)
        input_error("Cannot write ", path, " in AAM format: the sphere has fewer than two PHI rows within -90 to 90.");
    // AAM's sphere types (TR Table 4-37): BB is one-third octave bands 10-40
    // (10 Hz-10 kHz), NB anything else.  A third-octave set reaching past them is
    // still band levels, so it is BB with the bands outside left out (and said so):
    // labeled NB, AAM would read every band level as a tone's.
    const auto band_numbers = third_octave_band_numbers(sphere.frequencies);
    std::vector<std::size_t> bands;
    std::ostringstream outside;
    for (std::size_t k = 0; k < sphere.frequencies.size(); k++)
    {
        if (band_numbers.empty() || (band_numbers[k] >= 10 && band_numbers[k] <= 40))
            bands.push_back(k);
        else
            outside << (outside.tellp() > 0 ? ", " : "") << sphere.frequencies[k];
    }
    const std::string left_out = outside.str();
    const bool broadband = !band_numbers.empty() && !bands.empty();
    if (!band_numbers.empty() && bands.empty())
    {
        warn("Writing ", path, " as AAM's narrowband type: its one-third octave bands (", left_out,
                " Hz) all lie outside AAM's broadband set, 10 Hz to 10 kHz.");
        for (std::size_t k = 0; k < sphere.frequencies.size(); k++)
            bands.push_back(k);
    }
    else if (!left_out.empty())
    {
        warn("Leaving out of ", path, " the one-third octave bands outside AAM's broadband set (10 Hz to 10 kHz): ",
                left_out, " Hz.");
    }
    std::vector<double> frequencies;
    for (const auto k : bands)
        frequencies.push_back(sphere.frequencies[k]);
    ensure_parent_directory(path);

    const double m2ft = 1.0 / ft2m;
    const double mps2kt = 1.0 / knot;

    // Classic netCDF, as AAM's own spheres and panam's are.
    int file = 0;
    nc_check(nc_create(path.c_str(), NC_CLOBBER, &file), "creating " + path);
    NcGuard guard(file);

    // The AAM/RNM hemisphere layout, as the source spheres themselves carry it:
    // a handful of scalar descriptors, the three axes, and the spectrum.  AAM 3.1
    // reads them by position ("Variable ID mismatch" otherwise), so they are
    // declared in its order.  The scalars are true scalars, each beside a
    // singleton dimension of its own name, as NASA's and panam's spheres have
    // them; MASTTILT, which AAM does not read, comes after AMPLITUDE.  Scalar
    // units are blank-padded to 20 characters, the Fortran field AAM's spheres write.
    auto scalar_dim = [&](const char* name) {
        int dim = 0;
        nc_check(nc_def_dim(file, name, 1, &dim), std::string("defining ") + name);
    };
    // An axis along `dim`, or with no dim a scalar.
    auto define_var = [&](const char* name, const int* dim, const std::string& unit) {
        int var = 0;
        nc_check(nc_def_var(file, name, NC_FLOAT, dim ? 1 : 0, dim, &var), std::string("defining ") + name);
        nc_check(nc_put_att_text(file, var, "unit", unit.size(), unit.c_str()),
                std::string("annotating ") + name);
        return var;
    };
    auto padded = [](const char* unit) {
        std::string text(unit);
        text.resize(20, ' ');
        return text;
    };
    auto scalar_var = [&](const char* name, const char* unit) {
        scalar_dim(name);
        return define_var(name, nullptr, padded(unit));
    };

    const int bb_var = scalar_var("BB", "");
    const int nb_var = scalar_var("NB", "");
    const int pt_var = scalar_var("PT", "");
    const int dsr_var = scalar_var("DOPPLER_SHIFT_REMOVED", "");
    const int empty_var = scalar_var("EMPTY_WEIGHT", "POUNDS");
    const int fuel_var = scalar_var("FUEL_WEIGHT", "POUNDS");
    const int load_var = scalar_var("LOAD_WEIGHT", "POUNDS");
    const int radius_var = scalar_var("RADIUS", "FEET");
    const int fpa_var = scalar_var("FLIGHT_PATH_ANGLE", "DEGREE");
    const int pylon_var = scalar_var("PYLON_ANGLE", "DEGREE");
    const int speed_var = scalar_var("SPEED", "KNOTS");

    int xyz_dim = 0, phi_dim = 0, theta_dim = 0, freq_dim = 0;
    nc_check(nc_def_dim(file, "XYZ", 3, &xyz_dim), "defining XYZ dimension");
    nc_check(nc_def_dim(file, "PHI", rows.size(), &phi_dim), "defining PHI dimension");
    nc_check(nc_def_dim(file, "THETA", sphere.thetas.size(), &theta_dim),
            "defining THETA dimension");
    nc_check(nc_def_dim(file, "FREQUENCY", bands.size(), &freq_dim),
            "defining FREQUENCY dimension");
    scalar_dim("MASTTILT");

    const int xyz_var = define_var("XYZ", &xyz_dim, "FEET");
    const int phi_var = define_var("PHI", &phi_dim, "DEGREE");
    const int theta_var = define_var("THETA", &theta_dim, "DEGREE");
    const int freq_var = define_var("FREQUENCY", &freq_dim, "HERTZ");

    int amplitude_var = 0;
    const int amplitude_dims[3] = {phi_dim, theta_dim, freq_dim};
    nc_check(nc_def_var(file, "AMPLITUDE", NC_FLOAT, 3, amplitude_dims, &amplitude_var),
            "defining AMPLITUDE");
    nc_check(nc_put_att_text(file, amplitude_var, "unit", 7, "DECIBEL"), "annotating AMPLITUDE");
    const int masttilt_var = define_var("MASTTILT", nullptr, padded("DEGREE"));

    const std::string title = "NICEOPS interpolated sphere";
    nc_check(nc_put_att_text(file, NC_GLOBAL, "title", title.size(), title.c_str()),
            "writing title");
    // The frame AMPLITUDE is in (flight_path_frame_amplitudes), which panam reads
    // back to rotate the sphere to level again.
    const std::string frame = "flight_path";
    nc_check(nc_put_att_text(file, NC_GLOBAL, "sphere_frame", frame.size(), frame.c_str()),
            "writing sphere_frame");
    nc_check(nc_enddef(file), "ending define mode");

    auto put_scalar = [&](int var, double value) {
        const float as_float = static_cast<float>(value);
        nc_check(nc_put_var_float(file, var, &as_float), "writing a scalar");
    };
    // AAM's sphere types (TR Table 4-37): BB + NB + PT = 1.
    put_scalar(bb_var, broadband ? 1.0 : 0.0);
    put_scalar(nb_var, broadband ? 0.0 : 1.0);
    put_scalar(pt_var, 0.0);
    put_scalar(dsr_var, 0.0);
    // The database records no weight breakdown, and the format has no way to
    // say "unknown", so these stay zero rather than inventing a figure.
    put_scalar(empty_var, 0.0);
    put_scalar(fuel_var, 0.0);
    put_scalar(load_var, 0.0);
    put_scalar(radius_var, sphere.radius * m2ft);
    put_scalar(fpa_var, sphere.flight_path_angle);
    put_scalar(pylon_var, 90.0);
    put_scalar(speed_var, sphere.advance_ratio * tip_speed * mps2kt);
    put_scalar(masttilt_var, 0.0);

    const float origin[3] = {0.0F, 0.0F, 0.0F};
    nc_check(nc_put_var_float(file, xyz_var, origin), "writing XYZ");

    auto put_axis = [&](int var, const std::vector<double>& values) {
        std::vector<float> as_float(values.begin(), values.end());
        nc_check(nc_put_var_float(file, var, as_float.data()), "writing an axis");
    };
    std::vector<double> phis;
    for (const auto m : rows)
        phis.push_back(sphere.phis[m]);
    put_axis(phi_var, phis);
    put_axis(theta_var, sphere.thetas);
    put_axis(freq_var, frequencies);

    // The lower rows of the pitched sphere, its kept bands, and an empty band or
    // any level that is not finite (NaN, +-inf) as AAM's missing level, as panam's
    // writer has it.  A sphere already in the flight-path frame is AAM's as it stands.
    auto flight_path = sphere.sphere_frame == SphereFrameKind::flight_path ? sphere.amplitudes
                                                                          : flight_path_frame_amplitudes(sphere);
    const std::size_t n_bands = sphere.frequencies.size();
    // AAM's levels at the sphere radius carry the absorption out to it, and AAM
    // absorbs only beyond.  A lossless sphere (sphere_levels_lossless) has none
    // yet, so it takes alpha(f) R here, in the air the caller gives.
    if (sphere.levels_lossless)
    {
        if (absorption == nullptr || absorption->size() != n_bands)
            input_error("Cannot write ", path, " in AAM format: its levels are lossless (no absorption to the sphere "
                    "radius), and AAM's carry it, so the writer needs the air's absorption at each band.");
        for (std::size_t k = 0; k < flight_path.size(); k++)
        {
            if (flight_path[k] > empty_level_db)
                flight_path[k] -= (*absorption)[k % n_bands] * sphere.radius;
        }
    }
    std::vector<float> amplitude;
    amplitude.reserve(rows.size() * sphere.thetas.size() * bands.size());
    for (const auto m : rows)
    {
        for (std::size_t n = 0; n < sphere.thetas.size(); n++)
        {
            for (const auto k : bands)
            {
                const double level = flight_path[(m * sphere.thetas.size() + n) * n_bands + k];
                amplitude.push_back(!std::isfinite(level) || level <= empty_level_db ? -999.0F
                                                                                     : static_cast<float>(level));
            }
        }
    }
    nc_check(nc_put_var_float(file, amplitude_var, amplitude.data()), "writing AMPLITUDE");

    nc_check(guard.close(), "closing " + path);
    // AAM reads FLIGHT_PATH_ANGLE to the horizontal.  An exported condition is a
    // steady one, where the effective angle is that angle and the sphere's axes are
    // level, so an effective database needs no conversion and the file, no record.
    log("Wrote AAM sphere to ", path, " (", rows.size(), " x ", sphere.thetas.size(),
            " x ", bands.size(), ").",
            sphere.path_angle_reference == PathAngleReference::effective
                    ? " Its database's path angles are effective; in the steady flight it stands for, that is the "
                      "geometric angle AAM reads." : "");
}

void Database::self_test(const std::string& datafile_path)
{
    std::size_t invalid = 0;
    std::size_t valid = 0;
    log("Begin database self test against file: ", datafile_path);
    const int file_ncid = open_database(datafile_path);
    NcGuard guard(file_ncid);

    // Only the format version is re-read: the constructor has already taken
    // everything else off this same file, and re-running its side effects here
    // would corrupt the object under test rather than check it.
    const int self_test_version = get_int_scalar(file_ncid, "database_version", 0);
    // Same flag the constructor reads -- see its comment on
    // shared_grid_and_frequency for when this holds.
    const bool shared_grid_and_frequency =
            get_int_scalar(file_ncid, "shared_grid_and_frequency", 0) != 0;
    std::vector<double> shared_phi_data, shared_theta_data;
    if (shared_grid_and_frequency)
    {
        const auto shared_nchannels = get_dim_length("channels", file_ncid);
        shared_theta_data.resize(shared_nchannels);
        require_array(file_ncid, "theta", shared_nchannels, shared_theta_data);
        shared_phi_data.resize(shared_nchannels);
        require_array(file_ncid, "phi", shared_nchannels, shared_phi_data);
    }

    auto group_ids = get_group_ids(file_ncid);
    // Local operating parameters
    double advance_ratio, flight_path_angle, thrust_coefficient, radius, scale, dimensional_radius;
    // Cycle through sphere groups and verify data
    for (std::size_t i = 0; i < group_ids.size(); i++)
    {
        auto group_id = group_ids[i];
        // Get the sphere parameters
        require_scalar(group_id, "advance_ratio", &advance_ratio);
        require_scalar(group_id, "flight_path_angle", &flight_path_angle);
        require_scalar(group_id, "thrust_coefficient", &thrust_coefficient);
        require_scalar(group_id, "radius", &radius);
        require_scalar(group_id, "rotor_scale", &scale);
        dimensional_radius = radius * scale;
        log("Checking sphere ", group_id, " with \t μ = ", advance_ratio, ",\t γ = ",
                flight_path_angle, ",\t CT = ", thrust_coefficient, ",\t scale = ", scale,
                ",\t radius = ", radius);

        // Get the data for this sphere
        std::vector<double> theta_data, phi_data;
        if (shared_grid_and_frequency)
        {
            theta_data = shared_theta_data;
            phi_data = shared_phi_data;
        }
        else
        {
            auto nchannels = get_dim_length("channels", group_id);
            theta_data.resize(nchannels);
            require_array(group_id, "theta", nchannels, theta_data);

            phi_data.resize(nchannels);
            require_array(group_id, "phi", nchannels, phi_data);
            // Interpret the file exactly as the loader did, or this compares
            // the grid built from repaired labels against queries at the raw
            // ones.
            if (self_test_version < 1)
            {
                repair_legacy_hover_directivity(phi_data);
            }
        }
        const auto nchannels = phi_data.size();

        std::vector<double> dBA_data(nchannels);
        require_array(group_id, "dBA", nchannels, dBA_data);

        std::vector<double> EAA_data(nchannels);
        require_array(group_id, "EAA", nchannels, EAA_data);

        // Every channel of a sphere is queried at that sphere's own operating
        // condition, so the blend is the same for all of them -- resolve it
        // once instead of running a Delaunay locate per channel.
        const auto blend = blend_at(advance_ratio, flight_path_angle, thrust_coefficient);

        // Validate the database against the known data at sphere surface
        for (std::size_t ch = 0; ch < dBA_data.size(); ch++)
        {
            // eval() can only ever read back no_energy_floor_db for a
            // direction the constructor floored, never the original -inf --
            // see its member comment -- so the raw file value gets the same
            // floor applied here before the comparison means anything.
            auto dBA = std::isfinite(dBA_data[ch]) ? dBA_data[ch] : no_energy_floor_db;
            auto level = eval(dimensional_radius, phi_data[ch], theta_data[ch], blend);
            // At a sphere's own condition and a grid node the blend and the
            // bilinear weights are [1, 0, 0, 0], so eval() returns the stored
            // double itself (measured: 0 difference over 22 million samples on every
            // shipped database).  The 1% the D original allowed -- 0.8 dB at 80 dBA
            // -- let a channel filed one grid cell off pass 60-90% of the time, which
            // is the very error this test exists to catch.  The EAA is the other half
            // of the cell and was never looked at: it comes back through eval as the
            // loss over a further 1000 m, less the spreading.
            constexpr double exact = 1e-9;
            const double far = dimensional_radius + 1000.0;
            const double eaa = std::isfinite(EAA_data[ch]) ? EAA_data[ch] : 0.0;
            const double eaa_back = level - eval(far, phi_data[ch], theta_data[ch], blend)
                    - 20.0 * std::log10(far / dimensional_radius);
            if (!approx_equal(dBA, level, exact, exact) || !approx_equal(eaa, eaa_back, exact, exact))
            {
                log("Surface level disagreement of D:", dBA, " versus N:", level, " for φ = ",
                        phi_data[ch], ", θ = ", theta_data[ch], ", μ  = ", advance_ratio, ",γ  =  ",
                        flight_path_angle, ", CT = ", thrust_coefficient);
                invalid++;
            }
            else
            {
                valid++;
            }
        }
    }
    if (!invalid)
    {
        log("Self test passed on all ", valid, " samples.");
    }
    else
    {
        input_error("Self test failed on ", invalid, " of ", valid + invalid, " samples.");
    }
}

} // namespace niceops
