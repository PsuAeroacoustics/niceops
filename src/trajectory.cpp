#include "trajectory.hpp"

#include <algorithm>
#include <cassert>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <map>
#include <sstream>

#include <nlohmann/json.hpp>

#include "smoothing_spline.hpp"
#include "util/constants.hpp"
#include "util/csv.hpp"
#include "util/logger.hpp"
#include "util/paths.hpp"
#include "util/unit_label.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// The vehicle JSONs store every value as a quoted string, and the D original
// read them with `.str` followed by `to!double`.  nlohmann's get<double>()
// throws on a string, so convert explicitly (tolerating a real JSON number).
double json_to_double(const nlohmann::json& value)
{
    if (value.is_string())
        return std::stod(value.get<std::string>());
    return value.get<double>();
}

// Where the labeled WGS84 format's columns sit in a particular file.  That
// format is read by column name rather than by position, so whatever a planner
// already exports can be used without being reordered first, and a file carries
// only the columns it actually has.
// The names a WGS84 track's heading column answers to.
const std::vector<const char*> heading_aliases = {"heading", "hdg", "true heading", "heading true", "heading deg"};

struct GeodeticColumns
{
    std::size_t time = LabeledCsv::npos;
    std::size_t utc = LabeledCsv::npos;
    std::size_t latitude = LabeledCsv::npos;
    std::size_t longitude = LabeledCsv::npos;
    std::size_t altitude = LabeledCsv::npos;
    std::size_t east_speed = LabeledCsv::npos;
    std::size_t north_speed = LabeledCsv::npos;
    std::size_t up_speed = LabeledCsv::npos;
    // Optional: the nose's compass heading, degrees from true north.
    std::size_t heading = LabeledCsv::npos;

    // A file is a WGS84 track when it says where the aircraft is.  Time can
    // come from either of two columns and velocity is optional, so neither of
    // those decides it.
    bool positioned() const
    {
        return latitude != LabeledCsv::npos && longitude != LabeledCsv::npos
                && altitude != LabeledCsv::npos;
    }

    // Velocity is taken from the file only when all three components are there;
    // two of them plus a differentiated third would mix two different estimates
    // of the same vector.
    bool velocity_given() const
    {
        return east_speed != LabeledCsv::npos && north_speed != LabeledCsv::npos
                && up_speed != LabeledCsv::npos;
    }

    // The widest index this file will be read at, so a short row is caught
    // where it can be named rather than as an out-of-range read.
    std::size_t width() const
    {
        std::size_t widest = 0;
        for (std::size_t index : {time, utc, latitude, longitude, altitude, east_speed,
                     north_speed, up_speed, heading})
        {
            if (index != LabeledCsv::npos)
                widest = std::max(widest, index + 1);
        }
        return widest;
    }
};

// A header that declares a unit -- "Alt (ft)", "Climb Rate [fpm]", "Time (ms)" --
// is checked against what this run reads that column in.  LabeledCsv::normalize
// drops the parenthesized part so the name matches whatever unit it carries,
// which left the declaration unchecked: a foot value read as meters put the
// aircraft 3.28 times too high, and a climb rate in feet per minute was read as
// feet per second, 60 times too large, with exit status 0.  Only tokens that are
// recognized and conflict are refused; an unfamiliar one ("deg", "msl") passes.
// The unit may stand anywhere in the label: "(MSL ft)" passed while only its first
// word was read.
void check_declared_units(const std::string& filename, const LabeledCsv& csv,
        const GeodeticColumns& columns, LengthUnit unit)
{
    const auto in = [](const std::string& token, std::initializer_list<const char*> list) {
        for (const char* candidate : list)
            if (token == candidate)
                return true;
        return false;
    };
    const auto check = [&](std::size_t index, const char* what, const std::string& declared,
                               const std::string& expected) {
        if (declared.empty())
            return;
        input_error("Column \"", csv.header[index], "\" of ", filename, " declares its ", what,
                " in ", declared, ", but this run reads it in ", expected,
                ". Nothing is converted: give the column in ", expected,
                ", or change --units for the lengths.");
    };
    const auto time_conflict = [&](std::size_t index) -> std::string {
        for (const auto& word : label_words(csv.unit_label(index)))
            if (in(word, {"ms", "msec", "millisecond", "milliseconds", "us", "min", "mins", "minute", "minutes", "h",
                        "hr", "hrs", "hour", "hours"}))
                return word;
        return "";
    };
    const auto speed_conflict = [&](std::size_t index) -> std::string {
        const std::string label = csv.unit_label(index);
        const auto speed = speed_unit_mps(label);
        return speed && *speed != unit.to_meters ? label : "";
    };
    const std::string speed_unit = std::string(unit.name) + "/s";
    if (columns.altitude != LabeledCsv::npos)
        check(columns.altitude, "altitude",
                conflicting_length(csv.unit_label(columns.altitude), unit).value_or(""), unit.name);
    for (std::size_t index : {columns.time, columns.utc})
        if (index != LabeledCsv::npos)
            check(index, "time", time_conflict(index), "seconds");
    for (std::size_t index : {columns.east_speed, columns.north_speed, columns.up_speed})
        if (index != LabeledCsv::npos)
            check(index, "velocity", speed_conflict(index), speed_unit);
    // The heading is held to more than a deny-list: a magnetic heading is
    // degrees too, and read as true it turns the nose by the declination (about
    // 12 degrees at the 2017 site, worth up to 2 dB) with nothing said.  So any
    // unit but degrees is refused, a header naming a magnetic reference is
    // refused, and so is a file offering two heading columns.
    //
    // A heading whose reference or unit is spelled into the name itself
    // ("magnetic heading", "heading_rad") matches no alias, and would be
    // passed over for the velocity's nose without a word; so every column
    // naming a heading is looked at, not only the one that matched.
    for (std::size_t i = 0; i < csv.header.size(); i++)
    {
        const std::string name = LabeledCsv::normalize(csv.header[i]);
        if (name.find("heading") == std::string::npos && name.find("hdg") == std::string::npos)
            continue;
        if (name.find("mag") != std::string::npos)
            input_error("Column \"", csv.header[i], "\" of ", filename, " is a magnetic heading, "
                    "and the heading is read in degrees from true north. Add the site's declination "
                    "and name the column heading.");
        // The unit as a word of the header: "heading_rad", "hdg turns".
        std::string word;
        for (const char c : csv.header[i] + " ")
        {
            if (std::isalnum(static_cast<unsigned char>(c)))
            {
                word.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
                continue;
            }
            if (in(word, {"rad", "rads", "radian", "radians", "turn", "turns", "grad", "grads", "gon", "mil", "mils"}))
                input_error("Column \"", csv.header[i], "\" of ", filename, " declares its heading in ", word,
                        ", but the heading is read in degrees from true north. Nothing is converted.");
            word.clear();
        }
    }
    if (columns.heading != LabeledCsv::npos)
    {
        std::string raw = csv.header[columns.heading];
        std::transform(raw.begin(), raw.end(), raw.begin(),
                [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (raw.find("mag") != std::string::npos)
            input_error("Column \"", csv.header[columns.heading], "\" of ", filename, " is a magnetic heading, "
                    "and the heading is read in degrees from true north. Add the site's declination "
                    "and name the column heading.");
        const std::string token = csv.unit_token(columns.heading);
        if (!token.empty() && !in(token, {"deg", "degs", "degree", "degrees", "degt", "true", "t"}))
            input_error("Column \"", csv.header[columns.heading], "\" of ", filename, " declares its heading in ",
                    token, ", but the heading is read in degrees from true north. Nothing is converted.");
        std::vector<std::string> candidates;
        for (std::size_t i = 0; i < csv.header.size(); i++)
            if (csv.column_matches(i, heading_aliases))
                candidates.push_back(csv.header[i]);
        if (candidates.size() > 1)
            input_error(filename, " has ", candidates.size(), " heading columns (\"", candidates[0], "\" and \"",
                    candidates[1], "\"): keep the one in degrees from true north.");
    }
}

GeodeticColumns find_geodetic_columns(const LabeledCsv& csv, LengthUnit unit)
{
    // Aliases are matched after LabeledCsv::normalize, which lower-cases,
    // drops a parenthesized unit and removes punctuation -- so "Alt (ft)",
    // "alt_ft" and "ALT" are all the one name, and a spelling here needs no
    // punctuation variants of its own.
    GeodeticColumns columns;
    columns.time = csv.column({"t", "time", "elapsed", "elapsed time", "seconds", "sec"});
    columns.utc = csv.column({"utcsec", "utc", "utc seconds", "utc time"});
    columns.latitude = csv.column({"lat", "latitude", "lat deg", "latitude deg"});
    columns.longitude = csv.column({"lon", "long", "longitude", "lon deg", "longitude deg"});
    // Only the spellings that agree with the unit actually being read.  A file
    // that says "alt_ft" while --units says meters is not matched, and failing
    // to parse is the right answer: matching it would read one unit as the
    // other and quietly fly the aircraft three times too high or too low.  The
    // bare spellings carry no claim and are always accepted.
    columns.altitude = csv.column({"alt", "altitude", "alt msl", "altitude msl", "height"});
    if (columns.altitude == LabeledCsv::npos)
    {
        columns.altitude = unit.to_meters == 1.0
                ? csv.column({"alt m", "altitude m", "alt msl m"})
                : csv.column({"alt ft", "altitude ft", "alt msl ft"});
    }
    columns.east_speed = csv.column({"ve", "v east", "veast", "east velocity"});
    columns.north_speed = csv.column({"vn", "v north", "vnorth", "north velocity"});
    columns.up_speed = csv.column({"vu", "vup", "v up", "up velocity", "climb rate", "climb"});
    columns.heading = csv.column(heading_aliases);
    return columns;
}

// Fit one coordinate against time.  within_tolerance bounds the *summed*
// squared residual, so an RMS bound in meters is scaled by the sample count to
// mean the same thing whatever the sample rate; zero interpolates, which is
// what a list of waypoints wants.
//
// A dense track (under half a second between samples, the ones that carry an
// aircraft's own motion) gets its ends freed from the natural condition: see
// SmoothingSpline::within_tolerance_extended.  Natural ends pin the acceleration
// at both ends of the track to zero and bias it for several seconds inward, which
// on an approach that ends in a stop is the part nearest the observers who hear it
// loudest.  Sparse waypoints are a statement of intent and are left as they were,
// and so is an exact interpolation (a zero budget has no bias to remove).
constexpr double end_window_seconds = 3.0;
constexpr double end_extension_seconds = 10.0;
constexpr double dense_track_spacing = 0.5; // seconds

SmoothingSpline fit_path(const std::vector<double>& t, const std::vector<double>& f, double rms_meters)
{
    const double spacing = (t.back() - t.front()) / static_cast<double>(t.size() - 1);
    if (rms_meters > 0.0 && t.size() >= 3 && spacing <= dense_track_spacing)
    {
        return SmoothingSpline::within_tolerance_extended(
                t, f, rms_meters, end_window_seconds, end_extension_seconds);
    }
    return SmoothingSpline::within_tolerance(
            t, f, rms_meters * rms_meters * static_cast<double>(t.size()));
}

// The unit left normal (-vy, vx)/|v| of each sample's horizontal velocity, for
// a lateral offset of d meters (+ left).  Below heading_nose_speed a velocity's
// direction is drift, so a sample that slow takes the normal of the nearest
// faster one (the earlier on a tie); a track that is never faster has no
// direction of travel and is refused.  The offset path's speed is (1 - d kappa)
// times the original's, kappa (given per sample, from a fitted path) the signed
// horizontal curvature (vx ay - vy ax)/|v|^3 (+ turning left), so an offset at or past 90% of the turn radius on
// the inside, 1 - d kappa <= 0.1, folds the path or nearly so, and is refused
// naming the time. Held samples are not tested for curvature: it is noise.
// A slow interval bounded by different travel directions is refused: switching
// held normals would jump sideways, and interpolating would invent a maneuver.
std::vector<std::array<double, 2>> lateral_normals(const std::vector<double>& t, const std::vector<double>& vx,
        const std::vector<double>& vy, const std::vector<double>& kappa, double d, LengthUnit unit,
        const std::string& filename)
{
    const std::size_t n = t.size();
    std::vector<std::array<double, 2>> normals(n);
    std::vector<char> valid(n, 0);
    bool any = false;
    for (std::size_t i = 0; i < n; i++)
    {
        const double speed = std::hypot(vx[i], vy[i]);
        if (!(speed >= heading_nose_speed))
            continue;
        valid[i] = 1;
        any = true;
        normals[i] = {-vy[i] / speed, vx[i] / speed};
        if (1.0 - d * kappa[i] <= 0.1)
        {
            input_error("Trajectory ", filename, ": a lateral offset of ", d / unit.to_meters, " ", unit.name,
                    " folds the path at t = ", t[i], " s, where it turns ", kappa[i] > 0.0 ? "left" : "right",
                    " on a radius of ", 1.0 / std::fabs(kappa[i]) / unit.to_meters, " ", unit.name,
                    ". An offset toward the inside of a turn must stay under 90% of its radius.");
        }
    }
    if (!any)
    {
        input_error("Trajectory ", filename, " never moves faster than 3 kt over the ground, so it has no "
                "direction of travel to offset it across. Move a hover's position instead.");
    }
    // Hold each slow sample's normal from the nearest valid one.
    std::vector<std::size_t> before(n, n), after(n, n);
    for (std::size_t i = 0, last = n; i < n; i++)
    {
        if (valid[i])
            last = i;
        before[i] = last;
    }
    for (std::size_t i = n, next = n; i-- > 0;)
    {
        if (valid[i])
            next = i;
        after[i] = next;
    }
    for (std::size_t i = 0; i < n; i++)
    {
        if (valid[i])
            continue;
        const std::size_t b = before[i], a = after[i];
        // Only roundoff-sized differences count as the same direction. This
        // dimensionless tolerance is about one microradian; compare vectors
        // directly to avoid losing precision in acos near parallel headings.
        constexpr double normal_tolerance = 1e-6;
        if (b != n && a != n
                && std::hypot(normals[b][0] - normals[a][0], normals[b][1] - normals[a][1]) > normal_tolerance)
        {
            input_error("Trajectory ", filename, ": a lateral offset of ", d / unit.to_meters, " ", unit.name,
                    " would jump across a slow interval between t = ", t[b], " and ", t[a],
                    " s: the direction of travel changes while below 3 kt. Give the displaced path explicitly "
                    "or use an offset of zero.");
        }
        const std::size_t source = a == n || (b != n && t[i] - t[b] <= t[a] - t[i]) ? b : a;
        normals[i] = normals[source];
    }
    return normals;
}

// The smoothing of the fit an AC track's fold test takes its curvature from:
// the --path_smoothing default, which that option does not otherwise reach.
constexpr double ac_fold_smoothing = 10.0 * ft2m;

// A fitted path's direction is least sure at its ends, and a subtrack is displaced
// along it: where the track begins or ends in a turn that moved levels near the end
// by up to 0.9 dB, and 1.2 dB unsmoothed.
void warn_of_a_turning_end(const std::vector<double>& t, const std::vector<std::array<double, 2>>& normals,
        const std::string& filename)
{
    constexpr double window = 5.0; // s
    const double turning = std::cos(5.0 * pi / 180.0);
    const auto turns = [&](std::size_t end, std::size_t within) {
        return normals[end][0] * normals[within][0] + normals[end][1] * normals[within][1] < turning;
    };
    const auto from_front = static_cast<std::size_t>(std::upper_bound(t.begin(), t.end(), t.front() + window) - t.begin());
    const auto from_back = static_cast<std::size_t>(std::lower_bound(t.begin(), t.end(), t.back() - window) - t.begin());
    const bool front = turns(0, from_front - 1), back = turns(t.size() - 1, from_back);
    if (front || back)
    {
        warn("Trajectory ", filename, front && back ? ": begins and ends" : front ? ": begins" : ": ends",
                " in a turn, where the direction its lateral offset is taken from is the least certain: levels "
                "near there can be 1 dB off. Let the track run a few seconds past the turn, or give velocity columns.");
    }
}

// Displace a geodetic track's raw samples d meters along the left normal of a
// preliminary fit at the same smoothing, oriented by the file's own velocity
// columns when it has them (vx, vy non-empty), so the path fitted afterward is
// the subtrack itself and its velocity and load factor are the subtrack's.
void offset_raw_samples(const std::vector<double>& time, std::vector<double>& x, std::vector<double>& y,
        const std::vector<double>& vx, const std::vector<double>& vy, double d, double smoothing, LengthUnit unit,
        const std::string& filename)
{
    const auto fit_x = fit_path(time, x, smoothing);
    const auto fit_y = fit_path(time, y, smoothing);
    const std::size_t n = time.size();
    std::vector<double> ux(n), uy(n), kappa(n);
    for (std::size_t i = 0; i < n; i++)
    {
        const double fitted_vx = fit_x.derivative(time[i], 1);
        const double fitted_vy = fit_y.derivative(time[i], 1);
        ux[i] = vx.empty() ? fitted_vx : vx[i];
        uy[i] = vy.empty() ? fitted_vy : vy[i];
        // Recorded velocities orient the offset only. Curvature must use
        // derivatives of one path: mixing recorded speed with fitted
        // acceleration would change the fold radius when only speed changes.
        const double speed = std::hypot(fitted_vx, fitted_vy);
        kappa[i] = speed > 0.0
                ? (fitted_vx * fit_y.derivative(time[i], 2) - fitted_vy * fit_x.derivative(time[i], 2))
                        / (speed * speed * speed)
                : 0.0;
    }
    const auto normals = lateral_normals(time, ux, uy, kappa, d, unit, filename);
    if (vx.empty() && d != 0.0)
        warn_of_a_turning_end(time, normals, filename);
    for (std::size_t i = 0; i < n; i++)
    {
        x[i] += d * normals[i][0];
        y[i] += d * normals[i][1];
    }
}

// "a" or "a, b" ...: headers quoted for a message.
std::string quoted(const std::vector<std::string>& names)
{
    std::string out;
    for (const auto& name : names)
        out += (out.empty() ? "\"" : ", \"") + name + "\"";
    return out;
}

// Say so when a file has columns that look like a velocity but the three that are
// read (vE, vN and vUp) are not all there.  The velocity from the positions is
// sound, but it is not the one the file gives.
void warn_of_unread_velocity(const std::string& filename, const LabeledCsv& csv, LengthUnit unit)
{
    static const std::vector<const char*> velocity_names = {"ve", "vn", "vu", "vd", "v east", "v north", "v up",
            "v down", "east velocity", "north velocity", "up velocity", "down velocity", "climb rate", "climb"};
    // With a unit spelled into the name ("vE_kt"), which no alias carries.
    static const std::vector<const char*> units = {"", "kt", "kts", "knots", "fps", "fts", "ftps", "fpm", "mps", "ms"};
    std::vector<std::string> unread;
    for (std::size_t i = 0; i < csv.header.size(); i++)
    {
        const std::string field = LabeledCsv::normalize(csv.header[i]);
        const bool velocity = std::any_of(velocity_names.begin(), velocity_names.end(), [&](const char* name) {
            return std::any_of(units.begin(), units.end(),
                    [&](const char* u) { return field == LabeledCsv::normalize(std::string(name) + u); });
        });
        if (velocity)
            unread.push_back(csv.header[i]);
    }
    if (!unread.empty())
        warn("Trajectory ", filename, ": ", quoted(unread), unread.size() == 1 ? " looks" : " look", " like velocity but "
                "will not be read; the velocity comes from the positions. To give it, name all three columns vE, vN and "
                "vUp, in ", unit.name, "/s.");
}

// The unit a column's values appear to be in, given the factor that turns them
// into m/s: ", as values in kt would", or nothing when no unit fits to 3 percent.
std::string apparent_speed_unit(double to_mps, LengthUnit read_in)
{
    static const struct
    {
        double mps;
        const char* name;
    } units[] = {{1.0, "m/s"}, {ft2m, "ft/s"}, {knot, "kt"}, {1000.0 / 3600.0, "km/h"},
            {5280.0 * ft2m / 3600.0, "mph"}, {ft2m / 60.0, "ft/min"}, {1.0 / 60.0, "m/min"}};
    for (const auto& u : units)
        if (u.mps != read_in.to_meters && std::fabs(to_mps / u.mps - 1.0) < 0.03)
            return std::string(", as values in ") + u.name + " would";
    return "";
}

// A speed as messages give it.
std::string speed_text(double mps, LengthUnit unit)
{
    std::ostringstream out;
    out << std::setprecision(3) << mps / unit.to_meters << " " << unit.name << "/s";
    return out.str();
}

// How a track's velocity columns compare with its positions: the columns' mean over
// five seconds (over one interval, if longer) against the displacement in them, which
// is exact in a turn too and leaves little of what the positions are rounded to.  m/s;
// sums over the n windows.
struct VelocityAgreement
{
    double miss = 0.0, miss_up = 0.0;             // squared difference, horizontal and vertical
    double moved = 0.0, given = 0.0;              // horizontal squared speed of the positions, of the columns
    double dot = 0.0, cross = 0.0;                // of the columns' velocity and the positions'
    double up_moved = 0.0, up_given = 0.0, up_dot = 0.0;
    std::vector<double> relative;                 // difference over speed, of windows that move
    std::size_t n = 0;

    double rms(double sum) const
    {
        return std::sqrt(sum / static_cast<double>(n));
    }
};

VelocityAgreement velocity_agreement(const std::vector<double>& t,
        const std::array<const std::vector<double>*, 3>& position,
        const std::array<const std::vector<double>*, 3>& velocity)
{
    constexpr double window = 5.0; // s
    constexpr double moving = 5.0; // m/s
    const std::size_t rows = t.size();
    std::array<std::vector<double>, 3> integral;
    for (std::size_t c = 0; c < 3; c++)
    {
        const auto& v = *velocity[c];
        integral[c].assign(rows, 0.0);
        for (std::size_t k = 1; k < rows; k++)
            integral[c][k] = integral[c][k - 1] + 0.5 * (t[k] - t[k - 1]) * (v[k - 1] + v[k]);
    }
    VelocityAgreement a;
    for (std::size_t i = 0, j = 1; i + 1 < rows; i++)
    {
        // Less round-off in the times.
        j = std::max(j, i + 1);
        while (j < rows && t[j] - t[i] < window - 1e-9)
            j++;
        if (j >= rows)
        {
            if (a.n > 0)
                break;
            j = rows - 1; // a track shorter than the window
        }
        const double dt = t[j] - t[i];
        double given[3], moved[3];
        for (std::size_t c = 0; c < 3; c++)
        {
            given[c] = (integral[c][j] - integral[c][i]) / dt;
            moved[c] = ((*position[c])[j] - (*position[c])[i]) / dt;
        }
        const double off = std::hypot(given[0] - moved[0], given[1] - moved[1]);
        const double speed = std::hypot(moved[0], moved[1]);
        a.miss += off * off;
        a.moved += speed * speed;
        a.given += given[0] * given[0] + given[1] * given[1];
        a.dot += given[0] * moved[0] + given[1] * moved[1];
        a.cross += moved[0] * given[1] - moved[1] * given[0];
        a.miss_up += (given[2] - moved[2]) * (given[2] - moved[2]);
        a.up_moved += moved[2] * moved[2];
        a.up_given += given[2] * given[2];
        a.up_dot += given[2] * moved[2];
        if (speed > moving)
            a.relative.push_back(off / speed);
        a.n++;
    }
    return a;
}

// What a sound track's velocity may differ from its positions, rms, of the speed.
constexpr double suspect_velocity = 0.2;

// Hold a file's velocity columns to its positions.  Nothing else can tell values
// in the wrong unit, swapped axes or a vUp that is positive down, each worth 1 to
// 14 dB in the footprint, from good ones.
//
// On 378 flight tracks the horizontal rms difference was at most 1 percent of the
// speed for sound columns, 10 with the positions noisy by 1 m, 20 with points 10 s
// apart, and at least 24 for a wrong unit, swapped axes or a 14 degree rotation;
// hence 20 percent.  A hover's wander is as large as its speed, hence no less than
// 3 m/s.  What could still be poor data (sparse points in a turn, a jump in the
// positions) is warned about; what cannot be is refused.
void check_velocity_columns(const std::string& filename, const std::vector<double>& t,
        const std::array<const std::vector<double>*, 3>& position,
        const std::array<const std::vector<double>*, 3>& velocity, LengthUnit unit)
{
    constexpr double floor = 3.0;           // m/s
    constexpr double wrong = 0.3;           // of the speed, at the median moving window
    constexpr double vertical_wrong = 10.0; // m/s
    constexpr double sparse = 2.0;          // s between points: a turn hides in more
    double longest = 0.0;
    for (std::size_t k = 1; k < t.size(); k++)
        longest = std::max(longest, t[k] - t[k - 1]);
    auto a = velocity_agreement(t, position, velocity);
    const auto rms = [&a](double sum) { return a.rms(sum); };
    const auto report = [&](bool certain, const std::string& problem) {
        const std::string text = "Trajectory " + filename + ": " + problem + " Give the columns in "
                + unit.name + "/s, vUp positive up, or leave them out and the velocity comes from the positions.";
        if (certain && longest <= sparse)
            input_error(text);
        warn(text);
    };
    const auto shown = [&](double mps) { return speed_text(mps, unit); };

    if (rms(a.miss) > std::max(suspect_velocity * rms(a.moved), floor))
    {
        double median = 0.0;
        if (!a.relative.empty())
        {
            const auto middle = a.relative.begin() + static_cast<std::ptrdiff_t>(a.relative.size() / 2);
            std::nth_element(a.relative.begin(), middle, a.relative.end());
            median = *middle;
        }
        report(median > wrong, "its vE and vN columns do not match its positions: they differ by "
                + shown(rms(a.miss)) + " rms, where the positions move at " + shown(rms(a.moved))
                + (a.given > 0.0 ? apparent_speed_unit(a.dot / a.given * unit.to_meters, unit) : std::string()) + ".");
    }
    // The test the AC reader decides vz's sign by.  Here the header says up, so a
    // reversed column is refused rather than turned over.
    constexpr double some = 0.3, plenty = 0.5; // m/s rms: a hover bobs at less
    if (rms(a.up_given) > some && rms(a.up_moved) > some && a.up_dot < -0.5 * std::sqrt(a.up_given * a.up_moved))
    {
        report(rms(a.up_given) > plenty && rms(a.up_moved) > plenty,
                "its vUp column runs opposite to its altitude, as a velocity that is positive down would.");
    }
    else if (rms(a.miss_up) > floor)
    {
        report(rms(a.miss_up) > vertical_wrong && a.up_given > 100.0 * a.up_moved,
                "its vUp column does not match its altitude: they differ by " + shown(rms(a.miss_up))
                        + " rms, where the altitude changes at " + shown(rms(a.up_moved))
                        + (a.up_given > 0.0 ? apparent_speed_unit(a.up_dot / a.up_given * unit.to_meters, unit)
                                            : std::string())
                        + ".");
    }
}

// The same for an AC track's vx and vy, which cannot be left out, so it only warns.
// These are 50 Hz records: on some 2,400 flown tracks, sound columns came within
// 1.3 m/s rms of the positions, and what was farther off was turned by 48 degrees.
// Below the speed the nose starts to follow the velocity at, it hardly matters.
void warn_of_velocity_off_the_track(const std::string& filename, const std::vector<State>& states, LengthUnit unit)
{
    if (states.size() < 2)
        return;
    std::vector<double> t;
    std::array<std::vector<double>, 3> position, velocity;
    t.reserve(states.size());
    for (const auto& s : states)
    {
        t.push_back(s.t);
        const double at[] = {s.x, s.y, s.z}, v[] = {s.vx, s.vy, s.vz};
        for (std::size_t c = 0; c < 3; c++)
        {
            position[c].push_back(at[c]);
            velocity[c].push_back(v[c]);
        }
    }
    const auto a = velocity_agreement(t, {&position[0], &position[1], &position[2]},
            {&velocity[0], &velocity[1], &velocity[2]});
    const double miss = a.rms(a.miss), moved = a.rms(a.moved);
    if (!(miss > std::max(suspect_velocity * moved, heading_nose_speed)))
        return;
    const double turn = std::atan2(a.cross, a.dot) * 180.0 / pi;
    const std::string how = std::fabs(turn) > 5.0
            ? ", and point " + std::to_string(std::lround(std::fabs(turn))) + " degrees to the "
                    + (turn > 0.0 ? "left" : "right") + " of the motion"
            : a.given > 0.0 ? apparent_speed_unit(a.dot / a.given * unit.to_meters, unit) : std::string();
    warn("Trajectory ", filename, ": its vx and vy do not match its x and y: they differ by ", speed_text(miss, unit),
            " rms, where the positions move at ", speed_text(moved, unit), how, ". The flight condition and the "
            "direction of the sphere's nose come from vx and vy: check the file's frame and units.");
}

// Warn where a velocity column is rounded so coarsely for its sample rate that
// its steps are accelerations of their own: the velocities are interpolated
// exactly and differentiated for the load factor, so a 50 Hz log rounded to 1 kt
// steps by 2.6 g and moves the footprint 0.4 to 1 dB.  A step is a change with
// none on either side of it, which a smooth column does not have.
void warn_of_rounded_velocity(const std::string& filename, const LabeledCsv& csv, const GeodeticColumns& columns,
        const std::vector<double>& t, LengthUnit unit)
{
    constexpr double tolerable = 0.2; // g
    constexpr std::size_t enough = 10;
    for (const std::size_t column : {columns.east_speed, columns.north_speed, columns.up_speed})
    {
        std::vector<double> change(t.size() - 1);
        for (std::size_t i = 0; i < change.size(); i++)
            change[i] = csv.rows[i + 1][column] - csv.rows[i][column];
        double smallest = std::numeric_limits<double>::infinity(), rate = 0.0;
        std::size_t steps = 0;
        for (std::size_t i = 0; i < change.size(); i++)
        {
            if (change[i] == 0.0)
                continue;
            const double dt = t[i + 1] - t[i];
            if (std::fabs(change[i]) / dt < smallest)
            {
                smallest = std::fabs(change[i]) / dt;
                rate = 1.0 / dt;
            }
            if ((i == 0 || change[i - 1] == 0.0) && (i + 1 == change.size() || change[i + 1] == 0.0))
                steps++;
        }
        const double acceleration = smallest * unit.to_meters * mps2g;
        if (steps >= enough && acceleration > tolerable)
        {
            warn("Trajectory ", filename, ": column \"", csv.header[column], "\" moves in steps of ", smallest / rate, " ",
                    unit.name, "/s at ", rate, " Hz, each an acceleration of ", acceleration, " g, and the load factor is its "
                    "derivative. Leave the velocity columns out, and the velocity comes from the positions, or give them "
                    "unrounded.");
            return;
        }
    }
}

// Read a labeled WGS84 trajectory into local Cartesian states.  The file gives
// position against time; the velocity and the load factor that sets CT come
// from differentiating the fitted path, unless the file carries velocity
// columns of its own.
void read_geodetic_states(const std::string& filename, const LabeledCsv& csv,
        const GeodeticColumns& columns, const dimensional_data& vehicle,
        const GeodeticInput& input, LengthUnit unit, std::optional<LocalFrame>& frame,
        std::vector<State>& states)
{
    const std::size_t rows = csv.rows.size();
    if (rows < 3)
    {
        input_error("Geodetic trajectory ", filename, " holds ", rows,
                " rows; three is the fewest a path and its curvature can be fitted to.");
    }
    if (!(input.resample_dt > 0.0))
        input_error("Resampling step must be positive, got ", input.resample_dt, " s.");

    const bool have_utc = columns.utc != LabeledCsv::npos;
    const bool from_utc = columns.time == LabeledCsv::npos;
    if (from_utc && !have_utc)
    {
        input_error("Geodetic trajectory ", filename, " names no time column. Add \"time\" "
                "(seconds from the start of the track) or \"utcsec\" (seconds since UTC "
                "midnight).");
    }
    check_declared_units(filename, csv, columns, unit);
    const std::size_t time_column = from_utc ? columns.utc : columns.time;
    const std::size_t needed = columns.width();
    const bool velocity_given = columns.velocity_given();

    std::vector<double> time;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    std::vector<double> vx;
    std::vector<double> vy;
    std::vector<double> vz;
    std::vector<double> heading;
    time.reserve(rows);
    x.reserve(rows);
    y.reserve(rows);
    z.reserve(rows);

    double first_time = 0.0;
    for (std::size_t row = 0; row < rows; row++)
    {
        const auto& data = csv.rows[row];
        if (data.size() < needed)
        {
            input_error("Data row ", row + 1, " of ", filename, " has ", data.size(),
                    " fields, too few for the columns its header names.");
        }
        const double latitude = data[columns.latitude];
        const double longitude = data[columns.longitude];
        if (!(std::fabs(latitude) <= 90.0) || !(std::fabs(longitude) <= 180.0))
        {
            input_error("Data row ", row + 1, " of ", filename,
                    " is not a WGS84 position: latitude ", latitude, ", longitude ", longitude,
                    ". Latitude and longitude are read in degrees.");
        }
        if (!frame)
        {
            // Nothing settled the frame for us, so this lone trajectory centers
            // one on its own first position, x east and y north.  A run with
            // several trajectories settles it up front instead -- they share
            // the observers, so they have to share the frame.
            frame = LocalFrame(Geodetic {latitude, longitude, 0.0});
            info("Projecting ", filename, " about its first position, ", latitude, ", ",
                    longitude, ", with x east and y north.");
        }

        // lat and lon were range-checked above, which a NaN fails; the rest of
        // what is read is not, and one NaN then ran through the spline fit into
        // every footprint cell.
        for (std::size_t index : {time_column, columns.altitude, columns.east_speed,
                     columns.north_speed, columns.up_speed, columns.heading})
        {
            if (index != LabeledCsv::npos && !std::isfinite(data[index]))
            {
                input_error("Data row ", row + 1, " of ", filename, " holds a value that is not a "
                        "number (", csv.header[index], ").");
            }
        }

        const double raw_time = data[time_column];
        if (row == 0)
            first_time = raw_time;
        time.push_back(from_utc ? raw_time - first_time : raw_time);

        // Altitude is above mean sea level while z is height above the plane
        // the observers stand on, so the ground's elevation comes off first.
        const double height
                = data[columns.altitude] * unit.to_meters - input.ground_elevation;
        const Vec3 local = frame->to_local(Geodetic {latitude, longitude, height});
        x.push_back(local(0));
        y.push_back(local(1));
        z.push_back(local(2));

        if (columns.heading != LabeledCsv::npos)
        {
            // Unwrapped as it is read, so that interpolating between two rows
            // either side of north turns through north rather than the long
            // way round through south.
            double h = data[columns.heading];
            if (!heading.empty())
                h = heading.back() + std::remainder(h - heading.back(), 360.0);
            heading.push_back(h);
        }
        if (velocity_given)
        {
            // East/north/up in ft/s, turned onto the frame's axes.  A velocity
            // is a direction, so only the rotation applies to it.
            const Vec3 enu(data[columns.east_speed] * unit.to_meters,
                    data[columns.north_speed] * unit.to_meters,
                    data[columns.up_speed] * unit.to_meters);
            const Vec3 velocity = frame->from_east_north_up(enu);
            vx.push_back(velocity(0));
            vy.push_back(velocity(1));
            vz.push_back(velocity(2));
        }
    }

    for (std::size_t row = 1; row < rows; row++)
    {
        if (!(time[row] > time[row - 1]))
        {
            input_error("Time does not increase between data rows ", row, " and ", row + 1,
                    " of ", filename, ": ", time[row - 1], " then ", time[row], ".");
        }
    }

    if (velocity_given)
    {
        check_velocity_columns(filename, time, {&x, &y, &z}, {&vx, &vy, &vz}, unit);
        if (input.lateral_offset == 0.0)
            warn_of_rounded_velocity(filename, csv, columns, time, unit);
    }
    else
    {
        warn_of_unread_velocity(filename, csv, unit);
    }

    // A lateral subtrack is displaced here, on the raw samples, so that the fit
    // below smooths the subtrack and differentiates it: an offset applied to
    // the fitted states would keep the centerline's speed and load factor.
    // Given velocity columns are the centerline's, so they orient the shift
    // and are then dropped for the displaced path's own derivatives.
    const bool use_given_velocity = velocity_given && input.lateral_offset == 0.0;
    if (input.lateral_offset != 0.0)
    {
        offset_raw_samples(time, x, y, vx, vy, input.lateral_offset, input.path_smoothing, unit, filename);
        info("Offsetting ", filename, " by ", input.lateral_offset / unit.to_meters, " ", unit.name,
                " to the left of travel, before it is fitted.");
        if (velocity_given)
        {
            log("Geodetic trajectory ", filename, ": its velocity columns are the centerline's, so with a "
                    "lateral offset the velocity and load factor come from the displaced path instead.");
        }
    }

    const double span = time.back() - time.front();
    const double mean_step = span / static_cast<double>(rows - 1);
    double worst = 0.0;
    for (std::size_t row = 1; row < rows; row++)
        worst = std::max(worst, std::fabs((time[row] - time[row - 1]) - mean_step));
    const bool uniform = worst <= 1e-6 * mean_step;

    // Never coarsen.  The sound exposure integral is a Riemann sum over
    // whatever step the states end up with, so throwing away samples a file
    // already has would cost accuracy for nothing.
    const double step = std::min(input.resample_dt, mean_step);
    std::vector<double> sample_times;
    if (uniform && mean_step <= input.resample_dt * (1.0 + 1e-9))
    {
        sample_times = time;
    }
    else
    {
        // Counted by index rather than accumulated, so the spacing cannot
        // drift over a long track.
        const auto count = static_cast<std::size_t>(std::floor(span / step)) + 1;
        sample_times.resize(count);
        for (std::size_t i = 0; i < count; i++)
            sample_times[i] = time.front() + step * static_cast<double>(i);
        info("Resampling ", filename, " from ", rows, " ",
                uniform ? "evenly" : "unevenly", " spaced samples onto a ", step,
                " s grid of ", count, " states.");
    }

    if (!use_given_velocity && input.path_smoothing <= 0.0 && mean_step < 0.5)
    {
        // Differentiating an interpolant twice amplifies whatever resolution the
        // coordinates were written at by 1/step^2, and the load factor is that
        // second derivative.  The shipped tracks quantize latitude at 1e-8
        // degrees, about a millimeter, which at their 0.02 s spacing moves the
        // footprint by 11.6 dB at the median against the same flight's measured
        // accelerations.  The 10 ft default takes that to 0.085 dB; asking for
        // zero is asking for the 11.6.
        log("Geodetic trajectory ", filename, " is sampled every ", mean_step,
                " s and --path_smoothing 0 was given, so it is flown through exactly. The "
                "load factor is then the curvature of a path through every given point, "
                "coordinate rounding included, which on a track this dense is mostly noise: "
                "expect the footprint to be badly wrong. Drop the flag to use the 10 ft "
                "default.");
    }
    if (!use_given_velocity && mean_step > 1.0)
    {
        log("Geodetic trajectory ", filename, " is sampled every ", mean_step,
                " s on average. Velocity and load factor are the first and second derivatives "
                "of the fitted path at that spacing, so CT in particular reflects the "
                "interpolant rather than anything the file measured.");
    }
    const double integration_step = sample_times.size() > 1
            ? (sample_times[1] - sample_times[0])
            : 0.0;
    if (integration_step > 0.25)
    {
        log("States come out ", integration_step, " s apart, which is a coarse step for the "
                "sound exposure integral. Pass a smaller -s to resample more finely.");
    }

    const auto fit_x = fit_path(time, x, input.path_smoothing);
    const auto fit_y = fit_path(time, y, input.path_smoothing);
    const auto fit_z = fit_path(time, z, input.path_smoothing);
    // Empty, or the three velocity components; a vector rather than three
    // optionals because either all of them are fitted or none is.
    std::vector<SmoothingSpline> fit_velocity;
    if (use_given_velocity)
    {
        // Velocity gets its own tolerance, not path_smoothing.  That parameter
        // is a distance, and passing it here silently reused the same number as
        // a *speed* -- one value meaning both meters and meters per second.
        // Harmless while the default was zero; at the current default it would
        // hand every velocity column a ~3 m/s (6 kt) smoothing budget nobody
        // asked for.  Zero interpolates the given velocities, which is what
        // this path did by default before and what a file that bothers to carry
        // velocity columns means by them.
        const double velocity_tolerance = 0.0;
        fit_velocity.push_back(fit_path(time, vx, velocity_tolerance));
        fit_velocity.push_back(fit_path(time, vy, velocity_tolerance));
        fit_velocity.push_back(fit_path(time, vz, velocity_tolerance));
    }

    // A file with its own utcsec column dates the flight itself, unless an
    // operations file's local_time replaces it; otherwise the run says when
    // t = 0 was, and without that the states have no clock (NaN).
    const double utc_at_start = have_utc && !input.clock_replaces_track ? csv.rows.front()[columns.utc]
                                                                         : input.start_utc;

    states.clear();
    states.reserve(sample_times.size());
    for (const double t : sample_times)
    {
        State now {};
        now.t = t;
        now.utcsec = utc_at_start + (t - time.front());
        now.x = fit_x(t);
        now.y = fit_y(t);
        now.z = fit_z(t);
        if (use_given_velocity)
        {
            now.vx = fit_velocity[0](t);
            now.vy = fit_velocity[1](t);
            now.vz = fit_velocity[2](t);
            now.nx = fit_velocity[0].derivative(t, 1) * mps2g;
            now.ny = fit_velocity[1].derivative(t, 1) * mps2g;
            now.nz = fit_velocity[2].derivative(t, 1) * mps2g + 1.0;
        }
        else
        {
            now.vx = fit_x.derivative(t, 1);
            now.vy = fit_y.derivative(t, 1);
            now.vz = fit_z.derivative(t, 1);
            // The load factor is the acceleration in g, with gravity added back
            // on the vertical: the same convention adapt() uses when it derives
            // states from a smoothed path.
            now.nx = fit_x.derivative(t, 2) * mps2g;
            now.ny = fit_y.derivative(t, 2) * mps2g;
            now.nz = fit_z.derivative(t, 2) * mps2g + 1.0;
        }
        if (!heading.empty())
        {
            // Linear between rows, never a spline: a heading is a measured
            // angle, and a spline through a sharp turn overshoots it.
            const auto above = std::upper_bound(time.begin(), time.end(), t);
            const std::size_t hi = std::min<std::size_t>(
                    static_cast<std::size_t>(above - time.begin()), time.size() - 1);
            const std::size_t lo = hi == 0 ? 0 : hi - 1;
            const double fraction = hi == lo ? 0.0 : (t - time[lo]) / (time[hi] - time[lo]);
            double h = std::fmod(heading[lo] + fraction * (heading[hi] - heading[lo]), 360.0);
            if (h < 0.0)
                h += 360.0;
            now.heading = h;
        }
        derive_flight_parameters(now, vehicle);
        states.push_back(now);
        trace("Parsed geodetic state: ", states.back());
    }
}

} // namespace

namespace niceops {

std::optional<Geodetic> first_geodetic_position(const std::string& filename, LengthUnit unit)
{
    // Parses the whole file to read one row of it, which is the price of having
    // a single parser rather than a second, subtly different one.  It happens
    // once per trajectory at start-up, against a database load of about a
    // second, so it does not show.
    LabeledCsv csv;
    try
    {
        csv = read_labeled_csv(filename);
    }
    catch (const std::exception&)
    {
        // Unreadable, or not a CSV at all.  Say nothing here and let the real
        // load report it, so the failure is described once and in one place.
        return std::nullopt;
    }
    if (csv.rows.empty() || csv.rows.front().size() == 27)
        return std::nullopt; // Empty, or the positional AC state format.
    const auto columns = find_geodetic_columns(csv, unit);
    if (!columns.positioned() || csv.rows.front().size() < columns.width())
        return std::nullopt;
    return Geodetic {csv.rows.front()[columns.latitude], csv.rows.front()[columns.longitude], 0.0};
}

dimensional_data configure_vehicle(const std::string& filename)
{
    info("Reading vehicle configuration: ", filename);
    std::ifstream in(filename);
    if (!in)
        input_error("Unable to open vehicle configuration file: ", filename);
    auto config = nlohmann::json::parse(in);

    dimensional_data vehicle;
    vehicle.radius = json_to_double(config["Main Rotor"]["radius"]);
    vehicle.tip_speed = json_to_double(config["Main Rotor"]["tip speed"]);
    vehicle.weight = json_to_double(config["Vehicle"]["weight"]) * standard_gravity; // Actually a mass (kg), so convert to Newtons
    vehicle.rho = json_to_double(config["Atmosphere"]["density"]);

    // Atmospheric state, for the optional spectral path.  Only density is
    // required -- it is what CT needs -- so each of these falls back rather
    // than failing, and a file written before any of this existed still loads.
    const auto& air = config["Atmosphere"];
    if (air.contains("temperature"))
    {
        vehicle.atmosphere.temperature = json_to_double(air["temperature"]);
        vehicle.temperature_given = true;
    }
    if (air.contains("pressure"))
    {
        vehicle.atmosphere.pressure = json_to_double(air["pressure"]);
        vehicle.pressure_given = true;
    }
    else
    {
        // No pressure given: take the one implied by the density and
        // temperature already in the file, p = rho R T, rather than assuming a
        // standard day the file may not be describing.  S-76D.json pairs
        // 1.225 kg/m^3 with 300.71 K, which is not an ISA point and gives
        // 105.7 kPa, so assuming 101.325 would contradict its own numbers.
        constexpr double dry_air_gas_constant = 287.05; // J/(kg K)
        vehicle.atmosphere.pressure
                = vehicle.rho * dry_air_gas_constant * vehicle.atmosphere.temperature / 1000.0;
    }
    if (air.contains("relative humidity"))
    {
        vehicle.atmosphere.relative_humidity = json_to_double(air["relative humidity"]);
        vehicle.humidity_given = true;
    }

    // What the file gave has to be air.  A temperature of 0 or a pressure of 0
    // made every level NaN, and Celsius, Pa or a humidity fraction shifted the
    // footprint several dB, all with exit status 0.  (The defaults and the
    // pressure derived from density are checked too: a density in the wrong unit
    // shows up there.)
    const auto require_air = [&](const std::string& problem) {
        if (!problem.empty())
            input_error("Vehicle file ", filename, ", Atmosphere section: ", problem);
    };
    require_air(temperature_problem(vehicle.atmosphere.temperature));
    require_air(pressure_problem(vehicle.atmosphere.pressure));
    require_air(humidity_problem(vehicle.atmosphere.relative_humidity));

    trace("Vehicle data structure: ", vehicle);
    return vehicle;
}

namespace {

// The two flight path angles, from the velocity the rotor sees (air_velocity:
// the ground velocity until relative_to_air() sets a wind).  Needs nx/ny/nz
// already normalized.
void derive_path_angles(State& now)
{
    const auto [ux, uy, uz] = air_velocity(now);
    const double v = std::hypot(ux, uy, uz);
    const double w = path_angle_weight(v);
    if (w > 0.0)
    {
        // The sines scaled by the drift weight (trajectory.hpp): a hover's
        // drift has no angle, slow climbs and descents keep theirs, and the
        // weight is continuous between them.
        const auto vn_hat = (ux * now.nx + uy * now.ny + uz * now.nz) / v;
        now.fpa_e = 180.0 / pi * std::asin(w * vn_hat);
        now.fpa = 180.0 / pi * std::asin(w * uz / v);
    }
    else
    {
        // A hover (at or below 1 kt, the weight 0): both flight path angles are
        // zero.  At rest they are undefined (dividing by v put a NaN into mu's
        // sphere lookup and every level), and zero is the D original's answer
        // there (niceops commit 0b05d3a); D took the angle at any speed above
        // zero, which below 3 kt reads drift as climbs and descents (HISTORY,
        // departures from D).
        now.fpa_e = 0.0;
        now.fpa = 0.0;
    }
}

} // namespace

// Derive the non-dimensional flight parameters from a state's raw kinematics.
// The trajectory constructor and adapt() both need exactly this, from different
// sources, and previously each carried its own copy.  Expects nx/ny/nz to hold
// the un-normalized load-factor components on entry.
void derive_flight_parameters(State& now, const dimensional_data& vehicle)
{
    // Compute load factor
    now.LF = std::hypot(now.nx, now.ny, now.nz);
    // Normalize
    now.nx /= now.LF;
    now.ny /= now.LF;
    now.nz /= now.LF;
    // Non-dimensionalize
    now.CT = now.LF * vehicle.weight / (vehicle.rho * vehicle.tip_speed * vehicle.tip_speed * pi
            * vehicle.radius * vehicle.radius);
    const auto [ux, uy, uz] = air_velocity(now);
    now.mu = std::hypot(ux, uy, uz) / vehicle.tip_speed;
    derive_path_angles(now);
}

// The AC state format does not agree with itself about the sign of vz.  The
// 2019 tracks (tracks/B205/190337AC.csv) store it positive up, as z is; the
// 2017 Noise Abatement tracks store it positive DOWN while z stays positive up
// (vz against dz/dt correlates at -0.996 on B407 run 286270) -- except the 49
// files of EC130B4 test day 298, which are positive up.  Read as up, every
// 2017 descent became a climb of the same angle, selecting climb spheres and
// losing the descent's blade-vortex interaction.  az is positive up in both,
// so only vz is affected.
//
// Decide from the track itself: correlate vz with the derivative of z.  A track
// with too little vertical motion to tell is left alone -- there the sign
// barely matters, and guessing would be worse than not.  Returns true if the
// sign was corrected.
bool correct_vertical_speed_sign(std::vector<State>& states, const std::string& filename)
{
    if (states.size() < 3)
        return false;
    // Uncentered -- the cosine between vz and dz/dt, not their correlation -- so
    // a steady descent, whose dz/dt is constant and has no variance to
    // correlate, still decides: vz . dz/dt is +|dz/dt|^2 when the two agree.
    double s_vz_dz = 0.0, s_vz2 = 0.0, s_dz2 = 0.0;
    std::size_t n = 0;
    for (std::size_t i = 1; i + 1 < states.size(); i++)
    {
        const double dt = states[i + 1].t - states[i - 1].t;
        if (!(dt > 0.0))
            continue;
        const double dz = (states[i + 1].z - states[i - 1].z) / dt;
        const double vz = states[i].vz;
        s_vz_dz += vz * dz;
        s_vz2 += vz * vz;
        s_dz2 += dz * dz;
        n++;
    }
    if (n < 2)
        return false;
    // Below ~0.15 m/s rms of vertical speed there is nothing to decide from.
    if (s_vz2 / n < 0.0225 || s_dz2 / n < 0.0225)
        return false;
    const double agreement = s_vz_dz / std::sqrt(s_vz2 * s_dz2);
    if (agreement > -0.5)
        return false;
    warn("Trajectory ", filename, ": vz runs opposite to dz/dt (cosine ", agreement,
            "), so this file stores vertical speed positive down; negating it.");
    for (auto& now : states)
    {
        now.vz = -now.vz;
        // Only the path angles depend on vz's sign.  The speed, and so mu, do
        // not, and nx/ny/nz were already normalized when the state was derived.
        derive_path_angles(now);
    }
    return true;
}

namespace {

// A static operation: a file whose header names a duration, one row per hold.
// The aircraft stays at one place for each row's duration, with its nose on the
// row's compass heading, and the rows follow one another.  Every hold has to sit
// at the same point: a move is a trajectory, and a jump between holds would be
// neither.  Sampled at 50 Hz, like the AC tracks.  The rotor is at 1 g with zero
// velocity, so mu, both flight path angles and CT come from the same derivation
// as a flown state, and the sphere is read at hover (its nose is the heading).
// A hold has no clock of its own: its UTC seconds are start_utc + t, NaN when
// --start_utc gave none, so the day-night metrics refuse it rather than date it.
void read_static_states(const std::string& filename, const LabeledCsv& csv,
        const dimensional_data& vehicle, LengthUnit unit, double start_utc,
        std::vector<State>& states)
{
    const auto duration_column = csv.column({"duration"});
    const auto x_column = csv.column({"x"});
    const auto y_column = csv.column({"y"});
    const auto z_column = csv.column({"z"});
    const auto heading_column = csv.column({"heading"});
    if (duration_column == LabeledCsv::npos || x_column == LabeledCsv::npos
            || y_column == LabeledCsv::npos || z_column == LabeledCsv::npos
            || heading_column == LabeledCsv::npos)
    {
        input_error(filename, " is a static operation, and needs columns named duration, x, y, z "
                "and heading (x, y and z in --units; heading is compass degrees).");
    }
    for (const std::size_t column : {x_column, y_column, z_column})
        if (const auto declared = conflicting_length(csv.unit_label(column), unit))
            input_error("Column \"", csv.header[column], "\" of ", filename, " is in ", *declared, ", but this run "
                    "reads lengths in ", unit.name, ". Nothing is converted: give the column in ", unit.name,
                    ", or change --units.");
    constexpr double dt = 0.02;
    const std::size_t needed = std::max({duration_column, x_column, y_column, z_column,
            heading_column}) + 1;
    double t = 0.0;
    double x0 = 0.0, y0 = 0.0, z0 = 0.0;
    for (std::size_t row = 0; row < csv.rows.size(); row++)
    {
        const auto& data = csv.rows[row];
        if (data.size() < needed)
            input_error("Row ", row + 1, " of ", filename, " has ", data.size(),
                    " values, and the static columns need ", needed, ".");
        const double duration = data[duration_column];
        if (!std::isfinite(duration) || !(duration > 0.0))
            input_error("Hold ", row + 1, " of ", filename, " has duration ", duration,
                    " s; it has to be positive.");
        const double x = data[x_column] * unit.to_meters;
        const double y = data[y_column] * unit.to_meters;
        const double z = data[z_column] * unit.to_meters;
        if (row == 0)
        {
            x0 = x;
            y0 = y;
            z0 = z;
        }
        else if (std::fabs(x - x0) > 1e-6 || std::fabs(y - y0) > 1e-6 || std::fabs(z - z0) > 1e-6)
        {
            input_error("Hold ", row + 1, " of ", filename, " is not at the first hold's point. "
                    "Static holds share one position; a move between points is a trajectory.");
        }
        const std::size_t count = std::max<std::size_t>(1,
                static_cast<std::size_t>(std::llround(duration / dt)));
        for (std::size_t k = 0; k < count; k++)
        {
            State now{};
            now.t = t + static_cast<double>(k) * dt;
            now.utcsec = start_utc + now.t;
            now.x = x;
            now.y = y;
            now.z = z;
            now.nz = 1.0; // un-normalized, as derive_flight_parameters expects
            now.heading = data[heading_column];
            derive_flight_parameters(now, vehicle);
            states.push_back(now);
        }
        t += static_cast<double>(count) * dt;
    }
}

} // namespace

Trajectory::Trajectory(const std::string& filename, const std::string& vehicle_filename,
        const GeodeticInput& geodetic, LengthUnit unit)
    : Trajectory(filename, configure_vehicle(vehicle_filename), geodetic, unit)
{
}

Trajectory::Trajectory(const std::string& filename, const dimensional_data& vehicle_data,
        const GeodeticInput& geodetic, LengthUnit unit, const std::string* contents)
{
    vehicle = vehicle_data;

    // D: filename.splitter('.').retro.take(1).array()[0] -- the last '.' segment
    auto dotpos = filename.rfind('.');
    std::string extension = (dotpos == std::string::npos) ? filename : filename.substr(dotpos + 1);
    // Through unsigned char: tolower of a negative char (a non-ASCII byte in the
    // extension) is undefined.
    std::for_each(extension.begin(), extension.end(), [](char& c) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    });
    info("Opening file ", filename, " with extension ", extension);
    if (extension == "csv")
    {
        trace("Loading ", filename, " as CSV.");
        // D reads this with csvReader!(double)(contents, null), which discards
        // the first record as a header regardless of content.  The demo tracks
        // all carry a text header so both paths agreed by luck; a headerless
        // trajectory would have gained a spurious first state here.  The
        // labeled reader keeps that first record instead of discarding it,
        // because the simpler formats below are read by column name -- it
        // drops the same rows, so the AC path is unchanged.
        CsvReport report;
        const auto csv = [&] {
            if (contents == nullptr)
                return read_labeled_csv(filename, &report);
            std::istringstream text(*contents);
            return read_labeled_csv(text, &report);
        }();
        if (report.dropped > 0)
        {
            // A row that did not parse was dropped silently: a time gap in a
            // track, a missing point in the fit.  Text before the first number
            // is a header and was always fine.
            input_error("Line ", report.first_dropped_line, " of ", filename,
                    " is not a row of numbers", report.dropped > 1
                            ? " (and " + std::to_string(report.dropped - 1) + " more are not)"
                            : std::string(),
                    ". A text line is only allowed above the first row of data.");
        }

        // An empty file falls through to the "no usable states" check below,
        // which names the format it expected; front() on no rows would not.
        if (csv.rows.empty())
        {
            input_error("No usable rows in ", filename,
                    ": expected the 27-column NASA/FAA AC state format, or a WGS84 track whose "
                    "header names latitude, longitude, altitude and time columns.");
        }

        // 27 columns is the positional NASA/FAA AC state format; anything else
        // is read by the names in its header.  The AC format's own header
        // happens to name lat/lon/alt columns, so the width has to be tested
        // first or a state file would be read as a WGS84 track -- and its x/y
        // origin, which it does not record, is not its first position.
        if (csv.rows.front().size() == 27)
        {
            std::size_t data_row = 0;
            for (const auto& data : csv.rows)
            {
                data_row++;
                if (data.size() == 27)
                {
                    // One NaN or infinity in a column the states are built from
                    // used to run through the whole acoustics and come out as
                    // NaN footprint cells, with exit status 0.
                    static const struct
                    {
                        std::size_t column;
                        const char* name;
                    } used[] = {{1, "time"}, {5, "x"}, {6, "y"}, {7, "z"}, {11, "vx"}, {13, "vy"},
                            {15, "vz"}, {21, "ax"}, {22, "ay"}, {23, "az"}};
                    for (const auto& field : used)
                    {
                        if (!std::isfinite(data[field.column]))
                        {
                            input_error("Data row ", data_row, " of ", filename, " holds a value "
                                    "that is not a number (column ", field.column + 1, ", ",
                                    field.name, ").");
                        }
                    }
                    // Assume NASA/FAA AC state data format
                    State now {};
                    // Convert to metric
                    now.utcsec = data[0];
                    now.t = data[1];
                    now.x = data[5] * unit.to_meters;
                    now.y = data[6] * unit.to_meters;
                    now.z = data[7] * unit.to_meters;
                    now.vx = data[11] * unit.to_meters;
                    now.vy = data[13] * unit.to_meters;
                    now.vz = data[15] * unit.to_meters;
                    now.heading = data[8];
                    // Convert to "g"
                    // Accelerations carry the file's length unit too.  Chosen
                    // as a single constant rather than unit.to_meters * mps2g,
                    // so the feet path multiplies by exactly the same fps2g it
                    // always did -- the product of two constants is not the
                    // same double as two multiplies, and the state golden is
                    // pinned at 1e-9.
                    const double accel_to_g = unit.to_meters == 1.0 ? mps2g : fps2g;
                    now.nx = data[21] * accel_to_g;
                    now.ny = data[22] * accel_to_g;
                    now.nz = (data[23] * accel_to_g + 1.0);
                    if (std::isfinite(data[2]) && std::isfinite(data[3]) && std::isfinite(data[4]))
                    {
                        recorded.push_back({data[2], data[3], data[4] * unit.to_meters, now.x, now.y,
                                now.z});
                    }
                    derive_flight_parameters(now, vehicle);
                    states.push_back(now);
                    trace("Parsed state: ", states.back());
                }
                else
                {
                    input_error("Wrong number of columns in ", filename, ".");
                }
            }
            // The geodetic reader refuses a clock that does not advance; this one
            // did not, and a constant or descending time column gave a zero or
            // negative integration step and an all -inf or all NaN footprint.
            for (std::size_t i = 1; i < states.size(); i++)
            {
                if (!(states[i].t > states[i - 1].t))
                {
                    input_error("Time does not increase between data rows ", i, " and ", i + 1,
                            " of ", filename, ": ", states[i - 1].t, " then ", states[i].t, ".");
                }
            }
            correct_vertical_speed_sign(states, filename);
            warn_of_velocity_off_the_track(filename, states, unit);
            // A lateral subtrack of an AC track is the track translated
            // rigidly, state by state, along its left normal: the file's
            // velocities and accelerations are measurements and are kept, so
            // this is exact on a straight leg only.  `recorded` stays where
            // the file put it, since it is what the frame is checked against.
            if (geodetic.lateral_offset != 0.0)
            {
                const double d = geodetic.lateral_offset;
                const std::size_t n = states.size();
                std::vector<double> t(n), x(n), y(n), vx(n), vy(n), kappa(n);
                for (std::size_t i = 0; i < n; i++)
                {
                    t[i] = states[i].t;
                    x[i] = states[i].x;
                    y[i] = states[i].y;
                    vx[i] = states[i].vx;
                    vy[i] = states[i].vy;
                }
                // The fold test needs the path's curvature, and the recorded
                // acceleration is not it: sampled every 0.02 s, it jumps by
                // more than the turn's own centripetal term within a few
                // samples, and one such spike refused offsets well inside the
                // radius the heading turns through.  So kappa is taken from a
                // fit of the recorded x and y, as a WGS84 track's is, at the
                // --path_smoothing default; the normals stay on the recorded
                // velocity.
                const auto fit_x = fit_path(t, x, ac_fold_smoothing);
                const auto fit_y = fit_path(t, y, ac_fold_smoothing);
                for (std::size_t i = 0; i < n; i++)
                {
                    const double ux = fit_x.derivative(t[i], 1), uy = fit_y.derivative(t[i], 1);
                    const double speed = std::hypot(ux, uy);
                    kappa[i] = (ux * fit_y.derivative(t[i], 2) - uy * fit_x.derivative(t[i], 2))
                            / (speed * speed * speed);
                }
                const auto normals = lateral_normals(t, vx, vy, kappa, d, unit, filename);
                for (std::size_t i = 0; i < n; i++)
                {
                    states[i].x += d * normals[i][0];
                    states[i].y += d * normals[i][1];
                }
                info("Offsetting ", filename, " by ", d / unit.to_meters, " ", unit.name,
                        " to the left of travel, translating each state and keeping its recorded kinematics.");
            }
            // An operations file's local_time dates the flight in place of
            // the file's own UTC column.
            if (geodetic.clock_replaces_track)
            {
                const double t0 = states.front().t;
                for (auto& state : states)
                    state.utcsec = geodetic.start_utc + (state.t - t0);
            }
        }
        else if (csv.column({"duration"}) != LabeledCsv::npos)
        {
            if (geodetic.lateral_offset != 0.0)
            {
                input_error(filename, " is a static operation, which has no direction of travel for a lateral "
                        "offset to be measured from. Move the hold's x and y instead.");
            }
            read_static_states(filename, csv, vehicle, unit, geodetic.start_utc, states);
        }
        else
        {
            const auto columns = find_geodetic_columns(csv, unit);
            if (!columns.positioned())
            {
                input_error("Unrecognized trajectory format in ", filename,
                        ": it is neither the 27-column NASA/FAA AC state format nor a WGS84 "
                        "track. A WGS84 track needs a header naming latitude and longitude "
                        "columns in degrees, an altitude column in ", unit.name, ", and a time "
                        "or utcsec "
                        "column in seconds.");
            }
            frame_ = geodetic.frame;
            read_geodetic_states(filename, csv, columns, vehicle, geodetic, unit, frame_, states);
        }
    }
    else if (extension == "nc")
    {
        input_error("netCDF trajectories not yet supported: ", filename);
    }
    else
    {
        input_error("File extension ", extension, " not recognized: ", filename);
    }

    // Fail where the cause is legible.  An empty trajectory used to surface as
    // a segfault deep in the acoustics, when the level history turned out to
    // have no peak to integrate around.
    if (states.empty())
    {
        input_error("No usable states parsed from ", filename,
                "; expected the 27-column NASA/FAA AC state format with a header row.");
    }
    info("Parsed ", states.size(), " trajectory states.");
}

void Trajectory::write_state(const std::string& state_file) const
{
    info("Writing state data to ", state_file);
    // Create the directory first, as every other writer here does.  state/ is
    // not tracked, so on a fresh checkout `-S state/ci_state.csv` had nowhere
    // to write and fatal()'d -- which aborted with the message only in the log
    // file, before warnings and errors were echoed to stderr as well.
    ensure_parent_directory(state_file);
    std::ofstream file(state_file);
    if (!file)
        input_error("Unable to open state file for writing: ", state_file);
    // Write header from field names (mirrors __traits(allMembers, State))
    file << "t,x,y,z,vx,vy,vz,nx,ny,nz,LF,CT,mu,fpa_e,fpa\n";
    file << std::setprecision(17);
    for (const auto& state : states)
    {
        file << state.t << "," << state.x << "," << state.y << "," << state.z << "," << state.vx << ","
            << state.vy << "," << state.vz << "," << state.nx << "," << state.ny << "," << state.nz << ","
            << state.LF << "," << state.CT << "," << state.mu << "," << state.fpa_e << "," << state.fpa
            << "\n";
    }
    file.close();
    if (!file)
        input_error("Could not finish writing ", state_file, " (is the disk full?).");
}

void Trajectory::adapt(double dt, double smoothing, double tolerance)
{
    if (tolerance >= 0.0)
        info("Adapting trajectory to dt ", dt, ", smoothing to within a residual of ", tolerance);
    else
        info("Adapting trajectory to dt ", dt, " with smoothing parameter ", smoothing);
    assert(dt > 0.0);

    // Unpack states
    std::vector<double> t;
    std::vector<double> x;
    std::vector<double> y;
    std::vector<double> z;
    for (const auto& now : states)
    {
        t.push_back(now.t);
        x.push_back(now.x);
        y.push_back(now.y);
        z.push_back(now.z);
    }
    // The resampled instants, counted by index rather than accumulated so the
    // spacing cannot drift over a long track.
    std::vector<double> ti;
    const double span = t.back() - t.front();
    const auto steps = static_cast<std::size_t>(std::floor(span / dt));
    ti.reserve(steps + 1);
    for (std::size_t i = 0; i <= steps; i++)
        ti.push_back(t.front() + dt * static_cast<double>(i));

    trace("Smoothing x, y and z.");
    const auto fit = [&t, smoothing, tolerance](const std::vector<double>& f) {
        // A negative tolerance means "use the smoothing parameter"; otherwise
        // the penalty is solved for so the fit stays within `tolerance`.
        return tolerance >= 0.0 ? SmoothingSpline::within_tolerance(t, f, tolerance)
                                : SmoothingSpline::with_smoothing(t, f, smoothing);
    };
    const auto fit_x = fit(x);
    const auto fit_y = fit(y);
    const auto fit_z = fit(z);

    // UTC seconds ride along with the resampled time.  They used to be dropped:
    // the repacked State was value-initialized and nothing refilled utcsec, so
    // adapting a trajectory silently moved the whole flight to UTC midnight and
    // with it the day/night classification behind --dnlfile.
    const double utc_at_start = states.front().utcsec;
    const double t_at_start = t.front();

    // Repack data into states
    states.clear();
    trace("States reset to ", states);
    states.reserve(ti.size());
    for (const double now_t : ti)
    {
        State now {};
        now.t = now_t;
        now.utcsec = utc_at_start + (now_t - t_at_start);
        now.x = fit_x(now_t);
        now.y = fit_y(now_t);
        now.z = fit_z(now_t);
        // Velocity and acceleration come from the spline itself rather than
        // from finite differences over the resampled values.  Fitting a curve
        // and then differencing its samples throws away the exact derivatives
        // the fit already carries, and charges the resampling step's truncation
        // error for the privilege -- the load factor, which is the second
        // derivative, paid for that twice.  read_geodetic_states derives its
        // states the same way.
        now.vx = fit_x.derivative(now_t, 1);
        now.vy = fit_y.derivative(now_t, 1);
        now.vz = fit_z.derivative(now_t, 1);
        // Convert to "g", with gravity added back on the vertical
        now.nx = fit_x.derivative(now_t, 2) * mps2g;
        now.ny = fit_y.derivative(now_t, 2) * mps2g;
        now.nz = fit_z.derivative(now_t, 2) * mps2g + 1.0;
        derive_flight_parameters(now, vehicle);
        states.push_back(now);
        trace("Adapted state: ", states.back());
    }
}

std::vector<double> Trajectory::column(const std::string& varname) const
{
    static const std::map<std::string, double State::*> fields = {{"t", &State::t}, {"x", &State::x},
        {"y", &State::y}, {"z", &State::z}, {"vx", &State::vx}, {"vy", &State::vy}, {"vz", &State::vz},
        {"nx", &State::nx}, {"ny", &State::ny}, {"nz", &State::nz}, {"LF", &State::LF}, {"CT", &State::CT},
        {"mu", &State::mu}, {"fpa_e", &State::fpa_e}, {"fpa", &State::fpa}};
    auto it = fields.find(varname);
    if (it == fields.end())
        input_error("Unknown state variable: ", varname);
    std::vector<double> x;
    x.reserve(states.size());
    for (const auto& state : states)
    {
        x.push_back(state.*(it->second));
    }
    return x;
}

double Trajectory::relative_to_air(const std::function<std::array<double, 2>(double)>& wind)
{
    double strongest = 0.0;
    for (auto& now : states)
    {
        const auto w = wind(now.z);
        now.wx = w[0];
        now.wy = w[1];
        strongest = std::max(strongest, std::hypot(w[0], w[1]));
        // nx/ny/nz, LF and CT stay as the constructor derived them: normalized,
        // and inertial.
        const auto [ux, uy, uz] = air_velocity(now);
        now.mu = std::hypot(ux, uy, uz) / vehicle.tip_speed;
        derive_path_angles(now);
    }
    return strongest;
}

void Trajectory::watts_trim(double xstart_meters, LengthUnit unit)
{
    auto mu = column("mu");
    auto z = column("z");
    const std::size_t imin_z = std::min_element(z.begin(), z.end()) - z.begin();
    const std::size_t imin_v = std::min_element(mu.begin(), mu.end()) - mu.begin();
    // The crop ends at the lowest or the slowest state, whichever comes first, as
    // D has it.  At a constant speed the slowest is a tie that round-off settles,
    // usually near the start; the lowest point then decides.
    constexpr double same_speed = 1e-4;
    const bool tied = mu[imin_z] <= mu[imin_v] * (1.0 + same_speed);
    const std::size_t last = tied ? imin_z : std::min(imin_z, imin_v);
    auto x = column("x");
    // D looked for the first state past the start in +x only, which on a track
    // flown toward -x is its first state: nothing was cropped, without a word.
    const double sense = x[last] < x.front() ? -1.0 : 1.0;
    std::size_t ixmin = 0;
    for (std::size_t i = 0; i < x.size(); i++)
    {
        if (sense * x[i] > sense * xstart_meters)
            break;
        ixmin = i;
    }
    const auto shown = [&](double meters_value) { return meters_value / unit.to_meters; };
    // The trim runs from the last state at or before `xstart` to the track's
    // lowest or slowest point.  A start past that point built a vector from a
    // reversed iterator range, which threw "vector" with no hint of the cause on
    // libc++, and a start on it left a one-state trajectory that has no sample
    // interval to integrate over.
    if (ixmin >= last)
    {
        input_error("--trim ", shown(xstart_meters), " ", unit.name, " leaves ",
                ixmin > last ? std::string("nothing") : std::string("one state"),
                " of the trajectory: it is cropped from the last state at or before the trim "
                "start to the track's lowest or slowest point, which is at x = ", shown(x[last]),
                " ", unit.name, " (the track runs from x = ", shown(x.front()), " to ", shown(x.back()), " ", unit.name,
                "). Start the trim earlier along the track.");
    }
    if (sense * x.front() > sense * xstart_meters)
        warn("--trim ", shown(xstart_meters), " ", unit.name, " crops nothing from the start of the track, which begins "
                "past it, at x = ", shown(x.front()), " ", unit.name, ".");
    info("Trimming trajectory from x = ", x[ixmin], " to ", x[last]);
    std::vector<State> sub(states.begin() + static_cast<std::ptrdiff_t>(ixmin),
            states.begin() + static_cast<std::ptrdiff_t>(last) + 1);
    states.swap(sub);
}

std::optional<NoseSource> parse_nose_source(const std::string& name)
{
    if (name == "velocity")
        return NoseSource::velocity;
    if (name == "ground_velocity")
        return NoseSource::ground_velocity;
    if (name == "heading")
        return NoseSource::heading;
    return std::nullopt;
}

const char* to_string(NoseSource source)
{
    switch (source)
    {
    case NoseSource::ground_velocity:
        return "ground_velocity";
    case NoseSource::heading:
        return "heading";
    case NoseSource::velocity:
        break;
    }
    return "velocity";
}

double path_angle_weight(double speed)
{
    if (speed <= drift_path_angle_speed)
        return 0.0;
    if (speed >= full_path_angle_speed)
        return 1.0;
    const double s = (speed - drift_path_angle_speed) / (full_path_angle_speed - drift_path_angle_speed);
    return s * s * (3.0 - 2.0 * s);
}

double nose_velocity_weight(double speed)
{
    if (speed <= heading_nose_speed)
        return 0.0;
    if (speed >= velocity_nose_speed)
        return 1.0;
    const double s = (speed - heading_nose_speed) / (velocity_nose_speed - heading_nose_speed);
    return s * s * (3.0 - 2.0 * s);
}

std::optional<double> heading_offset(const std::vector<State>& states, double frame_bearing,
        bool ground)
{
    const bool has_heading = std::any_of(states.begin(), states.end(),
            [](const State& s) { return !std::isnan(s.heading); });
    if (!has_heading)
        return std::nullopt;
    // A known frame wins.  The fit below absorbs the track's mean crab, which on
    // a crabbed approach ending in hover turned the hover nose 2-7 degrees off
    // the heading the file gives.
    if (!std::isnan(frame_bearing))
        return frame_bearing * pi / 180.0;
    constexpr double fast = 20.0 * knot; // m/s
    constexpr std::size_t enough = 50;
    double sum_cos = 0.0, sum_sin = 0.0;
    std::size_t count = 0;
    for (const auto& s : states)
    {
        if (std::isnan(s.heading))
            continue;
        const auto v = ground ? ground_velocity(s) : air_velocity(s);
        if (std::hypot(v[0], v[1]) < fast)
            continue;
        const double offset = std::atan2(v[1], v[0]) + s.heading * pi / 180.0;
        sum_cos += std::cos(offset);
        sum_sin += std::sin(offset);
        count++;
    }
    if (count >= enough)
        return std::atan2(sum_sin, sum_cos);
    return std::nullopt;
}

double nose_speed(const State& state, NoseSource source)
{
    const double ground = std::hypot(state.vx, state.vy);
    if (source == NoseSource::ground_velocity)
        return ground;
    const auto v = air_velocity(state);
    return std::min(ground, std::hypot(v[0], v[1]));
}

std::array<double, 3> nose_direction(const State& state, std::optional<double> offset,
        NoseSource source)
{
    const auto v = source == NoseSource::ground_velocity ? ground_velocity(state)
                                                         : air_velocity(state);
    if (!offset || std::isnan(state.heading))
        return v;
    const double speed = std::hypot(v[0], v[1]);
    const double w = nose_velocity_weight(nose_speed(state, source));
    const double heading_angle = *offset - state.heading * pi / 180.0;
    if (source == NoseSource::heading)
    {
        // The heading's direction with the velocity's climb: parallel to v
        // itself when the heading is along the track.  The weight takes the
        // climb out at hover, where vz over a drift speed means nothing.
        return {std::cos(heading_angle), std::sin(heading_angle), w > 0.0 ? w * v[2] / speed : 0.0};
    }
    if (w >= 1.0)
        return v;
    if (w <= 0.0)
        return {std::cos(heading_angle), std::sin(heading_angle), 0.0};
    // The horizontal angle turns from the heading to the velocity along the
    // short way round, by a smoothstep weight on the speed, so the nose moves
    // continuously through the band.  The vertical part of the velocity is
    // carried by the same weight, scaled to the horizontal unit length.
    const double turn = std::remainder(std::atan2(v[1], v[0]) - heading_angle, 2.0 * pi);
    const double angle = heading_angle + w * turn;
    return {std::cos(angle), std::sin(angle), w * v[2] / speed};
}

} // namespace niceops
