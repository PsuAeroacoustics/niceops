// Ported from the unittest blocks in sphere_database.d.  The D tests use
// std.math.approxEqual (relative epsilon 1e-6), so the port uses the C++
// approx_equal() from sphere_database.hpp to keep identical pass/fail
// semantics rather than Catch::Approx.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <netcdf.h>

#include "atmosphere.hpp"
#include "sphere_database.hpp"
#include "sphere_laplacian.hpp"
#include "state_condition.hpp"
#include "tones.hpp"
#include "trajectory.hpp"
#include "weighting.hpp"
#include "util/logger.hpp"
#include "demo_database.hpp"

using namespace niceops;

namespace
{
// The S-76D database NICEOPS shipped before the 2019 rebuild, kept for what it lacks: it was
// written before panam recorded the azimuth reference, the build air and each sphere's
// coverage, so it is the older file those readers must leave silent.  (The database screen's
// tests use it for its defective spheres.)
const char* const legacy_database = "tests/data/legacy_S-76D.nod";
} // namespace

TEST_CASE("periodic_bilinear_interp", "[sphere_database]")
{
    // Test bilinear interpolation
    double x1 = -1.0, x2 = 1.0, y1 = -1.0, y2 = 1.0;
    double q11 = 0.0, q22 = 1.0, q12 = 0.5, q21 = 0.5;
    auto midpoint = periodic_bilinear_interp(q11, q12, q21, q22, x1, x2, y1, y2, 0.5, 0.5);
    REQUIRE(midpoint <= 1.0);
    REQUIRE(midpoint >= -1.0);

    x1 = 1.0;
    x2 = 1.0;
    y1 = -1.0;
    y2 = 1.0;
    q11 = 0.0;
    q22 = 1.0;
    q12 = 1.0;
    q21 = 0.0;
    midpoint = periodic_bilinear_interp(q11, q12, q21, q22, x1, x2, y1, y2, 0.0, 0.0);
    REQUIRE(approx_equal(midpoint, 0.5));

    x1 = 50.0;
    x2 = -40.0;
    y1 = 85;
    y2 = -95.0;
    q11 = 0.0;
    q22 = 1.0;
    q12 = 1.0;
    q21 = 0.0;
    midpoint = periodic_bilinear_interp(q11, q12, q21, q22, x1, x2, y1, y2, 5.0, -5.0);
    REQUIRE(approx_equal(midpoint, 0.5));
}

TEST_CASE("bracket", "[sphere_database]")
{
    // iota(-90.0, 180.0, 5.0) in D is inclusive of the stop value
    std::vector<double> test_range;
    for (int i = -90; i <= 180; i += 5)
    {
        test_range.push_back(static_cast<double>(i));
    }
    double target = 10.0;
    auto brack = bracket(test_range, target);
    // A matching value in the range
    REQUIRE((test_range[brack[0]] <= target && test_range[brack[1]] >= target));
    // A bracketed value
    target = 2.345;
    brack = bracket(test_range, target);
    REQUIRE((test_range[brack[0]] <= target && test_range[brack[1]] >= target));
    // at lower limit
    target = 0.0;
    brack = bracket(test_range, target);
    REQUIRE((test_range[brack[0]] <= target && test_range[brack[1]] >= target));
    // wrap around upper limit
    target = 180.0;
    brack = bracket(test_range, target);
    REQUIRE((test_range[brack[0]] <= target && brack[1] == 0));
}

TEST_CASE("GridAxis::bracket matches the binary search", "[sphere_database]")
{
    // GridAxis short-circuits the binary search when the axis is uniform, and
    // the whole optimization rests on it giving an identical answer.  Sweep
    // both a uniform axis (the shortcut) and a deliberately irregular one (the
    // fall-back), including values on the knots, between them, and off both
    // ends.
    std::vector<double> uniform;
    for (int i = -180; i < 180; i += 10)
        uniform.push_back(static_cast<double>(i));

    std::vector<double> irregular = {-180.0, -179.0, -100.0, -12.5, 0.0, 3.0, 61.25, 170.0};

    for (const auto& values : {uniform, irregular})
    {
        GridAxis axis;
        axis.reset(values);
        for (int step = -2000; step <= 2000; step++)
        {
            const double val = 0.1 * static_cast<double>(step);
            const auto expected = bracket(values, val);
            const auto got = axis.bracket(val);
            REQUIRE(got[0] == expected[0]);
            REQUIRE(got[1] == expected[1]);
        }
        // Exactly on every knot, where an off-by-one would be easiest to miss.
        for (auto val : values)
        {
            const auto expected = bracket(values, val);
            const auto got = axis.bracket(val);
            REQUIRE(got[0] == expected[0]);
            REQUIRE(got[1] == expected[1]);
        }
    }
}

TEST_CASE("GridAxis::locate matches the bilinear cell it replaces", "[sphere_database]")
{
    // eval() takes its interpolation weights from locate() rather than from
    // periodic_bilinear_interp(), which is what makes the hot path arithmetic
    // instead of four knot lookups and a divide.  The two have to agree, so
    // interpolate a known ramp both ways and compare: locate() gives the weight
    // on its `hi` corner, and periodic_bilinear_interp() applied to the same
    // pair has to land on the same value.
    //
    // Sweeps a uniform axis (locate's arithmetic path), an irregular one (the
    // bracket fall-back) and the wrap-around cell at either end.
    std::vector<double> uniform;
    for (int i = -180; i < 180; i += 10)
        uniform.push_back(static_cast<double>(i));

    std::vector<double> irregular = {-180.0, -179.0, -100.0, -12.5, 0.0, 3.0, 61.25, 170.0};

    for (const auto& values : {uniform, irregular})
    {
        GridAxis axis;
        axis.reset(values);
        for (int step = -2000; step <= 2000; step++)
        {
            const double val = 0.1 * static_cast<double>(step);
            const auto cell = axis.locate(val);
            const auto expected_pair = axis.bracket(val);
            REQUIRE(cell.lo == expected_pair[0]);
            REQUIRE(cell.hi == expected_pair[1]);

            // Corner values chosen so the interpolated answer is the weight
            // itself: 0 on `lo` and 1 on `hi`, held constant along the other
            // axis so only this one's weighting shows.
            if (values[cell.lo] > values[cell.hi])
            {
                // Past an end of an axis with no period D extrapolated through
                // the two ends; the nearer one is held instead.
                REQUIRE(cell.fraction == (val < values.front() ? 1.0 : 0.0));
                continue;
            }
            const double reference = periodic_bilinear_interp(0.0, 0.0, 1.0, 1.0,
                    values[cell.lo], values[cell.hi], 0.0, 1.0, val, 0.5);
            REQUIRE(std::fabs(cell.fraction - reference) <= 1e-12);
        }
        for (auto val : values)
        {
            const auto cell = axis.locate(val);
            const double reference = periodic_bilinear_interp(0.0, 0.0, 1.0, 1.0,
                    values[cell.lo], values[cell.hi], 0.0, 1.0, val, 0.5);
            REQUIRE(std::fabs(cell.fraction - reference) <= 1e-12);
        }
    }
}

TEST_CASE("DirectionBounds really bounds the level", "[extended][sphere_database]")
{
    // The observer loop skips a state when this bound puts it below the best
    // level found so far, so the whole peak search is only correct if the bound
    // is never exceeded.  Sweep a spread of source states and observers and
    // check it directly, in the energy form the hot path compares in.
    if (!std::filesystem::exists("databases/S-76D_load_factors.nod"))
        return;
    const Database& db = test::demo_database();

    std::vector<Database::SourceState> states;
    for (double mu : {0.0, 0.08, 0.15, 0.22})
        for (double gamma : {-6.0, 0.0, 6.0})
            for (double ct : {0.005, 0.007})
            {
                // A few attitudes, so the sphere frame is not always level.
                states.push_back(db.source_state(Vec3(0.0, 0.0, 150.0), Vec3(60.0, 10.0, 2.0),
                        Vec3(0.1, -0.05, 1.0), mu, gamma, ct));
                states.push_back(db.source_state(Vec3(20.0, -40.0, 300.0), Vec3(-30.0, 55.0, -3.0),
                        Vec3(-0.08, 0.12, 1.0), mu, gamma, ct));
            }

    const auto bounds = db.direction_bounds(states);
    REQUIRE(bounds.usable());

    const double radius = db.sphere_radius();
    std::size_t checked = 0;
    for (std::size_t s = 0; s < states.size(); s++)
    {
        for (double x = -2000.0; x <= 2000.0; x += 137.0)
        {
            for (double y = -2000.0; y <= 2000.0; y += 149.0)
            {
                const Vec3 observer(x, y, 0.0);
                const Vec3 delta = observer - states[s].position;
                const double squared_range = delta.squaredNorm();
                if (squared_range <= radius * radius)
                    continue; // inside the sphere, where the bound does not apply
                const int bin = DirectionBounds::bin(states[s].frame.nose.dot(delta),
                        states[s].frame.normal.dot(delta),
                        states[s].frame.starboard.dot(delta), squared_range);
                const double level = db.level_at_observer(observer, states[s]);
                // bound >= level, in the energy form: numerator >= 10^(L/10) r^2.
                REQUIRE(bounds.numerator(s, bin)
                        >= std::pow(10.0, 0.1 * level) * squared_range * (1.0 - 1e-12));
                checked++;
            }
        }
    }
    REQUIRE(checked > 10000);
}

TEST_CASE("DirectionBounds still bounds the level at the nose and tail axes", "[sphere_database][bounds]")
{
    // A cell is filed under the bin of its center direction.  At theta = 0 or 180
    // that direction has no azimuth (up = across = 0), so every phi of the pole
    // row landed in one azimuth bin and the bins either side of it never saw the
    // pole's value -- while a query a degree off the axis, in one of those
    // bins, weights the pole cells at up to 0.9.  The bound was then exceeded by
    // up to 0.8 dB, and the windowed peak search's exactness rests on it never
    // being.  The ordinary sweep above puts only a handful of observers within 2
    // degrees of an axis; this one aims at them, over the whole operating
    // envelope (the violation needs a pole value that is the local maximum of its
    // bin, which not every blend has).
    if (!std::filesystem::exists("databases/S-76D_load_factors.nod"))
        return;
    const Database& db = test::demo_database();

    std::vector<Database::SourceState> states;
    for (double mu = 0.0; mu <= 0.30001; mu += 0.02)
        for (double gamma = -12.0; gamma <= 12.0001; gamma += 3.0)
            for (double ct = 0.003; ct <= 0.0101; ct += 0.0014)
                states.push_back(db.source_state(Vec3(0.0, 0.0, 150.0), Vec3(60.0, 10.0, 2.0),
                        Vec3(0.1, -0.05, 1.0), mu, gamma, ct));
    const auto bounds = db.direction_bounds(states);
    REQUIRE(bounds.usable());

    const double radius = db.sphere_radius();
    std::size_t checked = 0, exceeded = 0;
    double worst_db = 0.0;
    for (std::size_t s = 0; s < states.size(); s++)
    {
        const auto& frame = states[s].frame;
        for (double theta : {0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0})
        {
            for (double sign : {1.0, -1.0}) // the nose axis, then the tail axis
            {
                for (double phi = -180.0; phi < 180.0; phi += 2.5)
                {
                    for (double range : {150.0, 400.0, 1200.0})
                    {
                    const double t = theta * pi / 180.0, p = phi * pi / 180.0;
                    Vec3 direction = sign * std::cos(t) * frame.nose
                            + std::sin(t) * std::cos(p) * frame.normal
                            + std::sin(t) * std::sin(p) * frame.starboard;
                    direction = direction.normalized();
                    const Vec3 observer = states[s].position + range * direction;
                    const Vec3 delta = observer - states[s].position;
                    const double squared_range = delta.squaredNorm();
                    if (squared_range <= radius * radius)
                        continue;
                    const int bin = DirectionBounds::bin(frame.nose.dot(delta),
                            frame.normal.dot(delta), frame.starboard.dot(delta), squared_range);
                    const double level = db.level_at_observer(observer, states[s]);
                    const double needed = std::pow(10.0, 0.1 * level) * squared_range * (1.0 - 1e-12);
                    checked++;
                    if (bounds.numerator(s, bin) < needed)
                    {
                        exceeded++;
                        worst_db = std::max(worst_db, 10.0 * std::log10(needed / bounds.numerator(s, bin)));
                    }
                    }
                }
            }
        }
    }
    INFO(exceeded << " of " << checked << " directions exceed the bound, worst " << worst_db << " dB");
    REQUIRE(checked > 5000000);
    REQUIRE(exceeded == 0);
}

TEST_CASE("clamp", "[sphere_database]")
{
    REQUIRE(clamp01(0.5) == 0.5);
    REQUIRE(clamp01(-10.) == 0.);
    REQUIRE(clamp01(2.3) == 1.0);
}

TEST_CASE("acosc clamps its argument", "[sphere_database]")
{
    // dot/norm/normalize/cross are one-line vector helpers and are not tested
    // here; testing them would test vec3.hpp, not this file.  acosc is
    // real: it clamps before acos so round-off past the ends is not NaN.
    //
    // Do not assert bit-identity against std::acos on a literal.  acosc is a
    // cross-TU call that reaches libm at run time, while std::acos(0.5) here
    // is folded by the compiler at build time -- GCC folds via MPFR, correctly
    // rounded, and the two answers differ by an ULP.  The contract is the
    // clamping, not agreement with whichever libm the build happens to link,
    // so compare acosc against itself at the clamp points and allow a few ULP
    // in between.
    REQUIRE(std::fabs(acosc(0.5) - std::acos(0.5))
            <= 4.0 * std::numeric_limits<double>::epsilon());
    REQUIRE(acosc(10.0) == acosc(1.0));
    REQUIRE(acosc(-10.0) == acosc(-1.0));

    // The reason it exists: a dot product of unit vectors can land a hair
    // outside [-1, 1], where a bare acos returns NaN.
    REQUIRE(!std::isnan(acosc(1.0 + 1e-15)));
    REQUIRE(!std::isnan(acosc(-1.0 - 1e-15)));
}

TEST_CASE("lookup_angles", "[sphere_database]")
{
    const double r = 123.456;
    Vec3 source(0, 0, r);
    Vec3 observer(r, 0, 0);
    Vec3 velocity1(1, 0, 0);
    Vec3 velocity2(0, 1, 0);
    Vec3 velocity3(0, -1, 0);
    Vec3 velocity4(-1, 0, 0);
    const double s2 = std::sqrt(2.);
    Vec3 normal1(0, 0, 1);
    Vec3 normal2(s2, 0, s2);
    Vec3 normal3(-s2, 0, s2);
    Vec3 normal4(0, s2, s2);
    Vec3 normal5(0, -s2, s2);

    // Check various headings only
    auto angles = lookup_angles(source, velocity1, normal1, observer);
    REQUIRE((approx_equal(angles[0], 0.0) && approx_equal(angles[1], 45.0)));
    angles = lookup_angles(source, velocity2, normal1, observer);
    REQUIRE((approx_equal(angles[0], 45.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity3, normal1, observer);
    REQUIRE((approx_equal(angles[0], -45.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity4, normal1, observer);
    REQUIRE((approx_equal(angles[0], 0.0) && approx_equal(angles[1], 135.0)));

    // Check various TPP tilt / heading combinations
    angles = lookup_angles(source, velocity1, normal2, observer);
    REQUIRE(approx_equal(angles[1], 0.0));
    angles = lookup_angles(source, velocity2, normal2, observer);
    REQUIRE((approx_equal(angles[0], 90.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity3, normal2, observer);
    REQUIRE((approx_equal(angles[0], -90.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity1, normal3, observer);
    REQUIRE((approx_equal(angles[0], 0.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity2, normal3, observer);
    REQUIRE((approx_equal(angles[0], 0.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity3, normal3, observer);
    REQUIRE((approx_equal(angles[0], 0.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity2, normal2, observer);
    REQUIRE((approx_equal(angles[0], 90.0) && approx_equal(angles[1], 90.0)));
    angles = lookup_angles(source, velocity1, normal4, observer);
    REQUIRE((approx_equal(angles[0], -45.0) && approx_equal(angles[1], 45.0)));
    angles = lookup_angles(source, velocity1, normal5, observer);
    REQUIRE((approx_equal(angles[0], 45.0) && approx_equal(angles[1], 45.0)));
}

TEST_CASE("Shaft power round-trips through a written sphere", "[sphere_database]")
{
    // No shipped database carries ShaftPower, so build one that does: take a
    // sphere out of the demo database, attach a power, write it, and read it
    // back.  This exercises the whole optional path -- write, detect, load,
    // blend -- which is otherwise unreachable with the data in this repository.
    const Database& source = test::demo_database();
    REQUIRE(!source.has_shaft_power());

    auto sphere = source.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE(std::isnan(sphere.shaft_power));
    const double power = 1234.5;
    sphere.shaft_power = power;

    const auto path = (std::filesystem::temp_directory_path() / "niceops_power_test.nod").string();
    write_sphere(sphere, path);

    Database reloaded(path);
    REQUIRE(reloaded.has_shaft_power());
    // One sphere, so every blend lands on it whatever the weights.
    const auto blend = reloaded.blend_at(0.15, -4.0, 0.006);
    REQUIRE(std::fabs(reloaded.shaft_power(blend) - power) < 1e-9);

    // And the levels still survive the round trip.
    REQUIRE(reloaded.sphere_radius() == sphere.radius);
    std::filesystem::remove(path);
}

TEST_CASE("speed_reference is read from the database root", "[sphere_database]")
{
    // Every database so far predates the attribute and was built against the
    // ground, so absent has to mean ground.  panam writes it with
    // netCDF4-python, as NC_CHAR text.
    const Database& source = test::demo_database();
    REQUIRE(source.speed_reference() == SpeedReference::ground);
    const auto sphere = source.interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_speed_reference.nod").string();

    const auto with_attribute = [&](const char* value) {
        write_sphere(sphere, path);
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "speed_reference", std::strlen(value), value)
                == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };

    write_sphere(sphere, path);
    REQUIRE(Database(path).speed_reference() == SpeedReference::ground);
    with_attribute("air");
    REQUIRE(Database(path).speed_reference() == SpeedReference::air);
    with_attribute("ground");
    REQUIRE(Database(path).speed_reference() == SpeedReference::ground);
    // Anything else is refused rather than guessed at.
    with_attribute("inertial");
    REQUIRE_THROWS(Database(path));
    std::filesystem::remove(path);

    REQUIRE(parse_speed_reference("air") == SpeedReference::air);
    REQUIRE(!parse_speed_reference("Air").has_value());
    REQUIRE(std::string(to_string(SpeedReference::ground)) == "ground");
}

TEST_CASE("azimuth_reference is read from the database root and survives export", "[sphere_database]")
{
    // Absent is the track, as every database built before the attribute was;
    // the Database still says that it was absent, so a run can tell an
    // explicit --nose against the file from one against a default.
    const Database source(legacy_database);
    REQUIRE(source.azimuth_reference() == AzimuthReference::track);
    REQUIRE_FALSE(source.recorded_azimuth_reference().has_value());
    auto sphere = source.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE_FALSE(sphere.azimuth_reference.has_value());
    const auto path = (std::filesystem::temp_directory_path() / "niceops_azimuth_reference.nod").string();

    const auto with_attribute = [&](const char* value) {
        write_sphere(sphere, path);
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "azimuth_reference", std::strlen(value), value)
                == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };

    // An export of a database that records nothing records nothing.
    write_sphere(sphere, path);
    REQUIRE_FALSE(Database(path).recorded_azimuth_reference().has_value());
    with_attribute("heading");
    {
        const Database reloaded(path);
        REQUIRE(reloaded.azimuth_reference() == AzimuthReference::heading);
        REQUIRE(reloaded.recorded_azimuth_reference() == AzimuthReference::heading);
        // And re-exported, it carries the attribute on.
        const auto again = reloaded.interpolate_sphere(0.15, -4.0, 0.006);
        REQUIRE(again.azimuth_reference == AzimuthReference::heading);
        const auto copy = (std::filesystem::temp_directory_path() / "niceops_azimuth_copy.nod").string();
        write_sphere(again, copy);
        REQUIRE(Database(copy).recorded_azimuth_reference() == AzimuthReference::heading);
        std::filesystem::remove(copy);
    }
    with_attribute("track");
    REQUIRE(Database(path).recorded_azimuth_reference() == AzimuthReference::track);
    // Anything else is refused rather than guessed at, padding aside.
    with_attribute("heading  ");
    REQUIRE(Database(path).azimuth_reference() == AzimuthReference::heading);
    with_attribute("nose");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("azimuth_reference is 'nose'"));
    std::filesystem::remove(path);

    REQUIRE(parse_azimuth_reference("heading") == AzimuthReference::heading);
    REQUIRE(parse_azimuth_reference("track") == AzimuthReference::track);
    REQUIRE(!parse_azimuth_reference("Heading").has_value());
    REQUIRE(std::string(to_string(AzimuthReference::heading)) == "heading");
    REQUIRE(std::string(to_string(AzimuthReference::track)) == "track");
}

TEST_CASE("flight_path_angle_reference is read from the database root and survives export", "[sphere_database][export]")
{
    // Absent is geometric, as every database built before the attribute was.
    const Database source(legacy_database);
    REQUIRE(source.path_angle_reference() == PathAngleReference::geometric);
    const auto sphere = source.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE_FALSE(sphere.path_angle_reference.has_value());
    const auto path = (std::filesystem::temp_directory_path() / "niceops_path_angle_reference.nod").string();
    const auto with_attribute = [&](const char* value) {
        write_sphere(sphere, path);
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "flight_path_angle_reference", std::strlen(value), value) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };

    // An export of a database that records nothing records nothing.
    write_sphere(sphere, path);
    REQUIRE_FALSE(Database(path).interpolate_sphere(0.15, -4.0, 0.006).path_angle_reference.has_value());
    for (const auto reference : {PathAngleReference::effective, PathAngleReference::geometric})
    {
        with_attribute(to_string(reference));
        const Database reloaded(path);
        REQUIRE(reloaded.path_angle_reference() == reference);
        // And re-exported, it carries the attribute on.
        const auto copy = (std::filesystem::temp_directory_path() / "niceops_path_angle_copy.nod").string();
        write_sphere(reloaded.interpolate_sphere(0.15, -4.0, 0.006), copy);
        const Database again(copy);
        CHECK(again.path_angle_reference() == reference);
        CHECK(again.interpolate_sphere(0.15, -4.0, 0.006).path_angle_reference == reference);
        std::filesystem::remove(copy);
    }
    with_attribute("tip_path_plane");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring(
            "flight_path_angle_reference is 'tip_path_plane'; expected 'geometric' or 'effective'"));
    std::filesystem::remove(path);
}

TEST_CASE("a database records its sphere frame, and an unknown one is refused", "[sphere_database]")
{
    // NICEOPS's sphere is level, as PANAM's and NORAH2's are; AAM's and WOPWOP's are in
    // the flight path's frame.  An export says which, and reloads in it; a frame the
    // loader does not know is refused, not read a flight path angle off.
    const auto sphere = test::demo_database().interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_sphere_frame.nod").string();
    write_sphere(sphere, path);
    REQUIRE(Database(path).root_attributes().at("sphere_frame") == "level");
    REQUIRE(Database(path).sphere_frame_kind() == SphereFrameKind::level);
    const auto set_frame = [&](const std::string& frame) {
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "sphere_frame", frame.size(), frame.c_str()) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };
    set_frame("flight_path");
    const Database flight_path(path);
    REQUIRE(flight_path.sphere_frame_kind() == SphereFrameKind::flight_path);
    // ... and its export says so in turn.
    const auto reexported = (std::filesystem::temp_directory_path() / "niceops_sphere_frame_again.nod").string();
    write_sphere(flight_path.interpolate_sphere(0.15, -4.0, 0.006), reexported);
    REQUIRE(Database(reexported).sphere_frame_kind() == SphereFrameKind::flight_path);
    std::filesystem::remove(reexported);
    set_frame("pitched");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("sphere_frame 'pitched'"));
    std::filesystem::remove(path);
}

// The vehicle a run takes without -v: the database's own, when its root records
// all of it (panam writes the rotor, the weight and the air density the weight
// coefficient was formed with), with the temperature and pressure it was built
// in but not its humidity.  niceops, its exports and niceops_procedure --check
// all take it through choose_vehicle.
TEST_CASE("a database that records its whole vehicle supplies it", "[sphere_database]")
{
    const auto sphere = test::demo_database().interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_root_vehicle.nod").string();
    write_sphere(sphere, path);
    auto put = [&](const char* name, double value) {
        int ncid = 0, var = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        if (nc_inq_varid(ncid, name, &var) != NC_NOERR)
            REQUIRE(nc_def_var(ncid, name, NC_DOUBLE, 0, nullptr, &var) == NC_NOERR);
        REQUIRE(nc_enddef(ncid) == NC_NOERR);
        REQUIRE(nc_put_var_double(ncid, var, &value) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };
    put("main_rotor_radius_meters", 5.334);
    put("main_rotor_tip_speed_meters_per_sec", 230.7);
    put("vehicle_weight_newtons", 22064.9625);
    {
        // The shipped database records its density, and the sphere carries it: take it away.
        int ncid = 0, var = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        if (nc_inq_varid(ncid, "air_density_kg_m3", &var) == NC_NOERR)
        {
            REQUIRE(nc_redef(ncid) == NC_NOERR);
            REQUIRE(nc_rename_var(ncid, var, "no_density") == NC_NOERR);
            REQUIRE(nc_enddef(ncid) == NC_NOERR);
        }
        REQUIRE(nc_close(ncid) == NC_NOERR);
    }
    // Without the density, no vehicle: the default vehicle file stands, and an
    // operations row with none (an empty file) is refused.
    REQUIRE(!database_vehicle(Database(path), path));
    REQUIRE(!database_records_vehicle(path));
    {
        const auto chosen = choose_vehicle(Database(path), path, "databases/S-76D.json", false);
        REQUIRE((!chosen.from_database && chosen.source == "databases/S-76D.json"));
    }
    REQUIRE_THROWS_WITH(choose_vehicle(Database(path), path, "", false),
            Catch::Matchers::ContainsSubstring("records no vehicle at its root"));

    // A recorded density that is not a number is a corrupt record, not a missing one.
    put("air_density_kg_m3", std::numeric_limits<double>::quiet_NaN());
    REQUIRE(database_records_vehicle(path));
    REQUIRE_THROWS_WITH(database_vehicle(Database(path), path), Catch::Matchers::ContainsSubstring("but not all of it"));
    put("air_density_kg_m3", 1.07);
    {
        // The build temperature and pressure are taken without a build humidity.
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        for (const auto& [name, value] : {std::pair {"build_temperature_K", 280.0}, {"build_pressure_kPa", 95.0}})
            REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, name, NC_DOUBLE, 1, &value) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
        const auto partial = database_vehicle(Database(path), path);
        REQUIRE((partial && partial->atmosphere.temperature == 280.0 && partial->atmosphere.pressure == 95.0));
        REQUIRE((partial->temperature_given && partial->pressure_given && !partial->humidity_given));
    }
    {
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        for (const auto& [name, value] : {std::pair {"build_temperature_K", 288.15},
                     {"build_pressure_kPa", 99.5}, {"build_relative_humidity_percent", 70.0}})
            REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, name, NC_DOUBLE, 1, &value) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    }
    REQUIRE(database_records_vehicle(path));
    const auto vehicle = database_vehicle(Database(path), path);
    REQUIRE(vehicle);
    REQUIRE(vehicle->radius == 5.334);
    REQUIRE(vehicle->tip_speed == 230.7);
    REQUIRE(vehicle->weight == 22064.9625);
    REQUIRE(vehicle->rho == 1.07);
    REQUIRE(vehicle->atmosphere.temperature == 288.15);
    REQUIRE(vehicle->atmosphere.pressure == 99.5);
    REQUIRE((vehicle->temperature_given && vehicle->pressure_given));
    // The build day's humidity is not this prediction's: left unset, so the
    // spectral path refuses to assume it.
    REQUIRE(!vehicle->humidity_given);
    REQUIRE(vehicle->atmosphere.relative_humidity == dimensional_data {}.atmosphere.relative_humidity);

    // Without -v the database's; with -v the file, whatever the database says.
    const auto own = choose_vehicle(Database(path), path, "databases/S-76D.json", false);
    REQUIRE((own.from_database && own.vehicle.rho == 1.07));
    REQUIRE(own.source == path + " (its root vehicle)");
    const auto given = choose_vehicle(Database(path), path, "databases/S-76D.json", true);
    REQUIRE((!given.from_database && given.source == "databases/S-76D.json" && given.vehicle.rho != 1.07));

    // An exported sphere carries the density with the rotor and the weight, so it
    // reloads to the same vehicle.
    {
        const auto exported = (std::filesystem::temp_directory_path() / "niceops_root_vehicle_export.nod").string();
        write_sphere(Database(path).interpolate_sphere(0.15, -4.0, 0.006), exported);
        const auto reloaded = database_vehicle(Database(exported), exported);
        REQUIRE(reloaded);
        REQUIRE((reloaded->radius == 5.334 && reloaded->tip_speed == 230.7 && reloaded->weight == 22064.9625
                && reloaded->rho == 1.07));
        std::filesystem::remove(exported);
    }

    // A recorded vehicle that cannot be one is refused, not used or passed over.
    put("air_density_kg_m3", 0.0);
    REQUIRE_THROWS_WITH(database_vehicle(Database(path), path), Catch::Matchers::ContainsSubstring("not one that can fly"));
    put("air_density_kg_m3", 1070.0);        // g/m^3
    REQUIRE_THROWS_WITH(database_vehicle(Database(path), path), Catch::Matchers::ContainsSubstring("which is not air"));
    put("air_density_kg_m3", 1.07);
    {
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        const double pascals = 99500.0;        // kPa written as Pa
        REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "build_pressure_kPa", NC_DOUBLE, 1, &pascals) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    }
    REQUIRE_THROWS_WITH(database_vehicle(Database(path), path), Catch::Matchers::ContainsSubstring("the vehicle it records"));
    std::filesystem::remove(path);
}

TEST_CASE("a database of bands other than one-third octaves is refused", "[sphere_database]")
{
    // panam records the bands it built from (band_type).  NICEOPS's weighting,
    // absorption and EPNL take one-third octaves; a 1/12-octave, narrowband or
    // pure-tone database is refused, one that says third_octave read.
    const auto sphere = test::demo_database().interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_band_type.nod").string();
    write_sphere(sphere, path);
    auto set_band_type = [&](const std::string& value) {
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "band_type", value.size(), value.c_str()) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };
    set_band_type("third_octave");
    REQUIRE(Database(path).root_attributes().at("band_type") == "third_octave");
    set_band_type("twelfth_octave");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("band_type 'twelfth_octave'"));
    std::filesystem::remove(path);
}

TEST_CASE("Spectra survive interpolation and re-export", "[sphere_database]")
{
    // Spectra are optional, and none of the shipped databases has any.
    const Database& plain = test::demo_database();
    REQUIRE(!plain.has_spectra());
    auto plain_sphere = plain.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE(plain_sphere.frequencies.empty());
    REQUIRE(plain_sphere.amplitudes.empty());

    // Build one that does have them, by attaching a synthetic spectrum to an
    // interpolated sphere and writing it out.  A real spectral database comes
    // from panam; this keeps the read/blend/write path covered without one.
    const std::size_t bands = 4;
    plain_sphere.frequencies = {100.0, 200.0, 400.0, 800.0};
    plain_sphere.amplitudes.resize(plain_sphere.cells.size() * bands);
    for (std::size_t cell = 0; cell < plain_sphere.cells.size(); cell++)
    {
        for (std::size_t band = 0; band < bands; band++)
        {
            // Something cell- and band-dependent, so a transposed or shifted
            // read shows up rather than canceling out.
            plain_sphere.amplitudes[cell * bands + band]
                    = 50.0 + 0.01 * static_cast<double>(cell) + static_cast<double>(band);
        }
    }

    const auto path = (std::filesystem::temp_directory_path() / "niceops_spectra_test.nod").string();
    write_sphere(plain_sphere, path);

    Database reloaded(path);
    REQUIRE(reloaded.has_spectra());
    auto round_tripped = reloaded.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE(round_tripped.frequencies == plain_sphere.frequencies);
    REQUIRE(round_tripped.amplitudes.size() == plain_sphere.amplitudes.size());
    // One sphere, so the blend is a copy: every band at every cell must come
    // back exactly as written.
    double worst = 0.0;
    for (std::size_t i = 0; i < round_tripped.amplitudes.size(); i++)
        worst = std::max(worst, std::fabs(round_tripped.amplitudes[i] - plain_sphere.amplitudes[i]));
    REQUIRE(worst < 1e-9);

    std::filesystem::remove(path);
}

TEST_CASE("a database with no condition groups is refused, not crashed", "[sphere_database]")
{
    // Every field the constructor fills comes out of the loop over the groups.
    // With none, the loop never ran and the tail of the constructor read an
    // uninitialized sphere radius and dereferenced max_element's end() on the
    // empty condition lists.  That segfaulted, with nothing on stderr, after a
    // log that looked like a successful load.
    const auto path = (std::filesystem::temp_directory_path() / "niceops_no_groups.nod").string();

    int file = 0;
    REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    int scalar_dim = 0;
    REQUIRE(nc_def_dim(file, "scalar", 1, &scalar_dim) == NC_NOERR);
    int same_grid = 0;
    REQUIRE(nc_def_var(file, "same_grid", NC_SHORT, 1, &scalar_dim, &same_grid) == NC_NOERR);
    int version = 0;
    REQUIRE(nc_def_var(file, "database_version", NC_INT, 1, &scalar_dim, &version) == NC_NOERR);
    REQUIRE(nc_enddef(file) == NC_NOERR);
    const short one = 1;
    const int one_int = 1;
    const std::size_t start = 0, count = 1;
    REQUIRE(nc_put_vara_short(file, same_grid, &start, &count, &one) == NC_NOERR);
    REQUIRE(nc_put_vara_int(file, version, &start, &count, &one_int) == NC_NOERR);
    REQUIRE(nc_close(file) == NC_NOERR);

    REQUIRE_THROWS_AS(Database(path), std::runtime_error);
    std::filesystem::remove(path);
}

namespace {

// Writes a minimal .nod with one group per (advance_ratio, flight_path_angle,
// thrust_coefficient, dBA) condition, each a uniform 2x2 (phi, theta) sphere
// (dBA and EAA=0 the same at every channel) -- enough for a real GridAxis on
// both axes without needing to hand-verify any phi/theta interpolation
// arithmetic, which is not what these tests are about. radius is always
// sphere_radius_m, so eval() at range == radius has spreading_loss == 0 and
// (EAA == 0) excess_attenuation == 0, leaving ground_level == sphere_level +
// level_correction_db exactly -- the cleanest point to query panam's
// load-factor scaling law against.
std::string write_fixed_load_factor_test_database(const std::string& name,
        const std::vector<std::array<double, 4>>& conditions, bool fixed_load_factor,
        double sphere_radius_m = 30.48, nc_type storage = NC_DOUBLE, double sphere_1_phi_shift = 0.0,
        double first_channel_eaa = 0.0)
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    int file = 0;
    REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    int scalar_dim = 0;
    REQUIRE(nc_def_dim(file, "scalar", 1, &scalar_dim) == NC_NOERR);
    int same_grid_var = 0, version_var = 0, flag_var = 0;
    REQUIRE(nc_def_var(file, "same_grid", NC_SHORT, 1, &scalar_dim, &same_grid_var) == NC_NOERR);
    REQUIRE(nc_def_var(file, "database_version", NC_INT, 1, &scalar_dim, &version_var) == NC_NOERR);
    REQUIRE(nc_def_var(file, "fixed_load_factor", NC_SHORT, 1, &scalar_dim, &flag_var) == NC_NOERR);

    struct GroupVars
    {
        int group, radius, scale, mu, gamma, ct, phi, theta, dba, eaa;
    };
    // Full-sphere coverage (every phi x every theta), or direction_bounds'
    // padding logic legitimately leaves bins this fixture never touches at
    // -infinity -- correct (a direction with no nearby grid data cannot be
    // bounded), but wrong for a test that wants to sweep observers broadly.
    // A real AAM sphere always covers the whole range for the same reason.
    const std::vector<double> phis = {-90.0, -30.0, 30.0, 90.0};
    const std::vector<double> thetas = {0.0, 60.0, 120.0, 180.0};
    const std::size_t n_channels = phis.size() * thetas.size();

    std::vector<GroupVars> groups;
    for (std::size_t i = 0; i < conditions.size(); i++)
    {
        int group = 0;
        REQUIRE(nc_def_grp(file, ("sphere" + std::to_string(i)).c_str(), &group) == NC_NOERR);
        int radii_dim = 0, condition_dim = 0, channel_dim = 0;
        REQUIRE(nc_def_dim(group, "radii", 1, &radii_dim) == NC_NOERR);
        REQUIRE(nc_def_dim(group, "condition", 1, &condition_dim) == NC_NOERR);
        REQUIRE(nc_def_dim(group, "channels", n_channels, &channel_dim) == NC_NOERR);
        GroupVars v {group, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        REQUIRE(nc_def_var(group, "radius", storage, 1, &radii_dim, &v.radius) == NC_NOERR);
        REQUIRE(nc_def_var(group, "rotor_scale", storage, 1, &condition_dim, &v.scale) == NC_NOERR);
        REQUIRE(nc_def_var(group, "advance_ratio", storage, 1, &condition_dim, &v.mu) == NC_NOERR);
        REQUIRE(nc_def_var(group, "flight_path_angle", storage, 1, &condition_dim, &v.gamma)
                == NC_NOERR);
        REQUIRE(nc_def_var(group, "thrust_coefficient", storage, 1, &condition_dim, &v.ct)
                == NC_NOERR);
        REQUIRE(nc_def_var(group, "phi", storage, 1, &channel_dim, &v.phi) == NC_NOERR);
        REQUIRE(nc_def_var(group, "theta", storage, 1, &channel_dim, &v.theta) == NC_NOERR);
        REQUIRE(nc_def_var(group, "dBA", storage, 1, &channel_dim, &v.dba) == NC_NOERR);
        REQUIRE(nc_def_var(group, "EAA", storage, 1, &channel_dim, &v.eaa) == NC_NOERR);
        groups.push_back(v);
    }
    REQUIRE(nc_enddef(file) == NC_NOERR);

    const short one = 1;
    const short flag = fixed_load_factor ? 1 : 0;
    const int version = 1;
    REQUIRE(nc_put_var_short(file, same_grid_var, &one) == NC_NOERR);
    REQUIRE(nc_put_var_int(file, version_var, &version) == NC_NOERR);
    REQUIRE(nc_put_var_short(file, flag_var, &flag) == NC_NOERR);

    const double scale = 1.0;
    std::vector<double> phi_channel, theta_channel;
    for (double p : phis)
        for (double t : thetas)
        {
            phi_channel.push_back(p);
            theta_channel.push_back(t);
        }
    for (std::size_t i = 0; i < conditions.size(); i++)
    {
        const auto& v = groups[i];
        // Uniform across every channel: these tests are about the
        // load-factor correction, not phi/theta interpolation, so the base
        // level is the same everywhere on a given condition's sphere.
        std::vector<double> eaa(n_channels, 0.0);
        if (i == 0)
            eaa[0] = first_channel_eaa;
        const std::vector<double> dba(n_channels, conditions[i][3]);
        REQUIRE(nc_put_var_double(v.group, v.radius, &sphere_radius_m) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.scale, &scale) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.mu, &conditions[i][0]) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.gamma, &conditions[i][1]) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.ct, &conditions[i][2]) == NC_NOERR);
        std::vector<double> labels = phi_channel;
        if (i == 1)
            for (double& label : labels)
                label += sphere_1_phi_shift;
        REQUIRE(nc_put_var_double(v.group, v.phi, labels.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.theta, theta_channel.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.dba, dba.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.eaa, eaa.data()) == NC_NOERR);
    }
    REQUIRE(nc_close(file) == NC_NOERR);
    return path;
}

// Three conditions at a shared reference CT, forming a non-degenerate
// triangle in (mu, gamma) so blend_at() has a real 2D locate to walk rather
// than the single-point nearest-condition fallback.
constexpr double test_ct_reference = 0.005;
const std::vector<std::array<double, 4>> fixed_load_factor_conditions = {
    {0.0, 0.0, test_ct_reference, 100.0},
    {1.0, 0.0, test_ct_reference, 110.0},
    {0.0, 1.0, test_ct_reference, 120.0},
};

// Writes a minimal .nod with one group per (advance_ratio, flight_path_angle,
// thrust_coefficient, dBA) condition, every condition sharing the same 4x4
// (phi, theta) sphere and, when with_spectrum, the same 2 frequency bands --
// the case shared_grid_and_frequency is meant to deduplicate.  When
// shared_grid_and_frequency is true, phi/theta/frequency are written once at
// the root and every group's dBA/EAA/amplitude resolve them by inheriting the
// root's dimensions (a plain netCDF4 group scoping rule), exactly as panam's
// writer does; when false, every group carries its own copies, so a test can
// build both forms of the same conditions and require identical eval()
// results between them.
//
// Two options for the blend and layout tests: channel_dba(condition, channel),
// when given, sets each channel's dBA (use -inf for a direction ambient gating
// emptied); reverse_phi_rows lays the channels -- and so the amplitude rows --
// out with phi descending, the way panam's unsorted completion order arrives,
// and writes each amplitude as 200 + that row's phi + 10 * band so a test can
// see which direction every spectrum landed in.  bands and cell_amplitude(condition,
// cell, band) replace the two bands and their levels.
std::string write_shared_grid_test_database(const std::string& name,
        const std::vector<std::array<double, 4>>& conditions, bool shared_grid_and_frequency,
        bool with_spectrum, double sphere_radius_m = 30.48,
        std::function<double(std::size_t, std::size_t)> channel_dba = {},
        bool reverse_phi_rows = false, std::vector<double> bands = {500.0, 2000.0},
        std::function<double(std::size_t, std::size_t, std::size_t)> cell_amplitude = {},
        std::vector<double> phis = {-90.0, -30.0, 30.0, 90.0}, std::vector<double> thetas = {0.0, 60.0, 120.0, 180.0})
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    int file = 0;
    REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    int scalar_dim = 0;
    REQUIRE(nc_def_dim(file, "scalar", 1, &scalar_dim) == NC_NOERR);
    int same_grid_var = 0, version_var = 0, shared_var = 0, fixed_lf_var = 0;
    REQUIRE(nc_def_var(file, "same_grid", NC_SHORT, 1, &scalar_dim, &same_grid_var) == NC_NOERR);
    // These fixtures give every sphere one thrust coefficient, which is what a
    // fixed_load_factor database is.  Written without the flag, the thrust axis
    // normalized 0/0 and the triangulation was built on NaN -- the loader now
    // refuses that, so the flag says what the fixture is.
    REQUIRE(nc_def_var(file, "fixed_load_factor", NC_SHORT, 1, &scalar_dim, &fixed_lf_var) == NC_NOERR);
    REQUIRE(nc_def_var(file, "database_version", NC_INT, 1, &scalar_dim, &version_var) == NC_NOERR);
    REQUIRE(nc_def_var(file, "shared_grid_and_frequency", NC_SHORT, 1, &scalar_dim, &shared_var)
            == NC_NOERR);

    const std::size_t n_channels = phis.size() * thetas.size();
    std::vector<double> phi_channel, theta_channel;
    std::vector<double> row_phis = phis;
    if (reverse_phi_rows)
        std::reverse(row_phis.begin(), row_phis.end());
    for (double p : row_phis)
        for (double t : thetas)
        {
            phi_channel.push_back(p);
            theta_channel.push_back(t);
        }

    int root_channels_dim = 0, root_phi_var = 0, root_theta_var = 0;
    int root_frequency_dim = 0, root_frequency_var = 0, root_phi_dim = 0, root_theta_dim = 0;
    if (shared_grid_and_frequency)
    {
        REQUIRE(nc_def_dim(file, "channels", n_channels, &root_channels_dim) == NC_NOERR);
        REQUIRE(nc_def_var(file, "phi", NC_DOUBLE, 1, &root_channels_dim, &root_phi_var)
                == NC_NOERR);
        REQUIRE(nc_def_var(file, "theta", NC_DOUBLE, 1, &root_channels_dim, &root_theta_var)
                == NC_NOERR);
        if (with_spectrum)
        {
            REQUIRE(nc_def_dim(file, "frequency", bands.size(), &root_frequency_dim)
                    == NC_NOERR);
            REQUIRE(nc_def_var(file, "frequency", NC_DOUBLE, 1, &root_frequency_dim,
                    &root_frequency_var) == NC_NOERR);
            REQUIRE(nc_def_dim(file, "PHI", phis.size(), &root_phi_dim) == NC_NOERR);
            REQUIRE(nc_def_dim(file, "THETA", thetas.size(), &root_theta_dim) == NC_NOERR);
        }
    }

    struct GroupVars
    {
        int group, radius, scale, mu, gamma, ct, phi, theta, dba, eaa, frequency, amplitude;
    };
    std::vector<GroupVars> groups;
    for (std::size_t i = 0; i < conditions.size(); i++)
    {
        int group = 0;
        REQUIRE(nc_def_grp(file, ("sphere" + std::to_string(i)).c_str(), &group) == NC_NOERR);
        int radii_dim = 0, condition_dim = 0;
        REQUIRE(nc_def_dim(group, "radii", 1, &radii_dim) == NC_NOERR);
        REQUIRE(nc_def_dim(group, "condition", 1, &condition_dim) == NC_NOERR);
        GroupVars v {group, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        REQUIRE(nc_def_var(group, "radius", NC_DOUBLE, 1, &radii_dim, &v.radius) == NC_NOERR);
        REQUIRE(nc_def_var(group, "rotor_scale", NC_DOUBLE, 1, &condition_dim, &v.scale) == NC_NOERR);
        REQUIRE(nc_def_var(group, "advance_ratio", NC_DOUBLE, 1, &condition_dim, &v.mu) == NC_NOERR);
        REQUIRE(nc_def_var(group, "flight_path_angle", NC_DOUBLE, 1, &condition_dim, &v.gamma)
                == NC_NOERR);
        REQUIRE(nc_def_var(group, "thrust_coefficient", NC_DOUBLE, 1, &condition_dim, &v.ct)
                == NC_NOERR);
        int channel_dim = root_channels_dim;
        if (!shared_grid_and_frequency)
        {
            REQUIRE(nc_def_dim(group, "channels", n_channels, &channel_dim) == NC_NOERR);
            REQUIRE(nc_def_var(group, "phi", NC_DOUBLE, 1, &channel_dim, &v.phi) == NC_NOERR);
            REQUIRE(nc_def_var(group, "theta", NC_DOUBLE, 1, &channel_dim, &v.theta) == NC_NOERR);
        }
        REQUIRE(nc_def_var(group, "dBA", NC_DOUBLE, 1, &channel_dim, &v.dba) == NC_NOERR);
        REQUIRE(nc_def_var(group, "EAA", NC_DOUBLE, 1, &channel_dim, &v.eaa) == NC_NOERR);
        if (with_spectrum)
        {
            int frequency_dim = root_frequency_dim, phi_dim = root_phi_dim,
                theta_dim = root_theta_dim;
            if (!shared_grid_and_frequency)
            {
                REQUIRE(nc_def_dim(group, "frequency", bands.size(), &frequency_dim) == NC_NOERR);
                REQUIRE(nc_def_dim(group, "PHI", phis.size(), &phi_dim) == NC_NOERR);
                REQUIRE(nc_def_dim(group, "THETA", thetas.size(), &theta_dim) == NC_NOERR);
                REQUIRE(nc_def_var(group, "frequency", NC_DOUBLE, 1, &frequency_dim,
                        &v.frequency) == NC_NOERR);
            }
            const int amplitude_dims[3] = {phi_dim, theta_dim, frequency_dim};
            REQUIRE(nc_def_var(group, "amplitude", NC_DOUBLE, 3, amplitude_dims, &v.amplitude)
                    == NC_NOERR);
        }
        groups.push_back(v);
    }
    REQUIRE(nc_enddef(file) == NC_NOERR);

    const short one = 1;
    const short shared_flag = shared_grid_and_frequency ? 1 : 0;
    const int version = 1;
    REQUIRE(nc_put_var_short(file, same_grid_var, &one) == NC_NOERR);
    REQUIRE(nc_put_var_int(file, version_var, &version) == NC_NOERR);
    REQUIRE(nc_put_var_short(file, shared_var, &shared_flag) == NC_NOERR);
    {
        bool constant_ct = conditions.size() > 1;
        for (const auto& condition : conditions)
            constant_ct = constant_ct && condition[2] == conditions.front()[2];
        const short fixed_flag = constant_ct ? 1 : 0;
        REQUIRE(nc_put_var_short(file, fixed_lf_var, &fixed_flag) == NC_NOERR);
    }
    if (shared_grid_and_frequency)
    {
        REQUIRE(nc_put_var_double(file, root_phi_var, phi_channel.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(file, root_theta_var, theta_channel.data()) == NC_NOERR);
        if (with_spectrum)
            REQUIRE(nc_put_var_double(file, root_frequency_var, bands.data()) == NC_NOERR);
    }

    const double scale = 1.0;
    for (std::size_t i = 0; i < conditions.size(); i++)
    {
        const auto& v = groups[i];
        const std::vector<double> eaa(n_channels, 0.0);
        std::vector<double> dba(n_channels, conditions[i][3]);
        if (channel_dba)
            for (std::size_t c = 0; c < n_channels; c++)
                dba[c] = channel_dba(i, c);
        REQUIRE(nc_put_var_double(v.group, v.radius, &sphere_radius_m) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.scale, &scale) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.mu, &conditions[i][0]) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.gamma, &conditions[i][1]) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.ct, &conditions[i][2]) == NC_NOERR);
        if (!shared_grid_and_frequency)
        {
            REQUIRE(nc_put_var_double(v.group, v.phi, phi_channel.data()) == NC_NOERR);
            REQUIRE(nc_put_var_double(v.group, v.theta, theta_channel.data()) == NC_NOERR);
        }
        REQUIRE(nc_put_var_double(v.group, v.dba, dba.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.eaa, eaa.data()) == NC_NOERR);
        if (with_spectrum)
        {
            if (!shared_grid_and_frequency)
                REQUIRE(nc_put_var_double(v.group, v.frequency, bands.data()) == NC_NOERR);
            // Distinguishable per condition and per band, uniform over phi/theta
            // (this test is about grid/frequency dedup, not spatial variation).
            std::vector<double> amplitude(phis.size() * thetas.size() * bands.size());
            for (std::size_t cell = 0; cell < phis.size() * thetas.size(); cell++)
                for (std::size_t band = 0; band < bands.size(); band++)
                    amplitude[cell * bands.size() + band] = cell_amplitude
                            ? cell_amplitude(i, cell, band)
                            : reverse_phi_rows
                            ? 200.0 + phi_channel[cell] + 10.0 * static_cast<double>(band)
                            : conditions[i][3] + 10.0 * static_cast<double>(band);
            REQUIRE(nc_put_var_double(v.group, v.amplitude, amplitude.data()) == NC_NOERR);
        }
    }
    REQUIRE(nc_close(file) == NC_NOERR);
    return path;
}

// A single condition on a 4x4 sphere with one channel's dBA at -inf, the way
// ambient gating legitimately empties a direction.  self_test() re-reads
// this raw value from the file to compare against eval(), so it has to know
// eval() can only ever answer no_energy_floor_db for it, never -inf itself.
std::string write_test_database_with_silent_direction(const std::string& name)
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    int file = 0;
    REQUIRE(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &file) == NC_NOERR);
    int scalar_dim = 0;
    REQUIRE(nc_def_dim(file, "scalar", 1, &scalar_dim) == NC_NOERR);
    int same_grid_var = 0;
    REQUIRE(nc_def_var(file, "same_grid", NC_SHORT, 1, &scalar_dim, &same_grid_var) == NC_NOERR);

    int group = 0;
    REQUIRE(nc_def_grp(file, "sphere0", &group) == NC_NOERR);
    int radii_dim = 0, condition_dim = 0, channel_dim = 0;
    REQUIRE(nc_def_dim(group, "radii", 1, &radii_dim) == NC_NOERR);
    REQUIRE(nc_def_dim(group, "condition", 1, &condition_dim) == NC_NOERR);
    const std::vector<double> phis = {-90.0, -30.0, 30.0, 90.0};
    const std::vector<double> thetas = {0.0, 60.0, 120.0, 180.0};
    const std::size_t n_channels = phis.size() * thetas.size();
    REQUIRE(nc_def_dim(group, "channels", n_channels, &channel_dim) == NC_NOERR);
    int radius_var = 0, scale_var = 0, mu_var = 0, gamma_var = 0, ct_var = 0, phi_var = 0,
        theta_var = 0, dba_var = 0, eaa_var = 0;
    REQUIRE(nc_def_var(group, "radius", NC_DOUBLE, 1, &radii_dim, &radius_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "rotor_scale", NC_DOUBLE, 1, &condition_dim, &scale_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "advance_ratio", NC_DOUBLE, 1, &condition_dim, &mu_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "flight_path_angle", NC_DOUBLE, 1, &condition_dim, &gamma_var)
            == NC_NOERR);
    REQUIRE(nc_def_var(group, "thrust_coefficient", NC_DOUBLE, 1, &condition_dim, &ct_var)
            == NC_NOERR);
    REQUIRE(nc_def_var(group, "phi", NC_DOUBLE, 1, &channel_dim, &phi_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "theta", NC_DOUBLE, 1, &channel_dim, &theta_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "dBA", NC_DOUBLE, 1, &channel_dim, &dba_var) == NC_NOERR);
    REQUIRE(nc_def_var(group, "EAA", NC_DOUBLE, 1, &channel_dim, &eaa_var) == NC_NOERR);
    REQUIRE(nc_enddef(file) == NC_NOERR);

    const short one = 1;
    REQUIRE(nc_put_var_short(file, same_grid_var, &one) == NC_NOERR);
    const double radius = 30.48, scale = 1.0, mu = 0.0, gamma = 0.0, ct = 0.005;
    REQUIRE(nc_put_var_double(group, radius_var, &radius) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, scale_var, &scale) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, mu_var, &mu) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, gamma_var, &gamma) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, ct_var, &ct) == NC_NOERR);
    std::vector<double> phi_channel, theta_channel;
    for (double p : phis)
        for (double t : thetas)
        {
            phi_channel.push_back(p);
            theta_channel.push_back(t);
        }
    REQUIRE(nc_put_var_double(group, phi_var, phi_channel.data()) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, theta_var, theta_channel.data()) == NC_NOERR);
    std::vector<double> dba(n_channels, 100.0);
    dba[0] = -std::numeric_limits<double>::infinity();
    const std::vector<double> eaa(n_channels, 0.0);
    REQUIRE(nc_put_var_double(group, dba_var, dba.data()) == NC_NOERR);
    REQUIRE(nc_put_var_double(group, eaa_var, eaa.data()) == NC_NOERR);
    REQUIRE(nc_close(file) == NC_NOERR);
    return path;
}

} // namespace

TEST_CASE("fixed_load_factor: query at or below the reference applies no correction",
        "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_no_correction.nod", fixed_load_factor_conditions, true);
    Database db(path);

    // At (mu=0, gamma=0) the blend lands on condition 0 alone -- "a sphere
    // exported at an operating condition the database already holds comes
    // back bit-for-bit as that sphere's own data" (interpolate_sphere's own
    // comment) -- so this is dBA=100.0 exactly, with no interpolation
    // arithmetic to account for.
    for (double ct : {test_ct_reference * 0.2, test_ct_reference * 0.5, test_ct_reference})
    {
        const auto blend = db.blend_at(0.0, 0.0, ct);
        REQUIRE(blend.level_correction_db == 0.0);
        // range == radius: spreading_loss and (EAA == 0) excess_attenuation
        // both vanish, so eval() is exactly the stored level.
        REQUIRE(approx_equal(db.eval(db.sphere_radius(), 0.0, 90.0, blend), 100.0));
    }
    std::filesystem::remove(path);
}

TEST_CASE("fixed_load_factor: query above the reference scales by 20*log10(load factor)",
        "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_correction.nod", fixed_load_factor_conditions, true);
    Database db(path);

    for (double load_factor : {1.1, 2.0, 5.0, 50.0}) // no upper bound, by design
    {
        const double ct = test_ct_reference * load_factor;
        const auto blend = db.blend_at(0.0, 0.0, ct);
        const double expected = 20.0 * std::log10(load_factor);
        REQUIRE(approx_equal(blend.level_correction_db, expected));
        REQUIRE(approx_equal(db.eval(db.sphere_radius(), 0.0, 90.0, blend), 100.0 + expected));
    }
    std::filesystem::remove(path);
}

TEST_CASE("source coverage distinguishes clamping from analytic load scaling", "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_source_coverage.nod", fixed_load_factor_conditions, true);
    Database db(path);
    const auto inside = db.blend_at(0.0, 0.0, test_ct_reference);
    CHECK_FALSE(inside.advance_ratio_clamped);
    CHECK_FALSE(inside.flight_path_angle_clamped);
    CHECK_FALSE(inside.thrust_coefficient_clamped);
    const auto outside = db.blend_at(-0.1, 1.1, 2.0 * test_ct_reference);
    CHECK(outside.advance_ratio_clamped);
    CHECK(outside.flight_path_angle_clamped);
    CHECK_FALSE(outside.thrust_coefficient_clamped);
    CHECK(outside.level_correction_db > 0.0);
    const auto boundary = db.blend_at(0.0, 1.0, 2.0 * test_ct_reference);
    CHECK_FALSE(boundary.advance_ratio_clamped);
    CHECK_FALSE(boundary.flight_path_angle_clamped);
    CHECK(db.eval(db.sphere_radius(), 0.0, 90.0, outside)
            == db.eval(db.sphere_radius(), 0.0, 90.0, boundary));
    std::filesystem::remove(path);
}

namespace
{
// Gives group "sphere<i>" of an existing test database the condition_origin
// attribute origins[i] (none where it is empty), as panam writes it.
void set_condition_origins(const std::string& path, const std::vector<std::string>& origins)
{
    int file = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &file) == NC_NOERR);
    REQUIRE(nc_redef(file) == NC_NOERR);
    for (std::size_t i = 0; i < origins.size(); i++)
    {
        if (origins[i].empty())
            continue;
        int group = 0;
        REQUIRE(nc_inq_ncid(file, ("sphere" + std::to_string(i)).c_str(), &group) == NC_NOERR);
        REQUIRE(nc_put_att_text(group, NC_GLOBAL, "condition_origin", origins[i].size(), origins[i].c_str())
                == NC_NOERR);
    }
    REQUIRE(nc_close(file) == NC_NOERR);
}
} // namespace

TEST_CASE("condition_origin: absent is measured, and a blend's weight sums by origin", "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_condition_origin.nod", fixed_load_factor_conditions, true);
    {
        Database db(path);
        for (std::size_t i = 0; i < db.condition_count(); i++)
            CHECK(db.origin(i) == ConditionOrigin::measured);
        const auto weights = db.origin_weights(db.blend_at(0.25, 0.25, test_ct_reference));
        CHECK(weights[0] == Catch::Approx(1.0));
    }
    // Sphere 1 (mu 1) extended, sphere 2 (gamma 1) a synthesized hover; sphere 0
    // says nothing and stays measured.
    set_condition_origins(path, {"", "extended_flight_path_angle", "synthesized_hover"});
    Database db(path);
    CHECK(db.origin(0) == ConditionOrigin::measured);
    CHECK(db.origin(1) == ConditionOrigin::extended_flight_path_angle);
    CHECK(db.origin(2) == ConditionOrigin::synthesized_hover);
    // Inside the triangle the barycentric weights are 1 - mu - gamma, mu, gamma.
    const auto weights = db.origin_weights(db.blend_at(0.25, 0.5, test_ct_reference));
    CHECK(weights[0] == Catch::Approx(0.25));
    CHECK(weights[1] == Catch::Approx(0.25));
    CHECK(weights[2] == Catch::Approx(0.5));
    std::filesystem::remove(path);
}

TEST_CASE("condition_origin: without it, the spheres a builder makes are guessed", "[sphere_database]")
{
    // A hover at mu 0; three spheres sharing the steepest angle exactly, as
    // copies carried there do; two at the shallowest, which flown spheres can.
    const std::vector<std::array<double, 4>> conditions = {
            {0.0, -3.0, test_ct_reference, 100.0}, {0.1, -24.0, test_ct_reference, 100.0},
            {0.2, -24.0, test_ct_reference, 100.0}, {0.3, -24.0, test_ct_reference, 100.0},
            {0.1, 6.0, test_ct_reference, 100.0}, {0.3, 6.0, test_ct_reference, 100.0},
            {0.2, -5.0, test_ct_reference, 100.0}};
    const auto path = write_fixed_load_factor_test_database("niceops_condition_origin_guess.nod", conditions, true);
    {
        Database db(path);
        CHECK_FALSE(db.records_origins());
        const auto likely = db.likely_origins();
        REQUIRE(likely.size() == conditions.size());
        CHECK(likely[0] == ConditionOrigin::synthesized_hover);
        for (const std::size_t i : {1, 2, 3})
            CHECK(likely[i] == ConditionOrigin::extended_flight_path_angle);
        for (const std::size_t i : {4, 5, 6})
            CHECK(likely[i] == ConditionOrigin::measured);
    }
    // What the database says stands.
    set_condition_origins(path, std::vector<std::string>(conditions.size(), "measured"));
    Database db(path);
    CHECK(db.records_origins());
    for (const auto origin : db.likely_origins())
        CHECK(origin == ConditionOrigin::measured);
    std::filesystem::remove(path);
}

TEST_CASE("condition_origin: a database computed on a grid of angles has none guessed", "[sphere_database]")
{
    // Its ends and its hover are as good as its middle; every run near them warned.
    std::vector<std::array<double, 4>> conditions;
    for (const double angle : {-12.0, -6.0, 0.0, 6.0})
        for (const double mu : {0.0, 0.1, 0.2, 0.3})
            conditions.push_back({mu, angle, test_ct_reference, 100.0});
    const auto path = write_fixed_load_factor_test_database("niceops_condition_origin_grid.nod", conditions, true);
    {
        const Database db(path);
        CHECK_FALSE(db.records_origins());
        for (const auto origin : db.likely_origins())
            CHECK(origin == ConditionOrigin::measured);
    }
    std::filesystem::remove(path);
}

TEST_CASE("condition_origin: a value panam does not write is refused", "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_condition_origin_bad.nod", fixed_load_factor_conditions, true);
    set_condition_origins(path, {"measured", "extrapolated", ""});
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("condition_origin 'extrapolated'"));
    std::filesystem::remove(path);
}

TEST_CASE("the weight a blend gives up to an empty sphere is reported", "[sphere_database]")
{
    // Sphere 0 has nothing measured at theta 0 and 60; the other two are whole.
    const double silent = -std::numeric_limits<double>::infinity();
    const auto path = write_shared_grid_test_database("niceops_empty_share.nod", fixed_load_factor_conditions, true,
            false, 30.48, [&](std::size_t condition, std::size_t channel) {
                return condition == 0 && channel % 4 < 2 ? silent : 100.0;
            });
    Database db(path);
    const auto blend = db.blend_at(0.1, 0.2, test_ct_reference); // weights 0.7, 0.1, 0.2
    CHECK(db.empty_share({0.0, 30.0}, blend) == Catch::Approx(0.7));
    CHECK(db.empty_share({0.0, 90.0}, blend) == Catch::Approx(0.35)); // halfway to theta 120
    CHECK(db.empty_share({0.0, 150.0}, blend) == 0.0);

    // An export above the reference thrust raises the levels, and leaves an
    // empty cell at the floor for its reader to take as empty.
    const auto sphere = db.interpolate_sphere(0.0, 0.0, 1.5 * test_ct_reference);
    std::size_t empty = 0, raised = 0;
    for (const auto& cell : sphere.cells)
    {
        empty += cell.dBA <= -999.0;
        raised += std::fabs(cell.dBA - 100.0 - 20.0 * std::log10(1.5)) < 1e-9;
    }
    CHECK(empty == 8);
    CHECK(empty + raised == sphere.cells.size());
    std::filesystem::remove(path);
}

TEST_CASE("past the ends of a cut theta axis the end cell holds", "[sphere_database]")
{
    // Theta from 20 to 140 only, with a hole beside each end: the D
    // extrapolation through the two ends weighted the corners -0.17 and 1.17,
    // and a hole left the remainder's weights summing to nearly nothing.
    const double silent = -std::numeric_limits<double>::infinity();
    const std::vector<double> thetas = {20.0, 60.0, 100.0, 140.0};
    const auto path = write_shared_grid_test_database("niceops_cut_theta.nod", fixed_load_factor_conditions, true,
            false, 30.48, [&](std::size_t, std::size_t channel) {
                return channel == 0 ? silent : 90.0 + 10.0 * static_cast<double>(channel % 4);
            }, false, {500.0, 2000.0}, {}, {-90.0, -30.0, 30.0, 90.0}, thetas);
    Database db(path);
    const auto blend = db.blend_at(0.0, 0.0, test_ct_reference);
    for (const double phi : {-60.0, -20.0, 0.0, 45.0})
    {
        for (const double theta : {0.0, 5.0, 19.9})
            CHECK(db.eval(db.sphere_radius(), phi, theta, blend) == db.eval(db.sphere_radius(), phi, 20.0, blend));
        for (const double theta : {140.1, 160.0, 180.0})
            CHECK(db.eval(db.sphere_radius(), phi, theta, blend) == db.eval(db.sphere_radius(), phi, 140.0, blend));
    }
    std::filesystem::remove(path);
}

TEST_CASE("fixed_load_factor: the air's density does not scale the load", "[sphere_database]")
{
    // The correction is on thrust, and both C_T are formed with one density.
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_density.nod", fixed_load_factor_conditions, true);
    Database db(path);
    State state {};
    state.CT = test_ct_reference;
    CHECK(state_condition(state, db, true, 2.0, {}, 1.0 / 0.74).thrust_coefficient == test_ct_reference);
    std::filesystem::remove(path);
}

TEST_CASE("fixed_load_factor: cull_range accounts for the correction", "[sphere_database]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_cull.nod", fixed_load_factor_conditions, true);
    Database db(path);

    // A cutoff comfortably above the stored 100 dBA but below the corrected
    // level at 3x load factor (100 + 20*log10(3) ~= 109.5): cull_range must
    // not treat this state as culled at any finite range, or eval() at a
    // range where it is still genuinely audible would be skipped.
    const auto blend = db.blend_at(0.0, 0.0, test_ct_reference * 3.0);
    const double cutoff = 105.0;
    const double range = db.cull_range(blend, cutoff);
    REQUIRE(std::isfinite(range));

    // Sweep ranges out to (and past) the bound and check the invariant
    // cull_range exists to guarantee: eval() must be below cutoff at or
    // beyond it.  (EAA == 0 in this fixture, so level is non-increasing in
    // range and one boundary check would do, but sweeping is what the real
    // DirectionBounds test above does and catches an off-by-factor error
    // the same way.)
    for (double r = range; r <= range * 1.5; r += db.sphere_radius())
        REQUIRE(db.eval(r, 0.0, 90.0, blend) <= cutoff + 1e-9);
    // And it must not be trivially large: just below it, the level this
    // fixture actually has is still above cutoff, so a bound of 0 (or
    // unbounded) would not have been wrong, but would have been useless.
    REQUIRE(db.eval(range * 0.9, 0.0, 90.0, blend) > cutoff);
    std::filesystem::remove(path);
}

TEST_CASE("fixed_load_factor: direction_bounds accounts for varying load factor "
        "at the same (mu, gamma)",
        "[sphere_database]")
{
    // Two states share (mu, gamma) = (0, 0) -- the same 2D blend indices --
    // but query different load factors, which the 2D locate cannot see: this
    // is exactly the case the indices-alone grouping in direction_bounds
    // would have merged, applying one state's correction to both.
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_bounds.nod", fixed_load_factor_conditions, true);
    Database db(path);

    std::vector<Database::SourceState> states;
    for (double load_factor : {1.0, 4.0})
    {
        states.push_back(db.source_state(Vec3(0.0, 0.0, 100.0), Vec3(50.0, 0.0, 0.0),
                Vec3(0.0, 0.0, 1.0), 0.0, 0.0, test_ct_reference * load_factor));
    }
    const auto bounds = db.direction_bounds(states);
    REQUIRE(bounds.usable());

    const double radius = db.sphere_radius();
    for (std::size_t s = 0; s < states.size(); s++)
    {
        for (double x = -300.0; x <= 300.0; x += 37.0)
        {
            for (double y = -300.0; y <= 300.0; y += 41.0)
            {
                const Vec3 observer(x, y, 0.0);
                const Vec3 delta = observer - states[s].position;
                const double squared_range = delta.squaredNorm();
                if (squared_range <= radius * radius)
                    continue;
                const int bin = DirectionBounds::bin(states[s].frame.nose.dot(delta),
                        states[s].frame.normal.dot(delta),
                        states[s].frame.starboard.dot(delta), squared_range);
                const double level = db.level_at_observer(observer, states[s]);
                REQUIRE(bounds.numerator(s, bin)
                        >= std::pow(10.0, 0.1 * level) * squared_range * (1.0 - 1e-9));
            }
        }
    }
    std::filesystem::remove(path);
}

TEST_CASE("fixed_load_factor requires thrust_coefficient to actually be constant",
        "[sphere_database]")
{
    // The flag is trusted for the triangulation (dropping CT from it entirely)
    // but not blindly: a file claiming fixed_load_factor with varying CT would
    // otherwise silently stop scaling correctly rather than fail loudly.
    auto conditions = fixed_load_factor_conditions;
    conditions[1][2] = test_ct_reference * 2.0; // now inconsistent with the others
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_inconsistent.nod", conditions, true);

    REQUIRE_THROWS_AS(Database(path), std::runtime_error);
    std::filesystem::remove(path);
}

TEST_CASE("shared_grid_and_frequency reproduces the per-group form exactly, "
        "levels and spectra alike",
        "[sphere_database]")
{
    const std::vector<std::array<double, 4>> conditions = {
        {0.0, 0.0, 0.005, 100.0},
        {1.0, 0.0, 0.005, 110.0},
        {0.0, 1.0, 0.005, 120.0},
    };
    const auto shared_path = write_shared_grid_test_database(
            "niceops_shared_grid.nod", conditions, true, true);
    const auto per_group_path = write_shared_grid_test_database(
            "niceops_per_group_grid.nod", conditions, false, true);
    Database shared_db(shared_path);
    Database per_group_db(per_group_path);

    for (const auto& c : conditions)
    {
        const auto shared_sphere = shared_db.interpolate_sphere(c[0], c[1], c[2]);
        const auto per_group_sphere = per_group_db.interpolate_sphere(c[0], c[1], c[2]);

        REQUIRE(shared_sphere.phis == per_group_sphere.phis);
        REQUIRE(shared_sphere.thetas == per_group_sphere.thetas);
        REQUIRE(shared_sphere.frequencies == per_group_sphere.frequencies);
        REQUIRE(shared_sphere.cells.size() == per_group_sphere.cells.size());
        for (std::size_t cell = 0; cell < shared_sphere.cells.size(); cell++)
        {
            CHECK(approx_equal(shared_sphere.cells[cell].dBA, per_group_sphere.cells[cell].dBA));
            CHECK(approx_equal(shared_sphere.cells[cell].EAA, per_group_sphere.cells[cell].EAA));
        }
        REQUIRE(shared_sphere.amplitudes.size() == per_group_sphere.amplitudes.size());
        for (std::size_t k = 0; k < shared_sphere.amplitudes.size(); k++)
        {
            CHECK(approx_equal(shared_sphere.amplitudes[k], per_group_sphere.amplitudes[k]));
        }
    }
    std::filesystem::remove(shared_path);
    std::filesystem::remove(per_group_path);
}

TEST_CASE("shared_grid_and_frequency: absent is the same as false (legacy files)",
        "[sphere_database]")
{
    // Every file every other test in this suite loads predates this flag, so
    // this is really just documenting the default rather than adding new
    // coverage: get_int_scalar's own default is what makes it work.
    // Three spheres spanning mu and gamma: two at one gamma left that axis
    // constant, which a database of several spheres is refused for.
    const std::vector<std::array<double, 4>> conditions = {
        {0.0, 0.0, 0.005, 100.0},
        {1.0, 0.0, 0.005, 110.0},
        {0.0, 1.0, 0.005, 120.0},
    };
    const auto path = write_shared_grid_test_database(
            "niceops_no_shared_flag.nod", conditions, false, false);
    Database db(path); // must not throw
    const auto sphere = db.interpolate_sphere(0.0, 0.0, 0.005);
    REQUIRE(approx_equal(sphere.cells[0].dBA, 100.0));
    std::filesystem::remove(path);
}

TEST_CASE("self_test does not flag a direction ambient gating legitimately emptied",
        "[sphere_database]")
{
    // A silent direction is stored as dBA = -inf, and the constructor floors
    // that to no_energy_floor_db so a zero barycentric weight against it
    // cannot produce a NaN (see the member comment). self_test() re-reads
    // the raw file value directly rather than going through that floor, so
    // without the same floor applied to its own comparison it always
    // disagreed with eval() -- found on Be407's real fixed_load_factor
    // database (3399 of 238428 samples), reproduced here on one channel.
    const auto path = write_test_database_with_silent_direction(
            "niceops_self_test_silent_direction.nod");
    Database db(path);
    db.self_test(path); // must not throw
    std::filesystem::remove(path);
}


// ---------------------------------------------------------------------------
// Empty directions drop out of the blends rather than silencing them.

namespace {
const double minus_inf = -std::numeric_limits<double>::infinity();
const std::vector<std::array<double, 4>> uniform_conditions = {
    {0.0, 0.0, 0.005, 100.0},
    {1.0, 0.0, 0.005, 100.0},
    {0.0, 1.0, 0.005, 100.0},
};
// Channel 5 is (phi -30, theta 60): row 1, column 1 of the 4x4 test sphere.
constexpr std::size_t gated_channel = 5;
} // namespace

TEST_CASE("a direction empty in one condition takes the others' level, not silence",
        "[sphere_database][empty]")
{
    // Blending in dB is linear, so before this a third of the weight on the
    // -1000 dB floor put the blended level near -270 dB: a measured direction
    // became silent because one neighboring condition had not measured it.
    const auto path = write_shared_grid_test_database("niceops_empty_one_condition.nod",
            uniform_conditions, false, false, 30.48,
            [](std::size_t condition, std::size_t channel) {
                return condition == 0 && channel == gated_channel ? minus_inf : 100.0;
            });
    Database db(path);
    const auto sphere = db.interpolate_sphere(0.3, 0.3, 0.005); // every condition weighted
    REQUIRE(approx_equal(sphere.cells[gated_channel].dBA, 100.0));
    REQUIRE(approx_equal(sphere.cells[0].dBA, 100.0));
    std::filesystem::remove(path);
}

TEST_CASE("a direction empty in every condition stays empty", "[sphere_database][empty]")
{
    const auto path = write_shared_grid_test_database("niceops_empty_all_conditions.nod",
            uniform_conditions, false, false, 30.48, [](std::size_t, std::size_t channel) {
                return channel == gated_channel ? minus_inf : 100.0;
            });
    Database db(path);
    const auto sphere = db.interpolate_sphere(0.3, 0.3, 0.005);
    REQUIRE(sphere.cells[gated_channel].dBA <= Database::no_energy_floor_db + 1.0);
    std::filesystem::remove(path);
}

TEST_CASE("an empty grid corner drops out of the bilinear step", "[sphere_database][empty]")
{
    // Every condition empty at one grid point, so the empty value reaches the
    // corner stage.  A direction in a cell that touches it must read the same
    // as one in a fully measured cell, the field being 100 dB all round.
    const auto path = write_shared_grid_test_database("niceops_empty_corner.nod",
            uniform_conditions, false, false, 30.48, [](std::size_t, std::size_t channel) {
                return channel == gated_channel ? minus_inf : 100.0;
            });
    Database db(path);
    const double range = 100.0;
    const double touching = db.eval(range, -45.0, 40.0, 0.3, 0.3, 0.005); // cell with (-30, 60)
    const double clear = db.eval(range, 60.0, 150.0, 0.3, 0.3, 0.005);    // (30..90, 120..180)
    REQUIRE(std::isfinite(touching));
    REQUIRE(approx_equal(touching, clear));
    std::filesystem::remove(path);
}

TEST_CASE("nothing empty: the blend is exactly what it always was", "[sphere_database][empty]")
{
    // The empty-aware path only runs when an entry is empty.  Fully measured,
    // querying a condition the database holds returns that condition's value.
    const std::vector<std::array<double, 4>> conditions = {
        {0.0, 0.0, 0.005, 90.0},
        {1.0, 0.0, 0.005, 100.0},
        {0.0, 1.0, 0.005, 110.0},
    };
    const auto path = write_shared_grid_test_database("niceops_empty_none.nod", conditions, false, false);
    Database db(path);
    const auto sphere = db.interpolate_sphere(1.0, 0.0, 0.005);
    REQUIRE(sphere.cells[gated_channel].dBA == 100.0);
    std::filesystem::remove(path);
}

TEST_CASE("spectra land in the direction their channel names, whatever the row order",
        "[sphere_database][spectrum]")
{
    // panam wrote amplitude rows in completion order (lower hemisphere, then
    // the mirrored upper surface), not sorted; read as sorted, every spectrum
    // sat in the wrong direction -- an exported Be407 sphere came back with its
    // lateral asymmetry reversed.  The channels say which row is which.
    for (bool shared : {false, true})
    {
        const auto path = write_shared_grid_test_database(
                shared ? "niceops_reversed_rows_shared.nod" : "niceops_reversed_rows.nod",
                uniform_conditions, shared, true, 30.48, {}, true);
        Database db(path);
        const auto sphere = db.interpolate_sphere(0.0, 0.0, 0.005);
        const std::size_t n_bands = sphere.frequencies.size();
        REQUIRE(n_bands == 2);
        for (std::size_t m = 0; m < sphere.phis.size(); m++)
            for (std::size_t n = 0; n < sphere.thetas.size(); n++)
                for (std::size_t b = 0; b < n_bands; b++)
                    REQUIRE(approx_equal(
                            sphere.amplitudes[(m * sphere.thetas.size() + n) * n_bands + b],
                            200.0 + sphere.phis[m] + 10.0 * static_cast<double>(b)));
        std::filesystem::remove(path);
    }
}

namespace {

// A database of `conditions` as the shared-grid writer lays it out, loaded and
// removed again; returns what loading it said was wrong, or empty.
std::string load_problem_of(const std::string& name,
        const std::vector<std::array<double, 4>>& conditions)
{
    const auto path = write_shared_grid_test_database(name, conditions, false, false);
    std::string problem;
    try
    {
        Database db(path);
    }
    catch (const std::exception& e)
    {
        problem = e.what();
    }
    std::filesystem::remove(path);
    return problem;
}

} // namespace

TEST_CASE("a database whose conditions do not vary is refused, not NaN", "[sphere_database][validation]")
{
    // (x - min) / (max - min) is 0/0 on an axis that does not vary, and the
    // triangulation was built on NaN: every query then returned one arbitrary
    // sphere (114.0 dB at four conditions whose true levels were 100 to 112),
    // silently.  The writer flags equal thrust coefficients as fixed_load_factor,
    // as a real build of reference spheres is.
    const std::vector<std::array<double, 4>> level_flight_only = {
        {0.0, 0.0, 0.004, 100.0}, {0.1, 0.0, 0.004, 105.0}, {0.2, 0.0, 0.004, 110.0},
        {0.0, 0.0, 0.008, 104.0}, {0.1, 0.0, 0.008, 109.0}, {0.2, 0.0, 0.008, 114.0}};
    const auto problem = load_problem_of("niceops_constant_gamma.nod", level_flight_only);
    REQUIRE(problem.find("flight path angle is 0 in all 6 spheres") != std::string::npos);

    const std::vector<std::array<double, 4>> constant_mu = {
        {0.0, 0.0, 0.005, 100.0}, {0.0, 1.0, 0.005, 110.0}, {0.0, 2.0, 0.005, 120.0}};
    REQUIRE(load_problem_of("niceops_constant_mu.nod", constant_mu).find("advance ratio is 0")
            != std::string::npos);

    // A varying set loads.
    const std::vector<std::array<double, 4>> fine = {
        {0.0, 0.0, 0.005, 100.0}, {1.0, 0.0, 0.005, 110.0}, {0.0, 1.0, 0.005, 120.0}};
    REQUIRE(load_problem_of("niceops_varying.nod", fine).empty());
}

TEST_CASE("two spheres at one operating condition are refused", "[sphere_database][validation]")
{
    // The second left a zero-volume simplex in the triangulation: the load
    // aborted with "could not locate a simplex", or every query walked the whole
    // mesh and fell through to the nearest sphere.
    const std::vector<std::array<double, 4>> duplicated = {
        {0.0, 0.0, 0.005, 100.0}, {1.0, 0.0, 0.005, 110.0}, {0.0, 1.0, 0.005, 120.0},
        {1.0, 1.0, 0.005, 130.0}, {1.0, 0.0, 0.005, 111.0}};
    const auto problem = load_problem_of("niceops_duplicate_condition.nod", duplicated);
    REQUIRE(problem.find("Spheres 1 and 4 are at the same operating condition")
            != std::string::npos);
}

TEST_CASE("inside the sphere the level is the surface's", "[sphere_database]")
{
    // Spherical spreading extrapolated inward grows as 1/r and diverges at r = 0:
    // an observer exactly at a source position got +inf in the CSV, an observer
    // within the 30 m sphere up to 4.4 dB more than at its surface, and with the
    // asserts live the r = 0 case aborted the run.  The sphere is the source's own
    // volume, so spreading and absorption start at its surface and the level inside
    // is the surface's.
    if (!std::filesystem::exists("databases/S-76D_load_factors.nod"))
        return;
    const Database& db = test::demo_database();
    const double radius = db.sphere_radius();
    const auto blend = db.blend_at(0.1, 0.0, 0.006);
    const double at_surface = db.eval(radius, 20.0, 60.0, blend);
    for (double fraction : {0.0, 1e-12, 1e-6, 0.01, 0.1, 0.5, 0.99, 1.0})
    {
        const double level = db.eval(fraction * radius, 20.0, 60.0, blend);
        INFO("range " << fraction << " radii");
        REQUIRE(std::isfinite(level));
        REQUIRE(level == at_surface);
    }
    // Beyond the surface the level still falls with range, as it always did.
    double previous = at_surface;
    for (double fraction : {1.01, 1.5, 2.0, 10.0, 100.0})
    {
        const double level = db.eval(fraction * radius, 20.0, 60.0, blend);
        INFO("range " << fraction << " radii");
        REQUIRE(level < previous);
        previous = level;
    }
}

TEST_CASE("a database stored as float32 loads as what it holds", "[sphere_database][validation]")
{
    // nc_get_var copies the file's external type unconverted, so a float32 .nod
    // was read as garbage into doubles: a sphere radius of 0, a maximum level of
    // 3e14, NaN footprints, and an exit status of 0.
    const auto path = write_fixed_load_factor_test_database(
            "niceops_float32.nod", fixed_load_factor_conditions, true, 30.0, NC_FLOAT);
    const Database database(path);
    CHECK(database.sphere_radius() == 30.0);
    // The conditions' own levels, from three different spheres.
    for (const auto& condition : fixed_load_factor_conditions)
    {
        const auto blend = database.blend_at(condition[0], condition[1], condition[2]);
        CHECK(database.eval(30.0, 0.0, 90.0, blend) == Catch::Approx(condition[3]).margin(1e-9));
    }
}

TEST_CASE("a sphere whose channels miss the grid is reported", "[sphere_database][validation]")
{
    // The axes come from sphere 0; a sphere whose phi labels are two degrees off
    // matches none of them, so its channels are dropped and its cells stay 0 dBA.
    // Nothing used to say so.
    const auto path = (std::filesystem::temp_directory_path() / "niceops_coverage.log").string();
    std::filesystem::remove(path);
    Logger::instance().set_file(path);
    const auto database_path = write_fixed_load_factor_test_database(
            "niceops_offgrid.nod", fixed_load_factor_conditions, true, 30.0, NC_DOUBLE, 2.0);
    const Database database(database_path);
    const Database aligned(write_fixed_load_factor_test_database(
            "niceops_ongrid.nod", fixed_load_factor_conditions, true, 30.0));
    Logger::instance().close_file();
    std::ifstream in(path);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    CHECK(text.find("sphere 1 leaves 16 of 16 (phi, theta) cells without a channel") != std::string::npos);
    CHECK(text.find("drops 16 of 16 channels") != std::string::npos);
    // The aligned twin says nothing of the sort: one warning, not two.
    CHECK(text.find("without a channel") == text.rfind("without a channel"));
}

namespace {
constexpr double netcdf_fill_value = 9.9692099683868690e+36;
} // namespace

TEST_CASE("a group holding the netCDF fill value is refused", "[sphere_database][validation][screen]")
{
    // A group panam never finished writing holds the fill value everywhere.  It
    // is finite, so the non-finite floor passed it, and it read as a 1e37 dB
    // level: an infinite SEL wherever a state reached that condition.
    const auto path = write_shared_grid_test_database("niceops_fill_value.nod", uniform_conditions,
            false, false, 30.48,
            [](std::size_t condition, std::size_t) { return condition == 2 ? netcdf_fill_value : 100.0; });
    std::string problem;
    try
    {
        Database db(path);
    }
    catch (const std::exception& e)
    {
        problem = e.what();
    }
    std::filesystem::remove(path);
    REQUIRE(problem.find("sphere 2 holds the netCDF fill value in 16 of 16 dBA entries") != std::string::npos);
}

TEST_CASE("a dBA cell far from the rest of its sphere is reported, and dropped when asked",
        "[sphere_database][screen]")
{
    // The S-76D M4 and fixed_load_factor files carry channels up to 1450 dBA
    // beside 90-100 dBA neighbors, which the blends took as real.
    const auto path = write_shared_grid_test_database("niceops_spike.nod", uniform_conditions, false,
            false, 30.48, [](std::size_t condition, std::size_t channel) {
                return condition == 0 && channel == gated_channel ? 1450.0 : 100.0;
            });
    const auto clean_path = write_shared_grid_test_database("niceops_spike_clean.nod",
            uniform_conditions, false, false);
    const Database kept(path);
    DatabaseLoadOptions mask;
    mask.mask_suspect_cells = true;
    const Database masked(path, mask);
    const Database clean(clean_path);
    CHECK(kept.suspect_cells() == 1);
    CHECK(kept.suspect_bands() == 0);
    CHECK(masked.suspect_cells() == 1);
    CHECK(clean.suspect_cells() == 0);
    // Kept, the spike is blended in; masked, it reads as a gated direction,
    // which takes the other conditions' level.
    CHECK(kept.interpolate_sphere(0.3, 0.3, 0.005).cells[gated_channel].dBA > 200.0);
    CHECK(approx_equal(masked.interpolate_sphere(0.3, 0.3, 0.005).cells[gated_channel].dBA, 100.0));
    // The per-sphere maximum leaves with it, or the cull and the bounds would
    // keep every observer in range of a level no direction holds.
    const double cutoff = 90.0;
    const double clean_range = clean.cull_range(clean.blend_at(0.0, 0.0, 0.005), cutoff);
    CHECK(masked.cull_range(masked.blend_at(0.0, 0.0, 0.005), cutoff) == clean_range);
    CHECK(kept.cull_range(kept.blend_at(0.0, 0.0, 0.005), cutoff) > clean_range);
    std::filesystem::remove(path);
    std::filesystem::remove(clean_path);
}

TEST_CASE("a near-silent cell is reported, and a steep but sound sphere is not",
        "[sphere_database][screen]")
{
    // B407_M3's written zeros and the September files' -70 dBA cells beside
    // 84 dBA neighbors are as wrong as a spike, the other way.
    const auto zero = write_shared_grid_test_database("niceops_zero_cell.nod", uniform_conditions,
            false, false, 30.48, [](std::size_t condition, std::size_t channel) {
                return condition == 1 && channel == gated_channel ? 0.0 : 100.0;
            });
    // 12 dB per row, 36 across the sphere: steeper than most real directivity,
    // well inside the margin.
    const auto steep = write_shared_grid_test_database("niceops_steep.nod", uniform_conditions,
            false, false, 30.48, [](std::size_t, std::size_t channel) {
                return 60.0 + 12.0 * static_cast<double>(channel / 4);
            });
    CHECK(Database(zero).suspect_cells() == 1);
    CHECK(Database(steep).suspect_cells() == 0);
    std::filesystem::remove(zero);
    std::filesystem::remove(steep);
}

TEST_CASE("a sound cell beside a strip of zeros is not flagged with it", "[sphere_database][screen]")
{
    // Channels 7 to 11 are zeros (row 2, and the end of row 1).  Against its
    // grid neighbors, half of them zeros, channel 6 read 50 dB off and the
    // whole of row 3 was cut off behind the strip: next to B407_M3's zero
    // blocks, 224 sound 88 dBA cells were flagged that way.  Against the
    // sphere's median, only the zeros are.
    const auto path = write_shared_grid_test_database("niceops_zero_strip.nod", uniform_conditions,
            false, false, 30.48, [](std::size_t condition, std::size_t channel) {
                return condition == 0 && channel >= 7 && channel <= 11 ? 0.0 : 100.0;
            });
    const auto list = (std::filesystem::temp_directory_path() / "niceops_zero_strip_screen.csv").string();
    DatabaseLoadOptions load;
    load.screen_file = list;
    CHECK(Database(path, load).suspect_cells() == 5);
    std::ifstream in(list);
    std::string line;
    std::getline(in, line);
    std::getline(in, line);
    std::size_t rows = 0;
    while (std::getline(in, line))
    {
        rows++;
        CHECK(line.find(",,0,100,0") != std::string::npos); // a zero, against the median 100
    }
    CHECK(rows == 5);
    std::filesystem::remove(path);
    std::filesystem::remove(list);
}

TEST_CASE("a dropped dBA cell drops its spectrum too", "[sphere_database][screen][spectrum]")
{
    // The spectral path reads only the bands.  A spectrum lowered as a whole has
    // no band out of line with its own cell, so only the dBA screen sees it,
    // and masking the dBA alone left the default path blending it.
    const std::vector<double> bands = {500.0, 1000.0, 2000.0, 4000.0, 8000.0, 10000.0};
    const auto path = write_shared_grid_test_database("niceops_quiet_cell.nod", uniform_conditions,
            false, true, 30.48,
            [](std::size_t condition, std::size_t channel) {
                return condition == 1 && channel == gated_channel ? 10.0 : 100.0;
            },
            false, bands, [](std::size_t condition, std::size_t cell, std::size_t) {
                return condition == 1 && cell == gated_channel ? 5.0 : 90.0;
            });
    DatabaseLoadOptions mask;
    mask.mask_suspect_cells = true;
    const Database masked(path, mask);
    CHECK(masked.suspect_cells() == 1);
    CHECK(masked.suspect_bands() == 0);
    const auto sphere = masked.interpolate_sphere(1.0, 0.0, 0.005);
    for (std::size_t band = 0; band < bands.size(); band++)
        CHECK(sphere.amplitudes[gated_channel * bands.size() + band] <= Database::no_energy_floor_db + 1.0);
    CHECK(sphere.amplitudes[(gated_channel + 1) * bands.size()] == 90.0);
    std::filesystem::remove(path);
}

TEST_CASE("the band screen flags what the median says, however the bands lie", "[sphere_database][screen][spectrum]")
{
    // The screen skips the median where most bands lie near the largest.  Spectra of two or three
    // well separated levels, gated bands among them, put cells on both sides of that and on it.
    for (const std::size_t n_bands : {std::size_t {5}, std::size_t {6}, std::size_t {9}})
    {
        std::vector<double> bands;
        for (std::size_t b = 0; b < n_bands; b++)
            bands.push_back(100.0 * std::pow(2.0, static_cast<double>(b)));
        const auto level = [&](std::size_t condition, std::size_t cell, std::size_t band) {
            std::mt19937 random(static_cast<unsigned>(1000 * condition + 37 * cell + band + 100000 * n_bands));
            random.discard(5);
            const double steps[4] = {40.0, 85.0, 85.5, 131.0};
            return random() % 9 == 0 ? -std::numeric_limits<double>::infinity() : steps[random() % 4];
        };
        const auto path = write_shared_grid_test_database("niceops_band_screen_medians.nod", uniform_conditions, false,
                true, 30.48, {}, false, bands, level);
        std::size_t expected = 0;
        for (std::size_t condition = 0; condition < uniform_conditions.size(); condition++)
            for (std::size_t cell = 0; cell < 16; cell++)
            {
                std::vector<double> held;
                for (std::size_t band = 0; band < n_bands; band++)
                    if (std::isfinite(level(condition, cell, band)))
                        held.push_back(level(condition, cell, band));
                if (held.size() < 5)
                    continue;
                std::sort(held.begin(), held.end());
                const double median = 0.5 * (held[(held.size() - 1) / 2] + held[held.size() / 2]);
                for (const double v : held)
                    expected += v - median > Database::suspect_band_margin_db;
            }
        INFO(n_bands << " bands");
        CHECK(expected > 0);
        CHECK(Database(path).suspect_bands() == expected);
        std::filesystem::remove(path);
    }
}

TEST_CASE("a band far above its cell's spectrum is reported, listed and dropped when asked",
        "[sphere_database][screen][spectrum]")
{
    // NASA's R44 spheres hold 135-170 dB at 8 and 10 kHz in cells whose other
    // bands are 64-82 dB.  A band 40 dB above the rest is inside the margin.
    const std::vector<double> bands = {500.0, 1000.0, 2000.0, 4000.0, 8000.0, 10000.0};
    const auto path = write_shared_grid_test_database("niceops_hot_band.nod", uniform_conditions,
            false, true, 30.48, {}, false, bands,
            [](std::size_t condition, std::size_t cell, std::size_t band) {
                if (condition == 1 && cell == gated_channel && band == 5)
                    return 170.0;
                if (condition == 1 && cell == 6 && band == 0)
                    return 120.0;
                return 80.0;
            });
    const auto list = (std::filesystem::temp_directory_path() / "niceops_hot_band_screen.csv").string();
    std::filesystem::remove(list);
    const Database kept(path);
    CHECK(kept.suspect_bands() == 1);
    CHECK(kept.suspect_cells() == 0);
    CHECK(kept.interpolate_sphere(1.0, 0.0, 0.005).amplitudes[gated_channel * bands.size() + 5] == 170.0);
    DatabaseLoadOptions mask;
    mask.mask_suspect_cells = true;
    mask.screen_file = list;
    const Database masked(path, mask);
    const auto sphere = masked.interpolate_sphere(1.0, 0.0, 0.005);
    CHECK(sphere.amplitudes[gated_channel * bands.size() + 5] <= Database::no_energy_floor_db + 1.0);
    CHECK(sphere.amplitudes[gated_channel * bands.size() + 4] == 80.0);
    CHECK(sphere.amplitudes[6 * bands.size()] == 120.0);
    std::ifstream in(list);
    std::vector<std::string> lines;
    for (std::string line; std::getline(in, line);)
        lines.push_back(line);
    REQUIRE(lines.size() == 3);
    CHECK(lines[1] == "sphere,advance_ratio,flight_path_angle,thrust_coefficient,phi,theta,band_hz,"
                      "level_db,reference_db,masked");
    CHECK(lines[2] == "1,1,0,0.005,-30,60,10000,170,80,1");
    std::filesystem::remove(path);
    std::filesystem::remove(list);
}

TEST_CASE("a frame with no velocity is still a frame", "[sphere_database][validation]")
{
    // Zero velocity, or velocity along the thrust axis, left the nose zero and with it
    // the starboard vector: every observer was looked up at (phi 0, theta 90), the same
    // point of the sphere from every side, and the answer jumped when the velocity
    // became a millimeter a second.
    for (const Vec3 velocity : {Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, -2.0), Vec3(0.0, 0.0, 2.0)})
    {
        const Vec3 normal(0.0, 0.0, 1.0);
        const auto frame = sphere_frame(velocity, normal);
        CHECK(frame.nose.norm() == Catch::Approx(1.0).margin(1e-12));
        CHECK(frame.starboard.norm() == Catch::Approx(1.0).margin(1e-12));
        CHECK(frame.nose.dot(frame.normal) == Catch::Approx(0.0).margin(1e-12));
        CHECK(frame.nose.dot(frame.starboard) == Catch::Approx(0.0).margin(1e-12));
        // And directions from different sides are looked up at different places.
        const auto ahead = lookup_angles(frame, Vec3(0.6, 0.0, -0.8));
        const auto beside = lookup_angles(frame, Vec3(0.0, 0.6, -0.8));
        CHECK(!(ahead[0] == beside[0] && ahead[1] == beside[1]));
    }
    // A velocity with a component in the plane is unchanged: the nose is that
    // component's direction.
    const auto moving = sphere_frame(Vec3(3.0, 4.0, 5.0), Vec3(0.0, 0.0, 1.0));
    CHECK(moving.nose.x == Catch::Approx(0.6).margin(1e-12));
    CHECK(moving.nose.y == Catch::Approx(0.8).margin(1e-12));
}

TEST_CASE("an exported sphere reloads as the sphere it was, cell for cell", "[sphere_database][export]")
{
    // Every level and EAA of the exported sphere, and what the root says about the
    // vehicle and its speed reference, comes back exactly.  Swapped dBA and EAA, a
    // dropped load-factor correction or a transposed grid all passed the whole
    // suite before this.
    const Database& source = test::demo_database();
    const auto sphere = source.interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_round_trip.nod").string();
    write_sphere(sphere, path);
    const Database reloaded(path);
    const auto again = reloaded.interpolate_sphere(0.15, -4.0, 0.006);
    REQUIRE(again.phis == sphere.phis);
    REQUIRE(again.thetas == sphere.thetas);
    REQUIRE(again.cells.size() == sphere.cells.size());
    double eaa_sum = 0.0;
    for (std::size_t c = 0; c < sphere.cells.size(); c++)
    {
        REQUIRE(again.cells[c].dBA == sphere.cells[c].dBA);
        REQUIRE(again.cells[c].EAA == sphere.cells[c].EAA);
        eaa_sum += std::fabs(sphere.cells[c].EAA);
    }
    // The test means something only if the two differ: dBA and EAA are not the same field.
    REQUIRE(eaa_sum > 0.0);
    REQUIRE(sphere.cells[0].dBA != sphere.cells[0].EAA);
    // What the root records.
    CHECK(reloaded.speed_reference() == source.speed_reference());
    if (!std::isnan(source.tip_speed()))
        CHECK(reloaded.tip_speed() == source.tip_speed());
    std::filesystem::remove(path);
}

TEST_CASE("an exported sphere keeps its speed reference and rotor", "[sphere_database][export]")
{
    // The loader decides how to read a run's flight conditions from the root's
    // speed_reference, and checks the vehicle file against the rotor it records; an
    // export that dropped both reloaded as ground-referenced with no rotor, and the
    // run neither refused nor referred to the air.
    const auto source_path = write_fixed_load_factor_test_database(
            "niceops_air_source.nod", fixed_load_factor_conditions, true);
    int ncid = 0;
    REQUIRE(nc_open(source_path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "speed_reference", 3, "air") == NC_NOERR);
    int scalar_dim = 0;
    REQUIRE(nc_inq_dimid(ncid, "scalar", &scalar_dim) == NC_NOERR);
    int tip_var = 0, radius_var = 0, weight_var = 0;
    REQUIRE(nc_def_var(ncid, "main_rotor_tip_speed_meters_per_sec", NC_DOUBLE, 1, &scalar_dim, &tip_var) == NC_NOERR);
    REQUIRE(nc_def_var(ncid, "main_rotor_radius_meters", NC_DOUBLE, 1, &scalar_dim, &radius_var) == NC_NOERR);
    REQUIRE(nc_def_var(ncid, "vehicle_weight_newtons", NC_DOUBLE, 1, &scalar_dim, &weight_var) == NC_NOERR);
    REQUIRE(nc_enddef(ncid) == NC_NOERR);
    const double tip = 213.4, radius = 6.7, weight = 49033.2;
    REQUIRE(nc_put_var_double(ncid, tip_var, &tip) == NC_NOERR);
    REQUIRE(nc_put_var_double(ncid, radius_var, &radius) == NC_NOERR);
    REQUIRE(nc_put_var_double(ncid, weight_var, &weight) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);

    const Database source(source_path);
    REQUIRE(source.speed_reference() == SpeedReference::air);
    // Above the reference thrust coefficient, so the load-factor correction is in
    // the exported levels as well.
    const auto sphere = source.interpolate_sphere(0.2, 0.2, 2.0 * test_ct_reference);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_air_export.nod").string();
    write_sphere(sphere, path);
    const Database reloaded(path);
    CHECK(reloaded.speed_reference() == SpeedReference::air);
    CHECK(reloaded.tip_speed() == tip);
    CHECK(reloaded.rotor_radius() == radius);
    CHECK(reloaded.vehicle_weight() == weight);
    // The correction survived: 20 log10 of the load factor (2), on levels of 100-120 dB.
    const auto again = reloaded.interpolate_sphere(0.2, 0.2, 2.0 * test_ct_reference);
    for (std::size_t c = 0; c < sphere.cells.size(); c++)
        REQUIRE(again.cells[c].dBA == Catch::Approx(sphere.cells[c].dBA).margin(1e-9));
    const auto uncorrected = source.interpolate_sphere(0.2, 0.2, test_ct_reference);
    CHECK(sphere.cells[0].dBA - uncorrected.cells[0].dBA == Catch::Approx(20.0 * std::log10(2.0)).margin(1e-9));
    std::filesystem::remove(path);
    std::filesystem::remove(source_path);
}

TEST_CASE("an AAM export lays out its axes and amplitudes as the format says", "[sphere_database][export]")
{
    // AMPLITUDE(PHI, THETA, FREQUENCY), the axes in degrees and hertz, RADIUS in feet
    // and SPEED in knots from the advance ratio and the tip speed.  Nothing read an
    // AAM file back before this.  Level flight, where AAM's flight-path frame is
    // the level one, so the payload is the sphere's own to the bit.
    const Database& source = test::demo_database();
    auto sphere = source.interpolate_sphere(0.15, 0.0, 0.006);
    const std::size_t bands = 3;
    sphere.frequencies = {125.0, 250.0, 500.0};
    sphere.amplitudes.resize(sphere.cells.size() * bands);
    for (std::size_t cell = 0; cell < sphere.cells.size(); cell++)
        for (std::size_t band = 0; band < bands; band++)
            sphere.amplitudes[cell * bands + band] = 40.0 + 0.5 * static_cast<double>(cell % 97) + 10.0 * band;
    // AAM's spheres are lower hemispheres: the rows with |phi| <= 90, in order.
    std::vector<std::size_t> rows;
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
        if (std::fabs(sphere.phis[m]) <= 90.0)
            rows.push_back(m);
    REQUIRE(rows.size() < sphere.phis.size());
    // An empty band (the load-time floor) is AAM's missing level, -999.
    const std::size_t empty = (rows[3] * sphere.thetas.size() + 4) * bands + 1;
    sphere.amplitudes[empty] = Database::no_energy_floor_db;
    const auto path = (std::filesystem::temp_directory_path() / "niceops_aam_export.nc").string();
    const double tip_speed = 213.0;
    write_aam_sphere(sphere, path, tip_speed);

    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_NOWRITE, &ncid) == NC_NOERR);
    auto length = [&](const char* name) {
        int dim = 0;
        std::size_t n = 0;
        REQUIRE(nc_inq_dimid(ncid, name, &dim) == NC_NOERR);
        REQUIRE(nc_inq_dimlen(ncid, dim, &n) == NC_NOERR);
        return n;
    };
    REQUIRE(length("PHI") == rows.size());
    REQUIRE(length("THETA") == sphere.thetas.size());
    REQUIRE(length("FREQUENCY") == bands);
    auto read_floats = [&](const char* name, std::size_t n) {
        int var = 0;
        REQUIRE(nc_inq_varid(ncid, name, &var) == NC_NOERR);
        std::vector<float> values(n);
        REQUIRE(nc_get_var_float(ncid, var, values.data()) == NC_NOERR);
        return values;
    };
    const auto phi = read_floats("PHI", rows.size());
    const auto theta = read_floats("THETA", sphere.thetas.size());
    const auto frequency = read_floats("FREQUENCY", bands);
    for (std::size_t i = 0; i < phi.size(); i++)
        CHECK(phi[i] == static_cast<float>(sphere.phis[rows[i]]));
    for (std::size_t i = 0; i < theta.size(); i++)
        CHECK(theta[i] == static_cast<float>(sphere.thetas[i]));
    CHECK(frequency[1] == 250.0f);
    // Element order: phi slowest, then theta, then frequency.
    const auto amplitude = read_floats("AMPLITUDE", rows.size() * theta.size() * bands);
    for (std::size_t i = 0; i < phi.size(); i += 5)
        for (std::size_t n = 0; n < theta.size(); n += 3)
            for (std::size_t f = 0; f < bands; f++)
                REQUIRE(amplitude[(i * theta.size() + n) * bands + f]
                        == static_cast<float>(sphere.amplitudes[(rows[i] * theta.size() + n) * bands + f]));
    CHECK(amplitude[(3 * theta.size() + 4) * bands + 1] == -999.0f);
    CHECK(read_floats("RADIUS", 1)[0] == Catch::Approx(sphere.radius / 0.3048).epsilon(1e-6));
    CHECK(read_floats("SPEED", 1)[0] == Catch::Approx(0.15 * tip_speed / knot).epsilon(1e-6));
    CHECK(read_floats("FLIGHT_PATH_ANGLE", 1)[0] == Catch::Approx(0.0).margin(1e-6));
    // AAM 3.1 reads the variables by position: classic netCDF, its order, and
    // MASTTILT (which it does not read) after AMPLITUDE.
    int format = 0;
    REQUIRE(nc_inq_format(ncid, &format) == NC_NOERR);
    CHECK(format == NC_FORMAT_CLASSIC);
    // Third-octave bands are AAM's broadband type (BB), not narrowband.
    CHECK(read_floats("BB", 1)[0] == 1.0f);
    CHECK(read_floats("NB", 1)[0] == 0.0f);
    CHECK(read_floats("PT", 1)[0] == 0.0f);
    const char* order[] = {"BB", "NB", "PT", "DOPPLER_SHIFT_REMOVED", "EMPTY_WEIGHT", "FUEL_WEIGHT",
            "LOAD_WEIGHT", "RADIUS", "FLIGHT_PATH_ANGLE", "PYLON_ANGLE", "SPEED", "XYZ", "PHI", "THETA",
            "FREQUENCY", "AMPLITUDE", "MASTTILT"};
    for (int id = 0; id < static_cast<int>(std::size(order)); id++)
    {
        char name[NC_MAX_NAME + 1] = {};
        REQUIRE(nc_inq_varname(ncid, id, name) == NC_NOERR);
        CHECK(std::string(name) == order[id]);
        // True scalars, as NASA's and panam's spheres have them, but for the axes and AMPLITUDE.
        int ndims = -1;
        REQUIRE(nc_inq_varndims(ncid, id, &ndims) == NC_NOERR);
        const std::string n(name);
        CHECK(ndims == (n == "AMPLITUDE" ? 3 : n == "XYZ" || n == "PHI" || n == "THETA" || n == "FREQUENCY" ? 1 : 0));
    }
    std::size_t frame_length = 0;
    REQUIRE(nc_inq_attlen(ncid, NC_GLOBAL, "sphere_frame", &frame_length) == NC_NOERR);
    std::string frame(frame_length, ' ');
    REQUIRE(nc_get_att_text(ncid, NC_GLOBAL, "sphere_frame", frame.data()) == NC_NOERR);
    CHECK(frame == "flight_path");
    REQUIRE(nc_close(ncid) == NC_NOERR);
    std::filesystem::remove(path);
}

TEST_CASE("an AAM export of a lossless sphere carries the absorption out to its radius", "[sphere_database][export]")
{
    // AAM's levels at the radius are absorbed out to it, and AAM absorbs only
    // beyond: a lossless sphere (sphere_levels_lossless) takes alpha(f) R on the
    // way out, or it reads loud at high frequency.  Level flight, so the payload
    // is otherwise the sphere's own.
    const Database& source = test::demo_database();
    auto sphere = source.interpolate_sphere(0.15, 0.0, 0.006);
    const std::size_t bands = 3;
    sphere.frequencies = {125.0, 2000.0, 8000.0};
    sphere.amplitudes.resize(sphere.cells.size() * bands);
    for (std::size_t cell = 0; cell < sphere.cells.size(); cell++)
        for (std::size_t band = 0; band < bands; band++)
            sphere.amplitudes[cell * bands + band] = 60.0 + 0.25 * static_cast<double>(cell % 31) + 5.0 * band;
    sphere.levels_lossless = true;
    const std::vector<double> absorption = {0.0004, 0.009, 0.1};
    const auto path = (std::filesystem::temp_directory_path() / "niceops_aam_lossless.nc").string();
    REQUIRE_THROWS_WITH(write_aam_sphere(sphere, path, 213.0),
            Catch::Matchers::ContainsSubstring("needs the air's absorption"));
    write_aam_sphere(sphere, path, 213.0, &absorption);
    int ncid = 0, var = 0;
    REQUIRE(nc_open(path.c_str(), NC_NOWRITE, &ncid) == NC_NOERR);
    std::vector<std::size_t> rows;
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
        if (std::fabs(sphere.phis[m]) <= 90.0)
            rows.push_back(m);
    std::vector<float> amplitude(rows.size() * sphere.thetas.size() * bands);
    REQUIRE(nc_inq_varid(ncid, "AMPLITUDE", &var) == NC_NOERR);
    REQUIRE(nc_get_var_float(ncid, var, amplitude.data()) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);
    std::size_t k = 0;
    for (const auto m : rows)
        for (std::size_t n = 0; n < sphere.thetas.size(); n++)
            for (std::size_t band = 0; band < bands; band++, k++)
            {
                const double lossless = sphere.amplitudes[(m * sphere.thetas.size() + n) * bands + band];
                REQUIRE(amplitude[k] == static_cast<float>(lossless - absorption[band] * sphere.radius));
            }
    std::filesystem::remove(path);
}

TEST_CASE("AAM's sphere type follows the band set", "[sphere_database][export]")
{
    // BB is one-third octave bands 10-40 (TR Table 4-37), nominal or exact centers.
    std::vector<double> nominal = {10, 12.5, 16, 20, 25, 31.5, 40, 50, 63, 80, 100, 125, 160, 200, 250, 315,
            400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000, 5000, 6300, 8000, 10000};
    CHECK(aam_third_octave_bands(nominal));
    // Exact base-2 centers over the whole set: 9.84 Hz (band 10) is 0.069 from n in
    // 10 lg f, past the 0.05 the test once used, which wrote such sets as NB.
    std::vector<double> base_two;
    for (int k = -20; k <= 10; k++)
        base_two.push_back(1000.0 * std::pow(2.0, k / 3.0));
    CHECK(aam_third_octave_bands(base_two));
    CHECK(third_octave_band_numbers(base_two).front() == 10);
    CHECK(third_octave_band_numbers(base_two).back() == 40);
    CHECK(aam_third_octave_bands({500.0}));
    // A 1/12-octave set, a band past 10 kHz, a repeated band and nothing are not.
    std::vector<double> twelfth;
    for (int k = 0; k < 12; k++)
        twelfth.push_back(1000.0 * std::pow(2.0, k / 12.0));
    CHECK_FALSE(aam_third_octave_bands(twelfth));
    CHECK(third_octave_band_numbers(twelfth).empty());
    CHECK_FALSE(aam_third_octave_bands({8000.0, 12500.0}));
    CHECK(third_octave_band_numbers({8000.0, 12500.0}) == std::vector<long>{39, 41});
    CHECK_FALSE(aam_third_octave_bands({1000.0, 1000.0}));
    CHECK(third_octave_band_numbers({1000.0, 1000.0}).empty());
    CHECK_FALSE(aam_third_octave_bands({}));
}

TEST_CASE("an AAM export of third-octave bands past 10 kHz is BB, the bands outside left out",
        "[sphere_database][export]")
{
    // Bands 37, 40, 41 and 42: still band levels, so BB with 5 and 10 kHz kept, not NB
    // (AAM would read every band level as a tone's).  A level that is not finite is
    // AAM's missing level, -999, as panam's writer has it.  Level flight, so the
    // payload is the sphere's own.
    const Database& source = test::demo_database();
    auto sphere = source.interpolate_sphere(0.15, 0.0, 0.006);
    sphere.frequencies = {5000.0, 10000.0, 12500.0, 16000.0};
    const std::size_t bands = sphere.frequencies.size();
    sphere.amplitudes.resize(sphere.cells.size() * bands);
    for (std::size_t cell = 0; cell < sphere.cells.size(); cell++)
        for (std::size_t band = 0; band < bands; band++)
            sphere.amplitudes[cell * bands + band] = 30.0 + 0.25 * static_cast<double>(cell % 89) + 7.0 * band;
    std::vector<std::size_t> rows;
    for (std::size_t m = 0; m < sphere.phis.size(); m++)
        if (std::fabs(sphere.phis[m]) <= 90.0 + 1e-9)
            rows.push_back(m);
    const std::size_t thetas = sphere.thetas.size();
    auto at = [&](std::size_t row, std::size_t n, std::size_t band) {
        return (rows[row] * thetas + n) * bands + band;
    };
    sphere.amplitudes[at(2, 3, 0)] = std::numeric_limits<double>::quiet_NaN();
    sphere.amplitudes[at(4, 5, 1)] = std::numeric_limits<double>::infinity();
    sphere.amplitudes[at(6, 7, 0)] = -std::numeric_limits<double>::infinity();
    const auto path = (std::filesystem::temp_directory_path() / "niceops_aam_export_wide.nc").string();
    write_aam_sphere(sphere, path, 213.0);

    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_NOWRITE, &ncid) == NC_NOERR);
    auto length = [&](const char* name) {
        int dim = 0;
        std::size_t n = 0;
        REQUIRE(nc_inq_dimid(ncid, name, &dim) == NC_NOERR);
        REQUIRE(nc_inq_dimlen(ncid, dim, &n) == NC_NOERR);
        return n;
    };
    REQUIRE(length("PHI") == rows.size());
    REQUIRE(length("THETA") == thetas);
    REQUIRE(length("FREQUENCY") == 2);
    auto read_floats = [&](const char* name, std::size_t n) {
        int var = 0;
        REQUIRE(nc_inq_varid(ncid, name, &var) == NC_NOERR);
        std::vector<float> values(n);
        REQUIRE(nc_get_var_float(ncid, var, values.data()) == NC_NOERR);
        return values;
    };
    CHECK(read_floats("BB", 1)[0] == 1.0f);
    CHECK(read_floats("NB", 1)[0] == 0.0f);
    const auto frequency = read_floats("FREQUENCY", 2);
    CHECK(frequency[0] == 5000.0f);
    CHECK(frequency[1] == 10000.0f);
    const auto amplitude = read_floats("AMPLITUDE", rows.size() * thetas * 2);
    auto written = [&](std::size_t row, std::size_t n, std::size_t band) {
        return amplitude[(row * thetas + n) * 2 + band];
    };
    for (std::size_t i = 0; i < rows.size(); i += 5)
        for (std::size_t n = 0; n < thetas; n += 3)
            for (std::size_t band = 0; band < 2; band++)
                if (std::isfinite(sphere.amplitudes[at(i, n, band)]))
                    REQUIRE(written(i, n, band) == static_cast<float>(sphere.amplitudes[at(i, n, band)]));
    CHECK(written(2, 3, 0) == -999.0f);
    CHECK(written(4, 5, 1) == -999.0f);
    CHECK(written(6, 7, 0) == -999.0f);
    for (const float value : amplitude)
        REQUIRE(std::isfinite(value));
    REQUIRE(nc_close(ncid) == NC_NOERR);
    std::filesystem::remove(path);
}

TEST_CASE("an AAM export is pitched by its flight path angle", "[sphere_database][export]")
{
    // AAM's sphere is fixed to the body, pitched by AOA + gamma; NICEOPS's is level.
    // With levels that grow toward the level frame's straight down, every exported
    // cell must hold the level of the direction AAM will pitch it to: in a climb the
    // nose (theta 0) points up and is quieter, in a descent down and louder.  A
    // sign error, or an export left level, misses by up to 10 sin(gamma) dB.
    const Database& source = test::demo_database();
    for (const double gamma : {8.0, -8.0})
    {
        auto sphere = source.interpolate_sphere(0.15, gamma, 0.006);
        sphere.frequencies = {500.0};
        sphere.amplitudes.resize(sphere.cells.size());
        for (std::size_t m = 0; m < sphere.phis.size(); m++)
            for (std::size_t n = 0; n < sphere.thetas.size(); n++)
                sphere.amplitudes[m * sphere.thetas.size() + n] = 60.0
                        + 10.0 * std::sin(sphere.thetas[n] * pi / 180.0) * std::cos(sphere.phis[m] * pi / 180.0);
        const auto path = (std::filesystem::temp_directory_path() / "niceops_aam_pitched.nc").string();
        write_aam_sphere(sphere, path, 213.0);
        int ncid = 0, var = 0;
        REQUIRE(nc_open(path.c_str(), NC_NOWRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_inq_varid(ncid, "AMPLITUDE", &var) == NC_NOERR);
        std::vector<double> lower;
        for (const double phi : sphere.phis)
            if (std::fabs(phi) <= 90.0)
                lower.push_back(phi);
        std::vector<float> amplitude(lower.size() * sphere.thetas.size());
        REQUIRE(nc_get_var_float(ncid, var, amplitude.data()) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
        std::filesystem::remove(path);
        const double g = gamma * pi / 180.0;
        double worst = 0.0;
        for (std::size_t m = 0; m < lower.size(); m++)
        {
            for (std::size_t n = 0; n < sphere.thetas.size(); n++)
            {
                const double phi = lower[m] * pi / 180.0, theta = sphere.thetas[n] * pi / 180.0;
                const double level_down = -std::sin(g) * std::cos(theta) + std::cos(g) * std::sin(theta) * std::cos(phi);
                worst = std::max(worst, std::fabs(amplitude[m * sphere.thetas.size() + n] - (60.0 + 10.0 * level_down)));
            }
        }
        INFO("gamma " << gamma);
        CHECK(worst < 0.1);
        // The nose itself, read off the sphere's theta 0 row.
        CHECK(amplitude[0] == Catch::Approx(60.0 - 10.0 * std::sin(g)).margin(0.05));
    }
}

TEST_CASE("a negative excess-attenuation factor turns the bounds off", "[sphere_database][bounds]")
{
    // cull_range() and direction_bounds() are upper bounds only because they drop
    // the excess-attenuation term, which is a loss only if no EAA is negative.  The
    // guard is what keeps the windowed run exact on a database that has one; nothing
    // built a database with one, so removing the guard passed every test.
    std::vector<Database::SourceState> states;
    for (const double first_eaa : {0.0, -20.0})
    {
        const auto path = write_fixed_load_factor_test_database("niceops_negative_eaa.nod",
                fixed_load_factor_conditions, true, 30.48, NC_DOUBLE, 0.0, first_eaa);
        const Database database(path);
        states.clear();
        states.push_back(database.source_state(Vec3(0.0, 0.0, 100.0), Vec3(50.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0),
                0.0, 0.0, test_ct_reference));
        const auto blend = database.blend_at(0.0, 0.0, test_ct_reference);
        INFO("first channel's EAA " << first_eaa);
        if (first_eaa >= 0.0)
        {
            CHECK(database.direction_bounds(states).usable());
            CHECK(std::isfinite(database.cull_range(blend, 60.0)));
        }
        else
        {
            CHECK_FALSE(database.direction_bounds(states).usable());
            CHECK(std::isinf(database.cull_range(blend, 60.0)));
        }
        std::filesystem::remove(path);
    }
}

TEST_CASE("phi reads the upper half above the plane, and folds only when asked",
        "[sphere_database][upper_hemisphere]")
{
    // Directions built from the frame's own axes, so that up and across are
    // exactly what the lookup sees.  psi sweeps the circle about the nose.
    const auto frame = sphere_frame(Vec3(1.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0));
    const double to_degrees = 180.0 / pi;
    for (const double psi_degrees : {-150.0, -60.0, -20.0, 0.0, 45.0, 170.0})
    {
        const double psi = psi_degrees * pi / 180.0;
        const Vec3 direction = 0.6 * frame.nose + (0.8 * std::cos(psi)) * frame.normal
                + (0.8 * std::sin(psi)) * frame.starboard;
        const double up = frame.normal.dot(direction);
        const double across = frame.starboard.dot(direction);
        INFO("psi = " << psi_degrees);
        const auto full = lookup_angles(frame, direction);
        const auto folded = lookup_angles(frame, direction, true);
        // The full circle: atan2 of (across, -up), the stored layout's own
        // convention (phi = 0 straight down, 180 straight up).
        CHECK(full[0] == Catch::Approx(std::atan2(across, -up) * to_degrees).margin(1e-9));
        // The fold: the mirror image, atan(across / |up|), as before.
        CHECK(folded[0] == Catch::Approx(std::atan(across / std::fabs(up)) * to_degrees).margin(1e-9));
        CHECK(full[1] == folded[1]);
        if (up < 0.0)
            CHECK(full[0] == folded[0]);
        else
            CHECK(std::fabs(full[0]) > 90.0);
    }
}

TEST_CASE("GridAxis::locate crosses the seam of a periodic axis", "[sphere_database][upper_hemisphere]")
{
    // The full-circle phi axis runs -180 to 170 in 10-degree steps, so the one
    // cell that is not a cell of the axis itself is the seam, 170 to 180.
    std::vector<double> phi;
    for (int i = -180; i < 180; i += 10)
        phi.push_back(static_cast<double>(i));
    GridAxis axis;
    axis.reset(phi);
    axis.set_period(360.0);

    // Every value on the circle, seam included, weighs its two corners
    // exactly as the periodic reference does.
    for (int step = -720; step <= 720; step++)
    {
        const double val = 0.25 * static_cast<double>(step);
        const auto cell = axis.locate(val);
        CHECK(cell.fraction >= 0.0);
        CHECK(cell.fraction <= 1.0);
        // 180 is the same direction as -180, so the reference reads it there,
        // as locate() does.
        const double x = val >= 180.0 ? val - 360.0 : val;
        const double reference = periodic_bilinear_interp(0.0, 0.0, 1.0, 1.0,
                phi[cell.lo], phi[cell.hi], 0.0, 1.0, x, 0.5, 360.0);
        REQUIRE(std::fabs(cell.fraction - reference) <= 1e-12);
    }

    // Halfway across the seam sits halfway between the 170 knot and the -180
    // knot one period on, so the weight on the wrapped corner is one half.
    const auto seam = axis.locate(175.0);
    CHECK(seam.lo == phi.size() - 1);
    CHECK(seam.hi == 0);
    CHECK(seam.fraction == Catch::Approx(0.5));
    // 180 is the same direction as -180, the first knot.
    const auto pole = axis.locate(180.0);
    CHECK(phi[pole.lo] + pole.fraction * (phi[pole.hi] - phi[pole.lo]) == Catch::Approx(-180.0).margin(1e-9));
}

TEST_CASE("The build atmosphere and rotor speed are read when the file records them",
        "[sphere_database][build]")
{
    // Older databases carry neither, and must say nothing rather than guess.
    const Database plain(legacy_database);
    REQUIRE(!plain.build_atmosphere().has_value());
    REQUIRE(!plain.rotor_rpm().has_value());

    const auto sphere = plain.interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_build_attributes.nod").string();
    write_sphere(sphere, path);
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    const double temperature = 293.15;
    const double pressure = 101.325;
    const double humidity = 20.0;
    const double rpm = 393.0;
    REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "build_temperature_K", NC_DOUBLE, 1, &temperature)
            == NC_NOERR);
    REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "build_pressure_kPa", NC_DOUBLE, 1, &pressure)
            == NC_NOERR);
    REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "build_relative_humidity_percent", NC_DOUBLE, 1,
            &humidity) == NC_NOERR);
    REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "rotor_rpm", NC_DOUBLE, 1, &rpm) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);

    const Database recorded(path);
    REQUIRE(recorded.build_atmosphere().has_value());
    CHECK(recorded.build_atmosphere()->temperature_kelvin == Catch::Approx(293.15));
    CHECK(recorded.build_atmosphere()->pressure_kpa == Catch::Approx(101.325));
    CHECK(recorded.build_atmosphere()->relative_humidity_percent == Catch::Approx(20.0));
    REQUIRE(recorded.rotor_rpm().has_value());
    CHECK(*recorded.rotor_rpm() == Catch::Approx(393.0));
    std::filesystem::remove(path);
}

TEST_CASE("The unmeasured share follows the channels the builder did not measure",
        "[sphere_database][coverage]")
{
    // A database that records no coverage leaves the share undefined.
    const Database plain(legacy_database);
    REQUIRE(!plain.has_coverage());

    // One sphere written out, with a coverage variable along its channels:
    // measured where phi is negative, unmeasured elsewhere.
    const auto sphere = plain.interpolate_sphere(0.15, -4.0, 0.006);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_coverage.nod").string();
    write_sphere(sphere, path);
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    int group = 0;
    REQUIRE(nc_inq_grp_ncid(ncid, "sphere0", &group) == NC_NOERR);
    int channels_dim = 0;
    REQUIRE(nc_inq_dimid(group, "channels", &channels_dim) == NC_NOERR);
    std::size_t channels = 0;
    REQUIRE(nc_inq_dimlen(group, channels_dim, &channels) == NC_NOERR);
    int phi_var = 0;
    REQUIRE(nc_inq_varid(group, "phi", &phi_var) == NC_NOERR);
    std::vector<double> phi(channels);
    REQUIRE(nc_get_var_double(group, phi_var, phi.data()) == NC_NOERR);
    std::vector<int> coverage(channels);
    for (std::size_t c = 0; c < channels; c++)
        coverage[c] = phi[c] < 0.0 ? 1 : 0;
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    int coverage_var = 0;
    REQUIRE(nc_def_var(group, "coverage", NC_INT, 1, &channels_dim, &coverage_var) == NC_NOERR);
    REQUIRE(nc_enddef(ncid) == NC_NOERR);
    REQUIRE(nc_put_var_int(group, coverage_var, coverage.data()) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);

    const Database recorded(path);
    REQUIRE(recorded.has_coverage());
    const auto state = recorded.source_state(Vec3(0.0, 0.0, 150.0), Vec3(60.0, 10.0, 2.0),
            Vec3(0.1, -0.05, 1.0), 0.1, 0.0, 0.006);
    // Both corner columns measured: nothing unmeasured.
    CHECK(recorded.unmeasured_share({-45.0, 60.0}, state.blend) == Catch::Approx(0.0).margin(1e-12));
    // Both unmeasured: all of it.
    CHECK(recorded.unmeasured_share({45.0, 60.0}, state.blend) == Catch::Approx(1.0).margin(1e-12));
    // Halfway between a measured column (-10) and an unmeasured one (0): half.
    CHECK(recorded.unmeasured_share({-5.0, 60.0}, state.blend) == Catch::Approx(0.5).margin(1e-9));
    std::filesystem::remove(path);
}

TEST_CASE("Grid-shaped coverage counts an unmeasured band by its A-weighted energy",
        "[sphere_database][coverage]")
{
    // A spectral sphere, with coverage laid out as its amplitude is:
    // (PHI, THETA, frequency), every band at the same level.  Above the plane
    // one band is unmeasured, so those cells are unmeasured by that band's
    // share of the A-weighted energy: little for 100 Hz, most for 800 Hz.
    const Database& plain = test::demo_database();
    auto sphere = plain.interpolate_sphere(0.15, -4.0, 0.006);
    const std::size_t bands = 4;
    sphere.frequencies = {100.0, 200.0, 400.0, 800.0};
    sphere.amplitudes.assign(sphere.cells.size() * bands, 1.0);
    const auto gains = a_weighting_gains(sphere.frequencies, BandLimits {});
    const double total = gains[0] + gains[1] + gains[2] + gains[3];
    for (const std::size_t unmeasured_band : {std::size_t {0}, std::size_t {3}})
    {
        const auto path = (std::filesystem::temp_directory_path() / "niceops_grid_coverage.nod").string();
        write_sphere(sphere, path);

        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        int group = 0;
        REQUIRE(nc_inq_grp_ncid(ncid, "sphere0", &group) == NC_NOERR);
        // Dimensions for the coverage, in the group: the sphere's own axes, and
        // the frequency dimension write_sphere already defined.
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        int dims[3] = {0, 0, 0};
        REQUIRE(nc_def_dim(group, "coverage_phi", sphere.phis.size(), &dims[0]) == NC_NOERR);
        REQUIRE(nc_def_dim(group, "coverage_theta", sphere.thetas.size(), &dims[1]) == NC_NOERR);
        REQUIRE(nc_inq_dimid(group, "frequency", &dims[2]) == NC_NOERR);
        const std::size_t n_phi = sphere.phis.size();
        const std::size_t n_theta = sphere.thetas.size();
        const auto& phi = sphere.phis;
        std::vector<int> coverage(n_phi * n_theta * bands);
        for (std::size_t p = 0; p < n_phi; p++)
            for (std::size_t t = 0; t < n_theta; t++)
                for (std::size_t b = 0; b < bands; b++)
                    coverage[(p * n_theta + t) * bands + b] = (phi[p] < 0.0 || b != unmeasured_band) ? 1 : 0;
        int coverage_var = 0;
        REQUIRE(nc_def_var(group, "coverage", NC_INT, 3, dims, &coverage_var) == NC_NOERR);
        REQUIRE(nc_enddef(ncid) == NC_NOERR);
        REQUIRE(nc_put_var_int(group, coverage_var, coverage.data()) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);

        const Database recorded(path);
        REQUIRE(recorded.has_spectra());
        REQUIRE(recorded.has_coverage());
        const auto state = recorded.source_state(Vec3(0.0, 0.0, 150.0), Vec3(60.0, 10.0, 2.0),
                Vec3(0.1, -0.05, 1.0), 0.1, 0.0, 0.006);
        const double share = gains[unmeasured_band] / total;
        INFO("unmeasured band " << sphere.frequencies[unmeasured_band] << " Hz, share " << share);
        CHECK(recorded.unmeasured_share({-45.0, 60.0}, state.blend) == Catch::Approx(0.0).margin(1e-12));
        CHECK(recorded.unmeasured_share({45.0, 60.0}, state.blend) == Catch::Approx(share).margin(1e-6));
        CHECK(recorded.unmeasured_share({-5.0, 60.0}, state.blend) == Catch::Approx(0.5 * share).margin(1e-6));
        std::filesystem::remove(path);
    }
    // The two bands bracket the cases: 100 Hz carries about 1%, 800 Hz about two thirds.
    CHECK(gains[0] / total < 0.02);
    CHECK(gains[3] / total > 0.6);
}

// --blend and --load_factor_correction through Database::blend_at.  The
// fixtures give each sphere one constant level, so the level at the sphere's
// surface (no spreading, EAA 0) says which spheres a blend took and by how
// much.  The search rules themselves are swept on synthetic condition sets in
// test_condition_selection.cpp.
namespace {

double surface_level(const Database& db, const Database::Blend& blend)
{
    return db.eval(db.sphere_radius(), 0.0, 90.0, blend);
}

// A tip speed of 100 kt, so an advance ratio is knots / 100.
constexpr double tip_speed_100_kt = 100.0 * knot;

} // namespace

TEST_CASE("--blend nearest takes the stored condition nearest in the normalized space",
        "[sphere_database][blend]")
{
    // mu spans 0.3 and gamma 20 degrees: in raw units gamma would decide every
    // distance, which is why the search runs where the triangulation does.
    const std::vector<std::array<double, 4>> conditions = {
        {0.0, -10.0, test_ct_reference, 100.0},
        {0.3, -10.0, test_ct_reference, 110.0},
        {0.0, 10.0, test_ct_reference, 120.0},
    };
    const auto path = write_fixed_load_factor_test_database("niceops_blend_nearest.nod", conditions, true);
    const Database db(path);
    Database::BlendOptions nearest;
    nearest.policy = BlendPolicy::nearest;

    // (0.2, 1): normalized (0.67, 0.55), nearest sphere 1; in raw units
    // sphere 2 (gamma 9 degrees away against 11) would have been.
    const auto blend = db.blend_at(0.2, 1.0, test_ct_reference, nearest);
    REQUIRE(blend.weights[0] == 1.0);
    for (std::size_t k = 1; k < blend.weights.size(); k++)
    {
        REQUIRE(blend.weights[k] == 0.0);
        REQUIRE(blend.indices[k] == blend.indices[0]);
    }
    REQUIRE(surface_level(db, blend) == 110.0);
    REQUIRE(surface_level(db, db.blend_at(0.05, -8.0, test_ct_reference, nearest)) == 100.0);
    REQUIRE(surface_level(db, db.blend_at(0.02, 6.0, test_ct_reference, nearest)) == 120.0);
    // Outside the envelope it is still the nearest, from the clamped query.
    REQUIRE(surface_level(db, db.blend_at(0.9, -30.0, test_ct_reference, nearest)) == 110.0);

    // The default is unchanged: inside the triangle, a blend, not a pick.
    // (0.1, -5) is normalized (1/3, 1/4); sphere 0 is nearest.
    REQUIRE(surface_level(db, db.blend_at(0.1, -5.0, test_ct_reference, nearest)) == 100.0);
    REQUIRE(surface_level(db, db.blend_at(0.1, -5.0, test_ct_reference))
            == Catch::Approx(100.0 * 5.0 / 12.0 + 110.0 / 3.0 + 120.0 / 4.0));
    std::filesystem::remove(path);
}

TEST_CASE("--blend aam brackets speed in each path-angle row, then path angle", "[sphere_database][blend]")
{
    // Rows at -6 and -3 degrees with 60 and 75 kt in each; levels that are not
    // linear in (speed, angle), so AAM's bilinear blend and the Delaunay
    // blend differ.
    const std::vector<std::array<double, 4>> conditions = {
        {0.60, -6.0, test_ct_reference, 100.0},
        {0.75, -6.0, test_ct_reference, 106.0},
        {0.60, -3.0, test_ct_reference, 110.0},
        {0.75, -3.0, test_ct_reference, 120.0},
        {0.60, 4.0, test_ct_reference, 130.0},
    };
    const auto path = write_fixed_load_factor_test_database("niceops_blend_aam.nod", conditions, true);
    const Database db(path);
    REQUIRE(db.aam_layer_count() == 1);
    Database::BlendOptions aam;
    aam.policy = BlendPolicy::aam;
    aam.tip_speed = tip_speed_100_kt;

    // 65 kt at -4.5 degrees: a third of the way across each row's speeds, half
    // way across the rows (3 degrees apart, inside the approach gate).
    const double expected = 0.5 * (100.0 + 6.0 / 3.0) + 0.5 * (110.0 + 10.0 / 3.0);
    const auto blend = db.blend_at(0.65, -4.5, test_ct_reference, aam);
    REQUIRE(surface_level(db, blend) == Catch::Approx(expected).epsilon(1e-14));
    REQUIRE(surface_level(db, db.blend_at(0.65, -4.5, test_ct_reference)) != Catch::Approx(expected));

    // Climbing at 0.5 degrees: the -3/+4 rows are 7 degrees apart, past even
    // the departure gate, so the nearer row (-3) alone.
    REQUIRE(surface_level(db, db.blend_at(0.60, 0.5, test_ct_reference, aam)) == 110.0);
    // 110 kt: past every speed, the fastest in the row.
    REQUIRE(surface_level(db, db.blend_at(1.10, -6.0, test_ct_reference, aam)) == 106.0);

    // The 20 kt gate is converted with the tip speed: at 100 kt, mu 0.60 and
    // 0.75 are 15 kt apart and interpolated; at 150 kt they are 22.5 kt
    // apart, past the gate, and a state between them takes the nearer alone.
    aam.tip_speed = tip_speed_100_kt * 1.5;
    REQUIRE(surface_level(db, db.blend_at(0.65, -6.0, test_ct_reference, aam)) == 100.0);

    // A database with no tip speed of its own needs the vehicle's.
    aam.tip_speed = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS(db.blend_at(0.65, -4.5, test_ct_reference, aam));
    std::filesystem::remove(path);
}

TEST_CASE("--blend aam searches the nearest thrust layer of a load-factor database",
        "[sphere_database][blend]")
{
    // Not fixed_load_factor: two thrust coefficients, each a layer with its
    // own spheres.  AAM has no thrust axis, so a state takes the nearer
    // layer and searches it alone.
    const double low = 0.004, high = 0.008;
    const std::vector<std::array<double, 4>> conditions = {
        {0.5, -6.0, low, 100.0},
        {0.7, -6.0, low, 102.0},
        {0.5, 0.0, low, 104.0},
        {0.7, 0.0, low, 106.0},
        {0.5, -6.0, high, 110.0},
        {0.7, -6.0, high, 112.0},
        {0.5, 0.0, high, 114.0},
        {0.7, 0.0, high, 116.0},
    };
    const auto path = write_fixed_load_factor_test_database("niceops_blend_aam_layers.nod", conditions, false);
    const Database db(path);
    REQUIRE_FALSE(db.fixed_load_factor());
    REQUIRE(db.aam_layer_count() == 2);
    REQUIRE(db.aam_single_sphere_layers() == 0);
    Database::BlendOptions aam;
    aam.policy = BlendPolicy::aam;
    aam.tip_speed = tip_speed_100_kt;
    REQUIRE(surface_level(db, db.blend_at(0.5, -6.0, 0.0055, aam)) == 100.0);
    REQUIRE(surface_level(db, db.blend_at(0.5, -6.0, 0.0065, aam)) == 110.0);
    // Exactly between: the higher thrust, as speed ties take the faster.
    REQUIRE(surface_level(db, db.blend_at(0.5, -6.0, 0.006, aam)) == 110.0);
    // Within the layer it is the ordinary search: 60 kt, a row pair 6 degrees
    // apart (past the 3 degree approach gate), so the nearer row, two speeds.
    REQUIRE(surface_level(db, db.blend_at(0.6, -2.0, 0.0079, aam)) == Catch::Approx(115.0));
    std::filesystem::remove(path);
}

TEST_CASE("--blend aam counts the thrust layers that hold one sphere", "[sphere_database][blend]")
{
    // C_T scattered sphere by sphere rather than layered: every layer is one
    // sphere, and the run warns that AAM's search has nothing to bracket.
    const std::vector<std::array<double, 4>> conditions = {
        {0.5, -6.0, 0.0040, 100.0},
        {0.7, -6.0, 0.0050, 102.0},
        {0.5, 0.0, 0.0060, 104.0},
        {0.7, 0.0, 0.0075, 106.0},
    };
    const auto path = write_fixed_load_factor_test_database("niceops_blend_aam_scattered.nod", conditions, false);
    const Database db(path);
    REQUIRE(db.aam_layer_count() == 4);
    REQUIRE(db.aam_single_sphere_layers() == 4);
    std::filesystem::remove(path);
}

TEST_CASE("two-sided load-factor correction follows the law below the reference, to a floor",
        "[sphere_database][blend]")
{
    const auto path = write_fixed_load_factor_test_database(
            "niceops_fixed_lf_two_sided.nod", fixed_load_factor_conditions, true);
    const Database db(path);
    Database::BlendOptions two_sided;
    two_sided.load_factor_correction = LoadFactorCorrection::two_sided;
    two_sided.min_load_factor = 0.5;

    for (double load_factor : {0.5, 0.8, 1.0, 1.3, 3.0})
    {
        const auto blend = db.blend_at(0.0, 0.0, test_ct_reference * load_factor, two_sided);
        REQUIRE(blend.level_correction_db == Catch::Approx(20.0 * std::log10(load_factor)).margin(1e-12));
        REQUIRE(surface_level(db, blend) == Catch::Approx(100.0 + 20.0 * std::log10(load_factor)));
        // One-sided, the same states: nothing below the reference, the same law above it.
        const auto one_sided = db.blend_at(0.0, 0.0, test_ct_reference * load_factor);
        REQUIRE(one_sided.level_correction_db
                == (load_factor > 1.0 ? blend.level_correction_db : 0.0));
    }
    // Below the floor the correction is held there, through zero and below
    // (a state at negative g has a negative C_T, and no logarithm).
    for (double load_factor : {0.49, 0.2, 0.0, -0.5})
    {
        const auto blend = db.blend_at(0.0, 0.0, test_ct_reference * load_factor, two_sided);
        REQUIRE(blend.level_correction_db == Catch::Approx(20.0 * std::log10(0.5)));
    }
    two_sided.min_load_factor = 0.25;
    REQUIRE(db.blend_at(0.0, 0.0, test_ct_reference * 0.3, two_sided).level_correction_db
            == Catch::Approx(20.0 * std::log10(0.3)));
    REQUIRE(db.blend_at(0.0, 0.0, test_ct_reference * 0.1, two_sided).level_correction_db
            == Catch::Approx(20.0 * std::log10(0.25)));

    // An exported sphere carries it too.
    const auto sphere = db.interpolate_sphere(0.0, 0.0, test_ct_reference * 0.5,
            Database::BlendOptions {BlendPolicy::barycentric, LoadFactorCorrection::two_sided, 0.5});
    for (const auto& cell : sphere.cells)
        if (cell.dBA > -1000.0)
            REQUIRE(cell.dBA == Catch::Approx(100.0 + 20.0 * std::log10(0.5)));
    std::filesystem::remove(path);
}

TEST_CASE("direction bounds hold for two-sided corrections and the other policies",
        "[sphere_database][blend][bounds]")
{
    const std::vector<std::array<double, 4>> conditions = {
        {0.60, -6.0, test_ct_reference, 100.0},
        {0.75, -6.0, test_ct_reference, 106.0},
        {0.60, -3.0, test_ct_reference, 110.0},
        {0.75, -3.0, test_ct_reference, 120.0},
        {0.60, 4.0, test_ct_reference, 130.0},
    };
    const auto path = write_fixed_load_factor_test_database("niceops_blend_bounds.nod", conditions, true);
    const Database db(path);
    for (const auto policy : {BlendPolicy::barycentric, BlendPolicy::nearest, BlendPolicy::aam})
    {
        Database::BlendOptions options;
        options.policy = policy;
        options.tip_speed = tip_speed_100_kt;
        options.load_factor_correction = LoadFactorCorrection::two_sided;
        std::vector<Database::SourceState> states;
        // Two states at one condition and different load factors, and a few
        // more around the envelope.
        for (const auto& c : std::vector<std::array<double, 3>> {
                     {0.65, -4.5, 0.6}, {0.65, -4.5, 1.0}, {0.62, 0.5, 0.3}, {0.9, -9.0, 1.7}})
        {
            states.push_back(db.source_state(Vec3(0.0, 0.0, 100.0), Vec3(50.0, 0.0, -5.0),
                    Vec3(0.05, 0.0, 1.0), c[0], c[1], test_ct_reference * c[2], options));
        }
        const auto bounds = db.direction_bounds(states);
        REQUIRE(bounds.usable());
        const double radius = db.sphere_radius();
        for (std::size_t s = 0; s < states.size(); s++)
        {
            for (double x = -300.0; x <= 300.0; x += 37.0)
            {
                for (double y = -300.0; y <= 300.0; y += 41.0)
                {
                    const Vec3 observer(x, y, 0.0);
                    const Vec3 delta = observer - states[s].position;
                    const double squared_range = delta.squaredNorm();
                    if (squared_range <= radius * radius)
                        continue;
                    const int bin = DirectionBounds::bin(states[s].frame.nose.dot(delta),
                            states[s].frame.normal.dot(delta),
                            states[s].frame.starboard.dot(delta), squared_range);
                    const double level = db.level_at_observer(observer, states[s]);
                    INFO("policy " << to_string(policy) << ", state " << s);
                    REQUIRE(bounds.numerator(s, bin)
                            >= std::pow(10.0, 0.1 * level) * squared_range * (1.0 - 1e-9));
                }
            }
        }
        // cull_range stays a bound under a negative correction.
        const double cutoff = 95.0;
        const double range = db.cull_range(states[0].blend, cutoff);
        REQUIRE(std::isfinite(range));
        REQUIRE(db.eval(range, 0.0, 90.0, states[0].blend) <= cutoff + 1e-9);
    }
    std::filesystem::remove(path);
}

// ---- Format 2 (multisphere and phase, milestone 1): the flight-path frame, lossless
// spheres, the run's density in C_T, and the pure-tone sources' loader.

namespace {

void set_root_text(const std::string& path, const char* name, const std::string& value)
{
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, name, value.size(), value.c_str()) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);
}

void set_root_int(const std::string& path, const char* name, int value)
{
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    REQUIRE(nc_put_att_int(ncid, NC_GLOBAL, name, NC_INT, 1, &value) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);
}

// Overwrite one variable with `value` in every condition group.
void fill_group_variable(const std::string& path, const char* name, double value)
{
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    int n = 0;
    REQUIRE(nc_inq_grps(ncid, &n, nullptr) == NC_NOERR);
    std::vector<int> groups(static_cast<std::size_t>(n));
    REQUIRE(nc_inq_grps(ncid, &n, groups.data()) == NC_NOERR);
    for (const int group : groups)
    {
        int varid = 0;
        REQUIRE(nc_inq_varid(group, name, &varid) == NC_NOERR);
        int ndims = 0;
        REQUIRE(nc_inq_varndims(group, varid, &ndims) == NC_NOERR);
        std::vector<int> dims(static_cast<std::size_t>(ndims));
        REQUIRE(nc_inq_vardimid(group, varid, dims.data()) == NC_NOERR);
        std::size_t count = 1;
        for (const int dim : dims)
        {
            std::size_t length = 0;
            REQUIRE(nc_inq_dimlen(group, dim, &length) == NC_NOERR);
            count *= length;
        }
        const std::vector<double> values(count, value);
        REQUIRE(nc_put_var_double(group, varid, values.data()) == NC_NOERR);
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
}

// A dBA that varies with direction, so a frame turned the wrong way shows.
double directional_dba(std::size_t condition, std::size_t channel)
{
    return 100.0 + static_cast<double>(condition) + 1.5 * static_cast<double>(channel / 4)
            - 0.7 * static_cast<double>(channel % 4);
}

// Pure-tone sources added to a three-condition, 4 x 4, two-band database
// (write_shared_grid_test_database), laid out as format 2 is: each source a subgroup of
// every condition group named by its tag, its tones' amplitude and phase over the
// group's (PHI, THETA) grid.
struct ToneFixture
{
    std::vector<std::string> tags = {"front", "rear"};
    std::vector<double> shaft_rates = {40.0, -40.0};
    std::vector<int> harmonics = {2, 4};
    // The frequency of tone k of source s, or the exact shaft order when unset.
    std::function<double(std::size_t, std::size_t)> frequency;
    // The phase (deg) of tone k at grid cell (m, n).
    std::function<double(std::size_t, std::size_t, std::size_t)> phase = [](std::size_t m, std::size_t n,
                                                                            std::size_t k) {
        return 10.0 * static_cast<double>(m) + 5.0 * static_cast<double>(n) + 30.0 * static_cast<double>(k);
    };
    std::string band_content = "total"; // empty: absent
    std::string phase_reference = "rotor_azimuth"; // empty: absent
    std::string sync_group = "main"; // empty: absent
    std::string condition_axes; // empty: absent
    int version = 2;
    // Leave the second source out of the second condition.
    bool drop_rear_from_condition_1 = false;
    // The band centers of the spectrum beside the tones.
    std::vector<double> bands = {500.0, 2000.0};
    // The level (dB) of tone k of source s at grid cell (m, n); unset, a slope over
    // the grid, the same for every source.
    std::function<double(std::size_t, std::size_t, std::size_t, std::size_t)> amplitude;
    // Each source's hub (forward, starboard, up), m; unset, +-1.5 m fore and aft,
    // 0.3 m up.
    std::function<std::array<double, 3>(std::size_t)> center;
    // The rotor azimuth (deg) source s's phases were locked to at condition i
    // (the optional azimuth); unset, none written.
    std::function<double(std::size_t, std::size_t)> azimuth;
    // Rows (channels) with phi descending, as write_shared_grid_test_database's
    // reverse_phi_rows lays them out; the tones follow the same rows.
    bool reverse_phi_rows = false;
    // The root's tone_speed_exponent; NaN: none written.
    double tone_speed_exponent = std::numeric_limits<double>::quiet_NaN();
    // The incoherent_amplitude (dB) of tone k of source s at grid cell (m, n) at
    // condition i; unset, none written.  Only the sources it is given for when
    // `incoherent_sources` is not empty.
    std::function<double(std::size_t, std::size_t, std::size_t, std::size_t)> incoherent;
    std::vector<std::size_t> incoherent_sources;
    // Leave incoherent_amplitude out of the second condition.
    bool drop_incoherent_from_condition_1 = false;
    // The level (dB) and phase (deg) of tone k of source s at grid cell (m, n) at condition i, overriding amplitude
    // and phase where set: tones that differ between conditions.
    std::function<double(std::size_t, std::size_t, std::size_t, std::size_t, std::size_t)> condition_amplitude;
    std::function<double(std::size_t, std::size_t, std::size_t, std::size_t, std::size_t)> condition_phase;
    // The sphere grid (deg); unset, the 4 x 4 of write_shared_grid_test_database.
    std::vector<double> grid_phis = {-90.0, -30.0, 30.0, 90.0};
    std::vector<double> grid_thetas = {0.0, 60.0, 120.0, 180.0};
    // The incoherent_amplitude (dB) at condition i, overriding incoherent where set.
    std::function<double(std::size_t, std::size_t, std::size_t, std::size_t, std::size_t)> condition_incoherent;
    // The root's tone_phase_across_conditions; empty: absent.
    std::string phase_across_conditions;
};

std::string write_tone_test_database(const std::string& name, const ToneFixture& f)
{
    const auto path = write_shared_grid_test_database(name, fixed_load_factor_conditions, false, true, 30.48, {},
            f.reverse_phi_rows, f.bands, {}, f.grid_phis, f.grid_thetas);
    const std::size_t n_phi = f.grid_phis.size(), n_theta = f.grid_thetas.size();
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    std::string list;
    for (const auto& tag : f.tags)
        list += (list.empty() ? "" : ",") + tag;
    REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "sources", list.size(), list.c_str()) == NC_NOERR);
    if (!f.band_content.empty())
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "band_content", f.band_content.size(), f.band_content.c_str())
                == NC_NOERR);
    if (!f.condition_axes.empty())
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "condition_axes", f.condition_axes.size(),
                        f.condition_axes.c_str())
                == NC_NOERR);
    if (!f.phase_across_conditions.empty())
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "tone_phase_across_conditions", f.phase_across_conditions.size(),
                        f.phase_across_conditions.c_str())
                == NC_NOERR);
    if (std::isfinite(f.tone_speed_exponent))
        REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "tone_speed_exponent", NC_DOUBLE, 1, &f.tone_speed_exponent)
                == NC_NOERR);
    int n_groups = 0;
    REQUIRE(nc_inq_grps(ncid, &n_groups, nullptr) == NC_NOERR);
    std::vector<int> groups(static_cast<std::size_t>(n_groups));
    REQUIRE(nc_inq_grps(ncid, &n_groups, groups.data()) == NC_NOERR);
    struct SourceVars
    {
        int group, center, shaft_rate, harmonic, frequency, amplitude, phase, azimuth, incoherent;
        std::size_t s, condition;
    };
    std::vector<SourceVars> vars;
    const std::size_t n_tones = f.harmonics.size();
    for (std::size_t i = 0; i < groups.size(); i++)
    {
        int phi_dim = 0, theta_dim = 0;
        REQUIRE(nc_inq_dimid(groups[i], "PHI", &phi_dim) == NC_NOERR);
        REQUIRE(nc_inq_dimid(groups[i], "THETA", &theta_dim) == NC_NOERR);
        for (std::size_t s = 0; s < f.tags.size(); s++)
        {
            if (f.drop_rear_from_condition_1 && i == 1 && s == 1)
                continue;
            SourceVars v {0, 0, 0, 0, 0, 0, 0, -1, -1, s, i};
            REQUIRE(nc_def_grp(groups[i], f.tags[s].c_str(), &v.group) == NC_NOERR);
            int tone_dim = 0, xyz_dim = 0;
            REQUIRE(nc_def_dim(v.group, "tone", n_tones, &tone_dim) == NC_NOERR);
            REQUIRE(nc_def_dim(v.group, "xyz", 3, &xyz_dim) == NC_NOERR);
            REQUIRE(nc_def_var(v.group, "center", NC_DOUBLE, 1, &xyz_dim, &v.center) == NC_NOERR);
            REQUIRE(nc_def_var(v.group, "shaft_rate", NC_DOUBLE, 0, nullptr, &v.shaft_rate) == NC_NOERR);
            REQUIRE(nc_def_var(v.group, "harmonic", NC_INT, 1, &tone_dim, &v.harmonic) == NC_NOERR);
            REQUIRE(nc_def_var(v.group, "frequency", NC_DOUBLE, 1, &tone_dim, &v.frequency) == NC_NOERR);
            const int dims[3] = {phi_dim, theta_dim, tone_dim};
            REQUIRE(nc_def_var(v.group, "amplitude", NC_DOUBLE, 3, dims, &v.amplitude) == NC_NOERR);
            REQUIRE(nc_def_var(v.group, "phase", NC_DOUBLE, 3, dims, &v.phase) == NC_NOERR);
            if (f.azimuth)
                REQUIRE(nc_def_var(v.group, "azimuth", NC_DOUBLE, 0, nullptr, &v.azimuth) == NC_NOERR);
            if (f.incoherent && !(f.drop_incoherent_from_condition_1 && i == 1)
                    && (f.incoherent_sources.empty()
                            || std::find(f.incoherent_sources.begin(), f.incoherent_sources.end(), s)
                                    != f.incoherent_sources.end()))
                REQUIRE(nc_def_var(v.group, "incoherent_amplitude", NC_DOUBLE, 3, dims, &v.incoherent) == NC_NOERR);
            if (!f.phase_reference.empty())
                REQUIRE(nc_put_att_text(v.group, NC_GLOBAL, "phase_reference", f.phase_reference.size(),
                                f.phase_reference.c_str())
                        == NC_NOERR);
            if (!f.sync_group.empty())
                REQUIRE(nc_put_att_text(v.group, NC_GLOBAL, "sync_group", f.sync_group.size(), f.sync_group.c_str())
                        == NC_NOERR);
            vars.push_back(v);
        }
    }
    REQUIRE(nc_enddef(ncid) == NC_NOERR);
    int version_var = 0;
    REQUIRE(nc_inq_varid(ncid, "database_version", &version_var) == NC_NOERR);
    REQUIRE(nc_put_var_int(ncid, version_var, &f.version) == NC_NOERR);
    for (const auto& v : vars)
    {
        const std::array<double, 3> hub = f.center ? f.center(v.s) : std::array<double, 3> {v.s == 0 ? 1.5 : -1.5, 0.0, 0.3};
        const double center[3] = {hub[0], hub[1], hub[2]};
        REQUIRE(nc_put_var_double(v.group, v.center, center) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.shaft_rate, &f.shaft_rates[v.s]) == NC_NOERR);
        if (f.azimuth)
        {
            const double azimuth = f.azimuth(v.s, v.condition);
            REQUIRE(nc_put_var_double(v.group, v.azimuth, &azimuth) == NC_NOERR);
        }
        REQUIRE(nc_put_var_int(v.group, v.harmonic, f.harmonics.data()) == NC_NOERR);
        std::vector<double> frequency(n_tones);
        for (std::size_t k = 0; k < n_tones; k++)
            frequency[k] = f.frequency ? f.frequency(v.s, k)
                                       : f.harmonics[k] * std::fabs(f.shaft_rates[v.s]) / (2.0 * pi);
        REQUIRE(nc_put_var_double(v.group, v.frequency, frequency.data()) == NC_NOERR);
        std::vector<double> amplitude, phase;
        for (std::size_t row = 0; row < n_phi; row++)
            for (std::size_t n = 0; n < n_theta; n++)
                for (std::size_t k = 0; k < n_tones; k++)
                {
                    // The file's row `row` is sorted phi index m.
                    const std::size_t m = f.reverse_phi_rows ? n_phi - 1 - row : row;
                    amplitude.push_back(f.condition_amplitude ? f.condition_amplitude(v.condition, v.s, m, n, k)
                                    : f.amplitude ? f.amplitude(v.s, m, n, k)
                                                  : 80.0 + 2.0 * static_cast<double>(m) - static_cast<double>(n)
                                    - 3.0 * static_cast<double>(k));
                    phase.push_back(f.condition_phase ? f.condition_phase(v.condition, v.s, m, n, k)
                                                      : f.phase(m, n, k));
                }
        REQUIRE(nc_put_var_double(v.group, v.amplitude, amplitude.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(v.group, v.phase, phase.data()) == NC_NOERR);
        if (v.incoherent >= 0)
        {
            std::vector<double> incoherent;
            for (std::size_t row = 0; row < n_phi; row++)
                for (std::size_t n = 0; n < n_theta; n++)
                    for (std::size_t k = 0; k < n_tones; k++)
                        incoherent.push_back(f.condition_incoherent
                                        ? f.condition_incoherent(v.condition, v.s, f.reverse_phi_rows ? n_phi - 1 - row : row,
                                                  n, k)
                                        : f.incoherent(v.s, f.reverse_phi_rows ? n_phi - 1 - row : row, n, k));
            REQUIRE(nc_put_var_double(v.group, v.incoherent, incoherent.data()) == NC_NOERR);
        }
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
    return path;
}

} // namespace

TEST_CASE("tones land in the direction their rows name, as the bands beside them do", "[sphere_database][format2]")
{
    // A file whose rows are not in sorted (phi, theta) order: the bands are put in
    // their cells by the channels' own angles, and the tones beside them must be
    // too, or each tone sits in another direction than its bands.
    ToneFixture sorted;
    ToneFixture reversed;
    reversed.reverse_phi_rows = true;
    DatabaseLoadOptions evaluated;
    evaluated.tones_evaluated = true;
    const auto a_path = write_tone_test_database("niceops_tones_sorted_rows.nod", sorted);
    const auto b_path = write_tone_test_database("niceops_tones_reversed_rows.nod", reversed);
    const Database a(a_path, evaluated), b(b_path, evaluated);
    REQUIRE(a.tone_sources().size() == b.tone_sources().size());
    for (std::size_t s = 0; s < a.tone_sources().size(); s++)
    {
        REQUIRE(a.tone_sources()[s].amplitudes.size() == b.tone_sources()[s].amplitudes.size());
        REQUIRE(a.tone_sources()[s].amplitudes == b.tone_sources()[s].amplitudes);
    }
    std::filesystem::remove(a_path);
    std::filesystem::remove(b_path);
}

TEST_CASE("the flight-path frame's nose is the velocity, and level flight is the level frame",
        "[sphere_database][format2]")
{
    // Climbing at 10 degrees with a level tip-path plane: the level frame's nose is the
    // velocity's horizontal part, the flight-path frame's the velocity itself, with its up
    // tilted back by the same angle.
    const double gamma = 10.0 * pi / 180.0;
    const Vec3 climb(std::cos(gamma), 0.0, std::sin(gamma));
    const Vec3 up(0.0, 0.0, 1.0);
    const SphereFrame level = sphere_frame(climb * 40.0, up);
    const SphereFrame path = flight_path_sphere_frame(climb * 40.0, up);
    REQUIRE(lookup_angles(path, climb)[1] < 1e-6);
    REQUIRE(std::fabs(lookup_angles(level, climb)[1] - 10.0) < 1e-9);
    REQUIRE(std::fabs(path.normal.dot(Vec3(-std::sin(gamma), 0.0, std::cos(gamma))) - 1.0) < 1e-12);
    REQUIRE(std::fabs(path.starboard.dot(level.starboard) - 1.0) < 1e-12);
    // Level flight: the same frame, so the same angles everywhere.
    const Vec3 cruise(30.0, 5.0, 0.0);
    const SphereFrame a = sphere_frame(cruise, up);
    const SphereFrame b = flight_path_sphere_frame(cruise, up);
    for (double x = -1.0; x <= 1.0; x += 0.25)
        for (double z = -1.0; z <= 0.5; z += 0.25)
        {
            const Vec3 d = Vec3(x, 0.3, z).normalized();
            const auto la = lookup_angles(a, d), lb = lookup_angles(b, d);
            REQUIRE(std::fabs(la[0] - lb[0]) < 1e-9);
            REQUIRE(std::fabs(la[1] - lb[1]) < 1e-9);
        }
    // No velocity, or one along the TPP normal: the level frame's own fallback.
    const SphereFrame still = flight_path_sphere_frame(Vec3(0.0, 0.0, 0.0), up);
    const SphereFrame fallback = sphere_frame(Vec3(0.0, 0.0, 0.0), up);
    REQUIRE(still.nose.dot(fallback.nose) == 1.0);
    const SphereFrame vertical = flight_path_sphere_frame(Vec3(0.0, 0.0, 5.0), up);
    REQUIRE(std::fabs(vertical.nose.norm() - 1.0) < 1e-12);
    REQUIRE(std::fabs(vertical.normal.dot(vertical.nose)) < 1e-12);
}

TEST_CASE("a flight-path database in level flight reads as the same data labeled level",
        "[sphere_database][format2]")
{
    // The degenerate case: with no climb the two frames coincide, so the levels must too.
    const auto level_path = write_shared_grid_test_database("niceops_frame_level.nod",
            fixed_load_factor_conditions, false, false, 30.48, directional_dba);
    const auto path_path = write_shared_grid_test_database("niceops_frame_path.nod",
            fixed_load_factor_conditions, false, false, 30.48, directional_dba);
    set_root_text(path_path, "sphere_frame", "flight_path");
    const Database level(level_path), path(path_path);
    REQUIRE(path.sphere_frame_kind() == SphereFrameKind::flight_path);
    const Vec3 source(0.0, 0.0, 150.0), normal(0.0, 0.0, 1.0);
    const auto cruise_level = level.source_state(source, Vec3(40.0, 8.0, 0.0), normal, 0.4, 0.3, test_ct_reference);
    const auto cruise_path = path.source_state(source, Vec3(40.0, 8.0, 0.0), normal, 0.4, 0.3, test_ct_reference);
    double worst = 0.0;
    for (double x = -400.0; x <= 400.0; x += 50.0)
        for (double y = -400.0; y <= 400.0; y += 50.0)
        {
            const Vec3 observer(x, y, 0.0);
            worst = std::max(worst, std::fabs(level.level_at_observer(observer, cruise_level)
                                            - path.level_at_observer(observer, cruise_path)));
        }
    REQUIRE(worst < 1e-9);
    // Climbing, they read the sphere differently.
    const auto climb_level = level.source_state(source, Vec3(40.0, 0.0, 12.0), normal, 0.4, 0.3, test_ct_reference);
    const auto climb_path = path.source_state(source, Vec3(40.0, 0.0, 12.0), normal, 0.4, 0.3, test_ct_reference);
    double largest = 0.0;
    for (double x = -400.0; x <= 400.0; x += 50.0)
        largest = std::max(largest, std::fabs(level.level_at_observer(Vec3(x, 30.0, 0.0), climb_level)
                                            - path.level_at_observer(Vec3(x, 30.0, 0.0), climb_path)));
    REQUIRE(largest > 0.01);
    std::filesystem::remove(level_path);
    std::filesystem::remove(path_path);
}

TEST_CASE("an accelerating state reads the steady flight at its effective path angle, turned with its thrust axis",
        "[sphere_database][format2]")
{
    // What an "effective" database's spheres are (flight_path_angle_reference): the
    // state's thrust axis turned upright, velocity and observer with it, is a steady
    // flight whose geometric path angle is the state's effective one.  So the two must
    // read the same level, through every way a run reads a sphere, in either frame.
    const std::vector<std::array<double, 4>> conditions
            = {{0.1, -20.0, test_ct_reference, 0.0}, {0.4, -20.0, test_ct_reference, 0.0},
                {0.1, 20.0, test_ct_reference, 0.0}, {0.4, 20.0, test_ct_reference, 0.0}};
    const std::vector<double> phis = {-150.0, -90.0, -30.0, 30.0, 90.0, 150.0};
    const std::vector<double> thetas = {0.0, 45.0, 90.0, 135.0, 180.0};
    const auto level = [&](std::size_t condition, std::size_t cell) {
        const double phi = phis[cell / thetas.size()] * pi / 180.0, theta = thetas[cell % thetas.size()] * pi / 180.0;
        return 90.0 + 0.4 * conditions[condition][1] + 10.0 * conditions[condition][0] + 8.0 * std::cos(theta)
                + 5.0 * std::sin(theta) * std::sin(phi) - 3.0 * std::sin(theta) * std::cos(phi);
    };
    const auto path = write_shared_grid_test_database("niceops_effective_state.nod", conditions, true, true, 30.48, level,
            false, {500.0, 2000.0},
            [&](std::size_t condition, std::size_t cell, std::size_t band) { return level(condition, cell) - 3.0 * band; },
            phis, thetas);
    dimensional_data vehicle;
    vehicle.tip_speed = 200.0;
    vehicle.radius = 6.0;
    vehicle.rho = 1.2;
    vehicle.weight = test_ct_reference * vehicle.rho * vehicle.tip_speed * vehicle.tip_speed * pi * 36.0;
    // Slowing down in level flight; speeding up in a climb; a level left turn; a descending, slowing right turn.
    const double motions[4][6] = {{45.0, 0.0, 0.0, -0.15, 0.0, 0.0}, {40.0, 10.0, 3.0, 0.12, 0.03, 0.02},
            {50.0, 0.0, 0.0, 0.0, 0.45, 0.0}, {30.0, -20.0, -4.0, -0.1, -0.35, 0.05}};
    for (const char* frame : {"level", "flight_path"})
    {
        set_root_text(path, "sphere_frame", frame);
        const Database database(path);
        for (const auto& m : motions)
        {
            State state {};
            state.vx = m[0];
            state.vy = m[1];
            state.vz = m[2];
            state.nx = m[3];
            state.ny = m[4];
            state.nz = 1.0 + m[5];
            derive_flight_parameters(state, vehicle);
            const Vec3 velocity(m[0], m[1], m[2]), thrust(state.nx, state.ny, state.nz);
            // The turn taking the thrust axis to the vertical: rows of any right-handed triad on it.
            const Vec3 a = Vec3(0.3, 1.0, 0.1).cross(thrust).normalized(), b = thrust.cross(a);
            const auto upright = [&](const Vec3& v) { return Vec3(a.dot(v), b.dot(v), thrust.dot(v)); };
            State steady {};
            const Vec3 u = upright(velocity);
            steady.vx = u.x;
            steady.vy = u.y;
            steady.vz = u.z;
            steady.nz = 1.0;
            derive_flight_parameters(steady, vehicle);
            CHECK(std::fabs(steady.fpa - state.fpa_e) < 1e-9);
            // One thrust, so that the load factor is not in the comparison.
            const auto source = [&](const State& s, bool qsam) {
                const auto c = state_condition(s, database, qsam, 2.0, {});
                const auto nose = nose_direction(s, std::nullopt);
                return database.source_state(Vec3(0.0, 0.0, 0.0), Vec3(nose[0], nose[1], nose[2]),
                        Vec3(s.nx, s.ny, s.nz), c.advance_ratio, c.flight_path_angle, test_ct_reference);
            };
            const auto flown = source(state, true), reference = source(steady, true), geometric = source(state, false);
            double worst = 0.0, off = 0.0;
            for (double x = -400.0; x <= 400.0; x += 100.0)
                for (double y = -350.0; y <= 350.0; y += 100.0)
                {
                    const Vec3 observer(x, y, -120.0), turned = upright(observer);
                    const double here = database.level_at_observer(observer, flown);
                    worst = std::max(worst, std::fabs(here - database.level_at_observer(turned, reference)));
                    off = std::max(off, std::fabs(here - database.level_at_observer(observer, geometric)));
                    double bands[2], expected[2];
                    database.spectrum_along(flown, observer.normalized(), bands, 0, 2);
                    database.spectrum_along(reference, turned.normalized(), expected, 0, 2);
                    for (int k = 0; k < 2; k++)
                        worst = std::max(worst, std::fabs(bands[k] - expected[k]));
                }
            CHECK(worst < 1e-9);
            // The path angle to the horizontal is another condition (a level turn's is the same one).
            if (std::fabs(state.fpa - state.fpa_e) > 1.0)
                CHECK(off > 0.4);
        }
    }
    // A left turn's rotor leans left, so the ground straight below is to port of its axis, by the bank.
    const auto bank = lookup_angles(sphere_frame(Vec3(50.0, 0.0, 0.0), Vec3(0.0, std::tan(0.5), 1.0)), Vec3(0.0, 0.0, -1.0));
    CHECK(std::fabs(bank[0] + 0.5 * 180.0 / pi) < 1e-9);
    // And slowing down tips it back, nose up, so that point is behind the axis.
    const auto slowing = lookup_angles(sphere_frame(Vec3(50.0, 0.0, 0.0), Vec3(-std::tan(0.1), 0.0, 1.0)), Vec3(0.0, 0.0, -1.0));
    CHECK(std::fabs(slowing[1] - (90.0 + 0.1 * 180.0 / pi)) < 1e-9);
    std::filesystem::remove(path);
}

TEST_CASE("lossless sphere levels absorb from the hub, others from the sphere", "[sphere_database][format2]")
{
    // EAA 5 dB/km everywhere, and two bands, on a 30.48 m sphere.
    const double radius = 30.48;
    const auto plain_path = write_shared_grid_test_database("niceops_lossy.nod", fixed_load_factor_conditions,
            false, true, radius);
    const auto lossless_path = write_shared_grid_test_database("niceops_lossless.nod",
            fixed_load_factor_conditions, false, true, radius);
    const auto zero_path = write_shared_grid_test_database("niceops_lossless_zero.nod",
            fixed_load_factor_conditions, false, true, radius);
    for (const auto& p : {plain_path, lossless_path, zero_path})
        fill_group_variable(p, "EAA", 5.0);
    set_root_int(lossless_path, "sphere_levels_lossless", 1);
    set_root_int(zero_path, "sphere_levels_lossless", 0);
    const Database plain(plain_path), lossless(lossless_path), zero(zero_path);
    REQUIRE(!plain.sphere_levels_lossless());
    REQUIRE(lossless.sphere_levels_lossless());
    REQUIRE(!zero.sphere_levels_lossless());
    const auto blend = plain.blend_at(0.3, 0.3, test_ct_reference);
    const double absorption[2] = {0.002, 0.01};
    for (const double range : {500.0, 1000.0, 3000.0})
    {
        const double a = plain.eval(range, 0.0, 90.0, blend);
        // The broadband path's EAA runs over the radius too.
        REQUIRE(std::fabs(a - lossless.eval(range, 0.0, 90.0, blend) - 5.0 * radius * 1e-3) < 1e-9);
        // An explicit 0 is the default, to the bit.
        REQUIRE(zero.eval(range, 0.0, 90.0, blend) == a);
        double plain_levels[2], lossless_levels[2], zero_levels[2];
        plain.eval_spectrum(range, 0.0, 90.0, blend, absorption, plain_levels);
        lossless.eval_spectrum(range, 0.0, 90.0, blend, absorption, lossless_levels);
        zero.eval_spectrum(range, 0.0, 90.0, blend, absorption, zero_levels);
        for (std::size_t band = 0; band < 2; band++)
        {
            REQUIRE(std::fabs(plain_levels[band] - lossless_levels[band] - absorption[band] * radius) < 1e-9);
            REQUIRE(zero_levels[band] == plain_levels[band]);
        }
    }
    // Inside the sphere the level is the surface's, absorbed over the radius.
    double inside[2], surface[2];
    lossless.eval_spectrum(5.0, 0.0, 90.0, blend, absorption, inside);
    lossless.eval_spectrum(radius, 0.0, 90.0, blend, absorption, surface);
    REQUIRE(inside[0] == surface[0]);
    REQUIRE(inside[1] == surface[1]);
    // An export keeps the flag.
    const auto exported = (std::filesystem::temp_directory_path() / "niceops_lossless_export.nod").string();
    write_sphere(lossless.interpolate_sphere(0.3, 0.3, test_ct_reference), exported);
    REQUIRE(Database(exported).sphere_levels_lossless());
    set_root_int(zero_path, "sphere_levels_lossless", 2);
    REQUIRE_THROWS_WITH(Database(zero_path), Catch::Matchers::ContainsSubstring("sphere_levels_lossless 2"));
    for (const auto& p : {plain_path, lossless_path, zero_path, exported})
        std::filesystem::remove(p);
}

TEST_CASE("--condition_density scales C_T by the density ratio, and 1 leaves it alone",
        "[sphere_database][format2]")
{
    REQUIRE(parse_condition_density("vehicle") == ConditionDensity::vehicle);
    REQUIRE(parse_condition_density("atmosphere") == ConditionDensity::atmosphere);
    REQUIRE(!parse_condition_density("run").has_value());
    REQUIRE(std::string(to_string(ConditionDensity::atmosphere)) == "atmosphere");
    State state {};
    state.mu = 0.2;
    state.fpa = -3.0;
    state.fpa_e = -3.0;
    state.CT = 0.0071234567;
    const Database& database = test::demo_database();
    const auto as_built = state_condition(state, database, true, 2.0, {});
    REQUIRE(as_built.thrust_coefficient == state.CT);
    const auto same_air = state_condition(state, database, true, 2.0, {}, 1.0);
    REQUIRE(same_air.thrust_coefficient == state.CT);
    // A run's air 10 percent less dense than the vehicle file's raises C_T by 1/0.9.
    const auto thin = state_condition(state, database, true, 2.0, {}, 1.0 / 0.9);
    REQUIRE(std::fabs(thin.thrust_coefficient - state.CT / 0.9) < 1e-15);
    // Dry air at 15 C and 101.325 kPa: 1.2250 kg/m^3.
    Atmosphere air;
    air.temperature = 288.15;
    air.pressure = 101.325;
    REQUIRE(std::fabs(air.density() - 1.2250) < 1e-4);
}

TEST_CASE("the root attributes of format 2 are read, and bad values refused", "[sphere_database][format2]")
{
    const auto path = write_shared_grid_test_database("niceops_format2_root.nod", fixed_load_factor_conditions,
            false, true);
    {
        const Database database(path);
        REQUIRE(database.thrust_coefficient_density() == ThrustCoefficientDensity::vehicle);
        REQUIRE(database.band_content() == BandContent::total);
        REQUIRE(!database.has_tones());
    }
    set_root_text(path, "thrust_coefficient_density", "run");
    set_root_text(path, "band_content", "broadband");
    set_root_text(path, "condition_axes", "helicopter");
    {
        const Database database(path);
        REQUIRE(database.thrust_coefficient_density() == ThrustCoefficientDensity::run);
        REQUIRE(database.band_content() == BandContent::broadband);
        // An export says so in turn.
        const auto exported = (std::filesystem::temp_directory_path() / "niceops_format2_root_export.nod").string();
        write_sphere(database.interpolate_sphere(0.3, 0.3, test_ct_reference), exported);
        REQUIRE(Database(exported).thrust_coefficient_density() == ThrustCoefficientDensity::run);
        std::filesystem::remove(exported);
    }
    set_root_text(path, "thrust_coefficient_density", "standard");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("thrust_coefficient_density 'standard'"));
    set_root_text(path, "thrust_coefficient_density", "vehicle");
    set_root_text(path, "band_content", "tonal");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("band_content 'tonal'"));
    set_root_text(path, "band_content", "total");
    set_root_text(path, "condition_axes", "multirotor");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("multirotor axes"));
    set_root_text(path, "condition_axes", "drone");
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("condition_axes 'drone'"));
    std::filesystem::remove(path);
}

TEST_CASE("a format 2 database's pure-tone sources load", "[sphere_database][format2]")
{
    const ToneFixture fixture;
    const auto path = write_tone_test_database("niceops_tones.nod", fixture);
    const Database database(path);
    REQUIRE(database.database_version() == 2);
    REQUIRE(database.has_tones());
    const auto& sources = database.tone_sources();
    REQUIRE(sources.size() == 2);
    REQUIRE(sources[0].tag == "front");
    REQUIRE(sources[1].tag == "rear");
    REQUIRE(sources[0].phase_reference == PhaseReference::rotor_azimuth);
    REQUIRE(sources[1].sync_group == "main");
    REQUIRE(sources[0].harmonics == std::vector<int> {2, 4});
    REQUIRE(sources[1].shaft_rates.size() == 3);
    REQUIRE(sources[1].shaft_rates[2] == -40.0);
    REQUIRE(sources[1].centers[0][0] == -1.5);
    REQUIRE(std::fabs(sources[0].frequencies[1] - 4.0 * 40.0 / (2.0 * pi)) < 1e-12);
    // Cell (m 2, n 1), tone 1 at condition 2: 80 + 4 - 1 - 3 dB, phase 20 + 5 + 30 deg.
    const std::size_t cells = 16, tones = 2;
    const auto value = sources[0].amplitudes[(2 * cells + 2 * 4 + 1) * tones + 1];
    REQUIRE(std::fabs(std::abs(value) / std::pow(10.0, 80.0 / 20.0) - 1.0) < 1e-6);
    REQUIRE(std::fabs(std::arg(value) - 55.0 * pi / 180.0) < 1e-6);
    // A smooth phase is resolved.
    REQUIRE(sources[0].energy_only == std::vector<char> {0, 0});
    // The levels and bands are untouched by the sources.
    REQUIRE(database.has_spectra());
    std::filesystem::remove(path);
}

TEST_CASE("a tone whose phase the grid does not resolve is marked energy-only", "[sphere_database][format2]")
{
    // Tone 1 turns 120 degrees from one phi row to the next; tone 0 only 10.
    ToneFixture fixture;
    fixture.phase = [](std::size_t m, std::size_t n, std::size_t k) {
        return (k == 1 ? 120.0 : 10.0) * static_cast<double>(m) + 5.0 * static_cast<double>(n);
    };
    const auto path = write_tone_test_database("niceops_tones_unresolved.nod", fixture);
    REQUIRE(Database(path).tone_sources()[0].energy_only == std::vector<char> {0, 1});
    std::filesystem::remove(path);
    // Without a phase at all, every tone is energy-only.
    fixture.phase_reference = "none";
    const auto none_path = write_tone_test_database("niceops_tones_none.nod", fixture);
    REQUIRE(Database(none_path).tone_sources()[1].energy_only == std::vector<char> {1, 1});
    std::filesystem::remove(none_path);
}

TEST_CASE("a format 2 database that cannot be read as written is refused, naming why",
        "[sphere_database][format2]")
{
    const auto refused = [](const ToneFixture& fixture, const char* expected) {
        const auto path = write_tone_test_database("niceops_tones_refused.nod", fixture);
        REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring(expected));
        std::filesystem::remove(path);
    };
    ToneFixture unknown_version;
    unknown_version.version = 4;
    refused(unknown_version, "database_version 4; this NICEOPS reads formats up to 3");
    ToneFixture off_order;
    off_order.frequency = [](std::size_t s, std::size_t k) {
        return k == 1 && s == 0 ? 26.0 : (k == 0 ? 2.0 : 4.0) * 40.0 / (2.0 * pi);
    };
    refused(off_order, "is not shaft order");
    ToneFixture missing_rear;
    missing_rear.drop_rear_from_condition_1 = true;
    refused(missing_rear, "every condition must carry the same sources");
    ToneFixture no_reference;
    no_reference.phase_reference = "";
    refused(no_reference, "has no phase_reference");
    ToneFixture bad_reference;
    bad_reference.phase_reference = "hub";
    refused(bad_reference, "phase_reference 'hub'");
    ToneFixture multirotor;
    multirotor.condition_axes = "multirotor";
    refused(multirotor, "multirotor axes");
    ToneFixture silent_bands;
    silent_bands.band_content = "";
    refused(silent_bands, "no band_content");
    // Bands that leave the tones out cannot run until tones are evaluated ...
    ToneFixture broadband;
    broadband.band_content = "broadband";
    refused(broadband, "this caller does not evaluate pure tones");
    // ... and load for a caller that evaluates them.
    const auto path = write_tone_test_database("niceops_tones_broadband.nod", broadband);
    DatabaseLoadOptions evaluated;
    evaluated.tones_evaluated = true;
    REQUIRE(Database(path, evaluated).band_content() == BandContent::broadband);
    std::filesystem::remove(path);
    // A format 1 file listing sources is not one this loader can trust.
    ToneFixture version_one;
    version_one.version = 1;
    refused(version_one, "a database with sources is format 2 or 3");
}

// ---- Format 2 tones in a run (milestone 2): tones.hpp.

namespace {

// One omnidirectional tone per source (shaft order 4 at 250 Hz, 80 dB and zero
// phase everywhere), over bands that hold it.
ToneFixture omni_tones(std::vector<std::string> tags, const std::string& sync_group = "main")
{
    ToneFixture f;
    f.tags = std::move(tags);
    f.harmonics = {4};
    const double rate = 2.0 * pi * 62.5;
    f.shaft_rates.clear();
    for (std::size_t s = 0; s < f.tags.size(); s++)
        f.shaft_rates.push_back(s % 2 == 0 ? rate : -rate);
    f.bands = {125.0, 250.0, 500.0, 1000.0, 2000.0};
    f.band_content = "broadband";
    f.sync_group = sync_group;
    f.amplitude = [](std::size_t, std::size_t, std::size_t, std::size_t) { return 80.0; };
    f.phase = [](std::size_t, std::size_t, std::size_t) { return 0.0; };
    f.center = [](std::size_t s) { return std::array<double, 3> {s == 0 ? 1.5 : -1.5, 0.0, 0.0}; };
    return f;
}

struct ToneRun
{
    std::string path;
    Database database;
    ToneEvaluator tones;
    Database::SourceState state;

    ToneRun(const std::string& name, const ToneFixture& f, const ToneRunOptions& options = {},
            Vec3 position = Vec3(0.0, 0.0, 100.0))
        : path(write_tone_test_database(name, f)), database(path, evaluated()),
          tones(database, options, a_weighting_gains(database.band_centers(), BandLimits {}), 343.2),
          state(database.source_state(position, Vec3(1.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.2, 0.2,
                  test_ct_reference))
    {
    }
    ~ToneRun()
    {
        std::filesystem::remove(path);
    }
    static DatabaseLoadOptions evaluated()
    {
        DatabaseLoadOptions o;
        o.tones_evaluated = true;
        return o;
    }
    // Total tone power at an observer (p_ref^2), and the per-band arrays.
    double power(const Vec3& observer, const ToneEvaluator::Ground* ground = nullptr, double plane = 0.0,
            std::vector<double>* bands = nullptr, std::vector<double>* weighted = nullptr,
            Vec3 velocity = Vec3(0.0, 0.0, 0.0)) const
    {
        const std::size_t n = database.band_centers().size();
        std::vector<double> absorption(n, 0.0), p(n, 0.0), w(n, 0.0);
        const auto prepared = tones.prepare(state, velocity);
        tones.evaluate(state, prepared, observer, absorption.data(), ground, plane, p.data(), w.data());
        if (bands != nullptr)
            *bands = p;
        if (weighted != nullptr)
            *weighted = w;
        double total = 0.0;
        for (const double x : p)
            total += x;
        return total;
    }
};

} // namespace

TEST_CASE("a tone's arrival: its emission time solves the moving hub's light cone, and its Doppler factor",
        "[tones]")
{
    const double c = 343.2;
    const Vec3 hub(0.0, 0.0, 0.0), velocity(50.0, 0.0, -5.0), point(1000.0, 200.0, -300.0);
    const double lag = point.norm() / c;
    const ToneArrival a = tone_arrival(hub, velocity, point, lag, c);
    const Vec3 emitted = hub + velocity * a.delta;
    REQUIRE(std::fabs((point - emitted).norm() - c * (lag - a.delta)) < 1e-9);
    REQUIRE(std::fabs(a.length - (point - emitted).norm()) < 1e-9);
    const Vec3 n = (point - emitted).normalized();
    REQUIRE(std::fabs(a.doppler - (1.0 - velocity.dot(n) / c)) < 1e-15);
    // Approaching, so emitted earlier than a still hub's sound and heard higher.
    REQUIRE(a.delta < lag - point.norm() / c + 1e-12);
    REQUIRE(a.doppler < 1.0);
    // A still hub: the plain delay.
    const ToneArrival still = tone_arrival(hub, Vec3(0.0, 0.0, 0.0), point, lag, c);
    REQUIRE(std::fabs(still.delta) < 1e-12);
    REQUIRE(still.doppler == 1.0);
}

TEST_CASE("two hubs' relative phase is WOPWOP's far-field e^(+i omega n.d / (c (1 - M.n)))", "[tones]")
{
    // The form WOPWOP's tandem test pins: a hub d from another, both moving at V,
    // leads it by omega n.d / (c (1 - M.n)) at a far observer along n.
    const double c = 343.2, omega = 2.0 * pi * 500.0;
    const Vec3 velocity(60.0, 0.0, 0.0), d(1.2, -0.7, 0.4);
    const Vec3 n = Vec3(0.3, 0.5, -0.8).normalized();
    const Vec3 point = n * 20000.0;
    const double lag = point.norm() / c;
    const ToneArrival a1 = tone_arrival(Vec3(0.0, 0.0, 0.0), velocity, point, lag, c);
    const ToneArrival a2 = tone_arrival(d, velocity, point, lag, c);
    const Vec3 m = velocity / c;
    const double expected = omega * n.dot(d) / (c * (1.0 - m.dot(a1.direction)));
    REQUIRE(std::fabs(omega * (a2.delta - a1.delta) - expected) < 1e-3);
}

TEST_CASE("a tone over the ground is the exact two-ray sum with the model's Q at its frequency", "[tones]")
{
    auto fixture = omni_tones({"front"});
    fixture.center = [](std::size_t) { return std::array<double, 3> {0.0, 0.0, 0.0}; };
    const ToneRun run("niceops_tones_two_ray.nod", fixture, {}, Vec3(0.0, 0.0, 10.0));
    GroundModel ground;
    ground.receiver_height = 1.2;
    const AdmittanceTable admittance(ground, 10.0, 20000.0, 343.2);
    const ToneEvaluator::Ground g {&ground, &admittance};
    const double f = 4.0 * 62.5, k = 2.0 * pi * f / 343.2, radius = run.database.sphere_radius();
    for (const double x : {40.0, 80.0, 200.0, 600.0})
    {
        const Vec3 observer(x, 15.0, 1.2), image(x, 15.0, -1.2), hub(0.0, 0.0, 10.0);
        const double ld = (observer - hub).norm(), lr = (image - hub).norm();
        const auto q = spherical_reflection_coefficient((10.0 + 1.2) / lr, pi * f * lr / 343.2, admittance.at(f), true);
        const std::complex<double> direct = std::polar(1e4 * radius / ld, -k * ld);
        const std::complex<double> reflected
                = std::complex<double>(q[0], -q[1]) * std::polar(1e4 * radius / lr, -k * lr);
        const double exact = std::norm(direct + reflected);
        REQUIRE(std::fabs(run.power(observer, &g) / exact - 1.0) < 1e-9);
    }
}

TEST_CASE("inside the sphere a tone spreads down to --source_radius and holds below it", "[tones]")
{
    // The band path's inside-the-sphere rule (Database::eval_spectrum), for tones:
    // by default held at the sphere's surface; with a source radius r0, 1/r down
    // to r0 and held there.  No absorption here, so spreading alone.
    auto fixture = omni_tones({"front"});
    fixture.center = [](std::size_t) { return std::array<double, 3> {0.0, 0.0, 0.0}; };
    ToneRun run("niceops_tones_source_radius.nod", fixture);
    const double radius = run.database.sphere_radius();
    REQUIRE(radius < 90.0);
    const auto at = [&](double d) { return run.power(Vec3(0.0, 0.0, 100.0 - d)); };
    const double surface = at(radius);
    REQUIRE(surface > 0.0);
    REQUIRE(std::fabs(at(0.5 * radius) / surface - 1.0) < 1e-12);
    run.database.set_source_radius(0.25 * radius);
    REQUIRE(std::fabs(at(radius) / surface - 1.0) < 1e-12);
    REQUIRE(std::fabs(at(0.5 * radius) / surface - 4.0) < 1e-9);
    REQUIRE(std::fabs(at(0.25 * radius) / surface - 16.0) < 1e-9);
    REQUIRE(std::fabs(at(0.1 * radius) / surface - 16.0) < 1e-9);
}

TEST_CASE("a tone's ground is the band model's at any observer height", "[tones]")
{
    // The band model (excess_ground_attenuation on straight_ray) takes the plane
    // z = 0, the source's height above it, its own receiver height and the
    // horizontal separation, and puts the ratio on the direct level at the
    // observer itself.  The tone path must describe the same two rays wherever the
    // observer file puts the microphone: at one frequency, its ground is
    // |1 + Q (R1/R2) e^{-ik(R2 - R1)}|^2 of that geometry times the free field at
    // the observer.
    auto fixture = omni_tones({"front"});
    fixture.center = [](std::size_t) { return std::array<double, 3> {0.0, 0.0, 0.0}; };
    const ToneRun run("niceops_tones_band_geometry.nod", fixture, {}, Vec3(0.0, 0.0, 10.0));
    GroundModel ground;
    ground.receiver_height = 1.2;
    const AdmittanceTable admittance(ground, 10.0, 20000.0, 343.2);
    const ToneEvaluator::Ground g {&ground, &admittance};
    const double f = 4.0 * 62.5, k = 2.0 * pi * f / 343.2, radius = run.database.sphere_radius();
    const double hs = 10.0, hr = 1.2;
    for (const double z : {0.0, 1.2, 5.0})
        for (const double x : {40.0, 80.0, 200.0, 600.0})
        {
            const Vec3 observer(x, 15.0, z), hub(0.0, 0.0, hs);
            const double d = std::hypot(x, 15.0);
            const double r1 = std::hypot(d, hs - hr), r2 = std::hypot(d, hs + hr);
            const auto q = spherical_reflection_coefficient((hs + hr) / r2, pi * f * r2 / 343.2, admittance.at(f),
                    true);
            const std::complex<double> ratio
                    = 1.0 + std::complex<double>(q[0], -q[1]) * (r1 / r2) * std::polar(1.0, -k * (r2 - r1));
            const double free = std::pow(1e4 * radius / (observer - hub).norm(), 2.0);
            const double exact = free * std::norm(ratio);
            REQUIRE(std::fabs(run.power(observer, &g) / exact - 1.0) < 1e-9);
        }
}

TEST_CASE("a caller's tone counts are the evaluator's own, handed over once", "[tones]")
{
    // The run keeps its counts per thread and adds them once (no shared
    // counter per tone in the hot loop); the totals must be the same as the
    // evaluator's own counting.
    // A fixture whose levels and phases vary over the sphere, with the
    // near-field term on, so there is something to count.
    const auto path = write_tone_test_database("niceops_tones_counts.nod", ToneFixture {});
    DatabaseLoadOptions load;
    load.tones_evaluated = true;
    load.tone_near_field = true;
    const Database database(path, load);
    ToneRunOptions options;
    options.near_field = true;
    const ToneEvaluator tones(database, options, a_weighting_gains(database.band_centers(), BandLimits {}), 343.2);
    const auto state = database.source_state(Vec3(0.0, 0.0, 100.0), Vec3(1.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.2,
            0.2, test_ct_reference);
    struct
    {
        const Database& database;
        const ToneEvaluator& tones;
        const Database::SourceState& state;
    } run {database, tones, state};
    const std::size_t n = run.database.band_centers().size();
    std::vector<double> absorption(n, 0.0), p(n, 0.0), w(n, 0.0), q(n, 0.0), v(n, 0.0);
    const auto prepared = run.tones.prepare(run.state, Vec3(0.0, 0.0, 0.0));
    const Vec3 observer(300.0, 50.0, 0.0);
    run.tones.evaluate(run.state, prepared, observer, absorption.data(), nullptr, 0.0, p.data(), w.data());
    const std::size_t own = run.tones.near_field_evaluations();
    REQUIRE(own > 0);
    ToneEvaluator::Counts kept;
    run.tones.evaluate(run.state, prepared, observer, absorption.data(), nullptr, 0.0, q.data(), v.data(), &kept);
    REQUIRE(run.tones.near_field_evaluations() == own);
    REQUIRE(kept.near_field_evaluations == own);
    run.tones.add_counts(kept);
    REQUIRE(run.tones.near_field_evaluations() == 2 * own);
    REQUIRE(p == q);
    REQUIRE(w == v);
    std::filesystem::remove(path);
}

TEST_CASE("two rotors in one sync group: +6 dB in phase, a null in antiphase, +3 dB in energy", "[tones]")
{
    // On the plane between the two hubs, below the vehicle: the same path to both.
    const Vec3 observer(0.0, 0.0, -9900.0);
    const double one = ToneRun("niceops_tones_one.nod", omni_tones({"front"})).power(observer);
    REQUIRE(one > 0.0);
    const double together = ToneRun("niceops_tones_pair.nod", omni_tones({"front", "rear"})).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(together / one) - 20.0 * std::log10(2.0)) < 1e-9);
    // Shaft order 4: 45 degrees of azimuth is half a cycle.
    ToneRunOptions antiphase;
    antiphase.rotor_azimuth_deg["rear"] = 45.0;
    const double null = ToneRun("niceops_tones_null.nod", omni_tones({"front", "rear"}), antiphase).power(observer);
    REQUIRE(null < 1e-12 * one);
    ToneRunOptions energy;
    energy.coherence = ToneCoherence::energy;
    const double summed = ToneRun("niceops_tones_energy.nod", omni_tones({"front", "rear"}), energy).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(summed / one) - 10.0 * std::log10(2.0)) < 1e-9);
    const double free_running = ToneRun("niceops_tones_free.nod", omni_tones({"front", "rear"}, "")).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(free_running / one) - 10.0 * std::log10(2.0)) < 1e-9);
    // A run-time group makes free-running rotors coherent again.
    ToneRunOptions declared;
    declared.sync_groups = {{"front", "rear"}};
    const double grouped
            = ToneRun("niceops_tones_declared.nod", omni_tones({"front", "rear"}, ""), declared).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(grouped / one) - 20.0 * std::log10(2.0)) < 1e-9);
}

TEST_CASE("replayed rotors interfere at their logged azimuths, and sound at their logged rates", "[tones]")
{
    // Free-running sources (no database group) replayed from a log: together they are
    // a coherent group at the logged azimuths, as a sync group at those azimuths is.
    const Vec3 observer(0.0, 0.0, -9900.0);
    const double one = ToneRun("niceops_tones_history_one.nod", omni_tones({"front"})).power(observer);
    auto history = [](double offset_deg, double rate) {
        RotorHistory h;
        h.time = {-1.0, 1.0};
        h.azimuth = {offset_deg * pi / 180.0 - rate, offset_deg * pi / 180.0 + rate};
        h.rate = {rate, rate};
        return h;
    };
    const double rate = 2.0 * pi * 62.5;
    ToneRunOptions together;
    together.rotor_history = {{"front", history(0.0, rate)}, {"rear", history(0.0, rate)}};
    const double in_phase
            = ToneRun("niceops_tones_history_pair.nod", omni_tones({"front", "rear"}, ""), together).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(in_phase / one) - 20.0 * std::log10(2.0)) < 1e-9);
    ToneRunOptions apart;
    apart.rotor_history = {{"front", history(0.0, rate)}, {"rear", history(45.0, rate)}};
    const double null
            = ToneRun("niceops_tones_history_null.nod", omni_tones({"front", "rear"}, ""), apart).power(observer);
    REQUIRE(null < 1e-12 * one);
    // Rotors the database has at different rates (a measured multirotor's) replay together.
    auto unequal = omni_tones({"front", "rear"}, "");
    unequal.shaft_rates = {rate, -1.1 * rate};
    ToneRunOptions replayed;
    replayed.rotor_history = {{"front", history(0.0, rate)}, {"rear", history(0.0, rate)}};
    const double unequal_pair = ToneRun("niceops_tones_history_unequal.nod", unequal, replayed).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(unequal_pair / one) - 20.0 * std::log10(2.0)) < 1e-9);
    // A rotor logged at another rate sounds at it: shaft order 4 of 2 pi 100 rad/s is 400 Hz.
    ToneRunOptions faster;
    faster.rotor_history = {{"front", history(0.0, 2.0 * pi * 100.0)}};
    ToneRun run("niceops_tones_history_rate.nod", omni_tones({"front"}, ""), faster);
    const auto prepared = run.tones.prepare(run.state, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 0.5);
    REQUIRE(std::fabs(prepared.frequencies[0] - 400.0) < 1e-9);
    REQUIRE(std::fabs(prepared.azimuths[0] - 0.5 * 2.0 * pi * 100.0) < 1e-9);
    // A replayed rotor cannot also be set or grouped.
    ToneRunOptions both = faster;
    both.rotor_azimuth_deg["front"] = 10.0;
    REQUIRE_THROWS(ToneRun("niceops_tones_history_both.nod", omni_tones({"front"}, ""), both));
}

TEST_CASE("a tone's incoherent part adds in energy, each source alone, with its own arrivals' interference",
        "[tones]")
{
    // An incoherent part at the tone's own level, over a directivity whose phase
    // is uniform, doubles each source's power exactly, in free field and over the
    // ground (its direct and reflected arrivals interfere as the tone's do).
    const Vec3 observer(300.0, 40.0, 1.2);
    auto plain = omni_tones({"front"});
    plain.center = [](std::size_t) { return std::array<double, 3> {0.0, 0.0, 0.0}; };
    auto doubled = plain;
    doubled.incoherent = [](std::size_t, std::size_t, std::size_t, std::size_t) { return 80.0; };
    ToneRunOptions energy;
    energy.coherence = ToneCoherence::energy;
    const ToneRun a("niceops_tones_incoherent_plain.nod", plain, energy, Vec3(0.0, 0.0, 10.0));
    const ToneRun b("niceops_tones_incoherent_doubled.nod", doubled, energy, Vec3(0.0, 0.0, 10.0));
    REQUIRE(std::fabs(b.power(observer) / a.power(observer) - 2.0) < 1e-9);
    GroundModel ground;
    ground.receiver_height = 1.2;
    const AdmittanceTable admittance(ground, 10.0, 20000.0, 343.2);
    const ToneEvaluator::Ground g {&ground, &admittance};
    for (const double x : {40.0, 300.0, 900.0})
    {
        const Vec3 at(x, 15.0, 1.2);
        REQUIRE(std::fabs(b.power(at, &g) / a.power(at, &g) - 2.0) < 1e-9);
        // An observer off the model's receiver height takes the ratio there too.
        const Vec3 off(x, 15.0, 4.0);
        REQUIRE(std::fabs(b.power(off, &g) / a.power(off, &g) - 2.0) < 1e-9);
    }

    // Two rotors in one sync group: the tones add coherently, the incoherent parts
    // in energy, each the source's own power (the energy run's).
    auto pair = omni_tones({"front", "rear"});
    pair.amplitude = [](std::size_t s, std::size_t m, std::size_t n, std::size_t) {
        return 80.0 - 3.0 * static_cast<double>(s) + static_cast<double>(m) - 0.5 * static_cast<double>(n);
    };
    auto pair_incoherent = pair;
    pair_incoherent.incoherent = [&pair](std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return pair.amplitude(s, m, n, k);
    };
    const ToneRun coherent("niceops_tones_incoherent_pair.nod", pair);
    const ToneRun coherent_with("niceops_tones_incoherent_pair_with.nod", pair_incoherent);
    const ToneRun separate("niceops_tones_incoherent_pair_energy.nod", pair, energy);
    const Vec3 far(150.0, -60.0, 0.0);
    const double expected = coherent.power(far) + separate.power(far);
    // Float storage: the tone as a complex magnitude, its incoherent part in dB.
    REQUIRE(std::fabs(coherent_with.power(far) - expected) < 1e-7 * expected);

    // A source with the incoherent part at some conditions only is refused.
    auto partial = doubled;
    partial.drop_incoherent_from_condition_1 = true;
    REQUIRE_THROWS(ToneRun("niceops_tones_incoherent_partial.nod", partial));
    auto infinite = doubled;
    infinite.incoherent = [](std::size_t, std::size_t, std::size_t, std::size_t) {
        return std::numeric_limits<double>::infinity();
    };
    REQUIRE_THROWS(ToneRun("niceops_tones_incoherent_inf.nod", infinite));
}

TEST_CASE("a tone's pressure follows its rotor's speed where the database gives tone_speed_exponent", "[tones]")
{
    // RPM^6 in level is pressure as the rate cubed: a rotor replayed 10 % faster
    // than the database's rate is 1.1^6 louder; without the exponent it is not.
    const Vec3 observer(0.0, 0.0, -9900.0);
    const double rate = 2.0 * pi * 62.5;
    auto history = [](double w) {
        RotorHistory h;
        h.time = {-1.0, 1.0};
        h.azimuth = {-w, w};
        h.rate = {w, w};
        return h;
    };
    auto scaled = omni_tones({"front"}, "");
    scaled.tone_speed_exponent = 3.0;
    // Its incoherent part scales with it.
    scaled.incoherent = [](std::size_t, std::size_t, std::size_t, std::size_t) { return 86.0; };
    ToneRunOptions at_rate, faster;
    at_rate.rotor_history = {{"front", history(rate)}};
    faster.rotor_history = {{"front", history(1.1 * rate)}};
    const double base = ToneRun("niceops_tones_speed_base.nod", scaled, at_rate).power(observer);
    const double fast = ToneRun("niceops_tones_speed_fast.nod", scaled, faster).power(observer);
    REQUIRE(std::fabs(fast / base - std::pow(1.1, 6.0)) < 1e-9 * std::pow(1.1, 6.0));
    auto unscaled = scaled;
    unscaled.tone_speed_exponent = std::numeric_limits<double>::quiet_NaN();
    const double plain = ToneRun("niceops_tones_speed_plain.nod", unscaled, faster).power(observer);
    REQUIRE(std::fabs(plain / base - 1.0) < 1e-9);
    // A sync group held at the members' mean rate scales each by (mean / own)^3.
    auto unequal = omni_tones({"front", "rear"}, "");
    unequal.shaft_rates = {rate, -1.2 * rate};
    unequal.tone_speed_exponent = 3.0;
    ToneRunOptions locked;
    locked.sync_groups = {{"front", "rear"}};
    ToneRun run("niceops_tones_speed_group.nod", unequal, locked);
    const auto prepared = run.tones.prepare(run.state, Vec3(0.0, 0.0, 0.0));
    REQUIRE(std::fabs(prepared.amplitude_scales[0] - std::pow(1.1, 3.0)) < 1e-12);
    REQUIRE(std::fabs(prepared.amplitude_scales[1] - std::pow(1.1 / 1.2, 3.0)) < 1e-12);
    // A negative or non-finite exponent is refused.
    auto bad = omni_tones({"front"}, "");
    bad.tone_speed_exponent = -1.0;
    REQUIRE_THROWS(ToneRun("niceops_tones_speed_bad.nod", bad));
}

TEST_CASE("a rotor history file is unwrapped against its rate, and refused when it is not a history", "[tones]")
{
    const auto path = (std::filesystem::temp_directory_path() / "niceops_rotor_history.csv").string();
    auto write = [&](const std::string& text) {
        std::ofstream(path) << text;
    };
    // 50 rad/s logged every 0.1 s: 5 rad (286 deg) a step, wrapped to [-180, 180).
    std::ostringstream text;
    text.precision(17);
    text << "time,M1_azimuth,M1_rate,M2_azimuth,M2_rate\n";
    for (int k = 0; k <= 10; k++)
    {
        const double a = 50.0 * 0.1 * k * 180.0 / pi;
        text << 0.1 * k << "," << std::remainder(a, 360.0) << ",-50," << std::remainder(2.0 * a, 360.0) << ",100\n";
    }
    write(text.str());
    const auto h = read_rotor_history(path);
    REQUIRE(h.size() == 2);
    REQUIRE(std::fabs(h.at("M1").azimuth.back() - h.at("M1").azimuth.front() - 50.0) < 1e-9);
    REQUIRE(std::fabs(h.at("M2").azimuth.back() - h.at("M2").azimuth.front() - 100.0) < 1e-9);
    REQUIRE(h.at("M1").rate.front() == 50.0);
    REQUIRE(std::fabs(h.at("M1").azimuth_at(0.55) - h.at("M1").azimuth.front() - 27.5) < 1e-9);
    write("time,M1_azimuth,M1_rate\n0,0,10\n0,1,10\n");
    REQUIRE_THROWS(read_rotor_history(path));
    write("time,M1_azimuth\n0,0\n1,1\n");
    REQUIRE_THROWS(read_rotor_history(path));
    write("time,M1_azimuth,M1_rate\n0,0,10\n1,1,10\nend\n");
    REQUIRE_THROWS(read_rotor_history(path));
    std::filesystem::remove(path);
}

TEST_CASE("a rotor's recorded azimuth is the default phasing, and --rotor_azimuth replaces it", "[tones]")
{
    // The phases are locked to azimuths 10 and 55 degrees: 45 degrees apart, half a
    // cycle of shaft order 4, so the pair as predicted cancels below the vehicle.
    const Vec3 observer(0.0, 0.0, -9900.0);
    const double one = ToneRun("niceops_tones_az_one.nod", omni_tones({"front"})).power(observer);
    auto recorded = omni_tones({"front", "rear"});
    recorded.azimuth = [](std::size_t s, std::size_t) { return s == 0 ? 10.0 : 55.0; };
    const double as_predicted = ToneRun("niceops_tones_az_rec.nod", recorded).power(observer);
    REQUIRE(as_predicted < 1e-12 * one);
    // Set absolutely: the rear at the front's azimuth, so in phase.
    ToneRunOptions turned;
    turned.rotor_azimuth_deg["rear"] = 10.0;
    const double in_phase = ToneRun("niceops_tones_az_set.nod", recorded, turned).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(in_phase / one) - 20.0 * std::log10(2.0)) < 1e-9);
    // Without a recorded azimuth the stored phases stand as they are (in phase here).
    const double unrecorded = ToneRun("niceops_tones_az_none.nod", omni_tones({"front", "rear"})).power(observer);
    REQUIRE(std::fabs(10.0 * std::log10(unrecorded / one) - 20.0 * std::log10(2.0)) < 1e-9);
}

TEST_CASE("a tone in a uniform wind: still air in the frame moving with it", "[tones]")
{
    const double c = 343.2;
    const Vec3 wind(10.0, 0.0, 0.0), still(0.0, 0.0, 0.0), hub(0.0, 0.0, 0.0);
    // A still hub and microphone: no frequency shift, and sound reaches 1000 m
    // downwind in 1000 / (c + W) and upwind in 1000 / (c - W).
    const ToneArrival down = tone_arrival(hub, still, Vec3(1000.0, 0.0, 0.0), 1000.0 / (c + 10.0), c, wind);
    REQUIRE(std::fabs(down.delta) < 1e-9);
    REQUIRE(std::fabs(down.doppler - 1.0) < 1e-15);
    const ToneArrival up = tone_arrival(hub, still, Vec3(-1000.0, 0.0, 0.0), 1000.0 / (c - 10.0), c, wind);
    REQUIRE(std::fabs(up.delta) < 1e-9);
    REQUIRE(std::fabs(up.doppler - 1.0) < 1e-15);
    // Across the wind the wave normal leans upwind of the line of sight.
    const ToneArrival across = tone_arrival(hub, still, Vec3(0.0, 1000.0, 0.0), 1000.0 / c, c, wind);
    REQUIRE(across.direction.x < 0.0);
    // A hub drifting with the wind is a still source in the air's frame, heard by a
    // microphone moving at -W: the still-air solve at the moved point, and the
    // observer's Doppler factor alone.
    const Vec3 point(400.0, -300.0, -250.0);
    const double lag = point.norm() / c;
    const ToneArrival drifting = tone_arrival(hub, wind, point, lag, c, wind);
    const ToneArrival moved = tone_arrival(hub, still, point - wind * lag, lag, c);
    REQUIRE(std::fabs(drifting.delta - moved.delta) < 1e-12);
    REQUIRE(std::fabs(drifting.length - moved.length) < 1e-9);
    REQUIRE((drifting.direction - moved.direction).norm() < 1e-12);
    REQUIRE(std::fabs(drifting.doppler - 1.0 / (1.0 + wind.dot(drifting.direction) / c)) < 1e-15);
    // Calm air is the calm solve, to the bit.
    const Vec3 velocity(50.0, 0.0, -5.0);
    const ToneArrival calm = tone_arrival(hub, velocity, point, lag, c, still);
    const ToneArrival plain = tone_arrival(hub, velocity, point, lag, c);
    REQUIRE(calm.delta == plain.delta);
    REQUIRE(calm.length == plain.length);
    REQUIRE(calm.doppler == plain.doppler);
    REQUIRE((calm.direction - plain.direction).norm() == 0.0);
}

TEST_CASE("one source sums the same coherently or in energy, to the bit", "[tones]")
{
    auto fixture = omni_tones({"front"});
    fixture.harmonics = {2, 4, 6};
    fixture.phase = [](std::size_t m, std::size_t n, std::size_t k) {
        return 10.0 * static_cast<double>(m) + 7.0 * static_cast<double>(n) + 20.0 * static_cast<double>(k);
    };
    fixture.amplitude = [](std::size_t, std::size_t m, std::size_t n, std::size_t k) {
        return 80.0 - static_cast<double>(m) + 0.5 * static_cast<double>(n) - 2.0 * static_cast<double>(k);
    };
    ToneRunOptions energy;
    energy.coherence = ToneCoherence::energy;
    const ToneRun coherent("niceops_tones_c.nod", fixture), summed("niceops_tones_e.nod", fixture, energy);
    GroundModel ground;
    ground.turbulence = 4e-4;
    const AdmittanceTable admittance(ground, 10.0, 20000.0, 343.2);
    const ToneEvaluator::Ground g {&ground, &admittance};
    for (const Vec3 observer : {Vec3(120.0, -40.0, 1.2), Vec3(-300.0, 250.0, 1.2), Vec3(5.0, 5.0, 1.2)})
    {
        std::vector<double> a, b, wa, wb;
        coherent.power(observer, &g, 0.0, &a, &wa, Vec3(30.0, 0.0, 0.0));
        summed.power(observer, &g, 0.0, &b, &wb, Vec3(30.0, 0.0, 0.0));
        REQUIRE(a == b);
        REQUIRE(wa == wb);
    }
}

TEST_CASE("a tone is filed into its band, A-weighted at its own frequency", "[tones]")
{
    const ToneRun run("niceops_tones_band.nod", omni_tones({"front"}));
    std::vector<double> bands, weighted;
    run.power(Vec3(300.0, 0.0, 1.2), nullptr, 0.0, &bands, &weighted);
    for (std::size_t b = 0; b < bands.size(); b++)
        REQUIRE((b == 1) == (bands[b] > 0.0));
    const double f = 4.0 * 62.5;
    REQUIRE(std::fabs(weighted[1] / (bands[1] * std::pow(10.0, 0.1 * a_weighting(f))) - 1.0) < 1e-12);
    // Moving toward the observer, the tone is heard higher: f / (1 - M.n).
    std::vector<double> moving;
    run.power(Vec3(300.0, 0.0, 1.2), nullptr, 0.0, &moving, nullptr, Vec3(200.0, 0.0, 0.0));
    REQUIRE(moving[2] > 0.0);
    REQUIRE(run.tones.band_of(f / (1.0 - 200.0 / 343.2 * 0.95)) == 2);
}

TEST_CASE("the band fallback is the free-field tones times the band correction, to the bit", "[tones]")
{
    const ToneRun run("niceops_tones_fallback.nod", omni_tones({"front", "rear"}));
    std::vector<double> power, weighted;
    const Vec3 observer(400.0, 100.0, 1.2);
    run.power(observer, nullptr, 0.0, &power, &weighted);
    GroundModel ground;
    const auto& centers = run.database.band_centers();
    const auto impedance = ground_impedance(ground, centers);
    std::vector<double> ratio(centers.size());
    excess_ground_attenuation(ground, impedance, 100.0, observer.horizontal_norm(), 343.2, centers, ratio.data(), 0,
            centers.size(), true);
    std::vector<double> bands(centers.size(), 40.0), expected_bands = bands;
    const double level = add_tone_power(55.0, power.data(), weighted.data(), ratio.data(), 0, centers.size(),
            bands.data());
    double total = std::pow(10.0, 0.1 * 55.0);
    for (std::size_t b = 0; b < centers.size(); b++)
    {
        total += weighted[b] * ratio[b];
        if (power[b] > 0.0)
            expected_bands[b] = 10.0 * std::log10(std::pow(10.0, 0.1 * expected_bands[b]) + power[b] * ratio[b]);
    }
    REQUIRE(level == 10.0 * std::log10(total));
    REQUIRE(bands == expected_bands);
}

TEST_CASE("tone groups refuse what cannot add coherently, naming why", "[tones]")
{
    auto unequal = omni_tones({"front", "rear"});
    unequal.shaft_rates = {2.0 * pi * 62.5, -2.0 * pi * 60.0};
    unequal.frequency = [&](std::size_t s, std::size_t) { return 4.0 * (s == 0 ? 62.5 : 60.0); };
    REQUIRE_THROWS_WITH(ToneRun("niceops_tones_unequal.nod", unequal),
            Catch::Matchers::ContainsSubstring("must share a shaft rate"));
    // Declared at run time, the same pair is held at its mean rate.
    ToneRunOptions declared;
    declared.sync_groups = {{"front", "rear"}};
    auto free_pair = unequal;
    free_pair.sync_group = "";
    const ToneRun held("niceops_tones_held.nod", free_pair, declared);
    const auto prepared = held.tones.prepare(held.state, Vec3(0.0, 0.0, 0.0));
    REQUIRE(std::fabs(prepared.group_rates[0] - 2.0 * pi * 61.25) < 1e-9);
    REQUIRE(prepared.frequencies[0] == prepared.frequencies[1]);
    REQUIRE(std::fabs(prepared.frequencies[0] - 4.0 * 61.25) < 1e-9);
    ToneRunOptions unknown;
    unknown.sync_groups = {{"front", "middle"}};
    REQUIRE_THROWS_WITH(ToneRun("niceops_tones_unknown.nod", free_pair, unknown),
            Catch::Matchers::ContainsSubstring("does not carry"));
    ToneRunOptions azimuth;
    azimuth.rotor_azimuth_deg["tail"] = 10.0;
    REQUIRE_THROWS_WITH(ToneRun("niceops_tones_azimuth.nod", free_pair, azimuth),
            Catch::Matchers::ContainsSubstring("--rotor_azimuth names source tail"));
    auto relative = omni_tones({"front", "rear"}, "");
    relative.phase_reference = "relative";
    REQUIRE_THROWS_WITH(ToneRun("niceops_tones_relative.nod", relative, declared),
            Catch::Matchers::ContainsSubstring("cannot add coherently with another rotor"));
    std::map<std::string, double> parsed;
    parse_rotor_azimuths("front=10, rear=-22.5", parsed);
    REQUIRE(parsed.at("rear") == -22.5);
    REQUIRE_THROWS_WITH(parse_rotor_azimuths("front", parsed), Catch::Matchers::ContainsSubstring("tag=degrees"));
    REQUIRE(parse_sync_group("a, b ,c") == std::vector<std::string> {"a", "b", "c"});
}

// ---- Multirotor operating conditions (milestone 4): momentum similarity's axes
// (x, z, M_h), per-condition speed ratios, and phase unwinding about the shaft.

namespace {

struct MultirotorFixture
{
    // Each condition's (x, z, M_h), in the fixture's condition order.
    std::vector<std::array<double, 3>> conditions = {{0.0, 0.0, 0.25}, {1.0, 0.0, 0.25}, {0.0, 1.0, 0.25}};
    // Source s's speed ratio at condition i.
    std::function<double(std::size_t, std::size_t)> speed_ratio = [](std::size_t s, std::size_t i) {
        return 1.0 + 0.1 * static_cast<double>(i) + 0.01 * static_cast<double>(s);
    };
    bool rotor_count = true, rotor_radius = true, hover_ct = true, speed_ratios = true;
    // thrust_coefficient_density = run, which a multirotor database must record.
    bool run_density = true;
    bool keep_fixed_load_factor = false;
};

constexpr int test_rotors = 6;
constexpr double test_rotor_radius = 0.3556;
constexpr double test_hover_ct = 0.009;

// A tone database (write_tone_test_database) restated in multirotor axes.
std::string write_multirotor_test_database(const std::string& name, ToneFixture tones, const MultirotorFixture& m)
{
    tones.condition_axes = "multirotor";
    const auto path = write_tone_test_database(name, tones);
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    if (m.rotor_count)
        REQUIRE(nc_put_att_int(ncid, NC_GLOBAL, "rotor_count", NC_INT, 1, &test_rotors) == NC_NOERR);
    if (m.rotor_radius)
        REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "rotor_radius_m", NC_DOUBLE, 1, &test_rotor_radius) == NC_NOERR);
    if (m.hover_ct)
        REQUIRE(nc_put_att_double(ncid, NC_GLOBAL, "hover_thrust_coefficient", NC_DOUBLE, 1, &test_hover_ct)
                == NC_NOERR);
    if (m.run_density)
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "thrust_coefficient_density", 3, "run") == NC_NOERR);
    int n = 0;
    REQUIRE(nc_inq_grps(ncid, &n, nullptr) == NC_NOERR);
    std::vector<int> groups(static_cast<std::size_t>(n));
    REQUIRE(nc_inq_grps(ncid, &n, groups.data()) == NC_NOERR);
    REQUIRE(groups.size() == m.conditions.size());
    std::vector<std::array<int, 3>> axis_vars;
    std::vector<std::vector<std::pair<int, int>>> ratio_vars(groups.size());
    for (std::size_t i = 0; i < groups.size(); i++)
    {
        std::array<int, 3> v {};
        REQUIRE(nc_def_var(groups[i], "inplane_speed_ratio", NC_DOUBLE, 0, nullptr, &v[0]) == NC_NOERR);
        REQUIRE(nc_def_var(groups[i], "axial_speed_ratio", NC_DOUBLE, 0, nullptr, &v[1]) == NC_NOERR);
        REQUIRE(nc_def_var(groups[i], "hover_tip_mach", NC_DOUBLE, 0, nullptr, &v[2]) == NC_NOERR);
        axis_vars.push_back(v);
        if (!m.speed_ratios)
            continue;
        for (std::size_t s = 0; s < tones.tags.size(); s++)
        {
            int sid = 0, var = 0;
            REQUIRE(nc_inq_grp_ncid(groups[i], tones.tags[s].c_str(), &sid) == NC_NOERR);
            REQUIRE(nc_def_var(sid, "speed_ratio", NC_DOUBLE, 0, nullptr, &var) == NC_NOERR);
            ratio_vars[i].emplace_back(sid, var);
        }
    }
    REQUIRE(nc_enddef(ncid) == NC_NOERR);
    if (!m.keep_fixed_load_factor)
    {
        int fixed = 0;
        REQUIRE(nc_inq_varid(ncid, "fixed_load_factor", &fixed) == NC_NOERR);
        const short off = 0;
        REQUIRE(nc_put_var_short(ncid, fixed, &off) == NC_NOERR);
    }
    for (std::size_t i = 0; i < groups.size(); i++)
    {
        for (std::size_t a = 0; a < 3; a++)
            REQUIRE(nc_put_var_double(groups[i], axis_vars[i][a], &m.conditions[i][a]) == NC_NOERR);
        for (std::size_t s = 0; s < ratio_vars[i].size(); s++)
        {
            const double ratio = m.speed_ratio(s, i);
            REQUIRE(nc_put_var_double(ratio_vars[i][s].first, ratio_vars[i][s].second, &ratio) == NC_NOERR);
        }
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
    return path;
}

State multirotor_state(Vec3 velocity, Vec3 thrust, double load_factor)
{
    State s {};
    s.vx = velocity.x;
    s.vy = velocity.y;
    s.vz = velocity.z;
    s.nx = thrust.x;
    s.ny = thrust.y;
    s.nz = thrust.z;
    s.LF = load_factor;
    return s;
}

} // namespace

TEST_CASE("a multirotor state's x, z and M_h are momentum similarity's", "[multirotor]")
{
    const auto path = write_multirotor_test_database("niceops_multirotor_axes.nod", {}, {});
    const Database database(path);
    REQUIRE(database.multirotor());
    REQUIRE(database.rotor_count() == test_rotors);
    REQUIRE(database.multirotor_rotor_radius() == test_rotor_radius);
    REQUIRE(database.hover_thrust_coefficient() == test_hover_ct);
    const double W = 160.0, rho = 1.2, c = 340.0;
    const double disk = pi * test_rotor_radius * test_rotor_radius;
    const auto v_h = [&](double n) { return std::sqrt(n * W / (2.0 * rho * test_rotors * disk)); };
    const auto tip = [&](double n) { return std::sqrt(n * W / (test_rotors * rho * disk * test_hover_ct)); };
    const auto near = [](double a, double b) { return std::fabs(a - b) <= 1e-12 * std::max(1.0, std::fabs(b)); };
    const Vec3 up(0.0, 0.0, 1.0);

    // Hover: the origin, at the hover tip speed.
    auto k = multirotor_condition(multirotor_state(Vec3(0.0, 0.0, 0.0), up, 1.0), database, W, rho, c);
    REQUIRE(k.advance_ratio == 0.0);
    REQUIRE(k.flight_path_angle == 0.0);
    REQUIRE(near(k.thrust_coefficient, tip(1.0) / c));
    REQUIRE(near(k.hover_rotor_speed, tip(1.0) / test_rotor_radius));
    REQUIRE(!k.load_floored);
    // Level flight at 8 m/s: in plane only.
    k = multirotor_condition(multirotor_state(Vec3(8.0, 0.0, 0.0), up, 1.0), database, W, rho, c);
    REQUIRE(near(k.advance_ratio, 8.0 / v_h(1.0)));
    REQUIRE(k.flight_path_angle == 0.0);
    // A vertical climb at 3 m/s and a descent at 2: axial only, signed.
    k = multirotor_condition(multirotor_state(Vec3(0.0, 0.0, 3.0), up, 1.0), database, W, rho, c);
    REQUIRE(k.advance_ratio == 0.0);
    REQUIRE(near(k.flight_path_angle, 3.0 / v_h(1.0)));
    k = multirotor_condition(multirotor_state(Vec3(0.0, 0.0, -2.0), up, 1.0), database, W, rho, c);
    REQUIRE(near(k.flight_path_angle, -2.0 / v_h(1.0)));
    // A banked turn at 1.5 g: the thrust tilted about the velocity, the weight
    // times the load factor in v_h and Omega_h.
    const double bank = std::acos(1.0 / 1.5);
    k = multirotor_condition(multirotor_state(Vec3(10.0, 0.0, 0.0), Vec3(0.0, std::sin(bank), std::cos(bank)), 1.5),
            database, W, rho, c);
    REQUIRE(near(k.advance_ratio, 10.0 / v_h(1.5)));
    REQUIRE(std::fabs(k.flight_path_angle) < 1e-12);
    REQUIRE(near(k.thrust_coefficient, tip(1.5) / c));
    // Forward climb with the disk tilted 10 degrees forward: u split along the thrust.
    const double tilt = 10.0 * pi / 180.0;
    const Vec3 n(std::sin(tilt), 0.0, std::cos(tilt)), u(10.0, 0.0, 2.0);
    k = multirotor_condition(multirotor_state(u, n, 1.0), database, W, rho, c);
    const double axial = u.dot(n);
    REQUIRE(near(k.flight_path_angle, axial / v_h(1.0)));
    REQUIRE(near(k.advance_ratio, (u - axial * n).norm() / v_h(1.0)));
    // The wind is taken out: the air-relative velocity sets the axes.
    auto windy = multirotor_state(Vec3(12.0, 0.0, 0.0), up, 1.0);
    windy.wx = 4.0;
    k = multirotor_condition(windy, database, W, rho, c);
    REQUIRE(near(k.advance_ratio, 8.0 / v_h(1.0)));
    // A load factor near zero is held at the floor, and says so.
    k = multirotor_condition(multirotor_state(Vec3(5.0, 0.0, 0.0), up, 0.0), database, W, rho, c);
    REQUIRE(k.load_floored);
    REQUIRE(near(k.thrust_coefficient, tip(multirotor_minimum_load_factor) / c));
    std::filesystem::remove(path);
}

TEST_CASE("a multirotor database blends over the axes it varies; a node is its condition", "[multirotor]")
{
    const ToneFixture tones;
    const MultirotorFixture fixture;
    const auto path = write_multirotor_test_database("niceops_multirotor_blend.nod", tones, fixture);
    const Database database(path);
    // One M_h across the database: the triangulation is over (x, z).
    REQUIRE(database.active_condition_axes() == std::array<bool, 3> {true, true, false});
    REQUIRE(database.condition(1) == std::array<double, 3> {1.0, 0.0, 0.25});
    const double omega_h = 210.0;
    const auto rate = [&](const Database::Blend& blend, std::size_t s) {
        auto b = blend;
        b.hover_rotor_speed = omega_h;
        return database.tone_shaft_rate(s, b);
    };
    // At a node: that condition's speed ratio times the state's Omega_h, in the
    // rotor's own sense; its tones the shaft orders of that.
    auto blend = database.blend_at(1.0, 0.0, 0.25);
    for (std::size_t s = 0; s < 2; s++)
    {
        const double expected = std::copysign(fixture.speed_ratio(s, 1) * omega_h, tones.shaft_rates[s]);
        REQUIRE(std::fabs(rate(blend, s) - expected) < 1e-9);
        auto b = blend;
        b.hover_rotor_speed = omega_h;
        double frequencies[2];
        database.tone_frequencies(s, b, frequencies);
        for (std::size_t t = 0; t < 2; t++)
            REQUIRE(std::fabs(frequencies[t] - tones.harmonics[t] * std::fabs(expected) / (2.0 * pi)) < 1e-9);
    }
    REQUIRE(!blend.advance_ratio_clamped);
    REQUIRE(!blend.thrust_coefficient_clamped);
    // A node's tones are that condition's, at its grid nodes.
    const Vec3 position(0.0, 0.0, 100.0), velocity(10.0, 0.0, 0.0), normal(0.0, 0.0, 1.0);
    const auto state = database.source_state(position, velocity, normal, 1.0, 0.0, 0.25);
    const auto& source = database.tone_sources()[0];
    const std::size_t cells = 16, n_tones = 2;
    const double phis[4] = {-90.0, -30.0, 30.0, 90.0}, thetas[4] = {0.0, 60.0, 120.0, 180.0};
    for (std::size_t m = 1; m < 3; m++)
        for (std::size_t n = 1; n < 3; n++)
        {
            const double p = phis[m] * pi / 180.0, t = thetas[n] * pi / 180.0;
            const Vec3 d = state.frame.nose * std::cos(t) + state.frame.starboard * (std::sin(t) * std::sin(p))
                    - state.frame.normal * (std::sin(t) * std::cos(p));
            Database::ToneLookup out[2];
            database.tone_directivity(0, state, d.normalized(), out);
            for (std::size_t k = 0; k < n_tones; k++)
            {
                const auto a = source.amplitudes[(1 * cells + m * 4 + n) * n_tones + k];
                REQUIRE(std::fabs(out[k].level_db - 20.0 * std::log10(std::abs(a))) < 1e-4);
                REQUIRE(std::fabs(std::remainder(out[k].phase - std::arg(a), 2.0 * pi)) < 1e-5);
            }
        }
    // Halfway between two conditions: their weights halve, and so the rate.
    blend = database.blend_at(0.5, 0.0, 0.25);
    const double half = 0.5 * (fixture.speed_ratio(0, 0) + fixture.speed_ratio(0, 1)) * omega_h;
    REQUIRE(std::fabs(rate(blend, 0) - std::copysign(half, tones.shaft_rates[0])) < 1e-9);
    // Off the database's one M_h: clamped there, and said to be.
    blend = database.blend_at(0.5, 0.0, 0.3);
    REQUIRE(blend.thrust_coefficient_clamped);
    REQUIRE(std::fabs(rate(blend, 0) - std::copysign(half, tones.shaft_rates[0])) < 1e-9);
    // --blend aam brackets in airspeed and flight path angle: refused.
    BlendOptions aam;
    aam.policy = BlendPolicy::aam;
    REQUIRE_THROWS_WITH(database.blend_at(0.5, 0.0, 0.25, aam), Catch::Matchers::ContainsSubstring("multirotor axes"));
    std::filesystem::remove(path);
}

// A blend's total weight on one condition.
static double weight_on(const Database::Blend& blend, std::size_t condition)
{
    double total = 0.0;
    for (std::size_t k = 0; k < blend.weights.size(); k++)
        total += blend.indices[k] == condition ? blend.weights[k] : 0.0;
    return total;
}

TEST_CASE("a multirotor axis that varies only by noise is constant; a hover drifting off it is not clamped",
        "[multirotor]")
{
    // A measured build's conditions: hover, 10 and 20 mph in x, but z and M_h only noise (a June 2023 hexacopter
    // build: z 0, -9.2e-5, -0.0055; M_h 0.2316 to 0.2326).  Before, z and M_h were axes, each normalized by its noise:
    // a hover drifting 2 cm/s (z 0.004) was a hundred spans outside and clamped onto one condition.
    const ToneFixture tones;
    MultirotorFixture fixture;
    fixture.conditions = {{0.0, 0.0, 0.2316}, {0.844, -9.2e-5, 0.2326}, {1.68, -0.0055, 0.2326}};
    const auto path = write_multirotor_test_database("niceops_multirotor_noise_axes.nod", tones, fixture);
    const Database database(path);
    REQUIRE(database.active_condition_axes() == std::array<bool, 3> {true, false, false});
    // A drifting hover: almost all on the hover, the rest on 10 mph, and not clamped.
    auto blend = database.blend_at(0.01, 0.004, 0.2330);
    const double hover = weight_on(blend, 0), ten = weight_on(blend, 1);
    REQUIRE(std::fabs(hover - (1.0 - 0.01 / 0.844)) < 1e-9);
    REQUIRE(std::fabs(ten - 0.01 / 0.844) < 1e-9);
    REQUIRE(!blend.flight_path_angle_clamped);
    REQUIRE(!blend.thrust_coefficient_clamped);
    // Beyond the tolerance on a constant axis the state is still said to be off the database.
    blend = database.blend_at(0.5, 0.1, 0.2316);
    REQUIRE(blend.flight_path_angle_clamped);
    blend = database.blend_at(0.5, 0.0, 0.30);
    REQUIRE(blend.thrust_coefficient_clamped);
    std::filesystem::remove(path);

    // Conditions that would merge without the near-constant axis keep it: here two differ only in z, by 0.01.
    fixture.conditions = {{0.0, 0.0, 0.25}, {0.0, 0.01, 0.25}, {1.0, 0.0, 0.25}};
    const auto merged = write_multirotor_test_database("niceops_multirotor_merged_axes.nod", tones, fixture);
    const Database kept(merged);
    REQUIRE(kept.active_condition_axes() == std::array<bool, 3> {true, true, false});
    std::filesystem::remove(merged);
}

TEST_CASE("a multirotor database refuses what it cannot place a state with", "[multirotor]")
{
    const ToneFixture tones;
    const auto refused = [&](const char* name, MultirotorFixture m, const char* why) {
        const auto path = write_multirotor_test_database(name, tones, m);
        REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring(why));
        std::filesystem::remove(path);
    };
    MultirotorFixture m;
    m.rotor_count = false;
    refused("niceops_multirotor_no_count.nod", m, "lacks the root attribute rotor_count");
    m = {};
    m.hover_ct = false;
    refused("niceops_multirotor_no_ct.nod", m, "hover_thrust_coefficient");
    m = {};
    m.keep_fixed_load_factor = true;
    refused("niceops_multirotor_fixed.nod", m, "fixed_load_factor in multirotor axes");
    m = {};
    m.conditions = {{0.5, 0.2, 0.25}, {0.5, 0.2, 0.25}, {0.5, 0.2, 0.25}};
    refused("niceops_multirotor_one_condition.nod", m, "are all at one multirotor condition");
    m = {};
    m.speed_ratios = false;
    refused("niceops_multirotor_no_ratio.nod", m, "speed_ratio");
    m = {};
    m.conditions[1][0] = -0.5;
    refused("niceops_multirotor_negative_x.nod", m, "expected x >= 0");
    // Multirotor axes are formed with each condition's own air: a database that
    // does not record thrust_coefficient_density = run is refused.
    m = {};
    m.run_density = false;
    refused("niceops_multirotor_vehicle_density.nod", m, "thrust_coefficient_density is not 'run' (it has none)");
}

TEST_CASE("a shaft-order tone is interpolated with its phase unwound about the shaft", "[multirotor][tones]")
{
    // A tone whose phase winds exactly as a rotor's harmonic m does about the up
    // axis, exp(+i sign(Omega) m alpha) (the convention WOPWOP's tandem pins:
    // shaft_rate > 0 counterclockwise seen from above, alpha toward starboard):
    // unwound, it is constant, so the lookup between nodes is exact; wound, the
    // grid cannot resolve it.
    ToneFixture fixture;
    fixture.harmonics = {2, 4};
    fixture.shaft_rates = {40.0, -40.0};
    const double phis[4] = {-90.0, -30.0, 30.0, 90.0}, thetas[4] = {0.0, 60.0, 120.0, 180.0};
    const auto alpha = [](double phi_deg, double theta_deg) {
        const double p = phi_deg * pi / 180.0, t = theta_deg * pi / 180.0;
        return std::atan2(std::sin(t) * std::sin(p), std::cos(t));
    };
    // Both sources wind in their own sense: +m alpha for the counterclockwise one,
    // -m alpha for the clockwise; the fixture's phase function is shared, so the
    // two are written as two databases.
    for (const int sense : {1, -1})
    {
        fixture.phase = [&, sense](std::size_t m, std::size_t n, std::size_t k) {
            return sense * fixture.harmonics[k] * alpha(phis[m], thetas[n]) * 180.0 / pi + 15.0;
        };
        fixture.amplitude = [](std::size_t, std::size_t, std::size_t, std::size_t) { return 80.0; };
        fixture.shaft_rates = {sense * 40.0, sense * 40.0};
        fixture.sync_group = "main";
        const auto path = write_tone_test_database(sense > 0 ? "niceops_unwind_ccw.nod" : "niceops_unwind_cw.nod",
                fixture);
        const Database database(path);
        const auto& source = database.tone_sources()[0];
        REQUIRE(source.unwind_order == std::vector<int> {2 * sense, 4 * sense});
        REQUIRE(source.energy_only == std::vector<char> {0, 0});
        const Vec3 position(0.0, 0.0, 100.0), velocity(10.0, 0.0, 0.0), normal(0.0, 0.0, 1.0);
        const auto state = database.source_state(position, velocity, normal, 0.2, 0.2, test_ct_reference);
        for (double phi = -80.0; phi <= 80.0; phi += 17.0)
            for (double theta = 10.0; theta <= 170.0; theta += 23.0)
            {
                const double p = phi * pi / 180.0, t = theta * pi / 180.0;
                const Vec3 d = state.frame.nose * std::cos(t) + state.frame.starboard * (std::sin(t) * std::sin(p))
                        - state.frame.normal * (std::sin(t) * std::cos(p));
                Database::ToneLookup out[2];
                database.tone_directivity(0, state, d.normalized(), out);
                for (std::size_t k = 0; k < 2; k++)
                {
                    const double expected = sense * fixture.harmonics[k] * alpha(phi, theta) + 15.0 * pi / 180.0;
                    REQUIRE(std::fabs(std::remainder(out[k].phase - expected, 2.0 * pi)) < 1e-5);
                }
            }
        std::filesystem::remove(path);
    }
    // A phase that does not wind about the shaft is smoother as it is: left wound.
    fixture.phase = [](std::size_t m, std::size_t n, std::size_t k) {
        return 5.0 * static_cast<double>(m) + 3.0 * static_cast<double>(n) + 10.0 * static_cast<double>(k);
    };
    const auto path = write_tone_test_database("niceops_unwind_none.nod", fixture);
    const Database database(path);
    REQUIRE(database.tone_sources()[0].unwind_order == std::vector<int> {0, 0});
    std::filesystem::remove(path);
}

TEST_CASE("a tone locked to its rotor blends its conditions as complex amplitudes; one without a phase in energy",
        "[sphere_database][format2][tones]")
{
    // A tone 40 dB louder at the second condition (advance ratio 1) than at the
    // first (hover), its phase turned 60 deg: a forward-flight harmonic that grows
    // from almost nothing.  At advance ratio 0.2 the weights are 0.8 and 0.2.
    // Locked to its rotor (the fixture's phase_reference rotor_azimuth), the level
    // is the modulus of the weighted sum of amplitudes; where the database says its
    // conditions' phases are on independent references, the weighted mean square;
    // under --tone_blend db, the weighted levels.  Every cell holds the same
    // values, so the bilinear interpolation between cells changes nothing.  The
    // amplitudes are stored in single precision: levels to 1e-5 dB, phases to 1e-6.
    ToneFixture fixture;
    fixture.harmonics = {2, 4};
    fixture.condition_amplitude = [](std::size_t i, std::size_t, std::size_t, std::size_t, std::size_t) {
        return i == 1 ? 90.0 : 50.0;
    };
    fixture.condition_phase = [](std::size_t i, std::size_t, std::size_t, std::size_t, std::size_t) {
        return i == 1 ? 60.0 : 0.0;
    };
    const Vec3 position(0.0, 0.0, 100.0), velocity(10.0, 0.0, 0.0), normal(0.0, 0.0, 1.0);
    const Vec3 down(0.3, 0.2, -1.0);
    const auto lookup = [&](const std::string& path, ToneBlend blend, Database::ToneLookup* out) {
        DatabaseLoadOptions load;
        load.tone_blend = blend;
        const Database database(path, load);
        database.tone_directivity(0, database.source_state(position, velocity, normal, 0.2, 0.0, test_ct_reference),
                down.normalized(), out);
    };
    const auto path = write_tone_test_database("niceops_tone_blend.nod", fixture);
    double w_hover = 0.0, w_forward = 0.0;
    {
        const Database database(path);
        const auto state = database.source_state(position, velocity, normal, 0.2, 0.0, test_ct_reference);
        w_hover = weight_on(state.blend, 0);
        w_forward = weight_on(state.blend, 1);
        REQUIRE(std::fabs(w_hover - 0.8) < 1e-12);
        REQUIRE(std::fabs(w_forward - 0.2) < 1e-12);
    }
    const std::complex<double> hover = std::polar(std::pow(10.0, 50.0 / 20.0), 0.0);
    const std::complex<double> forward = std::polar(std::pow(10.0, 90.0 / 20.0), 60.0 * pi / 180.0);
    const std::complex<double> sum = w_hover * hover + w_forward * forward;
    const double complex_db = 20.0 * std::log10(std::abs(sum));
    const double energy_db = 10.0 * std::log10(w_hover * 1e5 + w_forward * 1e9);
    const double level_db = w_hover * 50.0 + w_forward * 90.0;    // 58 dB, 18 dB below the amplitudes' 76 dB
    Database::ToneLookup by_default[2], forced_db[2], forced_energy[2], shared[2], independent[2], forced[2];
    lookup(path, ToneBlend::database, by_default);
    lookup(path, ToneBlend::db, forced_db);
    lookup(path, ToneBlend::energy, forced_energy);
    fixture.phase_across_conditions = "shared";
    const auto shared_path = write_tone_test_database("niceops_tone_blend_shared.nod", fixture);
    lookup(shared_path, ToneBlend::database, shared);
    fixture.phase_across_conditions = "independent";
    const auto independent_path = write_tone_test_database("niceops_tone_blend_independent.nod", fixture);
    lookup(independent_path, ToneBlend::database, independent);
    lookup(independent_path, ToneBlend::complex, forced);
    for (std::size_t k = 0; k < 2; k++)
    {
        REQUIRE(std::fabs(by_default[k].level_db - complex_db) < 1e-5);
        REQUIRE(std::fabs(shared[k].level_db - complex_db) < 1e-5);
        REQUIRE(std::fabs(forced[k].level_db - complex_db) < 1e-5);
        REQUIRE(std::fabs(independent[k].level_db - energy_db) < 1e-5);
        REQUIRE(std::fabs(forced_energy[k].level_db - energy_db) < 1e-5);
        REQUIRE(std::fabs(forced_db[k].level_db - level_db) < 1e-5);
        REQUIRE(by_default[k].level_db - forced_db[k].level_db > 17.0);
        // The phase is the weighted sum's argument whatever the blend.
        for (const auto* o : {by_default, forced_db, independent})
            REQUIRE(std::fabs(o[k].phase - std::arg(sum)) < 1e-6);
    }
    std::filesystem::remove(shared_path);
    std::filesystem::remove(independent_path);
    // Any other word is refused.
    fixture.phase_across_conditions = "sometimes";
    const auto bad = write_tone_test_database("niceops_tone_blend_bad.nod", fixture);
    REQUIRE_THROWS_WITH(Database(bad), Catch::Matchers::ContainsSubstring("tone_phase_across_conditions"));
    std::filesystem::remove(bad);
    fixture.phase_across_conditions.clear();
    std::filesystem::remove(path);

    // A source without a phase locked to its rotor blends in energy by default.
    for (const char* reference : {"relative", "none"})
    {
        fixture.phase_reference = reference;
        const auto unlocked = write_tone_test_database("niceops_tone_blend_unlocked.nod", fixture);
        Database::ToneLookup out[2];
        lookup(unlocked, ToneBlend::database, out);
        for (std::size_t k = 0; k < 2; k++)
            REQUIRE(std::fabs(out[k].level_db - energy_db) < 1e-5);
        std::filesystem::remove(unlocked);
    }
    fixture.phase_reference = "rotor_azimuth";

    // The incoherent part, 50 dB in hover and 90 dB forward, blends in mean square (0.2 x 10^9 dominates: 83.0 dB),
    // or under --tone_blend db as the weighted levels (58 dB).
    fixture.incoherent = [](std::size_t, std::size_t, std::size_t, std::size_t) { return 0.0; };
    fixture.condition_incoherent = [](std::size_t i, std::size_t, std::size_t, std::size_t, std::size_t) {
        return i == 1 ? 90.0 : 50.0;
    };
    const auto path2 = write_tone_test_database("niceops_tone_blend_incoherent.nod", fixture);
    Database::ToneLookup a[2], b[2];
    lookup(path2, ToneBlend::db, a);
    lookup(path2, ToneBlend::database, b);
    for (std::size_t k = 0; k < 2; k++)
    {
        REQUIRE(std::fabs(a[k].incoherent_db - level_db) < 1e-5);
        REQUIRE(std::fabs(b[k].incoherent_db - energy_db) < 1e-5);
    }
    std::filesystem::remove(path2);

    // A condition with no measurement in a direction (an empty entry) drops out and the rest renormalize, as in dB:
    // the hover's 50 dB, not 0.8 of its amplitude.
    fixture.condition_incoherent = nullptr;
    fixture.incoherent = nullptr;
    fixture.condition_amplitude = [](std::size_t i, std::size_t, std::size_t, std::size_t, std::size_t) {
        return i == 1 ? std::numeric_limits<double>::quiet_NaN() : 50.0;
    };
    const auto path3 = write_tone_test_database("niceops_tone_blend_empty.nod", fixture);
    for (const ToneBlend blend : {ToneBlend::database, ToneBlend::energy})
    {
        Database::ToneLookup c[2];
        lookup(path3, blend, c);
        for (std::size_t k = 0; k < 2; k++)
            REQUIRE(std::fabs(c[k].level_db - 50.0) < 1e-5);
    }
    std::filesystem::remove(path3);
}

TEST_CASE("a phased tone is read between grid nodes from rotating modes, to 0.01 dB where it is band-limited",
        "[sphere_database][format2][tones]")
{
    // A tone that is a polynomial of degree 3 in the direction's components about the shaft (forward, starboard,
    // up) is a sum of spherical harmonics to degree 3: rotating modes e^{i k alpha}, |k| <= 3.  On a 10 deg grid the
    // fitted modes read it back between the nodes to 0.01 dB (the fit's smoothness penalty biases it by about 1e-4);
    // the grid's bilinear interpolation is off by more than 0.05 dB.
    const auto field = [](double phi_deg, double theta_deg) {
        const auto [f, st, up] = grid_direction(phi_deg, theta_deg);
        const std::complex<double> i(0.0, 1.0);
        return 2.0 + (f + i * st) * (f + i * st) + 0.6 * up * (f - i * st) + 0.3 * up;
    };
    ToneFixture fixture;
    fixture.harmonics = {2, 4};
    fixture.grid_phis.clear();
    fixture.grid_thetas.clear();
    for (int d = -90; d <= 90; d += 10)
        fixture.grid_phis.push_back(d);
    for (int d = 0; d <= 180; d += 10)
        fixture.grid_thetas.push_back(d);
    const auto phis = fixture.grid_phis, thetas = fixture.grid_thetas;
    fixture.amplitude = [&](std::size_t, std::size_t m, std::size_t n, std::size_t) {
        return 80.0 + 20.0 * std::log10(std::abs(field(phis[m], thetas[n])));
    };
    fixture.phase = [&](std::size_t m, std::size_t n, std::size_t) {
        return std::arg(field(phis[m], thetas[n])) * 180.0 / pi;
    };
    const auto path = write_tone_test_database("niceops_tone_modes.nod", fixture);
    const Database modes(path);
    DatabaseLoadOptions grid_load;
    grid_load.tone_modes = false;
    const Database grid(path, grid_load);
    REQUIRE(modes.tone_sources()[0].mode_degree == std::vector<int> {4, 4});
    REQUIRE(grid.tone_sources()[0].mode_degree.empty());
    const Vec3 position(0.0, 0.0, 100.0), velocity(10.0, 0.0, 0.0), normal(0.0, 0.0, 1.0);
    const auto state = modes.source_state(position, velocity, normal, 0.2, 0.0, test_ct_reference);
    double worst_modes = 0.0, worst_grid = 0.0;
    for (double phi = -83.0; phi <= 83.0; phi += 11.0)
        for (double theta = 7.0; theta <= 173.0; theta += 13.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup a[2], b[2];
            modes.tone_directivity(0, state, d, a);
            grid.tone_directivity(0, state, d, b);
            const auto truth = field(phi, theta);
            const double level = 80.0 + 20.0 * std::log10(std::abs(truth));
            for (std::size_t k = 0; k < 2; k++)
            {
                worst_modes = std::max(worst_modes, std::fabs(a[k].level_db - level));
                worst_grid = std::max(worst_grid, std::fabs(b[k].level_db - level));
                REQUIRE(std::fabs(std::remainder(a[k].phase - std::arg(truth), 2.0 * pi)) < 1e-3);
            }
        }
    REQUIRE(worst_modes < 0.01);
    REQUIRE(worst_grid > 0.05);
    std::filesystem::remove(path);
}

TEST_CASE("halfway between two conditions a tone read from its modes is halfway between their amplitudes",
        "[sphere_database][format2][tones]")
{
    // One band-limited field at both conditions, twice as strong at the second and
    // turned 40 deg: at half the advance ratio the modes' weighted sum is
    // (1 + 2 e^{i 40 deg}) / 2 times the field, between the grid's nodes as at them.
    const auto field = [](double phi_deg, double theta_deg) {
        const auto [f, st, up] = grid_direction(phi_deg, theta_deg);
        const std::complex<double> i(0.0, 1.0);
        return 2.0 + (f + i * st) * (f + i * st) + 0.6 * up * (f - i * st) + 0.3 * up;
    };
    ToneFixture fixture;
    fixture.harmonics = {2};
    fixture.grid_phis.clear();
    fixture.grid_thetas.clear();
    for (int d = -90; d <= 90; d += 10)
        fixture.grid_phis.push_back(d);
    for (int d = 0; d <= 180; d += 10)
        fixture.grid_thetas.push_back(d);
    const auto phis = fixture.grid_phis, thetas = fixture.grid_thetas;
    const double turned = 40.0;
    fixture.condition_amplitude = [&](std::size_t condition, std::size_t, std::size_t m, std::size_t n, std::size_t) {
        return 80.0 + 20.0 * std::log10((condition == 1 ? 2.0 : 1.0) * std::abs(field(phis[m], thetas[n])));
    };
    fixture.condition_phase = [&](std::size_t condition, std::size_t, std::size_t m, std::size_t n, std::size_t) {
        return std::arg(field(phis[m], thetas[n])) * 180.0 / pi + (condition == 1 ? turned : 0.0);
    };
    const auto path = write_tone_test_database("niceops_tone_modes_halfway.nod", fixture);
    const Database database(path);
    REQUIRE(database.tone_sources()[0].mode_degree == std::vector<int> {4});
    const auto state = database.source_state(
            Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.5, 0.0, test_ct_reference);
    REQUIRE(std::fabs(weight_on(state.blend, 0) - 0.5) < 1e-12);
    REQUIRE(std::fabs(weight_on(state.blend, 1) - 0.5) < 1e-12);
    const std::complex<double> factor = 0.5 * (1.0 + std::polar(2.0, turned * pi / 180.0));
    for (double phi = -83.0; phi <= 83.0; phi += 33.0)
        for (double theta = 7.0; theta <= 173.0; theta += 26.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup out[1];
            database.tone_directivity(0, state, d, out);
            const auto expected = factor * field(phi, theta);
            CHECK(std::fabs(out[0].level_db - (80.0 + 20.0 * std::log10(std::abs(expected)))) < 0.01);
            CHECK(std::fabs(std::remainder(out[0].phase - std::arg(expected), 2.0 * pi)) < 1e-3);
        }
    std::filesystem::remove(path);
}

TEST_CASE("a tone's rotating modes do not depend on the tones fitted beside it", "[sphere_database][format2][tones]")
{
    // The loader factors the fit once for each set of cells that holds a tone, and leaves a fit
    // at the condition that rejects it.  Four tones of one smooth field: whole; missing from three
    // cells; rough at the last condition only; whole again.  Each must be what it is alone.
    const auto field = [](double phi_deg, double theta_deg) {
        const auto [f, st, up] = grid_direction(phi_deg, theta_deg);
        const std::complex<double> i(0.0, 1.0);
        return 2.0 + (f + i * st) * (f + i * st) + 0.6 * up * (f - i * st) + 0.3 * up;
    };
    ToneFixture fixture;
    fixture.tags = {"front"};
    fixture.shaft_rates = {40.0};
    fixture.grid_phis.clear();
    fixture.grid_thetas.clear();
    for (int d = -90; d <= 90; d += 10)
        fixture.grid_phis.push_back(d);
    for (int d = 0; d <= 180; d += 10)
        fixture.grid_thetas.push_back(d);
    const auto phis = fixture.grid_phis, thetas = fixture.grid_thetas;
    const std::size_t last_condition = fixed_load_factor_conditions.size() - 1;
    // The tones by shaft order: 2 and 8 whole, 4 with a hole, 6 rough.
    const auto write = [&](const std::string& name, const std::vector<int>& harmonics) {
        fixture.harmonics = harmonics;
        fixture.condition_amplitude = [&, harmonics](std::size_t, std::size_t, std::size_t m, std::size_t n, std::size_t k) {
            if (harmonics[k] == 4 && m == 5 && n >= 6 && n <= 8)
                return -std::numeric_limits<double>::infinity();
            return 80.0 + 20.0 * std::log10(std::abs(field(phis[m], thetas[n])));
        };
        fixture.condition_phase = [&, harmonics](std::size_t condition, std::size_t, std::size_t m, std::size_t n,
                                          std::size_t k) {
            const double smooth = std::arg(field(phis[m], thetas[n])) * 180.0 / pi;
            return harmonics[k] == 6 && condition == last_condition ? smooth + 137.0 * static_cast<double>((3 * m + 7 * n) % 5)
                                                                    : smooth;
        };
        return write_tone_test_database(name, fixture);
    };
    const auto path = write("niceops_tone_modes_together.nod", {2, 4, 6, 8});
    const Database together(path);
    const auto& source = together.tone_sources()[0];
    REQUIRE(source.mode_degree == std::vector<int> {4, 4, 0, 4});
    std::filesystem::remove(path);
    const auto coefficients = [](const ToneSource& s, std::size_t k, std::size_t conditions) {
        std::vector<std::complex<double>> c;
        for (std::size_t i = 0; i < conditions; i++)
        {
            const auto from = s.modes.begin() + static_cast<std::ptrdiff_t>((i * s.tone_count() + k) * s.mode_stride);
            c.insert(c.end(), from, from + static_cast<std::ptrdiff_t>(s.mode_stride));
        }
        return c;
    };
    const std::size_t conditions = fixed_load_factor_conditions.size();
    CHECK(coefficients(source, 0, conditions) == coefficients(source, 3, conditions));
    CHECK(coefficients(source, 0, conditions) != coefficients(source, 1, conditions));
    const auto hole_path = write("niceops_tone_modes_alone.nod", {4});
    const Database hole(hole_path);
    CHECK(coefficients(hole.tone_sources()[0], 0, conditions) == coefficients(source, 1, conditions));
    std::filesystem::remove(hole_path);
}

namespace {

// A tone's complex peak pressure (Pa) at the sphere radius from coefficients in
// panam's convention: orthonormal harmonics, polar angle from the down axis,
// azimuth from the nose toward starboard, c[l (l + 1) + k].
std::complex<double> panam_directivity(const std::vector<std::complex<double>>& c, int degree, double phi_deg,
        double theta_deg)
{
    const auto g = grid_direction(phi_deg, theta_deg);
    std::vector<std::complex<double>> y(static_cast<std::size_t>((degree + 1) * (degree + 1)));
    spherical_harmonics(degree, std::acos(std::clamp(-g.up, -1.0, 1.0)), std::atan2(g.starboard, g.forward),
            y.data());
    std::complex<double> v(0.0, 0.0);
    for (std::size_t j = 0; j < y.size(); j++)
        v += c[j] * y[j];
    return v;
}

// Coefficients of degree `degree` for tone k: decaying with l, every azimuthal
// order present, so the field is neither axisymmetric nor of low degree.
std::vector<std::complex<double>> stored_test_coefficients(int degree, std::size_t k)
{
    std::vector<std::complex<double>> c;
    for (int l = 0; l <= degree; l++)
        for (int q = -l; q <= l; q++)
            c.push_back(0.2 / (1.0 + l) * std::polar(1.0, 0.7 * (l * (l + 1) + q) + 0.3 * static_cast<double>(k)));
    return c;
}

// A ToneFixture on a lower hemisphere `step` degrees apart whose tones are those coefficients
// evaluated, as panam's fitted_pt_sphere writes them.
ToneFixture stored_modes_fixture(int degree, int step = 10)
{
    ToneFixture fixture;
    fixture.harmonics = {2, 4};
    fixture.grid_phis.clear();
    fixture.grid_thetas.clear();
    for (int d = -90; d <= 90; d += step)
        fixture.grid_phis.push_back(d);
    for (int d = 0; d <= 180; d += step)
        fixture.grid_thetas.push_back(d);
    const auto phis = fixture.grid_phis, thetas = fixture.grid_thetas;
    fixture.amplitude = [=](std::size_t, std::size_t m, std::size_t n, std::size_t k) {
        const auto v = panam_directivity(stored_test_coefficients(degree, k), degree, phis[m], thetas[n]);
        return 20.0 * std::log10(std::abs(v) / std::sqrt(2.0) / 20e-6);
    };
    fixture.phase = [=](std::size_t m, std::size_t n, std::size_t k) {
        return std::arg(panam_directivity(stored_test_coefficients(degree, k), degree, phis[m], thetas[n]))
                * 180.0 / pi;
    };
    return fixture;
}

// Adds each source's stored directivity (directivity_real, directivity_imag and
// their degree) to every condition of a written tone database, `scale` times the
// coefficients the grid was evaluated from, and the sources' frame where given.
void add_stored_modes(const std::string& path, int degree, std::size_t tones, double scale = 1.0,
        const std::string& frame = "", const std::function<double(std::size_t)>& condition_scale = nullptr)
{
    int ncid = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    int n_groups = 0;
    REQUIRE(nc_inq_grps(ncid, &n_groups, nullptr) == NC_NOERR);
    std::vector<int> groups(static_cast<std::size_t>(n_groups));
    REQUIRE(nc_inq_grps(ncid, &n_groups, groups.data()) == NC_NOERR);
    const auto n = static_cast<std::size_t>((degree + 1) * (degree + 1));
    std::vector<std::array<int, 4>> vars;
    for (std::size_t i = 0; i < groups.size(); i++)
    {
        const int group = groups[i];
        int n_sub = 0;
        REQUIRE(nc_inq_grps(group, &n_sub, nullptr) == NC_NOERR);
        std::vector<int> subs(static_cast<std::size_t>(n_sub));
        REQUIRE(nc_inq_grps(group, &n_sub, subs.data()) == NC_NOERR);
        for (const int sid : subs)
        {
            int tone_dim = 0, coefficient_dim = 0, re = 0, im = 0;
            REQUIRE(nc_inq_dimid(sid, "tone", &tone_dim) == NC_NOERR);
            REQUIRE(nc_def_dim(sid, "coefficient", n, &coefficient_dim) == NC_NOERR);
            const int dims[2] = {tone_dim, coefficient_dim};
            REQUIRE(nc_def_var(sid, "directivity_real", NC_DOUBLE, 2, dims, &re) == NC_NOERR);
            REQUIRE(nc_def_var(sid, "directivity_imag", NC_DOUBLE, 2, dims, &im) == NC_NOERR);
            REQUIRE(nc_put_att_int(sid, re, "degree", NC_INT, 1, &degree) == NC_NOERR);
            if (!frame.empty())
                REQUIRE(nc_put_att_text(sid, NC_GLOBAL, "frame", frame.size(), frame.c_str()) == NC_NOERR);
            vars.push_back({sid, re, im, static_cast<int>(i)});
        }
    }
    REQUIRE(nc_enddef(ncid) == NC_NOERR);
    std::vector<double> real(tones * n), imag(tones * n);
    for (std::size_t k = 0; k < tones; k++)
    {
        const auto c = stored_test_coefficients(degree, k);
        for (std::size_t j = 0; j < n; j++)
        {
            real[k * n + j] = scale * c[j].real();
            imag[k * n + j] = scale * c[j].imag();
        }
    }
    for (const auto& [sid, re, im, condition] : vars)
    {
        const double f = condition_scale ? condition_scale(static_cast<std::size_t>(condition)) : 1.0;
        std::vector<double> r(real), q(imag);
        for (auto& x : r)
            x *= f;
        for (auto& x : q)
            x *= f;
        REQUIRE(nc_put_var_double(sid, re, r.data()) == NC_NOERR);
        REQUIRE(nc_put_var_double(sid, im, q.data()) == NC_NOERR);
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
}

} // namespace

TEST_CASE("the rotating modes' harmonics are the closed forms with the Condon-Shortley phase",
        "[sphere_database][format2][tones]")
{
    // Independent of the recurrences: the orthonormal Y_l^k written out, the Condon-Shortley (-1)^k on k > 0, and
    // Y_l^-k = (-1)^k conj(Y_l^k).  panam's scipy harmonics share these conventions, which the stored coefficients
    // rely on (a sign slip at odd k would flip those modes' phases).
    struct Case
    {
        int l, k;
        std::function<std::complex<double>(double, double)> y;
    };
    const auto e = [](int k, double a) { return std::polar(1.0, k * a); };
    const std::vector<Case> cases = {
        {0, 0, [](double, double) { return std::complex<double>(0.5 / std::sqrt(pi), 0.0); }},
        {1, 0, [](double b, double) { return std::complex<double>(std::sqrt(3.0 / (4.0 * pi)) * std::cos(b), 0.0); }},
        {1, 1, [&](double b, double a) { return -std::sqrt(3.0 / (8.0 * pi)) * std::sin(b) * e(1, a); }},
        {1, -1, [&](double b, double a) { return std::sqrt(3.0 / (8.0 * pi)) * std::sin(b) * e(-1, a); }},
        {2, 1, [&](double b, double a) { return -std::sqrt(15.0 / (8.0 * pi)) * std::sin(b) * std::cos(b) * e(1, a); }},
        {2, -2, [&](double b, double a) {
             return 0.25 * std::sqrt(15.0 / (2.0 * pi)) * std::sin(b) * std::sin(b) * e(-2, a);
         }},
        {3, 3, [&](double b, double a) {
             return -0.125 * std::sqrt(35.0 / pi) * std::pow(std::sin(b), 3) * e(3, a);
         }},
        {3, -2, [&](double b, double a) {
             return 0.25 * std::sqrt(105.0 / (2.0 * pi)) * std::sin(b) * std::sin(b) * std::cos(b) * e(-2, a);
         }},
    };
    std::vector<std::complex<double>> y(16);
    for (const double b : {0.3, 1.1, 2.0, 2.9})
        for (const double a : {-2.5, 0.4, 1.7})
        {
            spherical_harmonics(3, b, a, y.data());
            for (const auto& c : cases)
                REQUIRE(std::abs(y[static_cast<std::size_t>(c.l * (c.l + 1) + c.k)] - c.y(b, a)) < 1e-12);
        }
}

TEST_CASE("a source's stored directivity is read as its rotating modes exactly between the nodes",
        "[sphere_database][format2][tones]")
{
    // panam writes the fitted directivity beside the grid it evaluated it on, in its own frame (polar angle from
    // down) and units (peak Pa).  Read as stored, at its own degree, the modes give the field itself between the
    // nodes, even past the degree a 15 deg grid carries (9), where a fit to the grid cannot follow.
    constexpr int degree = 10;
    const auto fixture = stored_modes_fixture(degree, 15);
    const auto path = write_tone_test_database("niceops_tone_stored_modes.nod", fixture);
    const Database fitted(path);
    add_stored_modes(path, degree, 2);
    const Database stored(path);
    REQUIRE(stored.tone_sources()[0].stored_degree == degree);
    REQUIRE(stored.tone_sources()[0].mode_degree == std::vector<int> {degree, degree});
    REQUIRE(fitted.tone_sources()[0].mode_degree != std::vector<int> {degree, degree});
    const Vec3 position(0.0, 0.0, 100.0), velocity(10.0, 0.0, 0.0), normal(0.0, 0.0, 1.0);
    const auto state = stored.source_state(position, velocity, normal, 0.2, 0.0, test_ct_reference);
    double worst_level = 0.0, worst_phase = 0.0, worst_fit = 0.0;
    for (double phi = -83.0; phi <= 83.0; phi += 11.0)
        for (double theta = 7.0; theta <= 173.0; theta += 13.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup a[2], b[2];
            stored.tone_directivity(0, state, d, a);
            fitted.tone_directivity(0, state, d, b);
            for (std::size_t k = 0; k < 2; k++)
            {
                const auto truth = panam_directivity(stored_test_coefficients(degree, k), degree, phi, theta);
                const double level = 20.0 * std::log10(std::abs(truth) / std::sqrt(2.0) / 20e-6);
                worst_level = std::max(worst_level, std::fabs(a[k].level_db - level));
                worst_phase = std::max(worst_phase, std::fabs(std::remainder(a[k].phase - std::arg(truth), 2.0 * pi)));
                worst_fit = std::max(worst_fit, std::fabs(b[k].level_db - level));
            }
        }
    REQUIRE(worst_level < 1e-6);
    REQUIRE(worst_phase < 1e-6);
    REQUIRE(worst_fit > 1e-3);
    // Under --tone_interpolation grid the stored directivity is not read.
    DatabaseLoadOptions grid_load;
    grid_load.tone_modes = false;
    REQUIRE(Database(path, grid_load).tone_sources()[0].mode_degree.empty());
    std::filesystem::remove(path);

    // A stored directivity that is not the grid's (here 1 % louder) is refused: they cannot both be the field.
    const auto other = write_tone_test_database("niceops_tone_stored_modes_other.nod", fixture);
    add_stored_modes(other, degree, 2, 1.01);
    REQUIRE_THROWS_WITH(Database(other), Catch::Matchers::ContainsSubstring("differs from its grid"));
    std::filesystem::remove(other);
}

TEST_CASE("a mode-read tone's near-field term is its modes' Laplacian exactly", "[sphere_database][format2][tones]")
{
    // In hover (D = 1) Lap[A] is -l (l + 1) on each degree: the term relative to the field is exact at any direction.
    // In flight, D A is of one degree more and its Laplacian is projected exactly; the grid's differences reach it
    // at the nodes to their own error.
    constexpr int degree = 6;
    const auto fixture = stored_modes_fixture(degree, 5);
    const auto path = write_tone_test_database("niceops_tone_stored_near.nod", fixture);
    add_stored_modes(path, degree, 2);
    DatabaseLoadOptions load;
    load.tone_near_field = true;
    {
        const Database hover(path, load);
        REQUIRE(!hover.tone_sources()[0].near_modes.empty());
        const auto state = hover.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.0,
                0.0, test_ct_reference);
        double worst = 0.0;
        for (double phi = -83.0; phi <= 83.0; phi += 11.0)
            for (double theta = 7.0; theta <= 173.0; theta += 13.0)
            {
                const auto g = grid_direction(phi, theta);
                const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                        + state.frame.normal * g.up).normalized();
                Database::ToneLookup a[2];
                hover.tone_directivity(0, state, d, a);
                for (std::size_t k = 0; k < 2; k++)
                {
                    auto c = stored_test_coefficients(degree, k);
                    const auto truth = panam_directivity(c, degree, phi, theta);
                    for (int l = 0; l <= degree; l++)
                        for (int q = -l; q <= l; q++)
                            c[static_cast<std::size_t>(l * (l + 1) + q)] *= -static_cast<double>(l * (l + 1));
                    const auto lap = panam_directivity(c, degree, phi, theta);
                    const auto read = a[k].near_field / std::polar(std::pow(10.0, a[k].level_db / 20.0), a[k].phase);
                    worst = std::max(worst, std::abs(read - lap / truth) / std::abs(lap / truth));
                }
            }
        REQUIRE(worst < 1e-6);
    }
    // In flight: the root's tip speed gives each condition's Mach number (mu times it over 340.29 m/s, climbing at
    // the condition's flight path angle; 0.59 at the condition read).  The truth is independent of the harmonics:
    // a function of the direction alone has the sphere's Laplacian as its three-dimensional one at r = 1, taken
    // here by central differences.
    {
        int ncid = 0, scalar_dim = 0, tip_var = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        REQUIRE(nc_inq_dimid(ncid, "scalar", &scalar_dim) == NC_NOERR);
        REQUIRE(nc_def_var(ncid, "main_rotor_tip_speed_meters_per_sec", NC_DOUBLE, 1, &scalar_dim, &tip_var)
                == NC_NOERR);
        REQUIRE(nc_enddef(ncid) == NC_NOERR);
        const double tip = 200.0;
        REQUIRE(nc_put_var_double(ncid, tip_var, &tip) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    }
    const Database flight(path, load);
    const auto state = flight.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 1.0,
            0.0, test_ct_reference);
    // The field D_c A at a point x of space, taken at its direction (forward, starboard, up).
    const auto c0 = stored_test_coefficients(degree, 0);
    auto field = [&](double f, double st, double up, std::size_t condition) {
        const double r = std::sqrt(f * f + st * st + up * up);
        f /= r;
        st /= r;
        up /= r;
        const auto& cond = flight.condition(condition);
        const double m = cond[0] * 200.0 / 340.29, climb = cond[1] * pi / 180.0;
        const double d = 1.0 - m * (std::cos(climb) * f + std::sin(climb) * up);
        std::vector<std::complex<double>> y(static_cast<std::size_t>((degree + 1) * (degree + 1)));
        spherical_harmonics(degree, std::acos(std::clamp(-up, -1.0, 1.0)), std::atan2(st, f), y.data());
        std::complex<double> v(0.0, 0.0);
        for (std::size_t j = 0; j < y.size(); j++)
            v += c0[j] * y[j];
        return d * v;
    };
    double worst = 0.0, moved = 0.0;
    for (double phi = -83.0; phi <= 83.0; phi += 11.0)
        for (double theta = 7.0; theta <= 173.0; theta += 13.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup a[2];
            flight.tone_directivity(0, state, d, a);
            constexpr double h = 1e-3;
            std::complex<double> lap(0.0, 0.0);
            for (std::size_t c = 0; c < 4; c++)
            {
                const double w = state.blend.weights[c];
                if (w == 0.0)
                    continue;
                const std::size_t i = state.blend.indices[c];
                const std::complex<double> centre = field(g.forward, g.starboard, g.up, i);
                std::complex<double> sum = -6.0 * centre;
                for (const double s : {-h, h})
                    sum += field(g.forward + s, g.starboard, g.up, i) + field(g.forward, g.starboard + s, g.up, i)
                            + field(g.forward, g.starboard, g.up + s, i);
                lap += w * sum / (h * h);
            }
            // The field's own blend is A itself (every condition stores the same coefficients).
            const auto a_field = panam_directivity(c0, degree, phi, theta);
            const auto read = a[0].near_field / std::polar(std::pow(10.0, a[0].level_db / 20.0), a[0].phase);
            const auto truth = lap / a_field;
            worst = std::max(worst, std::abs(read - truth) / (1.0 + std::abs(truth)));
            // Against hover's -l (l + 1) A: the flight factor moves it.
            auto c = c0;
            for (int l = 0; l <= degree; l++)
                for (int q = -l; q <= l; q++)
                    c[static_cast<std::size_t>(l * (l + 1) + q)] *= -static_cast<double>(l * (l + 1));
            moved = std::max(moved, std::abs(read - panam_directivity(c, degree, phi, theta) / a_field)
                            / (1.0 + std::abs(truth)));
        }
    REQUIRE(worst < 1e-4);
    REQUIRE(moved > 0.1);
    std::filesystem::remove(path);
}

TEST_CASE("an attitude's body axes when level along the nose or pitched or rolled", "[tones][attitude]")
{
    // The frame's +x lies along the compass bearing given; heading, pitch and roll turn north-east-down into the
    // body's forward-right-down, read here as nose, starboard and up.
    const auto level = body_frame(90.0 * pi / 180.0, 0.0, 0.0, 90.0);
    REQUIRE(level.nose.x == Catch::Approx(1.0));
    REQUIRE(std::fabs(level.nose.y) < 1e-12);
    REQUIRE(level.starboard.y == Catch::Approx(-1.0));
    REQUIRE(level.normal.z == Catch::Approx(1.0));
    // North with +x north: starboard is east, the frame's -y.
    const auto north = body_frame(0.0, 0.0, 0.0, 0.0);
    REQUIRE(north.nose.x == Catch::Approx(1.0));
    REQUIRE(north.starboard.y == Catch::Approx(-1.0));
    const double ten = 10.0 * pi / 180.0;
    const auto pitched = body_frame(0.0, ten, 0.0, 0.0);
    REQUIRE(pitched.nose.z == Catch::Approx(std::sin(ten)));
    REQUIRE(pitched.normal.x == Catch::Approx(-std::sin(ten)));
    const auto rolled = body_frame(0.0, 0.0, ten, 0.0);
    REQUIRE(rolled.starboard.z == Catch::Approx(-std::sin(ten)));
    REQUIRE(rolled.normal.y == Catch::Approx(-std::sin(ten)));
    for (const auto& f : {level, north, pitched, rolled})
    {
        REQUIRE(std::fabs(f.nose.cross(f.normal).x - f.starboard.x) < 1e-12);
        REQUIRE(std::fabs(f.nose.cross(f.normal).y - f.starboard.y) < 1e-12);
        REQUIRE(std::fabs(f.nose.cross(f.normal).z - f.starboard.z) < 1e-12);
    }
}

TEST_CASE("a fitted tone's near-field term is its modes' Laplacian", "[sphere_database][format2][tones]")
{
    // Modes fitted to the grid sit at the source's stride, the grid's largest degree (14 on 10 deg: 225
    // coefficients), while the tone's own degree is 4 (25): the projection must sum the tone's own and no more.  The
    // truth is the fitted modes' own Laplacian on the sphere, the three-dimensional one at r = 1 by central
    // differences, in hover (D = 1).  (Against the field the modes were fitted to, a polynomial of degree 3, it is off
    // by 2 % of its peak: on a lower hemisphere the fit pins the values, not the curvature near the plane.)
    const auto field = [](double f, double st, double up) {
        const double r = std::sqrt(f * f + st * st + up * up);
        f /= r;
        st /= r;
        up /= r;
        const std::complex<double> i(0.0, 1.0);
        return 2.0 + (f + i * st) * (f + i * st) + 0.6 * up * (f - i * st) + 0.3 * up;
    };
    ToneFixture fixture;
    fixture.harmonics = {2, 4};
    fixture.grid_phis.clear();
    fixture.grid_thetas.clear();
    for (int d = -90; d <= 90; d += 10)
        fixture.grid_phis.push_back(d);
    for (int d = 0; d <= 180; d += 10)
        fixture.grid_thetas.push_back(d);
    const auto phis = fixture.grid_phis, thetas = fixture.grid_thetas;
    auto at = [&](double phi, double theta) {
        const auto g = grid_direction(phi, theta);
        return field(g.forward, g.starboard, g.up);
    };
    fixture.amplitude = [&](std::size_t, std::size_t m, std::size_t n, std::size_t) {
        return 80.0 + 20.0 * std::log10(std::abs(at(phis[m], thetas[n])));
    };
    fixture.phase = [&](std::size_t m, std::size_t n, std::size_t) {
        return std::arg(at(phis[m], thetas[n])) * 180.0 / pi;
    };
    const auto path = write_tone_test_database("niceops_tone_fitted_near.nod", fixture);
    DatabaseLoadOptions load;
    load.tone_near_field = true;
    const Database database(path, load);
    const auto& source = database.tone_sources()[0];
    REQUIRE(source.mode_degree == std::vector<int> {4, 4});
    REQUIRE(source.mode_stride > 25);
    REQUIRE(!source.near_modes.empty());
    const auto state = database.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.0,
            0.0, test_ct_reference);
    double worst = 0.0, peak = 0.0;
    for (double phi = -83.0; phi <= 83.0; phi += 11.0)
        for (double theta = 7.0; theta <= 173.0; theta += 13.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup a[2];
            database.tone_directivity(0, state, d, a);
            for (std::size_t k = 0; k < 2; k++)
            {
                // The fitted modes at a point x of space, taken at its direction (polar from up, azimuth from the
                // nose toward starboard); state 0 blends condition 0 alone.
                const auto* coef = &source.modes[k * source.mode_stride];
                auto modes_at = [&](double f, double st, double up) {
                    const double r = std::sqrt(f * f + st * st + up * up);
                    std::vector<std::complex<double>> y(25);
                    spherical_harmonics(4, std::acos(std::clamp(up / r, -1.0, 1.0)), std::atan2(st, f), y.data());
                    std::complex<double> v(0.0, 0.0);
                    for (std::size_t j = 0; j < 25; j++)
                        v += coef[j] * y[j];
                    return v;
                };
                constexpr double h = 1e-3;
                std::complex<double> lap = -6.0 * modes_at(g.forward, g.starboard, g.up);
                for (const double s : {-h, h})
                    lap += modes_at(g.forward + s, g.starboard, g.up) + modes_at(g.forward, g.starboard + s, g.up)
                            + modes_at(g.forward, g.starboard, g.up + s);
                const auto truth = lap / (h * h);
                peak = std::max(peak, std::abs(truth));
                worst = std::max(worst, std::abs(a[k].near_field - truth));
            }
        }
    REQUIRE(state.blend.weights[0] == 1.0);
    REQUIRE(state.blend.indices[0] == 0);
    REQUIRE(worst < 1e-5 * peak);
    std::filesystem::remove(path);
}

TEST_CASE("an attitude's roll passes through level the short way round", "[tones][attitude]")
{
    // 359 to 1 degrees of roll is two degrees through level, not a turn through inverted flight.
    const auto path = (std::filesystem::temp_directory_path() / "niceops_attitude_wrap.csv").string();
    {
        std::ofstream out(path);
        out << "time,heading,pitch,roll\n0,0,0,359\n1,0,0,1\n";
    }
    const auto h = read_attitude(path);
    const auto mid = h.frame_at(0.5, 0.0);
    REQUIRE(mid.normal.z == Catch::Approx(1.0));
    REQUIRE(std::fabs(mid.starboard.z) < 1e-12);
    std::filesystem::remove(path);
}

TEST_CASE("a stored directivity's degree is bounded before it is used", "[sphere_database][format2][tones]")
{
    // A degree whose (degree + 1)^2 would overflow is refused by name, before any coefficient is read.
    const auto fixture = stored_modes_fixture(4);
    const auto path = write_tone_test_database("niceops_tone_stored_huge_degree.nod", fixture);
    add_stored_modes(path, 4, 2);
    int ncid = 0, n_groups = 0;
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    REQUIRE(nc_inq_grps(ncid, &n_groups, nullptr) == NC_NOERR);
    std::vector<int> groups(static_cast<std::size_t>(n_groups));
    REQUIRE(nc_inq_grps(ncid, &n_groups, groups.data()) == NC_NOERR);
    for (const int group : groups)
    {
        int n_sub = 0;
        REQUIRE(nc_inq_grps(group, &n_sub, nullptr) == NC_NOERR);
        std::vector<int> subs(static_cast<std::size_t>(n_sub));
        REQUIRE(nc_inq_grps(group, &n_sub, subs.data()) == NC_NOERR);
        for (const int sid : subs)
        {
            int re = 0;
            const int huge = 65536;
            REQUIRE(nc_inq_varid(sid, "directivity_real", &re) == NC_NOERR);
            REQUIRE(nc_put_att_int(sid, re, "degree", NC_INT, 1, &huge) == NC_NOERR);
        }
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("an expansion's degree is at most 1000"));
    // A degree that is not whole is refused, not truncated.
    REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_redef(ncid) == NC_NOERR);
    for (const int group : groups)
    {
        int n_sub = 0;
        REQUIRE(nc_inq_grps(group, &n_sub, nullptr) == NC_NOERR);
        std::vector<int> subs(static_cast<std::size_t>(n_sub));
        REQUIRE(nc_inq_grps(group, &n_sub, subs.data()) == NC_NOERR);
        for (const int sid : subs)
        {
            int re = 0;
            const double fractional = 4.5;
            REQUIRE(nc_inq_varid(sid, "directivity_real", &re) == NC_NOERR);
            REQUIRE(nc_del_att(sid, re, "degree") == NC_NOERR);
            REQUIRE(nc_put_att_double(sid, re, "degree", NC_DOUBLE, 1, &fractional) == NC_NOERR);
        }
    }
    REQUIRE(nc_close(ncid) == NC_NOERR);
    REQUIRE_THROWS_WITH(Database(path), Catch::Matchers::ContainsSubstring("a whole number from 0"));
    std::filesystem::remove(path);
}

TEST_CASE("the modes blend each condition's own coefficients", "[sphere_database][format2][tones]")
{
    // Condition c holds (1 + c) times the field, stored and on the grid alike.  Between conditions the tone is the
    // complex blend sum_c w_c (1 + c) A: a lookup that read one condition's modes for all, or the wrong one, is off by
    // decibels.  Stored modes and modes fitted to the grid both.
    constexpr int degree = 4;
    auto fixture = stored_modes_fixture(degree);
    const auto level = fixture.amplitude;
    fixture.condition_amplitude = [level](std::size_t i, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return level(s, m, n, k) + 20.0 * std::log10(1.0 + static_cast<double>(i));
    };
    const auto fitted_path = write_tone_test_database("niceops_tone_modes_conditions_fitted.nod", fixture);
    const auto stored_path = write_tone_test_database("niceops_tone_modes_conditions_stored.nod", fixture);
    add_stored_modes(stored_path, degree, 2, 1.0, "", [](std::size_t i) { return 1.0 + static_cast<double>(i); });
    const Database fitted(fitted_path), stored(stored_path);
    REQUIRE(stored.tone_sources()[0].stored_degree == degree);
    REQUIRE(fitted.tone_sources()[0].stored_degree == 0);
    REQUIRE(fitted.tone_sources()[0].mode_degree[0] > 0);
    for (const auto& [mu, gamma] : {std::pair {0.3, 0.0}, std::pair {0.0, 0.4}, std::pair {0.3, 0.4}})
    {
        const auto state = stored.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), mu,
                gamma, test_ct_reference);
        double scale = 0.0, spread = 0.0;
        for (std::size_t c = 0; c < 4; c++)
        {
            scale += state.blend.weights[c] * (1.0 + static_cast<double>(state.blend.indices[c]));
            if (state.blend.weights[c] > 0.0 && state.blend.weights[c] < 1.0)
                spread += 1.0;
        }
        REQUIRE(spread >= 2.0);
        double worst_stored = 0.0, worst_fitted = 0.0, peak = 0.0;
        for (double phi = -83.0; phi <= 83.0; phi += 11.0)
            for (double theta = 7.0; theta <= 173.0; theta += 13.0)
            {
                const auto g = grid_direction(phi, theta);
                const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                        + state.frame.normal * g.up).normalized();
                Database::ToneLookup a[2], b[2];
                stored.tone_directivity(0, state, d, a);
                fitted.tone_directivity(0, state, d, b);
                for (std::size_t k = 0; k < 2; k++)
                {
                    const auto truth = scale * panam_directivity(stored_test_coefficients(degree, k), degree, phi, theta);
                    const double truth_db = 20.0 * std::log10(std::abs(truth) / std::sqrt(2.0) / 20e-6);
                    worst_stored = std::max(worst_stored, std::fabs(a[k].level_db - truth_db));
                    // The fit, compared as complex amplitudes against the peak (in dB its small error is large in
                    // the field's nulls): grid amplitude is rms over 20 uPa.
                    const auto unit = truth / (std::sqrt(2.0) * 20e-6);
                    peak = std::max(peak, std::abs(unit));
                    worst_fitted = std::max(worst_fitted,
                            std::abs(std::polar(std::pow(10.0, b[k].level_db / 20.0), b[k].phase) - unit));
                    REQUIRE(std::fabs(std::remainder(a[k].phase - std::arg(truth), 2.0 * pi)) < 1e-6);
                }
            }
        REQUIRE(worst_stored < 1e-6);
        // The fit's own error is 0.14 % of the peak here; a wrong condition would be 20 % or more.
        REQUIRE(worst_fitted < 1e-2 * peak);
    }
    std::filesystem::remove(fitted_path);
    std::filesystem::remove(stored_path);
}

TEST_CASE("a condition without a stored tone drops out of the modes' blend", "[sphere_database][format2][tones]")
{
    // Condition 1 holds no grid entry for the tones and zero coefficients (panam's writer where a condition lacks
    // them).  Between conditions 0 and 1 the modes renormalize over condition 0, as the grid's entries do: the tone
    // is condition 0's field, not the weight of it.
    constexpr int degree = 4;
    auto fixture = stored_modes_fixture(degree);
    const auto level = fixture.amplitude;
    fixture.condition_amplitude = [level](std::size_t i, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return i == 1 ? std::numeric_limits<double>::quiet_NaN() : level(s, m, n, k);
    };
    const auto path = write_tone_test_database("niceops_tone_stored_empty_condition.nod", fixture);
    add_stored_modes(path, degree, 2, 1.0, "", [](std::size_t i) { return i == 1 ? 0.0 : 1.0; });
    DatabaseLoadOptions load;
    load.tone_near_field = true;
    const Database database(path, load);
    REQUIRE(database.tone_sources()[0].mode_degree == std::vector<int> {degree, degree});
    const auto state = database.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.3,
            0.0, test_ct_reference);
    double on_1 = 0.0;
    for (std::size_t c = 0; c < 4; c++)
        if (state.blend.indices[c] == 1)
            on_1 += state.blend.weights[c];
    REQUIRE(on_1 > 0.1);
    REQUIRE(on_1 < 0.9);
    double worst = 0.0;
    for (double phi = -83.0; phi <= 83.0; phi += 11.0)
        for (double theta = 7.0; theta <= 173.0; theta += 13.0)
        {
            const auto g = grid_direction(phi, theta);
            const Vec3 d = (state.frame.nose * g.forward + state.frame.starboard * g.starboard
                    + state.frame.normal * g.up).normalized();
            Database::ToneLookup a[2];
            database.tone_directivity(0, state, d, a);
            for (std::size_t k = 0; k < 2; k++)
            {
                const auto truth = panam_directivity(stored_test_coefficients(degree, k), degree, phi, theta);
                worst = std::max(worst, std::fabs(a[k].level_db
                                                - 20.0 * std::log10(std::abs(truth) / std::sqrt(2.0) / 20e-6)));
            }
        }
    REQUIRE(worst < 1e-6);
    std::filesystem::remove(path);
}

TEST_CASE("a condition without a tone drops out of its near field and the near field's cap",
        "[sphere_database][format2][tones]")
{
    // Condition 1 lacks the tones.  Between conditions 0 and 1 the lookup is condition 0's, all of it: the level, the
    // near-field term and the peak that caps it.  Unnormalized, the term and the cap would be their weight of it, and
    // a near arrival would be capped too low.  Read from the grid in every blend, and from the stored modes.
    constexpr int degree = 4;
    auto fixture = stored_modes_fixture(degree);
    const auto level = fixture.amplitude;
    fixture.condition_amplitude = [level](std::size_t i, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return i == 1 ? std::numeric_limits<double>::quiet_NaN() : level(s, m, n, k);
    };
    const auto path = write_tone_test_database("niceops_tone_near_empty_condition.nod", fixture);
    add_stored_modes(path, degree, 2, 1.0, "", [](std::size_t i) { return i == 1 ? 0.0 : 1.0; });
    for (const auto& [modes, blend] : {std::pair {true, ToneBlend::complex}, std::pair {false, ToneBlend::complex},
                 std::pair {false, ToneBlend::energy}, std::pair {false, ToneBlend::db}})
    {
        DatabaseLoadOptions load;
        load.tone_near_field = true;
        load.tone_modes = modes;
        load.tone_blend = blend;
        const Database database(path, load);
        REQUIRE((database.tone_sources()[0].mode_degree.empty() || database.tone_sources()[0].mode_degree[0] == 0)
                == !modes);
        const auto at = [&](double mu) {
            return database.source_state(Vec3(0.0, 0.0, 100.0), Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), mu, 0.0,
                    test_ct_reference);
        };
        const auto between = at(0.3), alone = at(0.0);
        REQUIRE(weight_on(between.blend, 1) > 0.1);
        REQUIRE(weight_on(alone.blend, 0) > 1.0 - 1e-9);
        double near = 0.0;
        for (double phi = -83.0; phi <= 83.0; phi += 11.0)
            for (double theta = 7.0; theta <= 173.0; theta += 13.0)
            {
                const auto g = grid_direction(phi, theta);
                const Vec3 d = (between.frame.nose * g.forward + between.frame.starboard * g.starboard
                        + between.frame.normal * g.up).normalized();
                Database::ToneLookup a[2], b[2];
                database.tone_directivity(0, between, d, a);
                database.tone_directivity(0, alone, d, b);
                for (std::size_t k = 0; k < 2; k++)
                {
                    REQUIRE(b[k].peak_amplitude > 0.0);
                    REQUIRE(std::fabs(a[k].peak_amplitude / b[k].peak_amplitude - 1.0) < 1e-9);
                    REQUIRE(std::fabs(a[k].level_db - b[k].level_db) < 1e-6);
                    REQUIRE(std::abs(a[k].near_field - b[k].near_field) < 1e-6 * b[k].peak_amplitude);
                    near = std::max(near, std::abs(b[k].near_field) / b[k].peak_amplitude);
                }
            }
        REQUIRE(near > 0.1);
    }
    std::filesystem::remove(path);
}

TEST_CASE("a stored directivity must match its grid where the grid is quiet or empty too",
        "[sphere_database][format2][tones]")
{
    constexpr int degree = 4;
    const auto fixture = stored_modes_fixture(degree);
    const auto level = fixture.amplitude;
    // One grid row 60 dB down where the stored directivity is not: every loud cell agrees.
    auto quiet = fixture;
    quiet.condition_amplitude = [level](std::size_t, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return level(s, m, n, k) - (m == 2 ? 60.0 : 0.0);
    };
    const auto quiet_path = write_tone_test_database("niceops_tone_stored_quiet.nod", quiet);
    add_stored_modes(quiet_path, degree, 2);
    REQUIRE_THROWS_WITH(Database(quiet_path), Catch::Matchers::ContainsSubstring("differs from its grid"));
    std::filesystem::remove(quiet_path);
    // A condition with an empty grid and a directivity that is not zero.
    auto empty = fixture;
    empty.condition_amplitude = [level](std::size_t i, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return i == 1 ? -std::numeric_limits<double>::infinity() : level(s, m, n, k);
    };
    const auto empty_path = write_tone_test_database("niceops_tone_stored_empty_grid.nod", empty);
    add_stored_modes(empty_path, degree, 2);
    REQUIRE_THROWS_WITH(Database(empty_path), Catch::Matchers::ContainsSubstring("grid holds nothing at shaft order"));
    std::filesystem::remove(empty_path);
    // An empty cell is no data, and is not judged.
    auto hole = fixture;
    hole.condition_amplitude = [level](std::size_t, std::size_t s, std::size_t m, std::size_t n, std::size_t k) {
        return m == 2 && n == 1 ? -std::numeric_limits<double>::infinity() : level(s, m, n, k);
    };
    const auto hole_path = write_tone_test_database("niceops_tone_stored_hole.nod", hole);
    add_stored_modes(hole_path, degree, 2);
    REQUIRE(Database(hole_path).tone_sources()[0].mode_degree == std::vector<int> {degree, degree});
    std::filesystem::remove(hole_path);
}

TEST_CASE("a source in body axes turns with the airframe's attitude", "[tones][attitude]")
{
    // A database whose sources are in body axes (frame = body), its tones stored modes of degree 6.  Along the nose
    // and level, the attitude is the sphere frame and the run is the one without it; pitched and rolled, the field
    // turns rigidly with the airframe, hubs and all: the power at an observer is the level airframe's at that
    // observer turned back about the vehicle.  A database without such sources refuses --attitude.
    constexpr int degree = 6;
    // Shaft orders 80 and 320 of 40 rad/s: 509 and 2037 Hz, in the fixture's two bands.
    auto fixture = stored_modes_fixture(degree);
    fixture.harmonics = {80, 320};
    // Body axes are format 3: a reader of format 2 would take the source as level.
    const auto old_path = write_tone_test_database("niceops_tone_body_format_2.nod", fixture);
    add_stored_modes(old_path, degree, 2, 1.0, "body");
    REQUIRE_THROWS_WITH(Database(old_path), Catch::Matchers::ContainsSubstring("body axes need format 3"));
    std::filesystem::remove(old_path);
    fixture.version = 3;
    const auto path = write_tone_test_database("niceops_tone_body.nod", fixture);
    add_stored_modes(path, degree, 2, 1.0, "body");
    DatabaseLoadOptions load;
    load.tones_evaluated = true;
    const Database database(path, load);
    REQUIRE(database.tone_sources()[0].body_frame);
    const Vec3 position(0.0, 0.0, 100.0);
    // Flying +x: with the frame's +x along 90 (east), a heading of 90.
    const auto state = database.source_state(position, Vec3(10.0, 0.0, 0.0), Vec3(0.0, 0.0, 1.0), 0.2, 0.0,
            test_ct_reference);
    const auto gains = a_weighting_gains(database.band_centers(), BandLimits {});
    auto attitude = [](double pitch_deg, double roll_deg) {
        AttitudeHistory h;
        h.time = {0.0, 10.0};
        h.heading = {0.5 * pi, 0.5 * pi};
        h.pitch = {pitch_deg * pi / 180.0, pitch_deg * pi / 180.0};
        h.roll = {roll_deg * pi / 180.0, roll_deg * pi / 180.0};
        return h;
    };
    const std::size_t n = database.band_centers().size();
    auto power = [&](const ToneRunOptions& options, const Vec3& observer) {
        const ToneEvaluator tones(database, options, gains, 343.2);
        const auto prepared = tones.prepare(state, Vec3(0.0, 0.0, 0.0), Vec3(0.0, 0.0, 0.0), 5.0);
        std::vector<double> absorption(n, 0.0), p(n, 0.0), w(n, 0.0);
        tones.evaluate(state, prepared, observer, absorption.data(), nullptr, 0.0, p.data(), w.data());
        double total = 0.0;
        for (const double x : p)
            total += x;
        return total;
    };
    ToneRunOptions without;
    ToneRunOptions along = without;
    along.attitude = attitude(0.0, 0.0);
    along.frame_bearing_deg = 90.0;
    ToneRunOptions turned = along;
    turned.attitude = attitude(12.0, -20.0);
    const auto body = turned.attitude->frame_at(5.0, 90.0);
    const auto flat = along.attitude->frame_at(5.0, 90.0);
    double changed = 0.0;
    for (const auto& observer : {Vec3(300.0, 50.0, 0.0), Vec3(-120.0, -80.0, 0.0), Vec3(20.0, 200.0, 30.0),
                 Vec3(0.0, 0.0, 0.0)})
    {
        const double a = power(without, observer), b = power(along, observer);
        REQUIRE(std::fabs(b / a - 1.0) < 1e-9);
        // The observer in the turned airframe's axes, placed at those axes in the level one's.
        const Vec3 r = observer - position;
        const Vec3 back = position + flat.nose * r.dot(body.nose) + flat.starboard * r.dot(body.starboard)
                + flat.normal * r.dot(body.normal);
        const double c = power(turned, observer), d = power(along, back);
        REQUIRE(std::fabs(c / d - 1.0) < 1e-9);
        changed = std::max(changed, std::fabs(10.0 * std::log10(c / a)));
    }
    REQUIRE(changed > 0.5);

    ToneRunOptions bearing_unknown = along;
    bearing_unknown.frame_bearing_deg = std::numeric_limits<double>::quiet_NaN();
    REQUIRE_THROWS_WITH(ToneEvaluator(database, bearing_unknown, gains, 343.2),
            Catch::Matchers::ContainsSubstring("--frame_bearing"));
    std::filesystem::remove(path);
    const auto sphere_path = write_tone_test_database("niceops_tone_sphere_frame.nod", fixture);
    const Database sphere_frame_database(sphere_path, load);
    REQUIRE_THROWS_WITH(ToneEvaluator(sphere_frame_database, along, gains, 343.2),
            Catch::Matchers::ContainsSubstring("has none"));
    std::filesystem::remove(sphere_path);
}

TEST_CASE("band_type pure_tone passes only a format 2 database that lists tone sources", "[sphere_database][format2]")
{
    // A format 2 database carries its tones beside its band spheres, so its
    // band_type may say pure_tone; a file of tone spheres alone, read as bands,
    // would be weighted and absorbed as one-third octaves, so it is refused.
    auto set_pure_tone = [](const std::string& path) {
        int ncid = 0;
        REQUIRE(nc_open(path.c_str(), NC_WRITE, &ncid) == NC_NOERR);
        REQUIRE(nc_redef(ncid) == NC_NOERR);
        const std::string value = "pure_tone";
        REQUIRE(nc_put_att_text(ncid, NC_GLOBAL, "band_type", value.size(), value.c_str()) == NC_NOERR);
        REQUIRE(nc_close(ncid) == NC_NOERR);
    };
    const auto tones = write_tone_test_database("niceops_band_type_tones.nod", ToneFixture {});
    set_pure_tone(tones);
    REQUIRE(Database(tones).database_version() == 2);

    const auto sphere = test::demo_database().interpolate_sphere(0.15, -4.0, 0.006);
    const auto plain = (std::filesystem::temp_directory_path() / "niceops_band_type_plain.nod").string();
    write_sphere(sphere, plain);
    set_pure_tone(plain);
    REQUIRE_THROWS_WITH(Database(plain), Catch::Matchers::ContainsSubstring("band_type 'pure_tone'"));
    int ncid = 0, version_var = 0;
    REQUIRE(nc_open(plain.c_str(), NC_WRITE, &ncid) == NC_NOERR);
    REQUIRE(nc_inq_varid(ncid, "database_version", &version_var) == NC_NOERR);
    const int two = 2;
    REQUIRE(nc_put_var_int(ncid, version_var, &two) == NC_NOERR);
    REQUIRE(nc_close(ncid) == NC_NOERR);
    REQUIRE_THROWS_WITH(Database(plain), Catch::Matchers::ContainsSubstring("band_type 'pure_tone'"));
    std::filesystem::remove(tones);
    std::filesystem::remove(plain);
}
