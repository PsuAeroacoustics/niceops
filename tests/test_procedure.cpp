#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "geodetic.hpp"
#include "procedure.hpp"
#include "trajectory.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

std::string write_text(const std::string& name, const std::string& text)
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    std::ofstream(path) << text;
    return path;
}

Procedure start_at(double speed_kt, double course_deg, double alt_ft)
{
    Procedure p;
    p.start = Geodetic {39.8, -74.4, 0.0};
    p.altitude = alt_ft * ft2m;
    p.speed = speed_kt * knot;
    p.course = course_deg * deg_to_rad;
    return p;
}

} // namespace

TEST_CASE("level flight goes straight along its course at its speed", "[procedure]")
{
    auto p = start_at(100.0, 90.0, 1000.0);
    ProcedureSegment level;
    level.duration = 10.0;
    p.segments.push_back(level);
    const auto states = fly(p);
    REQUIRE(states.size() == 51); // 0 to 10 s every 0.2 s
    const LocalFrame frame(p.start);
    const Vec3 end = frame.to_local(states.back().position);
    CHECK(std::fabs(end(0) - 100.0 * knot * 10.0) < 1e-6);
    CHECK(std::fabs(end(1)) < 1e-6);
    CHECK(states.back().altitude == p.altitude);
    CHECK(std::fabs(states.back().heading - 90.0) < 1e-9);
}

TEST_CASE("a descent holds its path angle and stops at its altitude", "[procedure]")
{
    auto p = start_at(80.0, 0.0, 1500.0);
    ProcedureSegment descent;
    descent.kind = ProcedureSegment::Kind::climb;
    descent.path_angle = -6.0 * deg_to_rad;
    descent.until_altitude = 500.0 * ft2m;
    p.segments.push_back(descent);
    const auto states = fly(p);
    // In the steady part the climb rate over the speed is sin(-6 deg).
    const auto& mid = states[states.size() / 2];
    const double speed = std::sqrt(mid.east * mid.east + mid.north * mid.north + mid.up * mid.up);
    CHECK(std::fabs(mid.up / speed - std::sin(-6.0 * deg_to_rad)) < 1e-9);
    CHECK(states.back().altitude <= 500.0 * ft2m + 1.0);
    CHECK(states.back().altitude > 500.0 * ft2m - 2.0);
}

TEST_CASE("a speed segment changes speed at its rate", "[procedure]")
{
    auto p = start_at(80.0, 0.0, 500.0);
    ProcedureSegment slow;
    slow.kind = ProcedureSegment::Kind::speed;
    slow.target_speed = 40.0 * knot;
    slow.acceleration = 1.0 * knot; // 1 kt/s
    p.segments.push_back(slow);
    const auto states = fly(p);
    CHECK(std::fabs(states.back().t - 40.0) < 0.21);
    CHECK(std::fabs(states.back().north - 40.0 * knot) < 0.6);
}

TEST_CASE("niceops reads a flown turn's load factor as 1 / cos(bank)", "[procedure]")
{
    // A 30 degree coordinated turn through 180 degrees at 80 kt, written as a
    // WGS84 track and read back as niceops reads it (velocity columns,
    // differentiated for the load factor).
    auto p = start_at(80.0, 210.0, 1000.0);
    ProcedureSegment lead_in;
    lead_in.duration = 5.0;
    ProcedureSegment turn;
    turn.kind = ProcedureSegment::Kind::turn;
    turn.bank = 30.0 * deg_to_rad;
    turn.turn = 180.0 * deg_to_rad;
    ProcedureSegment lead_out;
    lead_out.duration = 5.0;
    p.segments = {lead_in, turn, lead_out};
    const auto states = fly(p);
    // Through 180 degrees, to within the roll-out's own turning.
    CHECK(std::fabs(std::remainder(states.back().heading - 30.0, 360.0)) < 3.0);
    const auto path = (std::filesystem::temp_directory_path() / "niceops_procedure_turn.csv").string();
    write_procedure_track(path, states, feet);
    GeodeticInput input;
    input.frame = LocalFrame(p.start);
    const Trajectory trajectory(path, "databases/S-76D.json", input);
    std::filesystem::remove(path);
    // The middle of the turn: steady bank.
    const auto& s = trajectory.states[trajectory.states.size() / 2];
    CHECK(std::fabs(s.LF - 1.0 / std::cos(30.0 * deg_to_rad)) < 1e-6);
    // And the heading column came through.
    CHECK(std::isfinite(s.heading));
}

TEST_CASE("a procedure names its units, and refuses what cannot be flown", "[procedure]")
{
    const auto bare = write_text("niceops_procedure_bare.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1000, "speed": 80, "course_deg": 0},
                "segments": [{"type": "level", "duration_s": 10}]})");
    REQUIRE_THROWS_WITH(read_procedure(bare), Catch::Matchers::ContainsSubstring("a bare number is refused"));
    const auto hover = write_text("niceops_procedure_hover.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 100, "speed_kt": 40, "course_deg": 0},
                "segments": [{"type": "hover", "duration_s": 10}]})");
    REQUIRE_THROWS_WITH(fly(read_procedure(hover)), Catch::Matchers::ContainsSubstring("slow to 0 first"));
    const auto both = write_text("niceops_procedure_both.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 100, "alt_m": 30, "speed_kt": 40, "course_deg": 0},
                "segments": [{"type": "level", "duration_s": 10}]})");
    REQUIRE_THROWS_WITH(read_procedure(both), Catch::Matchers::ContainsSubstring("gives both alt_ft and alt_m"));
    std::filesystem::remove(bare);
    std::filesystem::remove(hover);
    std::filesystem::remove(both);
}

namespace {

double final_heading_change(Procedure p)
{
    const auto states = fly(p);
    return std::remainder(states.back().heading - p.course * rad_to_deg, 360.0);
}

ProcedureSegment turn_of(double bank_deg, double turn_deg)
{
    ProcedureSegment s;
    s.kind = ProcedureSegment::Kind::turn;
    s.bank = bank_deg * deg_to_rad;
    s.turn = turn_deg * deg_to_rad;
    return s;
}

} // namespace

TEST_CASE("turns end where they are asked to, small, last or reversed", "[procedure]")
{
    ProcedureSegment level;
    level.duration = 5.0;
    // A right 90 then a left 45: the second used to count the first's roll-out
    // as its own turning, and ended at 89 degrees.
    auto s_turn = start_at(40.0, 0.0, 1000.0);
    s_turn.segments = {level, turn_of(30.0, 90.0), turn_of(-30.0, 45.0), level};
    CHECK(std::fabs(final_heading_change(s_turn) - 45.0) < 1.0);
    // Smaller than a full-bank roll-out's turning (about 24 degrees here): it
    // used to be skipped.  The bank builds only as far as the turn needs.
    auto small = start_at(40.0, 0.0, 1000.0);
    small.segments = {level, turn_of(30.0, 20.0), level};
    CHECK(std::fabs(final_heading_change(small) - 20.0) < 1.0);
    // The last segment rolls out within itself.
    auto last = start_at(40.0, 0.0, 1000.0);
    last.segments = {level, turn_of(30.0, 90.0)};
    const auto states = fly(last);
    CHECK(std::fabs(states.back().heading - 90.0) < 1.0);
    CHECK(std::fabs(states.back().heading - states[states.size() - 2].heading) < 0.01); // level-winged
    // Left, through north.
    auto left = start_at(100.0, 10.0, 1000.0);
    left.segments = {turn_of(-20.0, 120.0)};
    CHECK(std::fabs(final_heading_change(left) + 120.0) < 1.0);
}

TEST_CASE("a procedure refuses what it cannot fly as asked", "[procedure]")
{
    // A descent to an altitude above the start did nothing, silently.
    auto wrong_way = start_at(80.0, 0.0, 1000.0);
    ProcedureSegment descent;
    descent.kind = ProcedureSegment::Kind::climb;
    descent.path_angle = -6.0 * deg_to_rad;
    descent.until_altitude = 1500.0 * ft2m;
    wrong_way.segments = {descent};
    REQUIRE_THROWS_WITH(fly(wrong_way), Catch::Matchers::ContainsSubstring("already past it"));
    // A misspelled key flew the default.
    const auto typo = write_text("niceops_procedure_typo.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1000, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "descent", "angel_deg": 6, "until_alt_ft": 500}]})");
    REQUIRE_THROWS_WITH(read_procedure(typo), Catch::Matchers::ContainsSubstring("unknown key \"angel_deg\""));
    // A speed segment runs to its speed and a turn through its angle: a
    // duration on either was accepted and ignored.
    const auto timed = write_text("niceops_procedure_timed.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1000, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "speed", "to_speed_kt": 60, "duration_s": 30}]})");
    REQUIRE_THROWS_WITH(read_procedure(timed), Catch::Matchers::ContainsSubstring("unknown key \"duration_s\""));
    // A negative distance flew nothing.
    const auto backward = write_text("niceops_procedure_backward.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1000, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "level", "distance_ft": -500}]})");
    REQUIRE_THROWS_WITH(read_procedure(backward), Catch::Matchers::ContainsSubstring("distance must be positive"));
    // Past 90 degrees the path runs backward under a heading that points ahead.
    for (const char* segment : {R"({"type": "climb", "angle_deg": 100, "duration_s": 5})",
                 R"({"type": "descent", "angle_deg": 120, "duration_s": 5})",
                 R"({"type": "speed", "to_speed_kt": 20, "angle_deg": -100})",
                 R"({"type": "speed", "to_speed_kt": 20, "angle_deg": 90})"})
    {
        INFO(segment);
        const auto steep = write_text("niceops_procedure_steep.json",
                std::string(R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1000, "speed_kt": 80, "course_deg": 0},
                    "segments": [)") + segment + "]}");
        CHECK_THROWS_WITH(read_procedure(steep), Catch::Matchers::ContainsSubstring("angle_deg must be between -90 and 90 degrees"));
        std::filesystem::remove(steep);
    }
    std::filesystem::remove(typo);
    std::filesystem::remove(timed);
    std::filesystem::remove(backward);
}

TEST_CASE("a descending deceleration to rest can hover", "[procedure]")
{
    // At rest the path angle goes, so the hover is not refused for it.
    auto p = start_at(40.0, 0.0, 600.0);
    ProcedureSegment stop;
    stop.kind = ProcedureSegment::Kind::speed;
    stop.target_speed = 0.0;
    stop.acceleration = 1.0 * knot;
    stop.path_angle = -3.0 * deg_to_rad;
    ProcedureSegment hover;
    hover.kind = ProcedureSegment::Kind::hover;
    hover.duration = 10.0;
    p.segments = {stop, hover};
    const auto states = fly(p);
    CHECK(states.back().up == 0.0);
    CHECK(states.back().east == 0.0);
}

TEST_CASE("a descending turn holds its path angle and still ends on its course", "[procedure]")
{
    // A 6 degree descent through a 90 degree right turn at 60 kt: the sink is V sin(gamma) once the pull
    // has reached the angle, the turn ends level-winged on its course, and the level segment after it
    // pulls out.
    ProcedureSegment level;
    level.duration = 10.0;
    auto p = start_at(60.0, 0.0, 1500.0);
    auto turn = turn_of(20.0, 90.0);
    turn.path_angle = -6.0 * deg_to_rad;
    p.segments = {level, turn, level};
    const auto states = fly(p);
    CHECK(std::fabs(final_heading_change(p) - 90.0) < 1.0);
    double steepest = 0.0;
    for (const auto& s : states)
        steepest = std::min(steepest, s.up);
    CHECK(steepest == Catch::Approx(-60.0 * knot * std::sin(6.0 * deg_to_rad)).epsilon(1e-9));
    CHECK(states.back().up == Catch::Approx(0.0).margin(1e-9));
    CHECK(states.back().altitude < 1500.0 * ft2m - 30.0);
    // Read from JSON, signed; a level turn is unchanged.
    const auto json = write_text("niceops_procedure_descending_turn.json",
            R"({"start": {"lat": 39.8, "lon": -74.4, "alt_ft": 1500, "speed_kt": 60, "course_deg": 0},
                "segments": [{"type": "turn", "bank_deg": 20, "turn_deg": 90, "angle_deg": -6}]})");
    CHECK(read_procedure(json).segments.front().path_angle == Catch::Approx(-6.0 * deg_to_rad));
    std::filesystem::remove(json);
}

TEST_CASE("legs to a fix pass over it at its altitude, and refuse one they cannot reach", "[procedure]")
{
    const auto distance_to = [](const std::vector<ProcedureState>& states, double lat, double lon) {
        const LocalFrame frame(Geodetic {lat, lon, 0.0});
        double closest = 1e30;
        for (const auto& s : states)
        {
            const Vec3 r = frame.to_local(s.position);
            closest = std::min(closest, std::hypot(r.x, r.y));
        }
        return closest;
    };
    // North at 80 kt, then direct to a fix to the northeast, descending to 1000 ft there, then a track leg
    // to the southeast (from that fix) down to 700 ft, then a level leg to the southwest.
    const auto path = write_text("niceops_procedure_fixes.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "level", "duration_s": 10},
                             {"type": "direct_to", "lat": 40.96, "lon": -72.23, "alt_ft": 1000},
                             {"type": "track_to", "lat": 40.94, "lon": -72.21, "alt_ft": 700, "bank_deg": 25},
                             {"type": "track_to", "lat": 40.93, "lon": -72.23}]})");
    const auto p = read_procedure(path);
    REQUIRE(p.segments[1].kind == ProcedureSegment::Kind::direct_to);
    CHECK(p.segments[1].bank == Catch::Approx(20.0 * deg_to_rad)); // the default
    const auto states = fly(p);
    CHECK(distance_to(states, 40.96, -72.23) < 2.0);
    CHECK(distance_to(states, 40.94, -72.21) < 2.0);
    CHECK(distance_to(states, 40.93, -72.23) < 30.0);
    CHECK(std::fabs(states.back().altitude - 700.0 * ft2m) < 3.0);
    // A fix inside the turn circle (abeam, 100 m to the right at 80 kt and 20 degrees: radius 470 m) is circled.
    const auto inside = write_text("niceops_procedure_inside.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "direct_to", "lat": 40.95, "lon": -72.2488}]})");
    REQUIRE_THROWS_WITH(fly(read_procedure(inside)), Catch::Matchers::ContainsSubstring("the fix is inside the turn"));
    // A track leg too short to intercept from a reversal.
    const auto short_leg = write_text("niceops_procedure_short_leg.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "track_to", "lat": 40.951, "lon": -72.26}]})");
    REQUIRE_THROWS_WITH(fly(read_procedure(short_leg)), Catch::Matchers::ContainsSubstring("off the leg"));
    // A fix needs both coordinates.
    const auto no_lon = write_text("niceops_procedure_no_lon.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "direct_to", "lat": 40.96}]})");
    REQUIRE_THROWS_WITH(read_procedure(no_lon), Catch::Matchers::ContainsSubstring("needs the fix's lon"));
    for (const auto& f : {path, inside, short_leg, no_lon})
        std::filesystem::remove(f);
}

TEST_CASE("a leg to a fix changes speed on the way, guided", "[procedure]")
{
    // East at 120 kt, then direct to a fix 4 km northeast, slowing to 70 kt at 1 kt/s on the way.
    const auto path = write_text("niceops_procedure_fix_speed.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 120, "course_deg": 90},
                "segments": [{"type": "direct_to", "lat": 40.975, "lon": -72.215, "to_speed_kt": 70,
                              "rate_kt_per_s": 1}]})");
    const auto p = read_procedure(path);
    CHECK(p.segments[0].target_speed == Catch::Approx(70.0 * knot));
    const auto states = fly(p);
    const auto& end = states.back();
    CHECK(std::hypot(end.east, end.north) == Catch::Approx(70.0 * knot).epsilon(1e-9));
    // 50 kt at 1 kt/s: 50 s, then held.
    for (const auto& s : states)
        if (s.t > 0.0 && s.t < 49.0)
            CHECK(std::hypot(s.east, s.north) == Catch::Approx((120.0 - s.t) * knot).margin(0.02 * knot));
    const LocalFrame frame(Geodetic {40.975, -72.215, 0.0});
    const Vec3 miss = frame.to_local(end.position);
    CHECK(std::hypot(miss.x, miss.y) < 2.0 * 70.0 * knot * 0.2 + 1.0);
    // A rate needs a speed to change to.
    const auto bad = write_text("niceops_procedure_fix_rate.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 120, "course_deg": 90},
                "segments": [{"type": "direct_to", "lat": 40.975, "lon": -72.215, "rate_kt_per_s": 1}]})");
    REQUIRE_THROWS_WITH(read_procedure(bad), Catch::Matchers::ContainsSubstring("rate is to_speed's"));
    for (const auto& f : {path, bad})
        std::filesystem::remove(f);
}

TEST_CASE("an RF leg flies its arc to its fix, and a fix leg can descend late", "[procedure]")
{
    // North at 80 kt; an arc to the right about a center 1500 m east, through 90 degrees, descending
    // from 1500 to 1000 ft: it ends 1500 m east and 1500 m north of the start, heading east.
    const Geodetic start {40.95, -72.25, 0.0};
    const LocalFrame frame(start);
    const Geodetic center = frame.to_geodetic(Vec3(1500.0, 0.0, 0.0));
    const Geodetic fix = frame.to_geodetic(Vec3(1500.0, 1500.0, 0.0));
    char text[1024];
    std::snprintf(text, sizeof text,
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "arc_to", "lat": %.12f, "lon": %.12f, "center_lat": %.12f,
                              "center_lon": %.12f, "turn": "right", "alt_ft": 1000}]})",
            fix.latitude, fix.longitude, center.latitude, center.longitude);
    const auto path = write_text("niceops_procedure_arc.json", text);
    const auto p = read_procedure(path);
    REQUIRE(p.segments[0].kind == ProcedureSegment::Kind::arc_to);
    CHECK(p.segments[0].right);
    const auto states = fly(p);
    double worst = 0.0;
    for (const auto& s : states)
    {
        const Vec3 r = frame.to_local(s.position);
        worst = std::max(worst, std::fabs(std::hypot(r.x - 1500.0, r.y) - 1500.0));
    }
    CHECK(worst < 15.0);
    const Vec3 end = frame.to_local(states.back().position);
    CHECK(std::hypot(end.x - 1500.0, end.y - 1500.0) < 10.0);
    CHECK(std::fabs(states.back().heading - 90.0) < 3.0);
    CHECK(std::fabs(states.back().altitude - 1000.0 * ft2m) < 3.0);

    // A leg that starts off its arc, or joins it across its tangent, is refused.
    std::snprintf(text, sizeof text,
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "arc_to", "lat": %.12f, "lon": %.12f, "center_lat": %.12f,
                              "center_lon": %.12f, "turn": "left"}]})",
            fix.latitude, fix.longitude, center.latitude, center.longitude);
    const auto across = write_text("niceops_procedure_arc_across.json", text);
    REQUIRE_THROWS_WITH(fly(read_procedure(across)), Catch::Matchers::ContainsSubstring("off its arc's tangent"));
    const Geodetic far_center = frame.to_geodetic(Vec3(1800.0, 0.0, 0.0));
    std::snprintf(text, sizeof text,
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "arc_to", "lat": %.12f, "lon": %.12f, "center_lat": %.12f,
                              "center_lon": %.12f, "turn": "right"}]})",
            fix.latitude, fix.longitude, far_center.latitude, far_center.longitude);
    const auto off = write_text("niceops_procedure_arc_off.json", text);
    REQUIRE_THROWS_WITH(fly(read_procedure(off)), Catch::Matchers::ContainsSubstring("off its arc"));
    // A tight arc at speed needs more bank than the leg allows.
    const Geodetic near_center = frame.to_geodetic(Vec3(200.0, 0.0, 0.0));
    const Geodetic near_fix = frame.to_geodetic(Vec3(200.0, 200.0, 0.0));
    std::snprintf(text, sizeof text,
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "arc_to", "lat": %.12f, "lon": %.12f, "center_lat": %.12f,
                              "center_lon": %.12f, "turn": "right"}]})",
            near_fix.latitude, near_fix.longitude, near_center.latitude, near_center.longitude);
    const auto tight = write_text("niceops_procedure_arc_tight.json", text);
    REQUIRE_THROWS_WITH(fly(read_procedure(tight)), Catch::Matchers::ContainsSubstring("degrees of bank"));
    const auto no_turn = write_text("niceops_procedure_arc_no_turn.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "arc_to", "lat": 40.96, "lon": -72.24, "center_lat": 40.95,
                              "center_lon": -72.24}]})");
    REQUIRE_THROWS_WITH(read_procedure(no_turn), Catch::Matchers::ContainsSubstring("needs turn"));

    // Direct to a fix 6 km north, down 500 ft, holding 1500 ft until 2 km out.
    const Geodetic north = frame.to_geodetic(Vec3(0.0, 6000.0, 0.0));
    std::snprintf(text, sizeof text,
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "direct_to", "lat": %.12f, "lon": %.12f, "alt_ft": 1000,
                              "descend_within_m": 2000}]})",
            north.latitude, north.longitude);
    const auto late = write_text("niceops_procedure_late.json", text);
    const auto lp = read_procedure(late);
    CHECK(lp.segments[0].descend_within == Catch::Approx(2000.0));
    const auto late_states = fly(lp);
    for (const auto& s : late_states)
    {
        const Vec3 r = frame.to_local(s.position);
        if (r.y < 3990.0)
            CHECK(s.altitude == Catch::Approx(1500.0 * ft2m).margin(1e-6));
    }
    CHECK(std::fabs(late_states.back().altitude - 1000.0 * ft2m) < 3.0);
    const auto no_alt = write_text("niceops_procedure_late_no_alt.json",
            R"({"start": {"lat": 40.95, "lon": -72.25, "alt_ft": 1500, "speed_kt": 80, "course_deg": 0},
                "segments": [{"type": "direct_to", "lat": 40.99, "lon": -72.25, "descend_within_m": 2000}]})");
    REQUIRE_THROWS_WITH(read_procedure(no_alt), Catch::Matchers::ContainsSubstring("descend_within is alt's"));
    for (const auto& f : {path, across, off, tight, no_turn, late, no_alt})
        std::filesystem::remove(f);
}

TEST_CASE("a leg to a fix that cannot make its speed by the fix is refused", "[procedure]")
{
    // 120 kt to 40 kt at the default 0.5 m/s^2 takes about 3.4 km.
    const Geodetic start {40.95, -72.25, 0.0};
    const LocalFrame frame(start);
    const auto leg_of = [&](ProcedureSegment::Kind kind, double length, double to_speed_kt) {
        auto p = start_at(120.0, 0.0, 1500.0);
        p.start = start;
        ProcedureSegment leg;
        leg.kind = kind;
        leg.bank = 35.0 * deg_to_rad;
        leg.target_speed = to_speed_kt * knot;
        leg.fix = frame.to_geodetic(Vec3(0.0, length, 0.0));
        if (kind == ProcedureSegment::Kind::arc_to)
        {
            // A right quarter turn of that length.
            const double radius = length / (0.5 * pi);
            leg.center = frame.to_geodetic(Vec3(radius, 0.0, 0.0));
            leg.fix = frame.to_geodetic(Vec3(radius, radius, 0.0));
        }
        p.segments = {leg};
        return p;
    };
    for (const auto kind : {ProcedureSegment::Kind::direct_to, ProcedureSegment::Kind::track_to,
                 ProcedureSegment::Kind::arc_to})
    {
        REQUIRE_THROWS_WITH(fly(leg_of(kind, 1900.0, 40.0)), Catch::Matchers::ContainsSubstring("not its to_speed of 40 kt")
                        && Catch::Matchers::ContainsSubstring("higher rate"));
        // Speeding up as well.
        REQUIRE_THROWS_WITH(fly(leg_of(kind, 1900.0, 160.0)), Catch::Matchers::ContainsSubstring("not its to_speed of 160 kt"));
        // By how far: 120 kt to within 1 kt of 40 takes 3,366 m, in 1,900.
        try
        {
            fly(leg_of(kind, 1900.0, 40.0));
        }
        catch (const SpeedMissed& missed)
        {
            CHECK(missed.margin == Catch::Approx(1.0 - 3366.0 / 1900.0).margin(0.03));
        }
        // With room for it, flown.
        const auto states = fly(leg_of(kind, 4000.0, 40.0));
        CHECK(std::hypot(states.back().east, states.back().north) == Catch::Approx(40.0 * knot).epsilon(1e-9));
    }
    // Within 1 kt of its speed at the fix is close enough: 120 to 100 kt takes 1.17 km.
    CHECK_NOTHROW(fly(leg_of(ProcedureSegment::Kind::direct_to, 1150.0, 100.0)));
    REQUIRE_THROWS_WITH(fly(leg_of(ProcedureSegment::Kind::direct_to, 1050.0, 100.0)),
            Catch::Matchers::ContainsSubstring("not its to_speed"));
}

TEST_CASE("an RF leg flies past three quarters of a circle, either way", "[procedure]")
{
    // North from (0, 0) about a center 1000 m to one side.
    const double radius = 1000.0;
    for (const double sense : {1.0, -1.0})
        for (const double sweep_deg : {60.0, 185.0, 265.0, 275.0, 300.0, 350.0})
        {
            CAPTURE(sense, sweep_deg);
            auto p = start_at(80.0, 0.0, 1500.0);
            const LocalFrame frame(p.start);
            ProcedureSegment arc;
            arc.kind = ProcedureSegment::Kind::arc_to;
            arc.bank = 25.0 * deg_to_rad;
            arc.right = sense > 0.0;
            const double sweep = sweep_deg * deg_to_rad;
            arc.center = frame.to_geodetic(Vec3(sense * radius, 0.0, 0.0));
            arc.fix = frame.to_geodetic(Vec3(sense * radius * (1.0 - std::cos(sweep)), radius * std::sin(sweep), 0.0));
            p.segments = {arc};
            const auto states = fly(p);
            const Vec3 end = frame.to_local(states.back().position), fix = frame.to_local(arc.fix);
            CHECK(std::hypot(end.x - fix.x, end.y - fix.y) < 15.0);
            CHECK(states.back().t == Catch::Approx(radius * sweep / (80.0 * knot)).margin(1.0));
        }
    // From a start 20 m off the arc and 8 degrees off its tangent, as well.
    auto p = start_at(80.0, 0.0, 1500.0);
    const LocalFrame frame(p.start);
    ProcedureSegment arc;
    arc.kind = ProcedureSegment::Kind::arc_to;
    arc.bank = 25.0 * deg_to_rad;
    arc.center = frame.to_geodetic(Vec3(1020.0, 0.0, 0.0));
    const double sweep = 300.0 * deg_to_rad;
    arc.fix = frame.to_geodetic(Vec3(1020.0 - radius * std::cos(sweep), radius * std::sin(sweep), 0.0));
    p.course = -8.0 * deg_to_rad;
    p.segments = {arc};
    CHECK(fly(p).back().t == Catch::Approx(radius * sweep / (80.0 * knot)).margin(3.0));
}

TEST_CASE("an RF leg to the fix it starts at is refused, not flown as a full circle", "[procedure]")
{
    // The leg before overflies its fix by less than a step, which leaves the arc's fix just behind.
    for (const double lead : {300.0, 500.3, 1234.0})
        for (const double ahead : {0.0, -3.0, -20.0})
        {
            CAPTURE(lead, ahead);
            auto p = start_at(80.0, 0.0, 1500.0);
            const LocalFrame frame(p.start);
            ProcedureSegment to;
            to.kind = ProcedureSegment::Kind::direct_to;
            to.bank = 25.0 * deg_to_rad;
            to.fix = frame.to_geodetic(Vec3(0.0, lead, 0.0));
            ProcedureSegment arc = to;
            arc.kind = ProcedureSegment::Kind::arc_to;
            const double angle = ahead / 1000.0;
            arc.center = frame.to_geodetic(Vec3(1000.0, lead, 0.0));
            arc.fix = frame.to_geodetic(Vec3(1000.0 - 1000.0 * std::cos(angle), lead + 1000.0 * std::sin(angle), 0.0));
            p.segments = {to, arc};
            REQUIRE_THROWS_WITH(fly(p), Catch::Matchers::ContainsSubstring("segment 2 (arc_to) has no arc"));
        }
    // As the first segment, starting on its fix.
    auto p = start_at(80.0, 0.0, 1500.0);
    const LocalFrame frame(p.start);
    ProcedureSegment arc;
    arc.kind = ProcedureSegment::Kind::arc_to;
    arc.bank = 25.0 * deg_to_rad;
    arc.fix = p.start;
    arc.center = frame.to_geodetic(Vec3(1000.0, 0.0, 0.0));
    p.segments = {arc};
    REQUIRE_THROWS_WITH(fly(p), Catch::Matchers::ContainsSubstring("has no arc"));
    // A short arc ahead is flown, and so are 350 degrees of a small radius (17 m short of its circle).
    arc.fix = frame.to_geodetic(Vec3(0.2, 20.0, 0.0));
    p.segments = {arc};
    CHECK(fly(p).back().t < 1.0);
    p.speed = 30.0 * knot;
    const double sweep = 350.0 * deg_to_rad;
    arc.center = frame.to_geodetic(Vec3(100.0, 0.0, 0.0));
    arc.fix = frame.to_geodetic(Vec3(100.0 - 100.0 * std::cos(sweep), 100.0 * std::sin(sweep), 0.0));
    p.segments = {arc};
    CHECK(fly(p).back().t == Catch::Approx(100.0 * sweep / (30.0 * knot)).margin(1.0));
}

TEST_CASE("a track read back refuses a row that is not numbers", "[procedure]")
{
    // The bad rows used to be left out, and the rest checked as if the track were whole.
    const std::string header = "time,lat,lon,alt_ft,vE,vN,vUp,heading\n";
    const auto row = [](int t, const char* alt) {
        return std::to_string(t) + ",40,-75," + alt + ",0,100,0,0\n";
    };
    const auto one = write_text("niceops_track_bad_row.csv",
            header + row(0, "1000") + row(1, "1000") + row(2, "10o0") + row(3, "1000") + row(4, "1000"));
    REQUIRE_THROWS_WITH(read_procedure_track(one), Catch::Matchers::ContainsSubstring("niceops_track_bad_row.csv: line 4 is not a row of numbers. "));
    const auto three = write_text("niceops_track_bad_rows.csv",
            header + row(0, "1000") + row(1, "") + row(2, "x") + row(3, "1000") + row(4, "1000") + row(5, "x"));
    REQUIRE_THROWS_WITH(read_procedure_track(three), Catch::Matchers::ContainsSubstring("line 3 is not a row of numbers (and 2 more are not)"));
    // A broken first row is not a units line, whichever of its columns is broken.
    const auto first = write_text("niceops_track_bad_first.csv",
            header + "s,deg,deg,ft,ft/s,ft/s,ft/s,deg\n" + row(0, "10o0") + row(1, "1000") + row(2, "1000") + row(3, "1000"));
    REQUIRE_THROWS_WITH(read_procedure_track(first), Catch::Matchers::ContainsSubstring("line 3 is not a row of numbers"));
    const auto first_time = write_text("niceops_track_bad_first_time.csv",
            header + "O,40,-75,1000,0,100,0,0\n" + row(1, "1000") + row(2, "1000") + row(3, "1000"));
    REQUIRE_THROWS_WITH(read_procedure_track(first_time), Catch::Matchers::ContainsSubstring("line 2 is not a row of numbers"));
    // An unquoted thousands separator shifts the columns after it.
    const auto comma = write_text("niceops_track_comma.csv", header + row(0, "1000") + row(1, "1,000") + row(2, "1000"));
    REQUIRE_THROWS_WITH(read_procedure_track(comma), Catch::Matchers::ContainsSubstring("state 2: 9 values under a header of 8 columns"));
    // Text above the first row of data is a header.
    const auto units = write_text("niceops_track_units.csv",
            header + "s,deg,deg,ft,ft/s,ft/s,ft/s,deg\n" + row(0, "1000") + row(1, "1000") + row(2, "1000"));
    CHECK(read_procedure_track(units).size() == 3);
    // An unread last column may be empty, and a line of white space is blank; a comma inside a number still shows.
    const std::string noted = "time,lat,lon,alt_ft,vE,vN,vUp,heading,note\n";
    const auto with_note = [&](int t, const char* alt) {
        auto r = row(t, alt);
        r.back() = ',';
        return r + "\n";
    };
    const auto empty = write_text("niceops_track_empty_last.csv",
            noted + with_note(0, "1000") + "  \t\n" + with_note(1, "1000") + with_note(2, "1000") + "  \n");
    CHECK(read_procedure_track(empty).size() == 3);
    const auto empty_comma = write_text("niceops_track_empty_comma.csv",
            noted + with_note(0, "1000") + with_note(1, "1,000") + with_note(2, "1000"));
    REQUIRE_THROWS_WITH(read_procedure_track(empty_comma), Catch::Matchers::ContainsSubstring("state 2: 9 values, not the first state's 8"));
    const auto narrow = write_text("niceops_track_narrow.csv", header + "0,40,-75,1000,0,100\n1,40,-75,1000,0,100\n2,40,-75,1000,0,100\n");
    REQUIRE_THROWS_WITH(read_procedure_track(narrow), Catch::Matchers::ContainsSubstring("state 1: 6 values, too few for the columns read"));
    for (const auto& f : {one, three, units, first, first_time, comma, empty, empty_comma, narrow})
        std::filesystem::remove(f);
}
