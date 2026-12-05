// Routes under constraints (src/route.hpp): the problem reader, the decoding of a candidate into a
// procedure that flies to the landing, the margins against the flight checks and the limits, the
// scores and the search.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <filesystem>
#include <limits>
#include <fstream>
#include <string>
#include <vector>

#include "flight_checks.hpp"
#include "procedure.hpp"
#include "route.hpp"
#include "util/constants.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

const char* problem_file = "tests/data/route_problem.json";

RotorcraftPerformance b407()
{
    return read_performance("databases/B407.json");
}

std::vector<ProcedureState> fly_design(const RouteProblem& p, const RouteDesign& d, std::size_t& final_segment)
{
    const auto proc = route_procedure(p, d);
    final_segment = proc.final_segment;
    const std::string path = "integrated/test_route_candidate.json";
    std::filesystem::create_directories("integrated");
    std::ofstream(path) << proc.json.dump(2);
    return fly(read_procedure(path));
}

std::string write_problem(const std::string& name, const std::string& text)
{
    std::filesystem::create_directories("integrated");
    const std::string path = "integrated/" + name;
    std::ofstream(path) << text;
    return path;
}

} // namespace

TEST_CASE("a route problem is read with its units and its files beside it", "[route]")
{
    const auto p = read_route_problem(problem_file);
    CHECK(p.start_speed == Catch::Approx(110.0 * knot));
    CHECK(p.corridor == Catch::Approx(1500.0));
    CHECK(p.approach_angle.high == Catch::Approx(9.0 * deg_to_rad));
    CHECK(p.observers == (std::filesystem::path("tests/data") / "route_points.csv").string());
    CHECK(p.metric.kind == RouteMetric::Kind::energy_mean);
    CHECK(route_dimension(p) == 4 * 1 + 7);

    const std::string base = R"({"start": {"lat": 40, "lon": -75, "alt_ft": 2000, "speed_kt": 100, "course_deg": 90},
        "landing": {"lat": 40, "lon": -74.9, "alt_ft": 0, "course_deg": 90}, "observers": "p.csv")";
    CHECK_THROWS(read_route_problem(write_problem("route_bad1.json", base + R"(, "metric": {"kind": "loudest"}})")));
    CHECK_THROWS(read_route_problem(write_problem("route_bad2.json", base + R"(, "metric": {"kind": "above"}})")));
    CHECK_THROWS(read_route_problem(write_problem("route_bad3.json",
            base + R"(, "metric": {"kind": "max"}, "ranges": {"speed": [60, 100]}})")));
    CHECK_THROWS(read_route_problem(write_problem("route_bad4.json",
            base + R"(, "metric": {"kind": "max"}, "limits": {"max_added_time_s": 60}})")));
    CHECK_THROWS(read_route_problem(write_problem("route_bad5.json", base + R"(, "metric": {"kind": "max"}, "colour": 1})")));
    CHECK_NOTHROW(read_route_problem(write_problem("route_ok.json", base + R"(, "metric": {"kind": "max"}})")));
}

TEST_CASE("a decoded route places its fixes in the corridor and its final on the final course", "[route]")
{
    const auto p = read_route_problem(problem_file);
    std::vector<double> x(route_dimension(p), 0.5);
    x[1] = 1.0; // the free fix at the corridor's right edge
    const auto d = decode_route(p, x);
    REQUIRE(d.fixes.size() == 1);
    // Flying east, right is south.
    CHECK(d.fixes[0].north < d.intercept.north - 0.99 * p.corridor);
    // Final fix on the final course (090), at the final length, and at the altitude the path angle sets.
    CHECK(d.final_fix.north == Catch::Approx(d.landing_north).margin(1e-6));
    CHECK(d.landing_east - d.final_fix.east == Catch::Approx(d.final_length));
    CHECK(d.final_fix.altitude
            == Catch::Approx(p.landing_altitude + p.hover_height + d.final_length * std::tan(d.approach_angle)));
    CHECK(d.intercept.altitude >= d.final_fix.altitude);
}

TEST_CASE("a route flies to a hover over the landing site, down its path angle", "[route]")
{
    const auto p = read_route_problem(problem_file);
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    const LocalFrame frame(p.landing);
    const Vec3 end = frame.to_local(states.back().position);
    CHECK(std::hypot(end.x, end.y) < 30.0);
    CHECK(states.back().altitude == Catch::Approx(p.landing_altitude + p.hover_height).margin(5.0));
    // The guided final converges on the path angle: re-aimed at the braking point as it goes, from the
    // flight path angle it arrives at the final approach fix with, it holds it over its second half.
    std::vector<double> angles;
    for (const auto& s : states)
    {
        const double horizontal = std::hypot(s.east, s.north);
        if (s.segment == final_segment + 1 && horizontal > 20.0)
            angles.push_back(std::atan2(-s.up, horizontal));
    }
    REQUIRE(angles.size() > 20);
    for (std::size_t i = angles.size() / 2; i < angles.size(); i++)
        CHECK(angles[i] == Catch::Approx(d.approach_angle).margin(0.6 * deg_to_rad));
    const auto margins = flown_margins(p, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN());
    CHECK(feasible(margins));
}

TEST_CASE("the route's margins carry the flight checks' refusals", "[route]")
{
    auto p = read_route_problem(problem_file);
    // A steady glide below 28 degrees stays out of the vortex ring state in calm air; a tailwind takes the
    // airspeed's horizontal part away and puts the final in it.
    p.approach_speed = {18.0, 18.0};
    p.approach_angle = {0.4, 0.4};
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    const auto margin = [&](const std::vector<RouteMargin>& ms, const std::string& name) {
        for (const auto& m : ms)
            if (m.name == name)
                return m.value;
        return std::numeric_limits<double>::quiet_NaN();
    };
    const auto calm = prescreen(p, d, b407());
    CHECK(margin(calm, "vortex ring state, final approach (steady, calm air)") > 0.0);
    CHECK(margin(calm, "vortex ring state, final approach (steady, tailwind)") > 0.0); // 10 kt is not enough
    p.check_tailwind = "20kt";
    const auto pre = prescreen(p, d, b407());
    CHECK(margin(pre, "vortex ring state, final approach (steady, tailwind)") < 0.0);
    CHECK_FALSE(feasible(pre));
    // A flown leg checked as the flight check checks it: the same refusal, and the margin's sign.
    const auto v = b407();
    const double vh = std::sqrt(v.mass * standard_gravity / (2.0 * v.density * pi * v.radius * v.radius));
    std::vector<ProcedureState> states;
    for (int k = 0; k < 40; k++)
    {
        ProcedureState s;
        s.t = 0.2 * k;
        s.position = p.landing;
        s.east = 0.3 * vh;
        s.up = -0.9 * vh;
        s.altitude = 500.0 - k;
        states.push_back(s);
    }
    p.areas.clear();
    const auto flown = flown_margins(p, states, 1000, v, std::numeric_limits<double>::quiet_NaN());
    const auto r = check_flight(states, v, CheckWind {"calm air", 0.0, 0.0});
    REQUIRE_FALSE(refusals(r).empty());
    CHECK(flown.front().name == "vortex ring state in calm air");
    CHECK(flown.front().value <= 0.0);
}

TEST_CASE("an area the route must not overfly is a negative margin when overflown", "[route]")
{
    auto p = read_route_problem(problem_file);
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    // A box about the landing site: the final crosses it.
    RouteArea box;
    box.name = "the box";
    box.no_overflight = true;
    for (const auto& [e, n] : std::vector<std::pair<double, double>> {{-800, -300}, {-800, 300}, {-200, 300}, {-200, -300}})
        box.ring.push_back(LocalFrame(p.landing).to_geodetic(Vec3(e, n, 0.0)));
    p.areas = {box};
    const auto margins = flown_margins(p, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN());
    bool found = false;
    for (const auto& m : margins)
        if (m.name == "clear of the box")
        {
            found = true;
            CHECK(m.value == Catch::Approx(-300.0).margin(5.0)); // the deepest point, on the box's center line
        }
    CHECK(found);
    CHECK_FALSE(feasible(margins));
}

TEST_CASE("an allowed fix set replaces each free fix by the nearest", "[route]")
{
    auto p = read_route_problem(problem_file);
    p.fixes = 2;
    const Geodetic a = LocalFrame(p.start).to_geodetic(Vec3(3000.0, 800.0, 0.0));
    p.allowed = {{"ALPHA", a}};
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    // Both free fixes take ALPHA, and it is flown once.
    REQUIRE(d.fixes.size() == 1);
    CHECK(d.fixes[0].name == "ALPHA");
    CHECK(d.fixes[0].east == Catch::Approx(3000.0).margin(1e-6));
    CHECK(d.fixes[0].north == Catch::Approx(800.0).margin(1e-6));
}

TEST_CASE("route scores are the weighted metrics", "[route]")
{
    std::vector<RoutePoint> points(3);
    points[0].weight = 1.0;
    points[1].weight = 3.0;
    points[2].weight = 0.0;
    const std::vector<double> levels = {60.0, 70.0, 90.0};
    RouteMetric m;
    m.kind = RouteMetric::Kind::above;
    m.threshold = 65.0;
    const auto s = score_route(m, levels, points);
    CHECK(s.energy_mean == Catch::Approx(10.0 * std::log10((1e6 + 3e7) / 4.0)));
    CHECK(s.energy_sum == Catch::Approx(10.0 * std::log10(1e6 + 3e7)));
    CHECK(s.max == 70.0); // a weightless point is not the loudest
    CHECK(s.above == 3.0);
    CHECK(s.objective == Catch::Approx(1.0 / (1.0 + std::exp(5.0)) + 3.0 / (1.0 + std::exp(-5.0))));
    m.kind = RouteMetric::Kind::max;
    const auto top = score_route(m, levels, points);
    CHECK(top.objective >= 70.0);
    CHECK(top.objective < 70.01);
}

TEST_CASE("the search's CMA-ES finds a quadratic's minimum in the cube", "[route]")
{
    const std::vector<double> target = {0.2, 0.7, 0.4, 0.9, 0.55};
    RouteCmaes es(5, std::vector<double>(5, 0.5), 0.3, 12, 7);
    double best = 1e300;
    for (int g = 0; g < 200; g++)
    {
        const auto asked = es.ask();
        std::vector<double> keys;
        for (const auto& raw : asked)
        {
            double moved = 0.0;
            const auto x = clip(raw, moved);
            double f = 1e3 * moved;
            for (std::size_t i = 0; i < x.size(); i++)
                f += (i + 1.0) * (x[i] - target[i]) * (x[i] - target[i]);
            keys.push_back(f);
            best = std::min(best, f);
        }
        es.tell(asked, keys);
    }
    CHECK(best < 1e-8);
    for (std::size_t i = 0; i < target.size(); i++)
        CHECK(es.mean()[i] == Catch::Approx(target[i]).margin(1e-3));
}

TEST_CASE("route distance is zero between a track and itself", "[route]")
{
    const auto p = read_route_problem(problem_file);
    std::size_t final_segment = 0;
    const auto a = fly_design(p, decode_route(p, std::vector<double>(route_dimension(p), 0.5)), final_segment);
    std::vector<double> x(route_dimension(p), 0.5);
    x[1] = 1.0;
    const auto b = fly_design(p, decode_route(p, x), final_segment);
    CHECK(route_distance(a, a) == Catch::Approx(0.0).margin(1e-6));
    CHECK(route_distance(a, b) > 200.0);
}
