// Routes under constraints (src/route.hpp): the problem reader, the decoding of a candidate into a
// procedure that flies to the landing, the margins against the flight checks and the limits, the
// scores and the search.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <fstream>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "flight_checks.hpp"
#include "procedure.hpp"
#include "route.hpp"
#include "route_search.hpp"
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

TEST_CASE("a route's peak power is reported against the takeoff power, not limited", "[route]")
{
    // From 800 ft up to 2,500 ft and more at 100 kt: a climb the 206L3's engine does not have.
    auto p = read_route_problem(problem_file);
    p.start_altitude = 800.0 * ft2m;
    p.altitude = {2500.0 * ft2m, 3000.0 * ft2m};
    p.speed = {50.0, 55.0};
    const auto v = read_performance("databases/Be206L3.json");
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    const auto most = route_peak_power(p, states, v);
    // The checks' own number, in the wind it names.
    double highest = 0.0, hover = 0.0;
    std::string where;
    for (const auto& wind : check_winds(states, p.check_winds, p.check_tailwind))
    {
        const auto checked = check_flight(states, v, wind);
        hover = checked.hover_power;
        for (const auto& s : checked.samples)
            if (s.engine_power > highest)
            {
                highest = s.engine_power;
                where = wind.label;
            }
    }
    CHECK(most.of_takeoff == Catch::Approx(highest / v.takeoff_power));
    CHECK(most.of_hover == Catch::Approx(highest / hover));
    CHECK(most.wind == where);
    CHECK(most.of_takeoff > 1.0);
    // Reported only: no margin holds it.
    for (const auto& m : flown_margins(p, states, final_segment, v, std::numeric_limits<double>::quiet_NaN()))
        CHECK(m.name.find("power") == std::string::npos);
    // A vehicle file with no rating: not a number, rather than a pass.
    auto unrated = v;
    unrated.takeoff_power = std::numeric_limits<double>::quiet_NaN();
    CHECK(std::isnan(route_peak_power(p, states, unrated).of_takeoff));
}

TEST_CASE("the overspeed check names the vehicle keys it lacks", "[route][flight_checks]")
{
    auto v = b407();
    CHECK(missing_overspeed_keys(v).empty());
    v.rotor_inertia = std::numeric_limits<double>::quiet_NaN();
    CHECK(missing_overspeed_keys(v) == std::vector<std::string> {"Main Rotor.inertia"});
    v.drag_area = std::numeric_limits<double>::quiet_NaN();
    CHECK(missing_overspeed_keys(v) == std::vector<std::string> {"Vehicle.drag", "Main Rotor.inertia"});
}

TEST_CASE("the end of a coordinate's range is the planner's or the route's own", "[route]")
{
    auto p = read_route_problem(problem_file);
    const std::size_t k = 4 * p.fixes, intercept_altitude = k + 1, deceleration = k + 6;
    std::vector<double> x(route_dimension(p), 0.5);
    // A low final approach fix leaves the altitudes their own floor; a high one is the floor.
    p.altitude.low = 700.0;
    x[k + 4] = x[k + 5] = 0.0;
    REQUIRE(decode_route(p, x).final_fix.altitude < p.altitude.low);
    CHECK(route_range_holder(p, x, intercept_altitude, false).empty());
    p.altitude.low = 100.0;
    REQUIRE(decode_route(p, x).final_fix.altitude > p.altitude.low);
    CHECK(route_range_holder(p, x, intercept_altitude, false) == "the final approach fix's altitude");
    CHECK(route_range_holder(p, x, intercept_altitude, true).empty());
    // A free fix's floor is the planner's, but for monotone, which also caps what follows.
    CHECK(route_range_holder(p, x, 2, false).empty());
    p.monotone = true;
    CHECK(route_range_holder(p, x, 2, false) == "the final approach fix's altitude");
    CHECK(route_range_holder(p, x, intercept_altitude, true) == "limits.monotone: the altitude flown before it");
    CHECK(route_range_holder(p, x, k + 2, true) == "limits.monotone: the speed flown before it");
    // The gentlest deceleration that stops within the final.
    x[k + 3] = 1.0;
    p.deceleration = {0.1, 2.0};
    CHECK(route_range_holder(p, x, deceleration, false) == "the deceleration that stops within the final approach");
    CHECK(route_range_holder(p, x, deceleration, true).empty());
    // Every named range is one the relaxations can widen.
    for (const auto& c : route_coordinates(p))
        CHECK((route_planner_range(c.range) != nullptr) == (!c.range.empty() && c.range != "corridor"));
}

TEST_CASE("the rank key of a weight above a threshold does not depend on the weights' scale", "[route]")
{
    RouteMetric metric;
    metric.kind = RouteMetric::Kind::above;
    metric.threshold = 65.0;
    const std::vector<double> levels {60.0, 66.0, 70.0};
    std::vector<RoutePoint> few {{"a", 0.0, 0.0, 10.0}, {"b", 0.0, 0.0, 20.0}, {"c", 0.0, 0.0, 30.0}}, many = few;
    for (auto& q : many)
        q.weight *= 1e6;
    const double a = route_key(metric, score_route(metric, levels, few).objective, few);
    const double b = route_key(metric, score_route(metric, levels, many).objective, many);
    CHECK(a == Catch::Approx(b).epsilon(1e-12));
    // A feasible route's key is under every infeasible one's, though 50 million people hear it.
    CHECK(score_route(metric, levels, many).objective > route_infeasible_key);
    CHECK(b < 100.0);
    metric.kind = RouteMetric::Kind::energy_mean;
    CHECK(route_key(metric, 71.5, many) == 71.5);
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

TEST_CASE("the nearest allowed fix is the nearest to the free fix, whatever order they are given in", "[route]")
{
    auto p = read_route_problem(problem_file);
    const LocalFrame frame(p.start);
    const std::vector<double> x(route_dimension(p), 0.5);
    const auto free = decode_route(p, x).fixes.at(0);
    // The first is 1000 m off; the second 900 m off the other way, and so 1900 m from the first; the third
    // 950 m off, but only 50 m from the first.
    const auto off = [&](const char* name, double north) {
        return std::make_pair(std::string(name), frame.to_geodetic(Vec3(free.east, free.north + north, 0.0)));
    };
    p.allowed = {off("FIRST", 1000.0), off("NEAREST", -900.0), off("BESIDE", 950.0)};
    std::sort(p.allowed.begin(), p.allowed.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    do
    {
        const auto d = decode_route(p, x);
        REQUIRE(d.fixes.size() == 1);
        INFO(p.allowed[0].first << ", " << p.allowed[1].first << ", " << p.allowed[2].first);
        CHECK(d.fixes[0].name == "NEAREST");
        CHECK(d.fixes[0].north == Catch::Approx(free.north - 900.0).margin(1e-3));
    } while (std::next_permutation(p.allowed.begin(), p.allowed.end(),
            [](const auto& a, const auto& b) { return a.first < b.first; }));
}

TEST_CASE("the route's points refuse a cell that is not wholly a number", "[route]")
{
    const auto read = [](const std::string& rows) {
        return read_route_points(write_problem("route_points_cells.csv", "name,lat,lon,weight\n" + rows));
    };
    const auto good = read("a, 40.5 ,\t-72.25,1.2e3\r\n");
    REQUIRE(good.size() == 1);
    CHECK(good[0].latitude == 40.5);
    CHECK(good[0].longitude == -72.25);
    CHECK(good[0].weight == 1200.0);
    const auto refused = [&](const std::string& row, const std::string& column, const std::string& cell) {
        INFO(row);
        using Catch::Matchers::ContainsSubstring;
        CHECK_THROWS_WITH(read("a,40.5,-72.25,1\n" + row + "\n"), ContainsSubstring("route_points_cells.csv")
                        && ContainsSubstring("row 3") && ContainsSubstring(column) && ContainsSubstring("\"" + cell + "\""));
    };
    refused("b,40.5,72.25W,1", "lon", "72.25W");
    refused("b,40.5N,-72.25,1", "lat", "40.5N");
    refused("b,40.5,-72.25,1 200", "weight", "1 200");
    refused("b,40 30,-72.25,1", "lat", "40 30");
    refused("b,40.5,,1", "lon", "");
    refused("b,nan,-72.25,1", "lat", "nan");
    refused("b,40.5,-72.25,inf", "weight", "inf");
    // A comma inside the last number is a cell past the header; empty cells past it hold nothing.
    CHECK_THROWS_WITH(read("a,40.5,-72.25,1\nb,40.5,-72.25,1,200\n"),
            Catch::Matchers::ContainsSubstring("row 3: more cells than the header's 4 columns"));
    CHECK(read("a,40.5,-72.25,12,\nb,40.5,-72.25,3,,\n").size() == 2);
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

namespace {

// Drives an optimizer on f over the cube, its key the value plus a penalty on any distance clipped;
// where `feasible` refuses a point its key is the infeasible tier's, by the margin it misses by.
template <class F, class G>
double drive(RouteOptimizer& opt, std::size_t budget, F f, G margin)
{
    double best = 1e300;
    std::size_t used = 0;
    while (used < budget)
    {
        const auto asked = opt.ask();
        std::vector<RouteOutcome> outcomes;
        for (const auto& raw : asked)
        {
            double moved = 0.0;
            const auto x = clip(raw, moved);
            RouteOutcome o;
            o.margin = margin(x);
            o.feasible = o.margin > 0.0;
            o.objective = f(x);
            o.key = o.feasible ? o.objective + 1e2 * moved : 1e6 - 1e3 * o.margin + 1e3 * moved;
            if (o.feasible)
                best = std::min(best, o.objective);
            outcomes.push_back(o);
        }
        used += asked.size();
        opt.tell(asked, outcomes);
        if (opt.converged())
            break;
    }
    return best;
}

RouteProblem search_problem(RouteSearch::Method method, std::size_t fixes)
{
    RouteProblem p;
    p.fixes = fixes;
    p.search.method = method;
    p.search.seed = 3;
    return p;
}

} // namespace

TEST_CASE("each route optimizer finds a quadratic's minimum in the cube", "[route]")
{
    // n = 11, as a route with one free fix; the minimum on a face of the cube for one coordinate.
    const std::vector<double> target = {0.2, 0.7, 0.4, 0.9, 0.55, 0.3, 0.6, 0.1, 0.8, 0.45, 1.0};
    const auto f = [&](const std::vector<double>& x) {
        double v = 0.0;
        for (std::size_t i = 0; i < x.size(); i++)
            v += (1.0 + 0.3 * i) * (x[i] - target[i]) * (x[i] - target[i]);
        return v;
    };
    const auto always = [](const std::vector<double>&) { return 1.0; };
    struct Case
    {
        RouteSearch::Method method;
        std::size_t budget;
        double tolerance;
    };
    for (const Case c : {Case {RouteSearch::Method::cmaes, 3000, 1e-4}, Case {RouteSearch::Method::de, 6000, 1e-4},
                 Case {RouteSearch::Method::mads, 3000, 1e-4}, Case {RouteSearch::Method::cmaes_mads, 3000, 1e-4}, Case {RouteSearch::Method::bo, 150, 2e-2},
                 Case {RouteSearch::Method::random, 1000, 1.5}})
    {
        RouteProblem p = search_problem(c.method, 1);
        p.search.generations = 1000;
        auto opt = make_route_optimizer(p, target.size(), 0);
        const double best = drive(*opt, c.budget, f, always);
        INFO("method " << static_cast<int>(c.method) << ": best " << best);
        CHECK(best < c.tolerance);
    }
}

TEST_CASE("the route optimizers keep to the feasible side of a constraint", "[route]")
{
    // The unconstrained minimum at the center; feasible where x0 + x1 >= 1.3, so the constrained one is
    // on the plane, at x0 = x1 = 0.65, f = 2 (0.15)^2 = 0.045.
    const auto f = [](const std::vector<double>& x) {
        double v = 0.0;
        for (const double xi : x)
            v += (xi - 0.5) * (xi - 0.5);
        return v;
    };
    const auto margin = [](const std::vector<double>& x) { return x[0] + x[1] - 1.3; };
    for (const auto m : {RouteSearch::Method::cmaes, RouteSearch::Method::de, RouteSearch::Method::mads,
                 RouteSearch::Method::bo, RouteSearch::Method::cmaes_mads})
    {
        RouteProblem p = search_problem(m, 0);
        p.search.generations = 1000;
        auto opt = make_route_optimizer(p, 4, 0);
        const double best = drive(*opt, m == RouteSearch::Method::bo ? 80 : 3000, f, margin);
        INFO("method " << static_cast<int>(m) << ": best " << best);
        CHECK(best >= 0.045 - 1e-12);
        CHECK(best < 0.045 + 5e-3);
    }
}

TEST_CASE("the Bayesian optimizer's process interpolates what it was fitted to", "[route]")
{
    std::vector<std::vector<double>> x;
    std::vector<double> y;
    for (int i = 0; i < 30; i++)
    {
        const double a = (i % 6) / 5.0, b = (i / 6) / 4.0;
        x.push_back({a, b});
        y.push_back(std::sin(3.0 * a) + b * b);
    }
    RouteGp gp;
    gp.fit(x, y, 30, 1);
    double worst = 0.0;
    for (std::size_t i = 0; i < x.size(); i++)
    {
        double m, s;
        gp.predict(x[i], m, s);
        worst = std::max(worst, std::fabs(m - y[i]));
    }
    CHECK(worst < 1e-2);
    // Far from the data the uncertainty grows, and between points the mean is close.
    double m_near, s_near, m_far, s_far;
    gp.predict({0.5, 0.375}, m_near, s_near);
    gp.predict({0.5, 3.0}, m_far, s_far);
    CHECK(std::fabs(m_near - (std::sin(1.5) + 0.375 * 0.375)) < 0.05);
    CHECK(s_far > 10.0 * s_near);
}

TEST_CASE("a route problem names its search method and its budget", "[route]")
{
    const std::string base = R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2000, "speed_kt": 100, "course_deg": 90},
        "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90}, "observers": "../tests/data/route_points.csv",
        "metric": {"kind": "energy_mean", "level": "sel"},)";
    const auto p = read_route_problem(write_problem("route_method.json",
            base + R"("search": {"method": "mads", "evaluations": 500}})"));
    CHECK(p.search.method == RouteSearch::Method::mads);
    CHECK(p.search.evaluations == 500);
    CHECK(read_route_problem(write_problem("route_method_default.json", base + R"("search": {}})")).search.method
            == RouteSearch::Method::mads);
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_method_bad.json", base + R"("search": {"method": "astar"}})")),
            Catch::Matchers::ContainsSubstring("method must be one of"));
    // Seeds: one by default, up to 16.
    CHECK(read_route_problem(write_problem("route_seeds_default.json", base + R"("search": {}})")).search.seeds == 1);
    CHECK(read_route_problem(write_problem("route_seeds.json", base + R"("search": {"seeds": 3}})")).search.seeds == 3);
    CHECK_THROWS(read_route_problem(write_problem("route_seeds_bad.json", base + R"("search": {"seeds": 17}})")));
    CHECK_THROWS(read_route_problem(write_problem("route_seeds_zero.json", base + R"("search": {"seeds": 0}})")));
}

TEST_CASE("the flight time's lower bound is below the time flown, and refuses only what cannot meet a limit", "[route]")
{
    auto p = read_route_problem(problem_file);
    for (const double u : {0.1, 0.3, 0.5, 0.7})
    {
        const auto d = decode_route(p, std::vector<double>(route_dimension(p), u));
        std::size_t final_segment = 0;
        const auto states = fly_design(p, d, final_segment);
        const double bound = route_time_bound(p, d);
        INFO("u " << u << ": bound " << bound << " s, flown " << states.back().t << " s");
        CHECK(bound <= states.back().t);
        CHECK(bound > 0.5 * states.back().t); // and not a vacuous one
    }
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    const double bound = route_time_bound(p, d);
    const auto margin = [&](const std::vector<RouteMargin>& ms) {
        for (const auto& m : ms)
            if (m.name == "flight time (lower bound)")
                return m.value;
        return std::numeric_limits<double>::quiet_NaN();
    };
    p.max_time = bound + 1.0;
    CHECK(margin(prescreen(p, d, b407())) == Catch::Approx(1.0));
    p.max_time = bound - 1.0;
    CHECK_FALSE(feasible(prescreen(p, d, b407())));
}

TEST_CASE("the speed-change margins refuse most routes that miss a fix's speed, and none that fly", "[route]")
{
    const auto vehicle = b407();
    // A straight final, one whose fast starts circle a first fix inside their turn (which fly() accepts, the
    // speed made on the way round), and a curved final; then legs begun still turning, the leg before being short
    // for its turn: a start away from the landing, at 20 and at 15 degrees of bank, and four fixes.
    auto curved = read_route_problem(problem_file);
    curved.final_turn = 1;
    curved.late_descent = true;
    auto turned_back = read_route_problem(problem_file);
    turned_back.start_course = 270.0 * deg_to_rad;
    turned_back.start_speed = 140.0 * knot;
    turned_back.speed = {50.0 * knot, 140.0 * knot};
    auto less_bank = turned_back;
    less_bank.bank = 15.0 * deg_to_rad;
    auto four_fixes = read_route_problem("tests/data/route_problem_long_arrival.json");
    four_fixes.fixes = 4;
    struct Sampled
    {
        const char* name;
        RouteProblem problem;
        int draws;
        double least_screened; // the least share of the misses the prescreen is to refuse
    };
    for (const auto& [name, p, draws, least_screened] : {Sampled {"straight", read_route_problem(problem_file), 600, 0.4},
                 Sampled {"unflyable middle", read_route_problem("tests/data/route_problem_unflyable_middle.json"), 600, 0.5},
                 Sampled {"curved", curved, 600, 0.5}, Sampled {"turned back", turned_back, 1500, 0.1},
                 Sampled {"turned back, 15 degrees", less_bank, 1500, 0.0}, Sampled {"four fixes", four_fixes, 1500, 0.3}})
    {
        std::mt19937 rng(11);
        std::size_t flew = 0, missed = 0, screened = 0;
        for (int k = 0; k < draws; k++)
        {
            std::vector<double> x(route_dimension(p));
            for (auto& u : x)
                u = static_cast<double>(rng()) / 4294967295.0;
            const auto d = decode_route(p, x);
            double least = 1.0;
            bool others = true;
            for (const auto& m : prescreen(p, d, vehicle))
            {
                if (m.name.find("speed change") != std::string::npos)
                    least = std::min(least, m.value);
                else
                    others = others && feasible({m});
            }
            if (!others)
                continue;
            try
            {
                fly(read_procedure(route_procedure(p, d).json, "sampled"));
                flew++;
                INFO(name << ", candidate " << k);
                CHECK(least >= 0.0);
            }
            catch (const SpeedMissed& e)
            {
                missed++;
                screened += least < 0.0;
                CHECK(e.margin < 0.0);
            }
            catch (const InputError&)
            {
            }
        }
        INFO(name << ": " << flew << " flew, " << missed << " missed a speed, " << screened << " of them screened");
        CHECK(flew > 50);
        CHECK(missed > 20);
        CHECK(static_cast<double>(screened) >= least_screened * static_cast<double>(missed));
    }
    // Slower asked for at the first fix, on the same leg: the miss grows.
    const auto p = read_route_problem(problem_file);
    auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    const auto first = [&](double knots) {
        d.fixes[0].speed = knots * knot;
        for (const auto& m : prescreen(p, d, vehicle))
            if (m.name == "leg 1 speed change")
                return m.value;
        return std::numeric_limits<double>::quiet_NaN();
    };
    CHECK(first(110.0) == 1.0);
    CHECK(first(100.0) < 1.0);
    CHECK(first(30.0) < first(60.0));
}

TEST_CASE("an area's ceiling is a margin below it while over the area", "[route]")
{
    auto p = read_route_problem(problem_file);
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    double highest = -1e300;
    for (const auto& st : states)
        highest = std::max(highest, st.altitude);
    RouteArea shelf;
    shelf.name = "the shelf";
    shelf.max_altitude = highest - 50.0; // the route goes 50 m above it somewhere: everywhere is over the shelf
    for (const auto& [e, n] : std::vector<std::pair<double, double>> {{-1e5, -1e5}, {-1e5, 1e5}, {1e5, 1e5}, {1e5, -1e5}})
        shelf.ring.push_back(LocalFrame(p.landing).to_geodetic(Vec3(e, n, 0.0)));
    p.areas = {shelf};
    const auto margins = flown_margins(p, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN());
    bool found = false;
    for (const auto& m : margins)
        if (m.name == "ceiling over the shelf")
        {
            found = true;
            CHECK(m.value == Catch::Approx(-50.0).margin(1e-9));
        }
    CHECK(found);
}

TEST_CASE("a protected place's margin is its limit over the baseline's level", "[route]")
{
    nlohmann::json doc = nlohmann::json::parse(std::ifstream(problem_file));
    doc["limits"]["protect"] = {{{"name", "school"}, {"lat", 40.0}, {"lon", -75.02}, {"max_increase_db", 1.0}},
            {{"name", "park"}, {"lat", 40.01}, {"lon", -75.02}, {"max_increase_db", -2.0}, {"ignore_below_db", 50.0}}};
    // A change from the baseline needs one.
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_protect_alone.json", doc.dump())),
            Catch::Matchers::ContainsSubstring("limits.protect is a change from the baseline"));
    doc["baseline"] = "baseline.json";
    doc["places"] = {{{"name", "library"}, {"lat", 40.02}, {"lon", -75.02}}};
    const auto p = read_route_problem(write_problem("route_protect.json", doc.dump()));
    REQUIRE(p.protect.size() == 2);
    const auto pts = place_points(p);
    REQUIRE(pts.size() == 3); // the protected, then the reported
    CHECK(pts[0].name == "school");
    CHECK(pts[1].latitude == 40.01);
    CHECK(pts[0].weight == 0.0); // counted in no metric
    // The school: 60 + 1 dB allowed. The park must be 2 dB quieter, unless under 50 dB.
    auto m = protected_margins(p, {{60.5, 58.5, 90.0}}, {{60.0, 60.0, 60.0}});
    REQUIRE(m.size() == 2); // the reported place has no limit
    CHECK(m[0].value == Catch::Approx(0.5));
    CHECK(m[1].value == Catch::Approx(-0.5));
    CHECK_FALSE(feasible(m));
    m = protected_margins(p, {{61.0, 49.5, 0.0}}, {{60.0, 48.0, 0.0}});
    CHECK(m[1].value == Catch::Approx(0.5));
    CHECK(feasible(m));
    // Over several days the limit is each one's: the second is 1.5 dB over it, though the first is 5 under.
    m = protected_margins(p, {{56.0, 0.0, 0.0}, {62.5, 0.0, 0.0}}, {{60.0, 60.0, 0.0}, {60.0, 60.0, 0.0}});
    CHECK(m[0].value == Catch::Approx(-1.5));
    // An inaudible change is no change (0 dB unless ignore_below says otherwise), and a place no state
    // reaches is within any limit.
    const double none = -std::numeric_limits<double>::infinity();
    CHECK(feasible(protected_margins(p, {{-20.0, 0.0, 0.0}}, {{-54.9, 0.0, 0.0}})));
    CHECK(feasible(protected_margins(p, {{none, none, none}}, {{none, none, none}})));
    CHECK_FALSE(feasible(protected_margins(p, {{40.0, 0.0, 0.0}}, {{none, 0.0, 0.0}})));
    // Weight 0 leaves every metric as it was, the loudest point too.
    std::vector<RoutePoint> scored {{"a", 40.0, -75.0, 3.0}, {"b", 40.1, -75.0, 1.0}};
    for (const auto kind : {RouteMetric::Kind::energy_mean, RouteMetric::Kind::max, RouteMetric::Kind::above})
    {
        RouteMetric metric;
        metric.kind = kind;
        metric.threshold = 55.0;
        const auto alone = score_route(metric, {60.0, 50.0}, scored);
        auto with = scored;
        with.push_back(pts[0]);
        const auto both = score_route(metric, {60.0, 50.0, 90.0}, with);
        CHECK(both.objective == alone.objective);
        CHECK(both.max == alone.max);
    }
    doc["limits"]["protect"][0]["name"] = "a, b";
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_protect_name.json", doc.dump())),
            Catch::Matchers::ContainsSubstring("must not hold a comma"));
    doc["limits"]["protect"][0]["name"] = "library"; // the reported place's
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_protect_twice.json", doc.dump())),
            Catch::Matchers::ContainsSubstring("two places are named \"library\""));
    doc["places"][0]["max_increase_db"] = 1.0;
    CHECK_THROWS(read_route_problem(write_problem("route_place_limited.json", doc.dump())));
}

TEST_CASE("a route too loud at a protected place ranks between the feasible and the rest", "[route]")
{
    // However loud, before any that breaks a flight limit (violation 0 is the least of those), and after
    // every feasible route; the louder the later.
    double last = 1.0e5;
    for (const double violation : {0.0, 1e-6, 0.5, 3.0, 50.0, 1e4})
    {
        const double key = route_too_loud_key(violation);
        CHECK(key > last);
        CHECK(key < route_infeasible_key);
        last = key;
    }
}

TEST_CASE("a protected place binds by its whole name, within 5 % of the margin's scale", "[route]")
{
    const std::vector<RouteMargin> margins = {{"flown path angle", 0.01, 1.0}, {"noise at school annex", 0.14, 3.0},
            {"noise at school", 0.16, 3.0}, {"noise at park", -1.0, 3.0}};
    CHECK(route_place_binds(margins, "school annex"));
    CHECK_FALSE(route_place_binds(margins, "school")); // part of the annex's name
    CHECK(route_place_binds(margins, "park"));
    CHECK_FALSE(route_place_binds(margins, "library"));
}

TEST_CASE("clusters of points keep the points' weight, at their weighted centers", "[route]")
{
    std::vector<RoutePoint> pts;
    double total = 0.0;
    // Two tight groups 5 km apart, weighted unevenly, and a lone point.
    for (int i = 0; i < 20; i++)
    {
        const double w = 1.0 + i % 3;
        pts.push_back({"a" + std::to_string(i), 40.0 + 1e-4 * (i % 5), -75.0 + 1e-4 * (i / 5), w});
        pts.push_back({"b" + std::to_string(i), 40.045 + 1e-4 * (i % 5), -75.0 + 1e-4 * (i / 5), 2.0 * w});
        total += 3.0 * w;
    }
    pts.push_back({"c", 40.0, -74.94, 5.0});
    total += 5.0;
    const auto clusters = cluster_route_points(pts, 3, 1);
    REQUIRE(clusters.size() == 3);
    double sum = 0.0;
    for (const auto& c : clusters)
        sum += c.weight;
    CHECK(sum == Catch::Approx(total).epsilon(1e-12));
    bool lone = false;
    for (const auto& c : clusters)
        if (c.weight == Catch::Approx(5.0))
        {
            lone = true;
            CHECK(c.latitude == Catch::Approx(40.0).margin(1e-9));
            CHECK(c.longitude == Catch::Approx(-74.94).margin(1e-9));
        }
    CHECK(lone);
    // As many clusters as points, or more, is the points themselves.
    CHECK(cluster_route_points(pts, pts.size(), 1).size() == pts.size());
}

TEST_CASE("a route re-expressed for widened ranges is the same route", "[route]")
{
    const auto p = read_route_problem(problem_file);
    auto q = p;
    q.approach_speed.high += 5.0;
    q.altitude.high += 200.0;
    q.corridor *= 1.1;
    q.final_length.low -= 100.0;
    std::vector<double> x(route_dimension(p));
    for (std::size_t i = 0; i < x.size(); i++)
        x[i] = 0.1 + 0.8 * static_cast<double>(i) / static_cast<double>(x.size());
    x[4 * p.fixes + 3] = 1.0; // the approach speed at its old top
    const auto y = route_reencode(p, q, x);
    const auto a = decode_route(p, x), b = decode_route(q, y);
    CHECK(b.approach_speed == Catch::Approx(a.approach_speed).epsilon(1e-12));
    CHECK(y[4 * p.fixes + 3] < 1.0);
    CHECK(b.final_length == Catch::Approx(a.final_length).epsilon(1e-12));
    CHECK(b.intercept.altitude == Catch::Approx(a.intercept.altitude).epsilon(1e-12));
    CHECK(b.fixes[0].east == Catch::Approx(a.fixes[0].east).epsilon(1e-9));
    CHECK(b.fixes[0].north == Catch::Approx(a.fixes[0].north).epsilon(1e-9));
    CHECK(b.fixes[0].altitude == Catch::Approx(a.fixes[0].altitude).epsilon(1e-12));
    const auto coords = route_coordinates(p);
    REQUIRE(coords.size() == x.size());
    CHECK(coords[4 * p.fixes + 3].name == "approach speed");
    CHECK(coords[4 * p.fixes + 3].range == "approach_speed");
}

TEST_CASE("a route problem reads its weather days and its search's stages", "[route]")
{
    const std::string base = R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2000, "speed_kt": 100, "course_deg": 90},
        "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90}, "observers": "../tests/data/route_points.csv",
        "metric": {"kind": "energy_mean", "level": "sel"}, "baseline": "../tests/data/route_problem.json",)";
    const auto p = read_route_problem(write_problem("route_weather.json", base + R"(
        "weather": {"robust": "worst", "days": [{"name": "calm", "weight": 0.2, "niceops": ["--humidity", "70"]},
                                                {"name": "sea breeze", "weight": 0.8, "niceops": ["--wind", "8kt,200"]}]},
        "search": {"workers": 3, "cluster_points": 150, "polish": 50, "sensitivity": 0, "pareto_added_time_s": [30, 60]},
        "limits": {"areas": [{"name": "shelf", "polygon": [[40, -75], [40.1, -75], [40.1, -74.9]], "max_alt_ft": 3000}]}})"));
    REQUIRE(p.weather.size() == 2);
    CHECK(p.worst_day);
    CHECK(p.weather[1].name == "sea breeze");
    CHECK(p.weather[1].weight == 0.8);
    CHECK(p.weather[1].args == std::vector<std::string> {"--wind", "8kt,200"});
    CHECK(p.search.workers == 3);
    CHECK(p.search.cluster_points == 150);
    CHECK(p.search.polish == 50);
    CHECK(p.search.sensitivity == 0);
    CHECK(p.search.pareto_added_time == std::vector<double> {30.0, 60.0});
    REQUIRE(p.areas.size() == 1);
    CHECK(p.areas[0].max_altitude == Catch::Approx(3000.0 * ft2m));
    CHECK(std::isnan(p.areas[0].min_altitude));
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_weather_bad.json", base + R"(
        "weather": {"robust": "median", "days": [{"name": "calm"}]}})")),
            Catch::Matchers::ContainsSubstring("robust must be mean"));
    CHECK_THROWS_WITH(read_route_problem(write_problem("route_pareto_bad.json", base + R"(
        "search": {"pareto_added_time_s": [30, -60]}})")),
            Catch::Matchers::ContainsSubstring("pareto_added_time_s holds -60 s"));
}

TEST_CASE("a curved final flies its arc onto the final course, and late descents hold their altitude", "[route]")
{
    const auto base = read_route_problem(problem_file);
    for (const int turn : {1, -1})
    {
        auto p = base;
        p.final_turn = turn;
        REQUIRE(route_dimension(p) == route_dimension(base) + 1);
        REQUIRE(route_coordinates(p).back().range == "final_radius");
        const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
        REQUIRE(d.arc_radius == Catch::Approx(p.final_radius.at(0.5)));
        // The arc's start is on its circle, the final approach fix too, and the arc ends on the final course.
        CHECK(std::hypot(d.intercept.east - d.arc_center_east, d.intercept.north - d.arc_center_north)
                == Catch::Approx(d.arc_radius));
        CHECK(std::hypot(d.final_fix.east - d.arc_center_east, d.final_fix.north - d.arc_center_north)
                == Catch::Approx(d.arc_radius));
        std::size_t final_segment = 0;
        const auto states = fly_design(p, d, final_segment);
        const LocalFrame frame(p.landing);
        const Vec3 end = frame.to_local(states.back().position);
        CHECK(std::hypot(end.x, end.y) < 30.0);
        // Over the arc the track keeps to its circle.
        const LocalFrame start(p.start);
        double worst = 0.0;
        for (const auto& s : states)
            if (s.segment == final_segment)
            {
                const Vec3 r = start.to_local(s.position);
                worst = std::max(worst, std::fabs(std::hypot(r.x - d.arc_center_east, r.y - d.arc_center_north) - d.arc_radius));
            }
        CHECK(worst < 20.0);
        CHECK(route_time_bound(p, d) <= states.back().t);
        const auto margins = flown_margins(p, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN());
        CHECK(feasible(margins));
        bool bank = false;
        for (const auto& m : prescreen(p, d, b407()))
            bank = bank || m.name == "curved final's bank";
        CHECK(bank);
    }
    // A late descent holds the start's altitude while more than its descent's run from the fix.
    auto p = base;
    p.late_descent = true;
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    REQUIRE(d.fixes.front().altitude < p.start_altitude - 50.0);
    const auto proc = route_procedure(p, d);
    REQUIRE(proc.json["segments"][0].contains("descend_within_m"));
    const double within = proc.json["segments"][0]["descend_within_m"].get<double>();
    const double v = std::max(p.start_speed, d.fixes.front().speed);
    CHECK(within == Catch::Approx((p.start_altitude - d.fixes.front().altitude) / std::tan(0.9 * p.max_path_angle)
                                  + v * v * 0.9 * p.max_path_angle / (standard_gravity * 0.1)));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    // Ahead of the descent's run from the fix the altitude is the start's.
    const LocalFrame start(p.start);
    std::size_t held = 0;
    for (const auto& s : states)
    {
        const Vec3 r = start.to_local(s.position);
        if (s.segment == 1 && std::hypot(d.fixes.front().east - r.x, d.fixes.front().north - r.y) > within + 100.0)
        {
            CHECK(s.altitude == Catch::Approx(p.start_altitude).margin(1e-6));
            held++;
        }
    }
    CHECK(held > 10);
    // The final keeps its own path angle: no leg from the final approach fix on holds altitude, with a
    // straight final or after a curved one (whose arc ends at the final approach fix), even where the
    // final is shallower than the late descent's angle.
    for (const int turn : {0, 1})
    {
        auto q = p;
        q.final_turn = turn;
        auto x = std::vector<double>(route_dimension(q), 0.5);
        x[4 * q.fixes + 4] = 0.0; // the shallowest final
        const auto dq = decode_route(q, x);
        REQUIRE(dq.approach_angle < 0.9 * q.max_path_angle);
        const auto pq = route_procedure(q, dq);
        for (std::size_t i = pq.final_segment; i < pq.json["segments"].size(); i++)
        {
            INFO("turn " << turn << ", segment " << i);
            CHECK_FALSE(pq.json["segments"][i].contains("descend_within_m"));
        }
    }
    // A curved final's radius is read only with a curved final.
    const auto bad = write_problem("route_bad_radius.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "ranges": {"final_radius_nm": [0.5, 1.5]}, "metric": {"kind": "energy_mean", "level": "sel"},
        "observers": "../tests/data/route_points.csv"})");
    REQUIRE_THROWS_WITH(read_route_problem(bad), Catch::Matchers::ContainsSubstring("final_radius is the curved final's"));
}

TEST_CASE("the overspeed margin a route keeps is the problem's", "[route]")
{
    auto p = read_route_problem(problem_file);
    REQUIRE(p.overspeed_margin == 0.0);
    const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    const auto value = [&](const RouteProblem& q) {
        for (const auto& m : flown_margins(q, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN()))
            if (m.name.rfind("rotor overspeed in calm air", 0) == 0)
                return m.value;
        return std::numeric_limits<double>::quiet_NaN();
    };
    const double strict = value(p);
    REQUIRE(std::isfinite(strict));
    p.overspeed_margin = 0.25;
    CHECK(value(p) == Catch::Approx(strict - 0.25));
    const auto bad = write_problem("route_bad_overspeed.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "limits": {"overspeed_margin": -1}, "metric": {"kind": "energy_mean", "level": "sel"},
        "observers": "../tests/data/route_points.csv"})");
    REQUIRE_THROWS_WITH(read_route_problem(bad), Catch::Matchers::ContainsSubstring("A route never overspeeds the rotor"));
}

TEST_CASE("an allowed fix can be the intercept, joined by the arc through it", "[route]")
{
    auto p = read_route_problem(problem_file);
    // Allowed fixes north of the straight line, behind the final approach fix, and one on the extended final.
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
            {"B", start.to_geodetic(Vec3(pad.x - 5000.0, pad.y, 0.0))}};
    p.intercept_at_allowed = true;
    for (const std::size_t which : {0U, 1U})
    {
        p.fix_sequence = {which};
        const auto d = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
        REQUIRE(d.fixes.empty());
        REQUIRE(d.intercept_allowed);
        CHECK(d.intercept.name == p.allowed[which].first);
        const Vec3 fix = start.to_local(p.allowed[which].second);
        CHECK(d.intercept.east == Catch::Approx(fix.x));
        if (which == 0)
        {
            // Through the fix and the final approach fix, the center square to the final course at the latter.
            REQUIRE(d.arc_radius > 0.0);
            CHECK_FALSE(d.arc_right); // the fix is left of an eastbound final
            CHECK(std::hypot(fix.x - d.arc_center_east, fix.y - d.arc_center_north) == Catch::Approx(d.arc_radius));
            CHECK(std::hypot(d.final_fix.east - d.arc_center_east, d.final_fix.north - d.arc_center_north)
                    == Catch::Approx(d.arc_radius));
            CHECK(d.arc_center_east == Catch::Approx(d.final_fix.east).margin(1e-6));
        }
        else
            CHECK(d.arc_radius == 0.0); // on the extended final: straight
        std::size_t final_segment = 0;
        const auto states = fly_design(p, d, final_segment);
        const LocalFrame site(p.landing);
        const Vec3 end = site.to_local(states.back().position);
        CHECK(std::hypot(end.x, end.y) < 30.0);
        double passed = 1e30;
        for (const auto& s : states)
        {
            const Vec3 r = start.to_local(s.position);
            passed = std::min(passed, std::hypot(r.x - fix.x, r.y - fix.y));
        }
        CHECK(passed < 30.0);
    }
    // A fix ahead of the final approach fix is a negative margin.
    p.allowed = {{"C", start.to_geodetic(Vec3(pad.x - 300.0, pad.y + 800.0, 0.0))}};
    p.fix_sequence = {0};
    const auto ahead = decode_route(p, std::vector<double>(route_dimension(p), 0.5));
    bool refused = false;
    for (const auto& m : prescreen(p, ahead, b407()))
        refused = refused || (m.name == "intercept fix behind the final approach fix" && m.value < 0.0);
    CHECK(refused);
}

TEST_CASE("on a held fix sequence, the frozen coordinates are exactly those that do not move the route", "[route]")
{
    auto p = read_route_problem(problem_file);
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
            {"B", start.to_geodetic(Vec3(pad.x - 4000.0, pad.y + 300.0, 0.0))}};
    p.fixes = 2;
    for (const bool at_allowed : {false, true})
        for (const std::vector<std::size_t>& sequence : {std::vector<std::size_t> {0, 1}, std::vector<std::size_t> {0, 0}})
        {
            p.intercept_at_allowed = at_allowed;
            p.fix_sequence = sequence;
            const auto dead = route_dead_coordinates(p);
            const std::vector<double> x(route_dimension(p), 0.4);
            const std::string base = route_procedure(p, decode_route(p, x)).json.dump();
            for (std::size_t i = 0; i < x.size(); i++)
            {
                auto y = x;
                y[i] = 0.7;
                const bool moved = route_procedure(p, decode_route(p, y)).json.dump() != base;
                INFO("intercept at allowed " << at_allowed << ", sequence " << sequence[0] << sequence[1]
                        << ", coordinate " << i);
                CHECK(moved == !dead[i]);
            }
        }
    p.fix_sequence.clear();
    for (const bool d : route_dead_coordinates(p))
        CHECK_FALSE(d);
}

TEST_CASE("a coordinate the held fix sequence does not fly is at no range's end", "[route]")
{
    // A held sequence freezes what it does not use wherever the search had it, often at 0 or 1: listed
    // as a range end, or relaxed, it asked for a range the route does not read.
    auto p = read_route_problem(problem_file);
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
            {"B", start.to_geodetic(Vec3(pad.x - 4000.0, pad.y + 300.0, 0.0))}};
    p.fixes = 2;
    p.intercept_at_allowed = true;
    const std::size_t intercept_distance = 4 * p.fixes, approach_speed = intercept_distance + 3;
    const std::size_t second_altitude = 4 + 2, first_speed = 3;
    const std::vector<double> x(route_dimension(p), 1.0);
    CHECK(route_at_range_end(p, x, second_altitude));
    CHECK(route_at_range_end(p, x, intercept_distance));
    CHECK_FALSE(route_at_range_end(p, x, 1)); // an allowed fix's offset
    p.fix_sequence = {0, 1};
    CHECK(route_at_range_end(p, x, first_speed));
    CHECK(route_at_range_end(p, x, approach_speed));
    CHECK_FALSE(route_at_range_end(p, x, intercept_distance)); // the intercept is at fix B
    CHECK_FALSE(route_at_range_end(p, x, second_altitude));    // which takes the intercept's altitude
    CHECK_FALSE(route_at_range_end(p, std::vector<double>(x.size(), 0.5), approach_speed));
}

TEST_CASE("an allowed intercept caps the final lengths searched, and a fix no final allows is no sequence", "[route]")
{
    auto p = read_route_problem(problem_file);
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing); // an eastbound final
    p.intercept_at_allowed = true;
    p.fix_sequence = {0};
    // 2,500 m back: finals to 2,300 m keep it 200 m behind the final approach fix.
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 2500.0, pad.y + 600.0, 0.0))}};
    REQUIRE(p.final_length.low < 2300.0);
    REQUIRE(p.final_length.high > 2300.0);
    CHECK(route_sequence_possible(p));
    CHECK(route_final_range(p).high == Catch::Approx(2300.0).margin(1.0));
    auto x = std::vector<double>(route_dimension(p), 0.5);
    x[4 * p.fixes + 5] = 1.0; // the longest final searched
    const auto d = decode_route(p, x);
    for (const auto& m : prescreen(p, d, b407()))
        if (m.name == "intercept fix behind the final approach fix")
            CHECK(m.value == Catch::Approx(0.0).margin(1e-6));
    // Nearer than the shortest final allows: the sequence is impossible, and the range is left whole.
    p.allowed = {{"C", start.to_geodetic(Vec3(pad.x - p.final_length.low, pad.y + 600.0, 0.0))}};
    CHECK_FALSE(route_sequence_possible(p));
    CHECK(route_final_range(p).high == p.final_length.high);
    // No held intercept: nothing capped.
    p.intercept_at_allowed = false;
    CHECK(route_sequence_possible(p));
    CHECK(route_final_range(p).high == p.final_length.high);
}

TEST_CASE("the deceleration searched is one whose braking fits the final", "[route]")
{
    auto p = read_route_problem(problem_file);
    auto x = std::vector<double>(route_dimension(p), 0.5);
    const std::size_t k = 4 * p.fixes;
    x[k + 3] = 1.0; // the fastest approach
    x[k + 5] = 0.0; // the shortest final
    x[k + 6] = 0.0; // the gentlest braking searched
    const auto d = decode_route(p, x);
    const double braking = d.approach_speed * d.approach_speed * std::cos(d.approach_angle) / (2.0 * d.deceleration);
    REQUIRE(braking <= d.final_length);
    if (d.deceleration > p.deceleration.low)
        CHECK(braking == Catch::Approx(d.final_length).epsilon(1e-6)); // raised to fit, exactly
    for (const auto& m : prescreen(p, d, b407()))
        if (m.name == "deceleration fits the final approach")
            CHECK(m.value >= 0.0);
    // Where the range already fits, it is the problem's.
    const auto r = route_deceleration_range(p, 1.0, 0.0, 1e4);
    CHECK(r.low == p.deceleration.low);
    CHECK(r.high == p.deceleration.high);
}

TEST_CASE("a held sequence's start descends steadily and slows toward the final approach fix", "[route]")
{
    auto p = read_route_problem(problem_file);
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
            {"B", start.to_geodetic(Vec3(pad.x - 4000.0, pad.y + 300.0, 0.0))}};
    p.fixes = 2;
    for (const std::vector<std::size_t>& sequence : {std::vector<std::size_t> {0, 1}, std::vector<std::size_t> {1, 1}})
    {
        p.fix_sequence = sequence;
        const auto x = route_sequence_start(p);
        REQUIRE(x.size() == route_dimension(p));
        for (const double v : x)
            CHECK((v >= 0.0 && v <= 1.0));
        const auto d = decode_route(p, x);
        // Altitudes and speeds never rise along the route, from the start's to the final approach fix's.
        std::vector<double> alt {p.start_altitude}, speed {p.start_speed};
        for (std::size_t i = 0; i < d.fixes.size(); i++)
            if (i == 0 || sequence[i] != sequence[i - 1]) // a repeat is flown once, at its first slot
            {
                alt.push_back(d.fixes[i].altitude);
                speed.push_back(d.fixes[i].speed);
            }
        alt.push_back(d.intercept.altitude);
        speed.push_back(d.intercept.speed);
        for (std::size_t i = 1; i < alt.size(); i++)
        {
            INFO("sequence " << sequence[0] << sequence[1] << ", point " << i);
            CHECK(alt[i] <= std::max(alt[i - 1], p.altitude.low) + 1e-6);
            CHECK(speed[i] <= std::max(speed[i - 1], p.speed.low) + 1e-6);
        }
        CHECK(alt.back() >= d.final_fix.altitude - 1e-6);
        CHECK(alt[1] < p.start_altitude); // a descent begun, not held to the end
    }
}

TEST_CASE("allowed fixes are searched one sequence at a time unless the problem says not", "[route]")
{
    auto p = read_route_problem(problem_file);
    CHECK_FALSE(route_searches_by_sequence(p)); // no allowed fixes
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))}};
    CHECK(route_searches_by_sequence(p));
    p.search.by_sequence = false;
    CHECK_FALSE(route_searches_by_sequence(p));
    p.search.by_sequence.reset();
    p.search.enumerate_fixes = false;
    CHECK_FALSE(route_searches_by_sequence(p));
}

TEST_CASE("a monotone route never climbs after a descent or speeds up after slowing", "[route]")
{
    auto p = read_route_problem(problem_file);
    const LocalFrame start(p.start);
    const Vec3 pad = start.to_local(p.landing);
    p.monotone = true;
    p.fixes = 2;
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (const bool sequence : {false, true})
    {
        if (sequence)
        {
            p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
                    {"B", start.to_geodetic(Vec3(pad.x - 4000.0, pad.y + 300.0, 0.0))}};
            p.fix_sequence = {0, 1};
        }
        for (int trial = 0; trial < 200; trial++)
        {
            std::vector<double> x(route_dimension(p));
            for (auto& v : x)
                v = u(rng);
            const auto d = decode_route(p, x);
            std::vector<double> alt {p.start_altitude}, speed {p.start_speed};
            for (const auto& f : d.fixes)
            {
                alt.push_back(f.altitude);
                speed.push_back(f.speed);
            }
            alt.push_back(d.intercept.altitude);
            speed.push_back(d.intercept.speed);
            alt.push_back(d.final_fix.altitude);
            speed.push_back(d.approach_speed);
            // Where the final approach fix is above the start, the prescreen refuses the route.
            bool high = false;
            for (const auto& m : prescreen(p, d, b407()))
                if (m.name == "final approach fix below the start")
                    high = m.value < 0.0;
            CHECK(high == (d.final_fix.altitude > p.start_altitude));
            if (high)
                continue;
            for (std::size_t i = 1; i < alt.size(); i++)
            {
                INFO("trial " << trial << ", point " << i);
                // Each at most the one before, unless held at the floor (the final approach fix's).
                CHECK(alt[i] <= alt[i - 1] + 1e-9);
                CHECK(speed[i] <= std::max(speed[i - 1], d.approach_speed) + 1e-9);
            }
            // Re-encoded on itself, the same route.
            const auto again = decode_route(p, route_reencode(p, p, x));
            CHECK(again.intercept.altitude == Catch::Approx(d.intercept.altitude));
            CHECK(again.fixes.back().speed == Catch::Approx(d.fixes.back().speed));
        }
    }
    // The coordinates frozen on a held sequence still do not move the route.
    for (const std::vector<std::size_t>& seq : {std::vector<std::size_t> {0, 1}, std::vector<std::size_t> {0, 0}})
        for (const bool at_allowed : {false, true})
        {
            p.fix_sequence = seq;
            p.intercept_at_allowed = at_allowed;
            const auto dead = route_dead_coordinates(p);
            const std::vector<double> x(route_dimension(p), 0.4);
            const std::string base = route_procedure(p, decode_route(p, x)).json.dump();
            for (std::size_t i = 0; i < x.size(); i++)
                if (dead[i])
                {
                    auto y = x;
                    y[i] = 0.7;
                    INFO("sequence " << seq[0] << seq[1] << ", at allowed " << at_allowed << ", coordinate " << i);
                    CHECK(route_procedure(p, decode_route(p, y)).json.dump() == base);
                }
        }
}

TEST_CASE("the time to the ground is a limit on the flown route and on the final", "[route]")
{
    const auto p0 = read_route_problem(problem_file);
    const auto d = decode_route(p0, std::vector<double>(route_dimension(p0), 0.5));
    std::size_t final_segment = 0;
    const auto states = fly_design(p0, d, final_segment);
    const auto margin = [&](const RouteProblem& p, const std::string& name) {
        auto all = prescreen(p, d, b407());
        const auto flown = flown_margins(p, states, final_segment, b407(), std::numeric_limits<double>::quiet_NaN());
        all.insert(all.end(), flown.begin(), flown.end());
        for (const auto& m : all)
            if (m.name == name)
                return m.value;
        return std::numeric_limits<double>::quiet_NaN();
    };
    // On by default, at 15 s; NaN is off.
    CHECK(p0.min_time_to_ground == route_default_time_to_ground);
    CHECK(route_default_time_to_ground == 15.0);
    auto off = p0;
    off.min_time_to_ground = std::numeric_limits<double>::quiet_NaN();
    CHECK(std::isnan(margin(off, "flown time to the ground")));
    // The flown route's least height over sink, by hand.
    const double surface = std::max(p0.ground_altitude, p0.landing_altitude);
    double least = std::numeric_limits<double>::infinity();
    for (const auto& s : states)
        if (-s.up > 0.05)
            least = std::min(least, (s.altitude - surface) / -s.up);
    REQUIRE(std::isfinite(least));
    auto p = p0;
    p.min_time_to_ground = least - 1.0;
    CHECK(margin(p, "flown time to the ground") == Catch::Approx(1.0));
    p.min_time_to_ground = least + 1.0;
    CHECK(margin(p, "flown time to the ground") == Catch::Approx(-1.0));
    // The final's at its braking start: the hover height and the braking run over the sink there.
    const double run = route_braking_run(d.approach_speed, d.approach_angle, d.deceleration, d.final_length);
    const double foot = (p.hover_height + run * std::tan(d.approach_angle)) / (d.approach_speed * std::sin(d.approach_angle));
    p.min_time_to_ground = foot - 2.0;
    CHECK(margin(p, "final approach time to the ground") == Catch::Approx(2.0));
    // Read from the problem file, with units; a power floor is no limit (the overspeed is).
    const auto file = write_problem("route_guards.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "limits": {"monotone": true, "min_time_to_ground_s": 20},
        "metric": {"kind": "energy_mean", "level": "sel"}, "observers": "../tests/data/route_points.csv"})");
    const auto read = read_route_problem(file);
    CHECK(read.monotone);
    CHECK(read.min_time_to_ground == 20.0);
    // 0 turns it off; a negative time is refused.
    const auto none = write_problem("route_guards_none.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "limits": {"min_time_to_ground_s": 0},
        "metric": {"kind": "energy_mean", "level": "sel"}, "observers": "../tests/data/route_points.csv"})");
    CHECK(std::isnan(read_route_problem(none).min_time_to_ground));
    const auto negative = write_problem("route_guards_negative.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "limits": {"min_time_to_ground_s": -5},
        "metric": {"kind": "energy_mean", "level": "sel"}, "observers": "../tests/data/route_points.csv"})");
    REQUIRE_THROWS_WITH(read_route_problem(negative), Catch::Matchers::ContainsSubstring("0 for no limit"));
    const auto bad = write_problem("route_guards_bad.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "limits": {"min_power": 0.15},
        "metric": {"kind": "energy_mean", "level": "sel"}, "observers": "../tests/data/route_points.csv"})");
    REQUIRE_THROWS_WITH(read_route_problem(bad), Catch::Matchers::ContainsSubstring("unknown key"));
}

TEST_CASE("a two-angle final brakes on its lower angle, and at the approach angle is the one-angle final", "[route]")
{
    auto base = read_route_problem(problem_file);
    base.min_time_to_ground = std::numeric_limits<double>::quiet_NaN(); // the angle changes where braking starts
    auto p = base;
    p.two_angle_final = true;
    p.lower_approach_angle = {2.0 * deg_to_rad, 9.0 * deg_to_rad};
    REQUIRE(route_dimension(p) == route_dimension(base) + 1);
    REQUIRE(route_coordinates(p).back().range == "lower_approach_angle");
    const std::size_t k = 4 * p.fixes;
    std::vector<double> x(route_dimension(base), 0.5);
    x[k + 4] = 1.0; // the steepest approach, 9 deg here
    // The lower angle at its top, capped at the approach angle: the one-angle route, to the bit.
    auto y = x;
    y.push_back(1.0);
    const auto one = decode_route(base, x), two = decode_route(p, y);
    REQUIRE(two.braking_angle == two.approach_angle);
    CHECK(route_procedure(p, two).json.dump() == route_procedure(base, one).json.dump());
    // A lower angle of 4 deg: the braking flown on it from where it starts, the rest of the final steeper.
    y.back() = (4.0 - 2.0) / (two.approach_angle * rad_to_deg - 2.0);
    const auto d = decode_route(p, y);
    REQUIRE(d.braking_angle == Catch::Approx(4.0 * deg_to_rad));
    const double run = route_braking_run(d.approach_speed, d.braking_angle, d.deceleration, d.final_length);
    REQUIRE(run < d.final_length);
    CHECK(d.final_fix.altitude == Catch::Approx(p.landing_altitude + p.hover_height + run * std::tan(d.braking_angle)
                                                + (d.final_length - run) * std::tan(d.approach_angle)));
    const auto proc = route_procedure(p, d);
    const auto& segs = proc.json["segments"];
    CHECK(segs[segs.size() - 2]["angle_deg"].get<double>() == Catch::Approx(-4.0));
    std::size_t final_segment = 0;
    const auto states = fly_design(p, d, final_segment);
    const LocalFrame frame(p.landing);
    const Vec3 end = frame.to_local(states.back().position);
    CHECK(std::hypot(end.x, end.y) < 30.0);
    CHECK(states.back().altitude == Catch::Approx(p.landing_altitude + p.hover_height).margin(3.0));
    // Re-encoded on itself, the same route; and the deceleration still fits the final.
    const auto again = decode_route(p, route_reencode(p, p, y));
    CHECK(again.braking_angle == Catch::Approx(d.braking_angle));
    CHECK(again.deceleration == Catch::Approx(d.deceleration));
    for (const auto& m : prescreen(p, d, b407()))
        if (m.name == "deceleration fits the final approach")
            CHECK(m.value >= 0.0);
    // With a time to the ground, the angle changes where the steep part's reaches it: below there the
    // route sinks no faster than the lower angle at the approach speed, and still stops at the hover.
    p.min_time_to_ground = 30.0;
    const auto dl = decode_route(p, y);
    const double change = p.min_time_to_ground * dl.approach_speed * std::sin(dl.approach_angle);
    const double lower = route_lower_run(p, dl.approach_speed, dl.approach_angle, dl.braking_angle, dl.deceleration, dl.final_length);
    REQUIRE(lower > route_braking_run(dl.approach_speed, dl.braking_angle, dl.deceleration, dl.final_length) + 10.0);
    CHECK(p.hover_height + lower * std::tan(dl.braking_angle) == Catch::Approx(change));
    const auto low_states = fly_design(p, dl, final_segment);
    double sink = 0.0;
    for (const auto& s : low_states)
        if (s.altitude - p.landing_altitude < change - 10.0) // past the flare
            sink = std::max(sink, -s.up);
    CHECK(sink <= dl.approach_speed * std::sin(dl.braking_angle) * 1.05); // the flare's allowance steepens it a little
    CHECK(low_states.back().altitude == Catch::Approx(p.landing_altitude + p.hover_height).margin(3.0));
    p.min_time_to_ground = std::numeric_limits<double>::quiet_NaN();
    // Read from a problem file.
    const auto file = write_problem("route_two_angle.json", R"({"start": {"lat": 40, "lon": -75.1, "alt_ft": 2500,
        "speed_kt": 110, "course_deg": 90}, "landing": {"lat": 40, "lon": -75, "alt_ft": 0, "course_deg": 90},
        "ranges": {"lower_approach_angle_deg": [3, 7]}, "metric": {"kind": "energy_mean", "level": "sel"},
        "observers": "../tests/data/route_points.csv"})");
    const auto read = read_route_problem(file);
    CHECK(read.two_angle_final);
    CHECK(read.lower_approach_angle.high == Catch::Approx(7.0 * deg_to_rad));
}

TEST_CASE("a published route keeps to the problem's ranges and stays monotone", "[route]")
{
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_int_distribution<int> step(-3, 3);
    enum Final
    {
        straight,
        curved,
        two_angles,
        allowed_intercept
    };
    for (const bool monotone : {false, true})
        for (const bool narrow : {false, true})
            for (const Final final : {straight, curved, two_angles, allowed_intercept})
            {
                auto p = read_route_problem(problem_file);
                p.fixes = 2;
                p.monotone = monotone;
                // Off the publishing grid at every end.
                p.start_altitude = 2480.0 * ft2m;
                p.start_speed = 108.0 * knot;
                p.altitude = {1020.0 * ft2m, 2470.0 * ft2m};
                p.speed = {71.0 * knot, 107.0 * knot};
                p.approach_speed = {52.0 * knot, 78.0 * knot};
                p.approach_angle = {4.2 * deg_to_rad, 8.8 * deg_to_rad};
                p.deceleration = {0.83 * knot, 1.37 * knot};
                p.final_length = {1500.0, 3000.0};
                p.intercept_length = {1200.0, 2000.0};
                p.corridor = 1500.0;
                p.final_radius = {900.0, 1700.0};
                if (narrow) // no value of the grid inside, or one value alone
                {
                    p.approach_speed = {61.0 * knot, 63.0 * knot};
                    p.approach_angle = {6.2 * deg_to_rad, 6.2 * deg_to_rad};
                    p.corridor = 0.0;
                }
                const LocalFrame start(p.start);
                const Vec3 pad = start.to_local(p.landing);
                if (final == curved)
                    p.final_turn = 1;
                if (final == two_angles)
                {
                    p.two_angle_final = true;
                    p.lower_approach_angle = {3.1 * deg_to_rad, 6.1 * deg_to_rad};
                }
                if (final == allowed_intercept)
                {
                    p.allowed = {{"A", start.to_geodetic(Vec3(pad.x - 6000.0, pad.y + 1200.0, 0.0))},
                            {"B", start.to_geodetic(Vec3(pad.x - 4000.0, pad.y + 300.0, 0.0))}};
                    p.fix_sequence = {0, 1};
                    p.intercept_at_allowed = true;
                }
                const auto within = [](double v, const RouteRange& r) {
                    const double slack = 1e-6 * std::max(1.0, std::fabs(r.high));
                    return v >= r.low - slack && v <= r.high + slack;
                };
                for (int trial = 0; trial < 300; trial++)
                {
                    std::vector<double> x(route_dimension(p));
                    for (auto& v : x) // the ends often: the best routes sit there
                        v = std::clamp(1.4 * u(rng) - 0.2, 0.0, 1.0);
                    const auto d = decode_route(p, x);
                    std::vector<int> offsets(trial % 3 == 0 ? 0 : route_published_values(d));
                    for (auto& k : offsets)
                        k = step(rng);
                    const auto r = publish_route(p, d, offsets);
                    INFO("monotone " << monotone << ", narrow " << narrow << ", final " << final << ", trial " << trial);
                    REQUIRE(r.fixes.size() == d.fixes.size());
                    CHECK(within(r.approach_speed, p.approach_speed));
                    CHECK(within(r.approach_angle, p.approach_angle));
                    CHECK(within(r.final_length, p.final_length));
                    CHECK(within(r.deceleration, p.deceleration));
                    CHECK(within(r.intercept.speed, p.speed));
                    CHECK(r.intercept.altitude >= std::max(p.altitude.low, r.final_fix.altitude) - 1e-6);
                    CHECK(r.intercept.altitude <= std::max(p.altitude.high, r.final_fix.altitude) + 1e-6);
                    if (final == two_angles)
                    {
                        CHECK(within(r.braking_angle, p.lower_approach_angle));
                        CHECK(r.braking_angle <= r.approach_angle + 1e-9);
                    }
                    else
                        CHECK(r.braking_angle == r.approach_angle);
                    if (final == curved)
                        CHECK(within(r.arc_radius, p.final_radius));
                    if (final != allowed_intercept)
                        CHECK(within(r.intercept_length, p.intercept_length));
                    const auto& joined = r.arc_radius > 0.0 ? r.lead_in : r.intercept;
                    const double length = std::hypot(joined.east, joined.north);
                    for (std::size_t i = 0; i < r.fixes.size(); i++)
                    {
                        const auto& f = r.fixes[i];
                        CHECK(within(f.speed, p.speed));
                        CHECK((monotone || within(f.altitude, p.altitude)));
                        CHECK(f.altitude >= p.altitude.low - 1e-6);
                        if (!f.name.empty())
                        {
                            CHECK((f.east == d.fixes[i].east && f.north == d.fixes[i].north));
                            continue;
                        }
                        const double cross = (f.east * joined.north - f.north * joined.east) / length;
                        CHECK(std::fabs(cross) <= p.corridor + 0.01);
                    }
                    if (!monotone || r.final_fix.altitude > p.start_altitude) // the prescreen refuses that one
                        continue;
                    double altitude = p.start_altitude, speed = p.start_speed;
                    auto flown = r.fixes;
                    flown.push_back(r.intercept);
                    flown.push_back(r.final_fix);
                    for (const auto& f : flown)
                    {
                        CHECK(f.altitude <= altitude + 1e-6);
                        CHECK(f.speed <= speed + 1e-6);
                        altitude = f.altitude;
                        speed = f.speed;
                    }
                }
            }
}

TEST_CASE("a published route's values are on the publishing grid where the ranges allow", "[route]")
{
    const auto p = read_route_problem(problem_file); // every range's end on the grid but the lengths'
    std::vector<double> x(route_dimension(p), 0.43);
    const auto d = decode_route(p, x);
    std::vector<int> offsets(route_published_values(d), 0);
    offsets[0] = 1; // the free fix's altitude
    const auto r = publish_route(p, d, offsets);
    const auto on_grid = [](double v, double step) { return std::fabs(v / step - std::round(v / step)) < 1e-9; };
    CHECK(r.fixes.at(0).altitude == Catch::Approx((std::round(d.fixes.at(0).altitude / (100.0 * ft2m)) + 1.0) * 100.0 * ft2m));
    CHECK(on_grid(r.fixes[0].speed, 5.0 * knot));
    CHECK(on_grid(r.approach_speed, 5.0 * knot));
    CHECK(on_grid(r.approach_angle * rad_to_deg, 0.5));
    CHECK(on_grid(r.final_length / 1852.0, 0.1));
    CHECK(on_grid(r.intercept_length / 1852.0, 0.1));
    CHECK(on_grid(r.deceleration / knot, 0.1));
    const Geodetic g = LocalFrame(p.start).to_geodetic(Vec3(r.fixes[0].east, r.fixes[0].north, 0.0));
    CHECK(std::fabs(g.latitude * 1e3 - std::round(g.latitude * 1e3)) < 1e-4);
    CHECK(std::fabs(g.longitude * 1e3 - std::round(g.longitude * 1e3)) < 1e-4);
}

TEST_CASE("a route search's default workers stop where their setups cost more than they gain", "[route]")
{
    CHECK(route_default_workers(1) == 1);
    CHECK(route_default_workers(2) == 1);
    CHECK(route_default_workers(8) == 4);
    CHECK(route_default_workers(16) == 8);
    CHECK(route_default_workers(192) == 8);
}
