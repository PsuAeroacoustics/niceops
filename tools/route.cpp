// Search for quieter routes under constraints (src/route.hpp).
//
//   niceops_route problem.json -o routes/ -- -d databases/S-76D_M3.nod -v databases/S-76D.json --humidity 73
//
// The problem (JSON) gives the start, the landing, the lateral freedom, the ranges, the operator's
// limits, the winds to check in, the metric and its weighted points; everything after -- is niceops's
// own command line for the noise, which is run in process (niceops.hpp): the database, the observers
// and the atmosphere load once per setup, and every candidate is scored as that run's -t would be.
// The tool owns -t, -o, -b, --origin and --lamax_file.
//
// Setups.  The niceops runs are nested, each inside the last's drive hook, so the study holds all of
// them at once: for each weather day, `workers` setups at the search's points (the points, or their
// clusters) that score candidates side by side, each with its share of the threads; and, where the
// search scores clusters, one more per day at the points themselves for rescoring.  Results do not
// depend on the threads, so a candidate scores the same whichever worker takes it.
//
// Stages: the baseline; the search (route_search.hpp); a MADS polish of each distinct route; the
// finalists chosen at the points themselves; the range ends and limits each finalist is held by, and,
// for the best, what relaxing each buys; the noise-time front; and each finalist rounded to
// publishable values, flown and checked again.
//
// Writes, in the -o folder: report.json; route_<n>.json, the procedure of each finalist (fly it with
// niceops_procedure); route_<n>.csv, its track; route_<n>_points.csv, its level at each point (over the
// weather days); route_<n>_LAE.csv (or _LAmax.csv), the first day's levels as niceops writes them, which
// niceops reproduces from the track at scratch/points.csv; route_<n>_published.json, the rounded
// procedure, and where it holds its limits its track and levels, route_<n>_published.csv and
// route_<n>_published_points.csv; with a baseline, the same for it as baseline*; where only protected
// places refuse every route, the nearest as closest*; history.csv, every candidate evaluated; pareto.csv,
// the noise-time front (with a baseline); clusters.csv, the search's points when clustered.

#include <CLI/CLI.hpp>

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

#include <nlohmann/json.hpp>

#include "flight_checks.hpp"
#include "geodetic.hpp"
#include "niceops.hpp"
#include "procedure.hpp"
#include "route.hpp"
#include "route_search.hpp"
#include "util/constants.hpp"
#include "util/logger.hpp"
#include "util/parallel.hpp"
#include "util/paths.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

constexpr double infeasible_key = route_infeasible_key;
constexpr double not_a_number = std::numeric_limits<double>::quiet_NaN();

// A candidate's levels: per weather day, combined, and its scores.
struct Levels
{
    std::vector<std::vector<double>> by_day;
    std::vector<double> combined; // energy average over the days, by weight
    RouteScore score;             // of the combined levels; objective the worst day's where robust is worst
    std::vector<RouteScore> by_day_score;
    SourceCoverage coverage; // of the day furthest outside the source database
};

// One evaluated candidate.
struct Candidate
{
    std::vector<double> x;
    RouteDesign design;
    nlohmann::json procedure;
    std::vector<ProcedureState> states;
    std::vector<RouteMargin> margins;
    Levels levels; // at the search's points
    Levels full;   // at the points themselves, where the search scores clusters (rescored)
    bool rescored = false;
    std::string failure;  // why it could not be flown
    std::string rejected; // the constraint furthest from met, or the kind of failure
    bool prescreened_out = false;
    bool feasible = false;
    bool too_loud = false; // holds every flight limit, is scored, and breaks only a protected place's
    double key = 0.0;
    double margin = not_a_number; // the smallest margin over its scale
    double seconds = 0.0;
    std::size_t restart = 0;
    std::string phase;
    std::vector<std::size_t> fix_sequence; // the allowed fixes it was decoded with, where held
    const Levels& best_levels() const
    {
        return rescored ? full : levels;
    }
    double duration() const
    {
        return states.empty() ? not_a_number : states.back().t;
    }
};

const char* method_name(RouteSearch::Method m)
{
    switch (m)
    {
    case RouteSearch::Method::cmaes:
        return "cmaes";
    case RouteSearch::Method::random:
        return "random";
    case RouteSearch::Method::de:
        return "de";
    case RouteSearch::Method::mads:
        return "mads";
    case RouteSearch::Method::bo:
        return "bo";
    case RouteSearch::Method::cmaes_mads:
        return "cmaes_mads";
    }
    return "?";
}

std::string value_after(const std::vector<std::string>& args, std::initializer_list<const char*> names)
{
    for (std::size_t i = 0; i + 1 < args.size(); i++)
        for (const char* n : names)
            if (args[i] == n)
                return args[i + 1];
    for (const auto& a : args)
        for (const char* n : names)
            if (a.rfind(std::string(n) + "=", 0) == 0)
                return a.substr(std::string(n).size() + 1);
    return {};
}

bool has(const std::vector<std::string>& args, std::initializer_list<const char*> names)
{
    for (const auto& a : args)
        for (const char* n : names)
            if (a == n || a.rfind(std::string(n) + "=", 0) == 0)
                return true;
    return false;
}

// args with -j/--threads removed: the tool gives each setup its share.
std::vector<std::string> without_threads(const std::vector<std::string>& args)
{
    std::vector<std::string> out;
    for (std::size_t i = 0; i < args.size(); i++)
    {
        if (args[i] == "-j" || args[i] == "--threads")
        {
            i++;
            continue;
        }
        if (args[i].rfind("--threads=", 0) == 0)
            continue;
        out.push_back(args[i]);
    }
    return out;
}

double path_length(const std::vector<ProcedureState>& states)
{
    if (states.empty())
        return 0.0;
    const LocalFrame frame(states.front().position);
    double length = 0.0;
    Vec3 last = frame.to_local(states.front().position);
    for (const auto& s : states)
    {
        const Vec3 q = frame.to_local(s.position);
        length += std::hypot(q.x - last.x, q.y - last.y);
        last = q;
    }
    return length;
}

nlohmann::json margins_json(const std::vector<RouteMargin>& margins)
{
    // The tightest first, by value over scale.
    std::vector<RouteMargin> sorted = margins;
    std::stable_sort(sorted.begin(), sorted.end(), [](const RouteMargin& a, const RouteMargin& b) {
        const double ra = std::isnan(a.value) ? 1e300 : a.value / a.scale;
        const double rb = std::isnan(b.value) ? 1e300 : b.value / b.scale;
        return ra < rb;
    });
    nlohmann::json out = nlohmann::json::array();
    for (const auto& m : sorted)
        out.push_back({{"name", m.name}, {"margin", m.value}, {"scale", m.scale}});
    return out;
}

// The limits a route is held against: margins under 5 % of their scale.
nlohmann::json binding_json(const std::vector<RouteMargin>& margins)
{
    nlohmann::json out = nlohmann::json::array();
    for (const auto& m : margins)
        if (!std::isnan(m.value) && m.value / m.scale < 0.05)
            out.push_back({{"name", m.name}, {"margin", m.value}, {"scale", m.scale}});
    return out;
}

nlohmann::json design_json(const RouteProblem& p, const RouteDesign& d)
{
    const LocalFrame frame(p.start);
    const auto fix = [&](const RouteDesign::Fix& f) {
        const Geodetic g = frame.to_geodetic(Vec3(f.east, f.north, 0.0));
        nlohmann::json j = {{"lat", g.latitude}, {"lon", g.longitude}, {"alt_ft", f.altitude / ft2m},
                {"speed_kt", f.speed / knot}};
        if (!f.name.empty())
            j["name"] = f.name;
        return j;
    };
    nlohmann::json fixes = nlohmann::json::array();
    for (const auto& f : d.fixes)
        fixes.push_back(fix(f));
    nlohmann::json j = {{"fixes", fixes}, {"intercept_fix", fix(d.intercept)}, {"final_approach_fix", fix(d.final_fix)},
            {"approach_speed_kt", d.approach_speed / knot}, {"approach_angle_deg", d.approach_angle * rad_to_deg},
            {"final_nm", d.final_length / 1852.0}, {"deceleration_kt_per_s", d.deceleration / knot}};
    if (d.braking_angle != d.approach_angle)
    {
        // Where the angle changes: the braking's start, its height above the site and distance to it.
        const double run = route_lower_run(p, d.approach_speed, d.approach_angle, d.braking_angle, d.deceleration, d.final_length);
        j["braking_angle_deg"] = d.braking_angle * rad_to_deg;
        j["angle_change"] = {{"height_ft", (p.hover_height + run * std::tan(d.braking_angle)) / ft2m}, {"distance_nm", run / 1852.0}};
    }
    if (d.arc_radius > 0.0)
    {
        const Geodetic c = frame.to_geodetic(Vec3(d.arc_center_east, d.arc_center_north, 0.0));
        j["lead_in_fix"] = fix(d.lead_in);
        j["curved_final"] = {{"turn", d.arc_right ? "right" : "left"}, {"radius_nm", d.arc_radius / 1852.0},
                {"length_nm", d.intercept_length / 1852.0}, {"center_lat", c.latitude}, {"center_lon", c.longitude}};
    }
    return j;
}

nlohmann::json score_json(const RouteMetric& metric, const RouteScore& s)
{
    nlohmann::json j = {{"energy_mean_db", s.energy_mean}, {"energy_sum_db", s.energy_sum}, {"max_db", s.max}};
    if (!std::isnan(metric.threshold))
        j["weight_above_threshold"] = s.above;
    return j;
}

nlohmann::json coverage_json(const SourceCoverage& c)
{
    return {{"states", c.states}, {"clamped", c.clamped}, {"advance_ratio_clamped", c.advance_ratio_clamped},
            {"flight_path_angle_clamped", c.flight_path_angle_clamped},
            {"thrust_coefficient_clamped", c.thrust_coefficient_clamped}, {"load_factor_held", c.load_factor_held},
            {"mostly_unmeasured", c.mostly_unmeasured}, {"unmeasured_share", c.unmeasured_share}};
}

nlohmann::json power_json(const RoutePower& p)
{
    nlohmann::json j = {{"of_hover", p.of_hover}, {"of_takeoff", nullptr}, {"wind", p.wind}, {"t_s", p.t}};
    if (std::isfinite(p.of_takeoff))
        j["of_takeoff"] = p.of_takeoff;
    return j;
}

// What the user must know of a route the search may still return: source conditions outside the
// database (niceops's own warnings, which the search silences), and more power than the aircraft has.
std::vector<std::string> route_warnings(const std::string& route, const SourceCoverage& c, const RoutePower& power)
{
    std::vector<std::string> out;
    std::ostringstream text;
    if (c.clamped > 0)
    {
        text << route << ": " << c.clamped << " of " << c.states << " states are outside the source database's range (advance ratio "
             << c.advance_ratio_clamped << ", flight-path angle " << c.flight_path_angle_clamped << ", thrust coefficient "
             << c.thrust_coefficient_clamped << ") and take the noise of the range's edge, not that of their own conditions.";
        out.push_back(text.str());
        text.str("");
    }
    if (c.load_factor_held > 0)
    {
        text << route << ": " << c.load_factor_held << " of " << c.states << " states are over --max_load_factor and held at it.";
        out.push_back(text.str());
        text.str("");
    }
    if (c.mostly_unmeasured > 0)
    {
        text << route << ": " << c.mostly_unmeasured << " of " << c.states << " states take less than half their source from "
             << "measured spheres; the rest is extended to other flight path angles or synthesized as a hover, so their "
             << "levels are extrapolated.";
        out.push_back(text.str());
        text.str("");
    }
    if (power.of_takeoff > 1.0)
    {
        text << std::fixed << std::setprecision(2) << route << " needs up to " << power.of_takeoff << " of the vehicle's takeoff power ("
             << power.wind << ", t = " << std::setprecision(0) << power.t << " s), by an estimate that reads low, so the "
             << "aircraft cannot hold its speeds there. limits.max_path_angle or lower ranges bound a climb.";
        out.push_back(text.str());
    }
    return out;
}

void write_points(const std::string& path, const std::vector<RoutePoint>& points, const std::vector<double>& levels,
        const char* level_name)
{
    ensure_parent_directory(path);
    std::ofstream out(path);
    out.precision(10);
    out << "name,lat,lon,weight";
    if (!levels.empty())
        out << ',' << level_name << "_db";
    out << '\n';
    for (std::size_t i = 0; i < points.size(); i++)
    {
        out << points[i].name << ',' << points[i].latitude << ',' << points[i].longitude << ',' << points[i].weight;
        if (!levels.empty())
            out << ',' << levels[i];
        out << '\n';
    }
}

void write_observers(const std::string& path, const std::vector<RoutePoint>& points, const LocalFrame& frame,
        LengthUnit unit)
{
    std::ofstream obs(path);
    obs.precision(17);
    obs << "id,x,y,z\n";
    for (std::size_t i = 0; i < points.size(); i++)
    {
        const Vec3 q = frame.to_local({points[i].latitude, points[i].longitude, 0.0});
        obs << i + 1 << ',' << q.x / unit.to_meters << ',' << q.y / unit.to_meters << ",0\n";
    }
}

// The speed changes a procedure asks the pilot for: fix legs whose target differs from the speed before,
// and the braking to the hover.
std::size_t speed_changes(const RouteProblem& p, const RouteDesign& d)
{
    std::size_t changes = 1;
    double v = p.start_speed;
    const auto to = [&](double target) {
        if (std::fabs(target - v) > 0.5 * knot)
            changes++;
        v = target;
    };
    for (const auto& f : d.fixes)
        to(f.speed);
    to(d.intercept.speed);
    to(d.approach_speed);
    return changes;
}

// A relaxation of the problem: one range end widened or one limit eased, by a step a planner can weigh.
struct Relaxation
{
    std::string what; // "approach speed range top 80 -> 83 kt"
    RouteProblem problem;
};

std::string format(const char* f, double a, double b)
{
    char s[160];
    std::snprintf(s, sizeof s, f, a, b);
    return s;
}

// The relaxations of what holds a route: the planner's range ends its coordinates sit on, and its
// limits whose margins are under 5 % of their scale.  The flight checks are not relaxed.
std::vector<Relaxation> relaxations(const RouteProblem& p, const std::vector<double>& x,
        const std::vector<RouteMargin>& margins)
{
    std::vector<Relaxation> out;
    const auto coords = route_coordinates(p);
    std::vector<std::string> done;
    for (std::size_t i = 0; i < x.size(); i++)
    {
        const auto& c = coords[i];
        if (!route_at_range_end(p, x, i))
            continue;
        const bool high = x[i] > 0.5;
        // Widening the planner's range cannot move an end that something else holds.
        if (!route_range_holder(p, x, i, high).empty())
            continue;
        const std::string tag = c.range + (c.range == "corridor" ? "" : high ? " high" : " low");
        if (std::find(done.begin(), done.end(), tag) != done.end())
            continue;
        done.push_back(tag);
        RouteProblem q = p;
        if (c.range == "corridor")
        {
            q.corridor = p.corridor * 1.1;
            out.push_back({format("corridor %.2f -> %.2f nm either side", p.corridor / 1852.0, q.corridor / 1852.0), q});
            continue;
        }
        const auto range = route_planner_range(c.range);
        if (range == nullptr)
            continue;
        RouteRange* target = &(q.*range);
        const double step = 0.1 * (target->high - target->low);
        if (high)
        {
            const double from = target->high;
            target->high += step;
            out.push_back({c.name + format(" range top %.4g -> %.4g ", from / c.to_unit, target->high / c.to_unit) + c.unit, q});
        }
        else
        {
            // A range of positive quantities (speeds, lengths, angles, rates) stays positive.
            const double from = target->low;
            target->low = std::max(target->low - step, target->low > 0.0 ? 0.5 * target->low : -1e300);
            out.push_back({c.name + format(" range bottom %.4g -> %.4g ", from / c.to_unit, target->low / c.to_unit) + c.unit, q});
        }
    }
    const auto tight = [&](const std::string& prefix) {
        for (const auto& m : margins)
            if (m.name.find(prefix) != std::string::npos && !std::isnan(m.value) && m.value / m.scale < 0.05)
                return true;
        return false;
    };
    if (!std::isnan(p.max_added_time) && tight("time added over the baseline"))
    {
        RouteProblem q = p;
        q.max_added_time += 10.0;
        out.push_back({format("added time limit %.0f -> %.0f s", p.max_added_time, q.max_added_time), q});
    }
    if (!std::isnan(p.max_time) && tight("flight time"))
    {
        RouteProblem q = p;
        q.max_time += 10.0;
        out.push_back({format("flight time limit %.0f -> %.0f s", p.max_time, q.max_time), q});
    }
    if (!std::isnan(p.min_height) && tight("height before the final approach"))
    {
        RouteProblem q = p;
        q.min_height -= 50.0 * ft2m;
        out.push_back({format("minimum height %.0f -> %.0f ft", p.min_height / ft2m, q.min_height / ft2m), q});
    }
    if (!std::isnan(p.max_path_angle) && tight("path angle"))
    {
        RouteProblem q = p;
        q.max_path_angle += deg_to_rad;
        out.push_back({format("path angle limit %.1f -> %.1f deg", p.max_path_angle * rad_to_deg, q.max_path_angle * rad_to_deg), q});
    }
    if (!std::isnan(p.max_descent_rate) && tight("descent rate"))
    {
        RouteProblem q = p;
        q.max_descent_rate += 100.0 * ft2m / 60.0;
        out.push_back({format("descent rate limit %.0f -> %.0f ft/min", p.max_descent_rate / ft2m * 60.0,
                               q.max_descent_rate / ft2m * 60.0),
                q});
    }
    for (std::size_t i = 0; i < p.protect.size(); i++)
    {
        if (!route_place_binds(margins, p.protect[i].name))
            continue;
        RouteProblem q = p;
        q.protect[i].max_increase += 1.0;
        q.protect[i].ignore_below += 1.0;
        out.push_back({"noise at " + p.protect[i].name
                        + format(" up to %+.1f -> %+.1f dB over the baseline", p.protect[i].max_increase, q.protect[i].max_increase)
                        + (p.protect[i].ignore_below > 0.0 ? format(", or under %.1f -> %.1f dB whatever the baseline",
                                                                     p.protect[i].ignore_below, q.protect[i].ignore_below)
                                                           : std::string()),
                q});
    }
    return out;
}

} // namespace

int main(int argc, char* argv[])
{
    // Everything after -- is niceops's.
    std::vector<std::string> niceops_args;
    int own = argc;
    for (int i = 1; i < argc; i++)
        if (std::string(argv[i]) == "--")
        {
            own = i;
            for (int j = i + 1; j < argc; j++)
                niceops_args.emplace_back(argv[j]);
            break;
        }

    CLI::App app {"niceops_route: search for quieter routes under the operator's and the flight checks' limits. "
                  "Everything after -- is niceops's command line for the noise (-d, -v and the physics options)."};
    std::string problem_file;
    std::string out_dir = "routes";
    std::string log_file = "log/niceops_route.log";
    app.add_option("problem", problem_file, "The route problem (JSON)")->required();
    app.add_option("-o,--output", out_dir, "Folder for the report, the finalists' procedures and tracks")->capture_default_str();
    app.add_option("-l,--log_file", log_file, "Log file")->capture_default_str();
    try
    {
        app.parse(own, argv);
    }
    catch (const CLI::ParseError& e)
    {
        return app.exit(e);
    }
    Logger::instance().set_file(log_file);
    try
    {
        const RouteProblem problem = read_route_problem(problem_file);
        auto points = read_route_points(problem.observers);
        for (const char* owned : {"-t", "--trajectory", "-o", "--output", "-b", "--observer", "--origin", "--lamax_file",
                     "--operations", "--manifest"})
            if (has(niceops_args, {owned}))
                input_error("niceops_route sets ", owned, " itself; leave it out of niceops's command line.");
        for (const auto& day : problem.weather)
            for (const char* owned : {"-t", "--trajectory", "-o", "--output", "-b", "--observer", "--origin",
                         "--lamax_file", "--operations", "--manifest", "-j", "--threads", "-d", "--database", "-v",
                         "--vehicle"})
                if (has(day.args, {owned}))
                    input_error("Route problem ", problem.path, ", weather day ", day.name, ": ", owned,
                            " is the run's, not a day's; give it after -- or leave it out.");
        const std::string vehicle_file = value_after(niceops_args, {"-v", "--vehicle"});
        if (vehicle_file.empty())
            input_error("niceops_route needs the vehicle file on niceops's command line (-v): the flight checks read it.");
        const RotorcraftPerformance vehicle = read_performance(vehicle_file);
        const auto missing = missing_overspeed_keys(vehicle);
        if (!missing.empty())
        {
            std::string keys;
            for (const auto& key : missing)
                keys += (keys.empty() ? "" : ", ") + key;
            input_error("niceops_route keeps every route within the rotor's overspeed limit, and vehicle file ", vehicle_file,
                    " does not give ", keys, ", which that check needs.");
        }
        const std::string units_text = value_after(niceops_args, {"--units"});
        const LengthUnit unit = units_text == "m" ? meters : feet;
        const auto& s = problem.search;

        // Threads: the -j given (or niceops's default), shared among the workers.
        const std::string threads_text = value_after(niceops_args, {"-j", "--threads"});
        int threads_given = 0;
        const auto [end, bad] = std::from_chars(threads_text.data(), threads_text.data() + threads_text.size(), threads_given);
        if (!threads_text.empty() && (bad != std::errc() || end != threads_text.data() + threads_text.size()))
            input_error("niceops's -j ", threads_text, " is not a number of threads.");
        const unsigned threads = tool_thread_count(threads_given);
        const std::size_t workers = s.workers > 0 ? s.workers : route_default_workers(threads);
        const unsigned worker_threads = std::max(1U, threads / static_cast<unsigned>(workers));
        const std::vector<std::string> base_args = without_threads(niceops_args);

        namespace fs = std::filesystem;
        const fs::path out(out_dir), scratch = fs::path(out_dir) / "scratch";
        fs::create_directories(scratch);
        // An earlier study's nearest route, which this one may not have.
        for (const char* stale : {"closest.json", "closest.csv", "closest_points.csv"})
            fs::remove(out / stale);
        const std::string points_file = (scratch / "points.csv").string();
        const std::string clusters_file = (scratch / "clusters.csv").string();

        // The observers at the points (and their clusters), in the frame about the landing site.
        const LocalFrame frame(problem.landing);
        const bool clustered = s.cluster_points > 0 && s.cluster_points < points.size();
        std::vector<RoutePoint> search_points = clustered ? cluster_route_points(points, s.cluster_points, s.seed) : points;
        // The protected and the reported places last in both, at their own positions (never clustered), with no weight: every
        // evaluation has their levels and no metric counts them.
        const auto guarded = place_points(problem);
        points.insert(points.end(), guarded.begin(), guarded.end());
        search_points.insert(search_points.end(), guarded.begin(), guarded.end());
        write_observers(points_file, points, frame, unit);
        if (clustered)
        {
            write_observers(clusters_file, search_points, frame, unit);
            write_points((out / "clusters.csv").string(), search_points, {}, "");
        }

        const std::size_t n = route_dimension(problem);
        std::vector<RouteWeather> days = problem.weather;
        if (days.empty())
            days.push_back({"the run's atmosphere", 1.0, {}});
        const bool lamax = problem.metric.level == RouteMetric::Level::lamax;
        const char* level_name = lamax ? "lamax" : "sel";

        // niceops needs a -t to set up with, though it reads none until a trajectory is scored: the baseline,
        // or else ten seconds flown level from the start.  Not a design, which may be unflyable where
        // others are not.
        std::vector<ProcedureState> setup_states;
        double baseline_time = not_a_number;
        std::vector<ProcedureState> baseline_states;
        if (!problem.baseline.empty())
        {
            baseline_states = fly(read_procedure(problem.baseline));
            baseline_time = baseline_states.back().t;
            setup_states = baseline_states;
        }
        else
        {
            Procedure ahead;
            ahead.start = problem.start;
            ahead.altitude = problem.start_altitude;
            ahead.speed = problem.start_speed;
            ahead.course = problem.start_course;
            ahead.ground_altitude = problem.ground_altitude;
            ProcedureSegment level;
            level.duration = 10.0;
            ahead.segments = {level};
            setup_states = fly(ahead);
        }

        // The setups: for each day, the workers at the search's points; and one at the points themselves
        // where the search scores clusters.
        struct Setup
        {
            std::size_t day = 0;
            bool full = false;
            std::size_t worker = 0;
            std::string track, level, lamax_out;
            std::vector<std::string> args;
            TrajectoryEvaluator* evaluator = nullptr;
        };
        std::vector<Setup> setups;
        for (std::size_t d = 0; d < days.size(); d++)
        {
            for (std::size_t w = 0; w < workers; w++)
            {
                Setup u;
                u.day = d;
                u.full = !clustered;
                u.worker = w;
                setups.push_back(u);
            }
            if (clustered)
            {
                Setup u;
                u.day = d;
                u.full = true;
                setups.push_back(u);
            }
        }
        char origin_lat[64], origin_lon[64];
        std::snprintf(origin_lat, sizeof origin_lat, "%.10f", problem.landing.latitude);
        std::snprintf(origin_lon, sizeof origin_lon, "%.10f", problem.landing.longitude);
        for (std::size_t i = 0; i < setups.size(); i++)
        {
            auto& u = setups[i];
            const std::string stem = (scratch / ("setup" + std::to_string(i))).string();
            u.track = stem + "_track.csv";
            u.level = stem + "_LAE.csv";
            u.lamax_out = stem + "_LAmax.csv";
            write_procedure_track(u.track, setup_states, unit);
            u.args = {"niceops"};
            u.args.insert(u.args.end(), base_args.begin(), base_args.end());
            u.args.insert(u.args.end(), days[u.day].args.begin(), days[u.day].args.end());
            const unsigned j = u.full && clustered ? threads : worker_threads;
            u.args.insert(u.args.end(), {"-j", std::to_string(j), "-t", u.track, "-o", u.level, "-b",
                                                u.full ? points_file : clusters_file, "--origin", origin_lat, origin_lon});
            if (!has(base_args, {"--ground_elevation"}) && !has(days[u.day].args, {"--ground_elevation"}))
            {
                char g[64];
                std::snprintf(g, sizeof g, "%.10g", problem.ground_altitude / unit.to_meters);
                u.args.insert(u.args.end(), {"--ground_elevation", g});
            }
            if (lamax)
                u.args.insert(u.args.end(), {"--lamax_file", u.lamax_out});
        }

        nlohmann::json report;
        int status = 0;

        // ---- The study, once every setup is up.
        const auto study = [&]() -> int {
            for (const auto& u : setups)
                if (u.evaluator->observer_count() != (u.full ? points.size() : search_points.size()))
                    input_error("niceops evaluated ", u.evaluator->observer_count(), " observers of ",
                            u.full ? points.size() : search_points.size(),
                            " points: a point outside the run's terrain or a refused row?");
            const auto start_time = std::chrono::steady_clock::now();
            const auto elapsed = [&] {
                return std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
            };
            const auto setup_for = [&](std::size_t day, bool full, std::size_t worker) -> Setup& {
                for (auto& u : setups)
                    if (u.day == day && u.full == full && (u.worker == worker || (full && clustered)))
                        return u;
                assert(false);
                return setups.front();
            };

            // Levels of states at the points (full) or the search's points, by a worker's setups.
            // Quiet unless `announce`: niceops's "Physics:" line, for the baseline (before any worker runs).
            const auto score_states = [&](const std::vector<ProcedureState>& states, bool full, std::size_t worker,
                                              bool announce = false) {
                Levels l;
                const auto& pts = full ? points : search_points;
                std::vector<double> energy(pts.size(), 0.0);
                double total = 0.0;
                for (std::size_t d = 0; d < days.size(); d++)
                {
                    Setup& use = setup_for(d, full, worker);
                    // The track's text, not its file: the levels are the file's to the bit.
                    auto levels = use.evaluator->evaluate_text(use.track, procedure_track_text(states, unit), announce);
                    l.by_day.push_back(lamax ? levels.lamax : levels.sel);
                    l.by_day_score.push_back(score_route(problem.metric, l.by_day.back(), pts));
                    const auto outside = [](const SourceCoverage& c) { return c.clamped + c.load_factor_held + c.mostly_unmeasured; };
                    if (d == 0 || outside(levels.coverage) > outside(l.coverage))
                        l.coverage = levels.coverage;
                    for (std::size_t i = 0; i < pts.size(); i++)
                        energy[i] += days[d].weight * std::pow(10.0, l.by_day.back()[i] / 10.0);
                    total += days[d].weight;
                }
                if (days.size() == 1)
                    l.combined = l.by_day.front(); // bit for bit the run's levels
                else
                {
                    l.combined.resize(pts.size());
                    for (std::size_t i = 0; i < pts.size(); i++)
                        l.combined[i] = energy[i] > 0.0 ? 10.0 * std::log10(energy[i] / total) : -1e300;
                }
                l.score = score_route(problem.metric, l.combined, pts);
                if (problem.worst_day)
                {
                    l.score.objective = -std::numeric_limits<double>::infinity();
                    for (const auto& ds : l.by_day_score)
                        l.score.objective = std::max(l.score.objective, ds.objective);
                }
                return l;
            };
            // A route flown again (MADS polls back onto a point, fixes snap, a polish starts where the
            // search ended) is the same procedure, so the same states and levels: scored once.  About a
            // fifth of the scored candidates of an allowed-fix search are repeats.
            std::mutex scores_lock;
            std::map<std::string, Levels> scores[2]; // by procedure, at the search's points and at all
            std::size_t score_hits = 0;
            const auto score_procedure = [&](const Candidate& c, bool full, std::size_t worker) {
                const std::string key = c.procedure.dump();
                {
                    std::lock_guard<std::mutex> guard(scores_lock);
                    const auto found = scores[full].find(key);
                    if (found != scores[full].end())
                    {
                        score_hits++;
                        return found->second;
                    }
                }
                Levels l = score_states(c.states, full, worker);
                std::lock_guard<std::mutex> guard(scores_lock);
                scores[full].emplace(key, l);
                return l;
            };
            const auto rescore = [&](Candidate& c) {
                if (clustered && c.feasible && !c.rescored)
                {
                    c.full = score_procedure(c, true, 0);
                    c.rescored = true;
                }
            };

            // The baseline, at the run's own log level, so its warnings are seen once.
            Levels baseline_levels;
            const auto at_places = [&](const std::vector<double>& levels) {
                return std::vector<double>(levels.end() - static_cast<std::ptrdiff_t>(guarded.size()), levels.end());
            };
            // What the protected places' limits are held against: the days combined, or each day where the
            // study is of the worst one.
            const auto held_levels = [&](const Levels& l) {
                std::vector<std::vector<double>> rows;
                if (problem.worst_day)
                    for (const auto& day : l.by_day)
                        rows.push_back(at_places(day));
                else
                    rows.push_back(at_places(l.combined));
                return rows;
            };
            // The places under a route: the baseline's level, the route's, the change and the limit; null
            // where there is none (no baseline, a place no state reaches, a place only reported).
            const auto places_json = [&](const Levels& l) {
                const bool compared = !problem.baseline.empty();
                const auto level = [](double v) { return std::fabs(v) < 1e299 ? nlohmann::json(v) : nlohmann::json(); };
                const auto entry = [&](std::size_t i, const std::vector<double>& before, const std::vector<double>& after) {
                    const double was = compared ? before[i] : not_a_number;
                    const bool both = std::fabs(was) < 1e299 && std::fabs(after[i]) < 1e299;
                    return nlohmann::json {{"baseline_db", level(was)}, {"level_db", level(after[i])},
                            {"change_db", level(both ? after[i] - was : not_a_number)}};
                };
                const auto after = at_places(l.combined);
                const auto before = compared ? at_places(baseline_levels.combined) : after;
                nlohmann::json out = nlohmann::json::array();
                for (std::size_t i = 0; i < guarded.size(); i++)
                {
                    const bool limited = i < problem.protect.size();
                    nlohmann::json e = entry(i, before, after);
                    e["name"] = guarded[i].name;
                    e["protected"] = limited;
                    // Under the worst of several days the limit is each day's.
                    if (!problem.worst_day || days.size() == 1)
                        e["limit_db"] = limited ? level(problem.protect[i].limit(before[i])) : nlohmann::json();
                    if (days.size() > 1)
                    {
                        nlohmann::json list = nlohmann::json::array();
                        for (std::size_t d = 0; d < days.size(); d++)
                        {
                            const auto now = at_places(l.by_day[d]);
                            const auto was = compared ? at_places(baseline_levels.by_day[d]) : now;
                            nlohmann::json one = entry(i, was, now);
                            one["day"] = days[d].name;
                            if (problem.worst_day)
                                one["limit_db"] = limited ? level(problem.protect[i].limit(was[i])) : nlohmann::json();
                            list.push_back(one);
                        }
                        e["by_day"] = list;
                    }
                    out.push_back(e);
                }
                return out;
            };
            // A route's score each weather day, and its change from the baseline's.
            const auto by_day_json = [&](const Levels& l) {
                nlohmann::json out = nlohmann::json::array();
                for (std::size_t d = 0; d < days.size(); d++)
                {
                    nlohmann::json e = {{"day", days[d].name}, {"weight", days[d].weight},
                            {"score", score_json(problem.metric, l.by_day_score[d])}};
                    if (!problem.baseline.empty())
                        e["change_from_baseline_db"] = l.by_day_score[d].energy_mean - baseline_levels.by_day_score[d].energy_mean;
                    out.push_back(e);
                }
                return out;
            };
            const auto change_json = [&](const RouteScore& after, double time) {
                return nlohmann::json {{"energy_mean_db", after.energy_mean - baseline_levels.score.energy_mean},
                        {"max_db", after.max - baseline_levels.score.max}, {"time_s", time - baseline_time}};
            };
            if (!problem.baseline.empty())
            {
                baseline_levels = score_states(baseline_states, true, 0, true);
                const auto baseline_margins = flown_margins(problem, baseline_states, 0, vehicle, baseline_time);
                const auto baseline_power = route_peak_power(problem, baseline_states, vehicle);
                // Its source coverage niceops has just warned of.
                for (const auto& text : route_warnings("The baseline", SourceCoverage(), baseline_power))
                    warn(text);
                for (const auto& m : baseline_margins)
                    if (m.name == "stops over the landing site" && m.value < 0.0)
                        warn("The baseline ", problem.baseline, " ends ", std::lround(m.scale - m.value),
                                " m from the landing site: changes from it are not changes to the same arrival.");
                nlohmann::json by_day = nlohmann::json::array();
                for (std::size_t d = 0; d < days.size(); d++)
                    by_day.push_back({{"day", days[d].name}, {"score", score_json(problem.metric, baseline_levels.by_day_score[d])}});
                report["baseline"] = {{"procedure", problem.baseline}, {"time_s", baseline_time},
                        {"distance_nm", path_length(baseline_states) / 1852.0},
                        {"score", score_json(problem.metric, baseline_levels.score)}, {"by_day", by_day},
                        {"track", "baseline.csv"},
                        {"margins", margins_json(baseline_margins)}, {"power", power_json(baseline_power)},
                        {"source_coverage", coverage_json(baseline_levels.coverage)}};
                fs::copy_file(problem.baseline, out / "baseline.json", fs::copy_options::overwrite_existing);
                write_procedure_track((out / "baseline.csv").string(), baseline_states, unit);
                write_points((out / "baseline_points.csv").string(), points, baseline_levels.combined, level_name);
                std::printf("Baseline %s: %.2f dB energy mean, %.2f dB max, %.0f s\n", problem.baseline.c_str(),
                        baseline_levels.score.energy_mean, baseline_levels.score.max, baseline_time);
            }
            // Quiet from here, and loud again however study() ends: a refusal thrown by a candidate's run
            // (no humidity for the spectral path, say) must reach the user.
            const LogLevel saved = detail::min_level;
            Logger::instance().set_level(LogLevel::fatal);
            struct Restore
            {
                LogLevel level;
                ~Restore()
                {
                    Logger::instance().set_level(level);
                }
            } restore {saved};

            // ---- Evaluating a candidate: pure, so workers take candidates side by side.
            const auto rejected_name = [](const std::vector<RouteMargin>& margins) -> std::string {
                const RouteMargin* worst = nullptr;
                for (const auto& m : margins)
                    if (!std::isnan(m.value) && (worst == nullptr || m.value / m.scale < worst->value / worst->scale))
                        worst = &m;
                if (worst == nullptr)
                    return "";
                // Leg numbers apart, one name per kind of constraint.
                std::string name = worst->name;
                if (name.rfind("leg ", 0) == 0)
                    name = "leg" + name.substr(name.find(' ', 4));
                const auto at = name.find(", leg ");
                if (at != std::string::npos)
                    name = name.substr(0, at) + ", a leg" + name.substr(name.find(' ', at + 6));
                // The final course's bearing apart too.
                const auto bearing = name.find(" (");
                if (bearing != std::string::npos && name.find(" deg)", bearing) != std::string::npos)
                    name = name.substr(0, bearing);
                return name;
            };
            const auto smallest = [](const std::vector<RouteMargin>& margins) {
                double m = not_a_number;
                for (const auto& r : margins)
                    if (!std::isnan(r.value))
                        m = std::isnan(m) ? r.value / r.scale : std::min(m, r.value / r.scale);
                return m;
            };
            // A design checked and, where feasible, scored at the search's points.
            const auto assess = [&](Candidate& c, const RouteProblem& p, double moved, std::size_t worker) {
                const auto pre = prescreen(p, c.design, vehicle, baseline_time);
                if (!feasible(pre))
                {
                    c.prescreened_out = true;
                    c.margins = pre;
                    c.rejected = rejected_name(pre);
                    c.key = infeasible_key + 1.0e3 * violation(pre) + 1.0e3 * moved;
                    c.margin = smallest(pre);
                    return;
                }
                std::size_t final_segment = 0;
                try
                {
                    const auto proc = route_procedure(p, c.design);
                    c.procedure = proc.json;
                    c.states = fly(read_procedure(c.procedure, "candidate " + std::to_string(worker)));
                    final_segment = proc.final_segment;
                }
                catch (const std::exception& e)
                {
                    c.failure = e.what();
                    const std::string& what = c.failure;
                    c.rejected = "unflyable: "
                            + (what.find("circles its fix") != std::string::npos      ? std::string("circles a fix")
                                    : what.find("passes its fix") != std::string::npos ? std::string("misses the final course")
                                    : what.find("not its alt") != std::string::npos    ? std::string("misses a fix's altitude")
                                    : what.find("not its to_speed") != std::string::npos ? std::string("misses a fix's speed")
                                    : what.find("below the ground") != std::string::npos ? std::string("below the ground")
                                                                                         : std::string("other"));
                    // A speed missed is ranked by how far, as the prescreen's "speed change" margin is.
                    if (const auto* missed = dynamic_cast<const SpeedMissed*>(&e))
                    {
                        c.margin = missed->margin / route_speed_change_scale;
                        c.key = infeasible_key + 1.0e3 * -c.margin + 1.0e3 * moved;
                    }
                    else
                        c.key = infeasible_key + 1.0e4 + 1.0e3 * moved;
                    return;
                }
                c.margins = pre;
                const auto flown = flown_margins(p, c.states, final_segment, vehicle, baseline_time);
                c.margins.insert(c.margins.end(), flown.begin(), flown.end());
                c.margin = smallest(c.margins);
                if (!feasible(c.margins))
                {
                    c.rejected = rejected_name(c.margins);
                    c.key = infeasible_key + 1.0e3 * violation(c.margins) + 1.0e3 * moved;
                    return;
                }
                c.levels = score_procedure(c, !clustered, worker);
                if (!p.protect.empty())
                {
                    const auto noise = protected_margins(p, held_levels(c.levels), held_levels(baseline_levels));
                    c.margins.insert(c.margins.end(), noise.begin(), noise.end());
                    c.margin = smallest(c.margins);
                    if (!feasible(noise))
                    {
                        c.too_loud = true;
                        c.rejected = rejected_name(noise);
                        c.key = route_too_loud_key(violation(noise)) + 1.0e3 * moved;
                        return;
                    }
                }
                c.feasible = true;
                c.key = route_key(problem.metric, c.levels.score.objective, search_points) + 1.0e2 * moved;
            };
            const auto evaluate = [&](const std::vector<double>& raw, const RouteProblem& p, std::size_t worker) {
                Candidate c;
                double moved = 0.0;
                c.x = clip(raw, moved);
                c.fix_sequence = p.fix_sequence;
                c.design = decode_route(p, c.x);
                assess(c, p, moved, worker);
                return c;
            };
            // fn(i, worker) for i in [0, count), side by side on the workers; the first exception is rethrown.
            const auto side_by_side = [&](std::size_t count, const std::function<void(std::size_t, std::size_t)>& fn) {
                std::atomic<std::size_t> next {0};
                std::exception_ptr failure;
                std::mutex failure_lock;
                const auto work = [&](std::size_t worker) {
                    for (std::size_t i = next++; i < count; i = next++)
                    {
                        try
                        {
                            fn(i, worker);
                        }
                        catch (...)
                        {
                            std::lock_guard<std::mutex> lock(failure_lock);
                            if (!failure)
                                failure = std::current_exception();
                        }
                    }
                };
                const std::size_t used = std::min(workers, count);
                std::vector<std::thread> pool;
                for (std::size_t w = 1; w < used; w++)
                    pool.emplace_back(work, w);
                work(0);
                for (auto& t : pool)
                    t.join();
                if (failure)
                    std::rethrow_exception(failure);
            };
            // A batch, side by side, returned in the batch's order, each candidate under its own problem.
            const auto evaluate_each = [&](const std::vector<std::vector<double>>& xs,
                                               const std::vector<const RouteProblem*>& ps) {
                std::vector<Candidate> batch(xs.size());
                side_by_side(xs.size(), [&](std::size_t i, std::size_t worker) { batch[i] = evaluate(xs[i], *ps[i], worker); });
                return batch;
            };
            const auto evaluate_all = [&](const std::vector<std::vector<double>>& xs, const RouteProblem& p) {
                return evaluate_each(xs, std::vector<const RouteProblem*>(xs.size(), &p));
            };

            std::size_t evaluated = 0, screened = 0, unflyable = 0, infeasible = 0, too_loud = 0, scored = 0;
            std::map<std::string, std::size_t> rejected_by;
            // history.csv, written as the study goes (the MCP server counts its rows for progress, and reads
            // it after stopping a run): each row is one write, so a killed run leaves whole rows.  Only this
            // thread records; the workers evaluate.
            std::ofstream history(out / "history.csv");
            history.precision(10);
            // The seed column only where there are several (a one-seed history is as before).
            const bool by_seed = s.seeds > 1;
            history << "evaluation,seconds,restart,phase,key,feasible,objective,energy_mean_db,best_objective"
                    << (by_seed ? ",seed\n" : "\n") << std::flush;
            // Every feasible candidate within the study's own limits, which is what the stages after the
            // search choose from; one evaluated under looser limits (a relaxation's, a front limit past
            // max_added_time) is feasible there, not here, and stays out (PolishJob::kept).
            std::vector<Candidate> archive;
            Candidate least; // the lowest key under those limits, feasible or not (for a start when none is)
            bool have_least = false;
            double search_best = std::numeric_limits<double>::infinity();
            // The feasible candidates go to `kept`: the archive, or for a batch under looser limits than the
            // study's its own list, or none.
            const auto record = [&](const std::vector<Candidate>& batch, std::size_t restart, const std::string& phase,
                                        std::size_t seed_index, std::vector<Candidate>* kept) {
                for (const auto& c : batch)
                {
                    evaluated++;
                    if (c.prescreened_out)
                        screened++;
                    else if (!c.failure.empty())
                        unflyable++;
                    else if (c.too_loud)
                        too_loud++;
                    else if (!c.feasible)
                        infeasible++;
                    else
                        scored++;
                    if (!c.feasible && !c.rejected.empty())
                        rejected_by[c.rejected]++;
                    if (c.feasible && phase == "search")
                        search_best = std::min(search_best, c.levels.score.objective);
                    history << evaluated << ',' << elapsed() << ',' << restart + 1 << ',' << phase << ',' << c.key << ','
                            << (c.feasible ? 1 : 0) << ',' << (c.feasible ? c.levels.score.objective : not_a_number) << ','
                            << (c.feasible ? c.levels.score.energy_mean : not_a_number) << ',' << search_best;
                    if (by_seed)
                        history << ',' << seed_index + 1;
                    history << '\n' << std::flush;
                    if (kept == &archive && (!have_least || c.key < least.key))
                    {
                        least = c;
                        have_least = true;
                    }
                    if (c.feasible && kept != nullptr)
                    {
                        kept->push_back(c);
                        kept->back().phase = phase;
                        kept->back().restart = restart;
                    }
                }
            };
            const auto outcomes = [](const std::vector<Candidate>& batch) {
                std::vector<RouteOutcome> o;
                for (const auto& c : batch)
                    o.push_back({c.key, c.feasible, c.feasible ? c.levels.score.objective : 0.0, c.margin});
                return o;
            };
            // MADS polishes, each from a candidate under a problem (the study's, or one relaxed or
            // tightened): the best feasible candidate each finds, its start included where it is feasible
            // there.  Several run side by side, their polls pooled into one batch a round; each sees only
            // its own outcomes, so each finds what it would alone.
            struct PolishJob
            {
                const Candidate* from;
                RouteProblem problem;
                std::size_t budget;
                std::string phase;
                std::uint32_t seed;
                std::vector<bool> frozen;
                double poll = 1.0 / 16.0;
                std::map<std::string, std::size_t>* rejected = nullptr; // where given, what rejected its candidates
                // Where its feasible candidates go: the archive, unless `problem` is looser than the study's.
                std::vector<Candidate>* kept;
            };
            const auto polish_all = [&](std::vector<PolishJob> jobs) {
                struct Live
                {
                    RouteProblem p;
                    std::unique_ptr<RouteOptimizer> mads;
                    Candidate best;
                    std::size_t used = 1;
                    bool done = false;
                };
                std::vector<Live> live(jobs.size());
                std::vector<std::vector<double>> starts;
                std::vector<const RouteProblem*> start_problems;
                for (std::size_t j = 0; j < jobs.size(); j++)
                {
                    // A route on a held fix sequence stays on it, what does not move it frozen.
                    RouteProblem& p = live[j].p;
                    p = jobs[j].problem;
                    if (p.fix_sequence.empty() && !jobs[j].from->fix_sequence.empty())
                        p.fix_sequence = jobs[j].from->fix_sequence;
                    if (!p.fix_sequence.empty() && jobs[j].frozen.empty())
                        jobs[j].frozen = route_dead_coordinates(p);
                    // From the problem the candidate was found on: its coordinates mean what they did there
                    // (on a held sequence the final length's range is that sequence's, route_final_range).
                    RouteProblem origin = problem;
                    origin.fix_sequence = jobs[j].from->fix_sequence;
                    starts.push_back(route_reencode(origin, p, jobs[j].from->x));
                    start_problems.push_back(&p);
                }
                const auto started = evaluate_each(starts, start_problems);
                for (std::size_t j = 0; j < jobs.size(); j++)
                {
                    std::vector<Candidate> one {started[j]};
                    record(one, 0, jobs[j].phase, 0, jobs[j].kept);
                    live[j].best = started[j];
                    live[j].mads = make_route_polish(n, starts[j], started[j].key, jobs[j].poll, jobs[j].seed,
                            std::move(jobs[j].frozen));
                    live[j].done = live[j].used >= jobs[j].budget || live[j].mads->converged();
                }
                while (true)
                {
                    std::vector<std::vector<double>> pooled;
                    std::vector<const RouteProblem*> pooled_problems;
                    std::vector<std::pair<std::size_t, std::size_t>> span(jobs.size(), {0, 0});
                    std::vector<bool> last(jobs.size(), false);
                    for (std::size_t j = 0; j < jobs.size(); j++)
                    {
                        span[j] = {pooled.size(), pooled.size()};
                        if (live[j].done)
                            continue;
                        auto asked = live[j].mads->ask();
                        last[j] = live[j].used + asked.size() >= jobs[j].budget;
                        if (live[j].used + asked.size() > jobs[j].budget)
                            asked.resize(jobs[j].budget - live[j].used);
                        pooled.insert(pooled.end(), asked.begin(), asked.end());
                        pooled_problems.insert(pooled_problems.end(), asked.size(), &live[j].p);
                        span[j].second = pooled.size();
                    }
                    if (pooled.empty())
                        break;
                    const auto all = evaluate_each(pooled, pooled_problems);
                    for (std::size_t j = 0; j < jobs.size(); j++)
                    {
                        Live& l = live[j];
                        if (l.done)
                            continue;
                        const std::vector<std::vector<double>> asked(pooled.begin() + span[j].first, pooled.begin() + span[j].second);
                        const std::vector<Candidate> batch(all.begin() + span[j].first, all.begin() + span[j].second);
                        l.used += batch.size();
                        if (jobs[j].rejected != nullptr)
                            for (const auto& c : batch)
                                if (!c.feasible && !c.rejected.empty())
                                    (*jobs[j].rejected)[c.rejected]++;
                        for (const auto& c : batch)
                            if (c.feasible ? !l.best.feasible || c.levels.score.objective < l.best.levels.score.objective
                                           : !l.best.feasible && c.key < l.best.key)
                                l.best = c;
                        record(batch, 0, jobs[j].phase, 0, jobs[j].kept);
                        if (last[j])
                        {
                            l.done = true;
                            continue;
                        }
                        l.mads->tell(asked, outcomes(batch));
                        l.done = l.mads->converged();
                    }
                }
                std::vector<Candidate> found;
                for (auto& l : live)
                    found.push_back(std::move(l.best));
                return found;
            };
            const auto polish = [&](const Candidate& from, const RouteProblem& given, std::size_t budget,
                                        const std::string& phase, std::uint32_t seed, std::vector<Candidate>* kept) {
                return polish_all({PolishJob {&from, given, budget, phase, seed, {}, 1.0 / 16.0, nullptr, kept}}).front();
            };

            // ---- The search: search.seeds independent searches, each with the whole budget, their
            // asks pooled into one batch so the workers stay busy (a MADS poll is 2n points, and a
            // batch's last candidates leave workers idle).
            const std::size_t budget = route_budget(problem);
            struct Seeded
            {
                RouteProblem problem;
                std::unique_ptr<RouteOptimizer> optimizer;
                std::size_t restart = 0, generation = 0, asks = 0, evaluated = 0;
                double best = std::numeric_limits<double>::infinity();
                bool done = false;
            };
            std::vector<Seeded> seeded(s.seeds);
            for (std::size_t k = 0; k < s.seeds; k++)
            {
                seeded[k].problem = problem;
                seeded[k].problem.search.seed = s.seed + 104729U * static_cast<std::uint32_t>(k);
                seeded[k].optimizer = make_route_optimizer(seeded[k].problem, n, k);
            }
            const bool by_sequence = route_searches_by_sequence(problem);
            std::size_t search_evaluated = 0;
            nlohmann::json sequences = nlohmann::json::array();
            while (!by_sequence)
            {
                std::vector<std::vector<double>> pooled;
                std::vector<std::pair<std::size_t, std::size_t>> span(s.seeds, {0, 0}); // each seed's [from, to)
                std::vector<bool> last(s.seeds, false);
                for (std::size_t k = 0; k < s.seeds; k++)
                {
                    Seeded& q = seeded[k];
                    span[k] = {pooled.size(), pooled.size()};
                    if (q.done)
                        continue;
                    auto asked = q.optimizer->ask();
                    last[k] = q.evaluated + asked.size() >= budget;
                    if (q.evaluated + asked.size() > budget)
                        asked.resize(budget - q.evaluated);
                    pooled.insert(pooled.end(), asked.begin(), asked.end());
                    span[k].second = pooled.size();
                }
                if (pooled.empty())
                    break;
                const auto all = evaluate_all(pooled, problem);
                search_evaluated += all.size();
                for (std::size_t k = 0; k < s.seeds; k++)
                {
                    Seeded& q = seeded[k];
                    if (q.done)
                        continue;
                    const std::vector<std::vector<double>> asked(pooled.begin() + span[k].first, pooled.begin() + span[k].second);
                    const std::vector<Candidate> batch(all.begin() + span[k].first, all.begin() + span[k].second);
                    q.evaluated += batch.size();
                    std::size_t ok = 0;
                    for (const auto& c : batch)
                    {
                        ok += c.feasible ? 1 : 0;
                        if (c.feasible)
                            q.best = std::min(q.best, c.levels.score.objective);
                    }
                    record(batch, q.restart, "search", k, &archive);
                    q.asks++;
                    q.generation++;
                    if (asked.size() > 1 || q.asks % 20 == 0 || last[k])
                        std::fprintf(stderr, "%srestart %zu, generation %zu: %zu of %zu feasible, best %.3f, %s, %zu of %zu evaluated, %.0f s\n",
                                s.seeds > 1 ? ("seed " + std::to_string(k + 1) + ", ").c_str() : "", q.restart + 1,
                                q.generation, ok, asked.size(), q.best, q.optimizer->state().c_str(), q.evaluated, budget,
                                elapsed());
                    if (last[k])
                    {
                        q.done = true;
                        continue;
                    }
                    q.optimizer->tell(asked, outcomes(batch));
                    if (q.optimizer->converged())
                    {
                        q.restart++;
                        q.generation = 0;
                        q.optimizer = make_route_optimizer(q.problem, n, q.restart + k);
                    }
                }
            }
            // ---- search.by_sequence: a search on each fix sequence (its fixes held, what does not move
            // its route frozen) from its own start, route_sequence_start, and each seed a search per
            // sequence.  The budget, seeds x the search's, is shared by successive halving: each round has
            // an equal share of it, split among the searches still on; after it the better half (by best
            // key) goes on.  The last round has one search.
            if (by_sequence)
            {
                const auto all = route_fix_sequences(problem);
                struct Arm
                {
                    std::size_t q, k;
                    RouteProblem p;
                    std::vector<double> start;
                    std::vector<bool> frozen;
                    std::unique_ptr<RouteOptimizer> optimizer;
                    std::uint32_t seed;
                    std::size_t restart = 0, evaluated = 0, rounds = 0;
                    Candidate best;
                    bool have = false;
                    std::map<std::string, std::size_t> rejected;
                };
                std::vector<Arm> arms;
                std::vector<bool> possible(all.size(), false);
                for (std::size_t q = 0; q < all.size(); q++)
                {
                    RouteProblem fixed = problem;
                    fixed.fix_sequence = all[q];
                    while (fixed.fix_sequence.size() < problem.fixes)
                        fixed.fix_sequence.push_back(fixed.fix_sequence.back());
                    if (!route_sequence_possible(fixed))
                        continue;
                    possible[q] = true;
                    for (std::size_t k = 0; k < s.seeds; k++)
                    {
                        Arm a;
                        a.q = q;
                        a.k = k;
                        a.p = fixed;
                        a.start = route_sequence_start(fixed);
                        a.frozen = route_dead_coordinates(fixed);
                        a.seed = seeded[k].problem.search.seed + 13001U * static_cast<std::uint32_t>(q + 1);
                        a.optimizer = make_route_search_from(n, a.start, a.seed, a.frozen);
                        arms.push_back(std::move(a));
                    }
                }
                std::vector<std::size_t> on(arms.size());
                for (std::size_t i = 0; i < on.size(); i++)
                    on[i] = i;
                std::size_t rounds = 1;
                while ((std::size_t {1} << (rounds - 1)) < arms.size())
                    rounds++;
                const std::size_t total = budget * s.seeds;
                for (std::size_t r = 0; r < rounds && !on.empty(); r++)
                {
                    // This round's share each, on top of what the search has had.
                    const std::size_t share = std::max<std::size_t>(total / rounds / on.size(), 1);
                    std::vector<std::size_t> cap(arms.size(), 0);
                    for (const auto i : on)
                    {
                        cap[i] = arms[i].evaluated + share;
                        arms[i].rounds = r + 1;
                    }
                    while (true)
                    {
                        std::vector<std::vector<double>> pooled;
                        std::vector<const RouteProblem*> problems;
                        std::vector<std::pair<std::size_t, std::size_t>> span(arms.size(), {0, 0});
                        for (const auto i : on)
                        {
                            Arm& a = arms[i];
                            span[i] = {pooled.size(), pooled.size()};
                            if (a.evaluated >= cap[i])
                                continue;
                            auto asked = a.optimizer->ask();
                            if (a.evaluated + asked.size() > cap[i])
                                asked.resize(cap[i] - a.evaluated);
                            pooled.insert(pooled.end(), asked.begin(), asked.end());
                            problems.insert(problems.end(), asked.size(), &a.p);
                            span[i].second = pooled.size();
                        }
                        if (pooled.empty())
                            break;
                        const auto batch_all = evaluate_each(pooled, problems);
                        search_evaluated += batch_all.size();
                        for (const auto i : on)
                        {
                            Arm& a = arms[i];
                            if (span[i].first == span[i].second)
                                continue;
                            const std::vector<std::vector<double>> asked(pooled.begin() + span[i].first, pooled.begin() + span[i].second);
                            const std::vector<Candidate> batch(batch_all.begin() + span[i].first, batch_all.begin() + span[i].second);
                            a.evaluated += batch.size();
                            seeded[a.k].evaluated += batch.size();
                            for (const auto& c : batch)
                            {
                                if (!c.feasible && !c.rejected.empty())
                                    a.rejected[c.rejected]++;
                                if (!a.have || c.key < a.best.key)
                                {
                                    a.best = c;
                                    a.have = true;
                                }
                                if (c.feasible)
                                    seeded[a.k].best = std::min(seeded[a.k].best, c.levels.score.objective);
                            }
                            record(batch, a.restart, "search", a.k, &archive);
                            if (a.evaluated >= cap[i])
                                continue; // a partial poll: not told, and the search goes on from here next round
                            a.optimizer->tell(asked, outcomes(batch));
                            if (a.optimizer->converged())
                            {
                                // Again from its best, polled wide.
                                a.restart++;
                                a.optimizer = make_route_search_from(n, a.have ? a.best.x : a.start,
                                        a.seed + static_cast<std::uint32_t>(a.restart), a.frozen);
                            }
                        }
                    }
                    std::stable_sort(on.begin(), on.end(), [&](std::size_t a, std::size_t b) {
                        const double ka = arms[a].have ? arms[a].best.key : std::numeric_limits<double>::infinity();
                        const double kb = arms[b].have ? arms[b].best.key : std::numeric_limits<double>::infinity();
                        return ka < kb;
                    });
                    std::string line;
                    for (const auto i : on)
                    {
                        std::string names;
                        for (const auto f : all[arms[i].q])
                            names += (names.empty() ? "" : "-") + problem.allowed[f].first;
                        line += (line.empty() ? "" : ", ") + names
                                + (s.seeds > 1 ? "/" + std::to_string(arms[i].k + 1) : std::string())
                                + (arms[i].have && arms[i].best.feasible ? format(" %.3f", arms[i].best.levels.score.objective, 0.0)
                                                                         : std::string(" none"));
                    }
                    std::fprintf(stderr, "by sequence, round %zu of %zu, %zu each: %s; %.0f s\n", r + 1, rounds, share,
                            line.c_str(), elapsed());
                    on.resize((on.size() + 1) / 2);
                }
                for (std::size_t q = 0; q < all.size(); q++)
                {
                    std::string names;
                    for (const auto i : all[q])
                        names += (names.empty() ? "" : ", ") + problem.allowed[i].first;
                    if (!possible[q])
                    {
                        const std::string why = problem.allowed[all[q].back()].first
                                + " is never behind the final approach fix: it is the intercept, and lies too far along the final course";
                        sequences.push_back({{"fixes", names}, {"feasible", false}, {"skipped", why}});
                        continue;
                    }
                    // The sequence's best over its seeds, and how far its searches went.
                    const Arm* b = nullptr;
                    std::size_t used = 0, reached = 0;
                    std::map<std::string, std::size_t> rejected;
                    for (const auto& a : arms)
                        if (a.q == q)
                        {
                            used += a.evaluated;
                            reached = std::max(reached, a.rounds);
                            for (const auto& [why, count] : a.rejected)
                                rejected[why] += count;
                            if (a.have && (b == nullptr || a.best.key < b->best.key))
                                b = &a;
                        }
                    nlohmann::json e = {{"fixes", names}, {"feasible", b != nullptr && b->best.feasible},
                            {"evaluations", used}, {"rounds", reached}};
                    if (b != nullptr && b->best.feasible)
                        e["objective"] = b->best.levels.score.objective;
                    else if (b != nullptr && !b->best.margins.empty())
                        e["tightest"] = margins_json(b->best.margins)[0];
                    e["rejected_by"] = rejected;
                    sequences.push_back(e);
                }
            }
            const double search_seconds = elapsed();
            const std::size_t restart = seeded.front().restart;

            // ---- With allowed fixes, every sequence of them: the free fixes held on the sequence, the
            // rest polished from the search's best (its altitudes, speeds and final approach).
            if (!problem.allowed.empty() && s.enumerate_fixes && !by_sequence && (!archive.empty() || have_least))
            {
                // From the search's best feasible route, or where it found none (each sequence may hold
                // what the search's snapping kept missing), from its least infeasible one, polled wider.
                const auto all = route_fix_sequences(problem);
                const Candidate* from = archive.empty() ? &least : &archive.front();
                for (const auto& c : archive)
                    if (c.levels.score.objective < from->levels.score.objective)
                        from = &c;
                const Candidate seed_route = *from;
                const double sequence_poll = archive.empty() ? 0.25 : 1.0 / 16.0;
                // Each sequence polished with what does not move its route frozen (route_dead_coordinates),
                // its final lengths those its intercept allows (route_final_range); one no final allows is
                // not searched.
                std::vector<PolishJob> jobs;
                std::vector<std::size_t> searched; // the job of each sequence, or all.size() where skipped
                std::vector<std::map<std::string, std::size_t>> sequence_rejected(all.size());
                for (std::size_t q = 0; q < all.size(); q++)
                {
                    RouteProblem fixed = problem;
                    // A sequence shorter than the free fixes repeats its last fix, which is flown once.
                    fixed.fix_sequence = all[q];
                    while (fixed.fix_sequence.size() < problem.fixes)
                        fixed.fix_sequence.push_back(fixed.fix_sequence.back());
                    if (!route_sequence_possible(fixed))
                    {
                        searched.push_back(all.size());
                        continue;
                    }
                    searched.push_back(jobs.size());
                    jobs.push_back({&seed_route, fixed, s.sequence_evaluations, "fix sequence",
                            s.seed + 13001U + static_cast<std::uint32_t>(q), route_dead_coordinates(fixed), sequence_poll,
                            &sequence_rejected[q], &archive});
                }
                const auto polished = polish_all(std::move(jobs));
                for (std::size_t q = 0; q < all.size(); q++)
                {
                    std::string names;
                    for (const auto i : all[q])
                        names += (names.empty() ? "" : ", ") + problem.allowed[i].first;
                    if (searched[q] == all.size())
                    {
                        const std::string why = problem.allowed[all[q].back()].first
                                + " is never behind the final approach fix: it is the intercept, and lies too far along the final course";
                        sequences.push_back({{"fixes", names}, {"feasible", false}, {"skipped", why}});
                        std::fprintf(stderr, "fix sequence %s: skipped, %s\n", names.c_str(), why.c_str());
                        continue;
                    }
                    const Candidate& c = polished[searched[q]];
                    nlohmann::json e = {{"fixes", names}, {"feasible", c.feasible}};
                    if (c.feasible)
                        e["objective"] = c.levels.score.objective;
                    else if (!c.margins.empty())
                        e["tightest"] = margins_json(c.margins)[0];
                    e["rejected_by"] = sequence_rejected[q];
                    sequences.push_back(e);
                    std::fprintf(stderr, "fix sequence %s: %s, %.0f s\n", names.c_str(),
                            c.feasible ? format("%.3f", c.levels.score.objective, 0.0).c_str() : "none feasible", elapsed());
                }
            }

            // ---- Where routes can be flown and every one is too loud at a protected place, the nearest to its
            // limits polished: it may come to hold them, and else is the report's `closest`.
            if (archive.empty() && have_least && least.too_loud && s.polish > 0)
            {
                const Candidate from = least;
                polish(from, problem, s.polish, "polish", s.seed + 7001U, &archive);
                std::fprintf(stderr, "polished the nearest to the protected places' limits: %s, %.0f s\n",
                        archive.empty() ? "none holds them" : "found", elapsed());
            }

            // ---- How well the clusters rank: 30 candidates spread over the search's scores, rescored at
            // the points themselves (rank correlation, and the spread of the difference).
            nlohmann::json cluster_check;
            if (clustered && archive.size() >= 5)
            {
                std::vector<std::size_t> order(archive.size());
                for (std::size_t i = 0; i < order.size(); i++)
                    order[i] = i;
                std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
                    return archive[a].levels.score.objective < archive[b].levels.score.objective;
                });
                const std::size_t m = std::min<std::size_t>(30, order.size());
                std::vector<double> a, b;
                std::ofstream cc(out / "cluster_check.csv");
                cc.precision(10);
                cc << "clusters_objective,points_objective\n";
                for (std::size_t i = 0; i < m; i++)
                {
                    Candidate& c = archive[order[i * (order.size() - 1) / std::max<std::size_t>(m - 1, 1)]];
                    rescore(c);
                    a.push_back(c.levels.score.objective);
                    b.push_back(c.full.score.objective);
                    cc << a.back() << ',' << b.back() << '\n';
                }
                const auto ranks = [](const std::vector<double>& v) {
                    std::vector<std::size_t> o(v.size());
                    for (std::size_t i = 0; i < o.size(); i++)
                        o[i] = i;
                    std::stable_sort(o.begin(), o.end(), [&](std::size_t x, std::size_t y) { return v[x] < v[y]; });
                    std::vector<double> r(v.size());
                    for (std::size_t i = 0; i < o.size(); i++)
                        r[o[i]] = static_cast<double>(i);
                    return r;
                };
                const auto ra = ranks(a), rb = ranks(b);
                double d2 = 0.0, mean = 0.0;
                for (std::size_t i = 0; i < m; i++)
                {
                    d2 += (ra[i] - rb[i]) * (ra[i] - rb[i]);
                    mean += b[i] - a[i];
                }
                mean /= static_cast<double>(m);
                double spread = 0.0;
                for (std::size_t i = 0; i < m; i++)
                    spread += (b[i] - a[i] - mean) * (b[i] - a[i] - mean);
                const double md = static_cast<double>(m);
                cluster_check = {{"candidates", m}, {"rank_correlation", 1.0 - 6.0 * d2 / (md * (md * md - 1.0))},
                        {"mean_difference", mean}, {"rms_difference_about_mean", std::sqrt(spread / md)}};
                std::fprintf(stderr, "clusters against the points: rank correlation %.4f, rms %.3f about %+.3f\n",
                        cluster_check["rank_correlation"].get<double>(), std::sqrt(spread / md), mean);
            }

            // ---- The distinct routes: the best, then each next best far enough from every one taken.
            const auto distinct = [&](std::vector<const Candidate*> pool, std::size_t count, bool full) {
                std::stable_sort(pool.begin(), pool.end(), [&](const Candidate* a, const Candidate* b) {
                    const double oa = full ? a->best_levels().score.objective : a->levels.score.objective;
                    const double ob = full ? b->best_levels().score.objective : b->levels.score.objective;
                    return oa < ob;
                });
                std::vector<const Candidate*> taken;
                for (const auto* c : pool)
                {
                    if (taken.size() >= count)
                        break;
                    bool apart = true;
                    for (const auto* t : taken)
                        apart = apart && route_distance(c->states, t->states) >= s.separation;
                    if (apart)
                        taken.push_back(c);
                }
                return taken;
            };
            std::vector<Candidate> families;
            // Every other route scored at the points themselves and within the study's own limits: the
            // finalists and the front are chosen from these too, since the clusters' order, and a polish by it,
            // can leave a quieter one behind.
            std::vector<Candidate> known;
            std::size_t field_size = 0;
            {
                std::vector<const Candidate*> pool;
                for (const auto& c : archive)
                    pool.push_back(&c);
                const std::size_t count = s.polish > 0 || clustered ? s.finalists + 2 : s.finalists;
                if (!clustered)
                    for (const auto* c : distinct(pool, count, false))
                        families.push_back(*c);
                else
                {
                    // The clusters rank with a bias of tenths of a decibel that varies across the routes
                    // (cluster_check), enough to drop the best family before it is ever scored at the points:
                    // a field three times as wide, and each fix sequence's best, rescored there, and the
                    // families taken from it by those scores.
                    std::vector<Candidate> field;
                    for (const auto* c : distinct(pool, 3 * count, false))
                        field.push_back(*c);
                    std::map<std::vector<std::size_t>, const Candidate*> by_sequence;
                    for (const auto& c : archive)
                        if (!c.fix_sequence.empty())
                        {
                            auto& b = by_sequence[c.fix_sequence];
                            if (b == nullptr || c.levels.score.objective < b->levels.score.objective)
                                b = &c;
                        }
                    for (const auto& [sequence, c] : by_sequence)
                    {
                        bool have = false;
                        for (const auto& f : field)
                            have = have || f.procedure == c->procedure;
                        if (!have)
                            field.push_back(*c);
                    }
                    for (auto& c : field)
                        rescore(c);
                    field_size = field.size();
                    std::vector<const Candidate*> ranked;
                    for (const auto& c : field)
                        ranked.push_back(&c);
                    for (const auto* c : distinct(ranked, count, true))
                        families.push_back(*c);
                    known = std::move(field);
                }
            }
            // Each polished (side by side), and rescored at the points themselves.
            if (s.polish > 0 && !families.empty())
            {
                std::vector<PolishJob> jobs;
                for (std::size_t f = 0; f < families.size(); f++)
                    jobs.push_back({&families[f], problem, s.polish, "polish", s.seed + 7001U + static_cast<std::uint32_t>(f),
                            {}, 1.0 / 16.0, nullptr, &archive});
                auto polished = polish_all(std::move(jobs));
                for (std::size_t f = 0; f < families.size(); f++)
                {
                    families[f] = std::move(polished[f]);
                    std::fprintf(stderr, "polished route %zu: %.3f, %.0f s\n", f + 1, families[f].levels.score.objective, elapsed());
                }
            }
            for (auto& family : families)
                rescore(family);
            for (const auto& c : archive)
                if (c.rescored) // the cluster check's
                    known.push_back(c);
            const auto choose_finalists = [&](std::initializer_list<const std::vector<Candidate>*> lists) {
                std::vector<const Candidate*> pool;
                for (const auto* list : lists)
                    for (const auto& c : *list)
                        pool.push_back(&c);
                std::vector<Candidate> out;
                for (const auto* c : distinct(pool, s.finalists, true))
                    out.push_back(*c);
                return out;
            };
            std::vector<Candidate> finalists = choose_finalists({&families, &known});

            // ---- The control: the best route polished on under the study's own limits, with the budget each
            // relaxation gets.  Where it finds a better route, that is the best route; each relaxation starts from
            // it, and is measured against it, so a gain is the relaxation's and not further polish.
            double control_gain = 0.0;
            const auto run_control = [&] {
                if (finalists.empty() || s.sensitivity == 0)
                    return;
                Candidate control = polish(finalists.front(), problem, s.sensitivity, "sensitivity", s.seed + 9001U, &archive);
                rescore(control);
                control_gain = control.best_levels().score.objective - finalists.front().best_levels().score.objective;
                if (control.feasible && control_gain < 0.0)
                    finalists.front() = control;
                std::fprintf(stderr, "polish continued: %+.3f, %.0f s\n", control_gain, elapsed());
            };
            run_control();

            // ---- The noise-time front's routes.
            std::vector<std::pair<std::string, Candidate>> front_limits;
            if (std::isfinite(baseline_time) && !archive.empty())
            {
                std::vector<const Candidate*> pool;
                for (const auto& c : archive)
                    pool.push_back(&c);
                std::stable_sort(pool.begin(), pool.end(), [](const Candidate* a, const Candidate* b) {
                    return a->duration() < b->duration();
                });
                std::vector<const Candidate*> nondominated;
                double lowest = std::numeric_limits<double>::infinity();
                for (const auto* c : pool)
                    if (c->levels.score.objective < lowest - 1e-9)
                    {
                        lowest = c->levels.score.objective;
                        nondominated.push_back(c);
                    }
                // At most 25, spread over the durations.
                const std::size_t keep = std::min<std::size_t>(25, nondominated.size());
                for (std::size_t i = 0; i < keep; i++)
                {
                    const std::size_t at = keep == 1 ? 0 : i * (nondominated.size() - 1) / (keep - 1);
                    if (i > 0 && at == (i - 1) * (nondominated.size() - 1) / std::max<std::size_t>(keep - 1, 1))
                        continue;
                    known.push_back(*nondominated[at]);
                }
                // Under a limit past the study's own a polish may take longer than the study allows: what it
                // finds is on the front as that limit's, and starts the limits it is within, and nothing else.
                std::vector<Candidate> over_time;
                for (const double limit : s.pareto_added_time)
                {
                    const bool looser = limit > problem.max_added_time; // false where the study has none
                    RouteProblem q = problem;
                    q.max_added_time = limit;
                    // From the quietest candidate within the limit, else the quickest.
                    const Candidate* from = nullptr;
                    for (const auto* pool : {&archive, &over_time})
                        for (const auto& c : *pool)
                            if (c.duration() <= baseline_time + limit
                                    && (from == nullptr || c.levels.score.objective < from->levels.score.objective))
                                from = &c;
                    if (from == nullptr)
                        for (const auto& c : archive)
                            if (from == nullptr || c.duration() < from->duration())
                                from = &c;
                    Candidate c = polish(*from, q, std::max<std::size_t>(s.polish, 60), "pareto",
                            s.seed + 11001U + static_cast<std::uint32_t>(limit), looser ? &over_time : &archive);
                    if (c.feasible && c.duration() <= baseline_time + limit + 1e-9)
                    {
                        // Found under a looser limit but within the study's own, it is the study's as well: checked
                        // again under that, for its margins.
                        if (!looser)
                            known.push_back(c);
                        else
                        {
                            RouteProblem own = problem;
                            own.fix_sequence = c.fix_sequence;
                            Candidate again = evaluate(c.x, own, 0);
                            again.phase = "pareto";
                            if (again.feasible)
                                known.push_back(std::move(again));
                        }
                        front_limits.emplace_back("limit " + std::to_string(static_cast<long>(std::lround(limit))) + " s", c);
                    }
                    std::fprintf(stderr, "front at %.0f s added: %s, %.0f s\n", limit,
                            c.feasible ? "found" : "none feasible", elapsed());
                }
            }
            for (auto& c : known)
                rescore(c);
            // A route of the front quieter than the best, within the study's own limits, is the best: the clusters
            // ranked it lower, or a polish under one of the front's limits ended there.
            if (std::any_of(known.begin(), known.end(), [&](const Candidate& c) {
                    return c.best_levels().score.objective < finalists.front().best_levels().score.objective;
                }))
            {
                finalists = choose_finalists({&finalists, &families, &known});
                std::fprintf(stderr, "the front holds a better best route: %.3f, %.0f s\n",
                        finalists.front().best_levels().score.objective, elapsed());
                run_control();
            }

            // ---- What holds the best route, and what relaxing each buys.
            nlohmann::json sensitivity = nlohmann::json::array();
            if (!finalists.empty() && s.sensitivity > 0)
            {
                const Candidate& best = finalists.front();
                const double base_objective = best.best_levels().score.objective;
                const double base_energy = best.best_levels().score.energy_mean;
                sensitivity.push_back({{"relax", "none: the polish continued under the same limits"},
                        {"objective_change", std::min(control_gain, 0.0)}, {"energy_mean_change_db", nullptr},
                        {"time_change_s", nullptr}, {"note", "the best route is this polish's where it gained"}});
                RouteProblem best_problem = problem; // its coordinates' own problem, its sequence held
                best_problem.fix_sequence = best.fix_sequence;
                const auto items = relaxations(best_problem, best.x, best.margins);
                std::vector<PolishJob> jobs;
                for (std::size_t k = 0; k < items.size(); k++)
                    jobs.push_back({&best, items[k].problem, s.sensitivity, "sensitivity",
                            s.seed + 9002U + static_cast<std::uint32_t>(k), {}, 1.0 / 16.0, nullptr, nullptr});
                auto relaxed = polish_all(std::move(jobs));
                for (std::size_t k = 0; k < items.size(); k++)
                {
                    Candidate& c = relaxed[k];
                    rescore(c);
                    sensitivity.push_back({{"relax", items[k].what},
                            {"objective_change", c.best_levels().score.objective - base_objective},
                            {"energy_mean_change_db", c.best_levels().score.energy_mean - base_energy},
                            {"time_change_s", c.duration() - best.duration()}});
                    std::fprintf(stderr, "relaxed %s: %+.3f, %.0f s\n", items[k].what.c_str(),
                            c.best_levels().score.objective - base_objective, elapsed());
                }
            }

            // ---- The noise-time front: of the routes scored at the points, those that none beats (is no later
            // and no louder, and better in one), and each limit's own, marked where another beats it.
            nlohmann::json front = nlohmann::json::array();
            if (std::isfinite(baseline_time) && !archive.empty())
            {
                struct Row
                {
                    std::string source;
                    const Candidate* c;
                    double time, objective;
                    bool beaten;
                };
                std::vector<Row> rows;
                const auto add = [&](const std::string& source, const Candidate& c) {
                    rows.push_back({source, &c, c.duration(), c.best_levels().score.objective, false});
                };
                for (auto& [source, c] : front_limits)
                {
                    rescore(c);
                    add(source, c);
                }
                const std::size_t limits = rows.size();
                for (const auto* from : {&finalists, &families, &known})
                    for (const auto& c : *from)
                        add("searched", c);
                for (std::size_t i = 0; i < rows.size(); i++)
                    for (std::size_t j = 0; j < rows.size(); j++)
                    {
                        const Row &a = rows[i], &b = rows[j];
                        const bool same = a.time == b.time && a.objective == b.objective;
                        // A route listed twice counts once, as a limit's where it is one's.
                        if (same ? i >= limits && j < i : b.time <= a.time && b.objective <= a.objective)
                            rows[i].beaten = true;
                    }
                std::stable_sort(rows.begin() + static_cast<std::ptrdiff_t>(limits), rows.end(),
                        [](const Row& a, const Row& b) { return a.time < b.time; });
                std::rotate(rows.begin(), rows.begin() + static_cast<std::ptrdiff_t>(limits), rows.end());
                std::ofstream pf(out / "pareto.csv");
                pf.precision(10);
                pf << "source,added_time_s,objective,energy_mean_db,max_db,beaten\n";
                for (const auto& row : rows)
                {
                    const bool searched = row.source == "searched";
                    if (searched && row.beaten)
                        continue;
                    const auto& sc = row.c->best_levels().score;
                    const double added = row.time - baseline_time;
                    pf << row.source << ',' << added << ',' << sc.objective << ',' << sc.energy_mean << ',' << sc.max << ','
                       << (row.beaten ? 1 : 0) << '\n';
                    front.push_back({{"source", row.source}, {"added_time_s", added}, {"score", score_json(problem.metric, sc)},
                            {"objective", sc.objective}});
                    if (!searched)
                        front.back()["beaten"] = row.beaten;
                }
            }

            // ---- The finalists, and each rounded to publishable values.
            const auto coords = route_coordinates(problem);
            std::vector<std::string> warnings; // given once the log is loud again
            nlohmann::json list = nlohmann::json::array();
            std::size_t rank = 0;
            for (auto& c : finalists)
            {
                rank++;
                const std::string stem = "route_" + std::to_string(rank);
                for (const char* stale : {"_published.json", "_published.csv", "_published_points.csv"})
                    fs::remove(out / (stem + stale)); // an earlier study's, where this route has none
                const Levels& l = c.best_levels();
                {
                    std::ofstream f(out / (stem + ".json"));
                    f << c.procedure.dump(2) << '\n';
                }
                write_procedure_track((out / (stem + ".csv")).string(), c.states, unit);
                write_points((out / (stem + "_points.csv")).string(), points, l.combined, level_name);
                // The first day's levels again, as niceops writes them: the run of its track at the points.
                {
                    Setup& u = setup_for(0, true, 0);
                    write_procedure_track(u.track, c.states, unit);
                    u.evaluator->evaluate(u.track);
                    fs::copy_file(lamax ? u.lamax_out : u.level, out / (stem + (lamax ? "_LAmax.csv" : "_LAE.csv")),
                            fs::copy_options::overwrite_existing);
                }
                // Coordinates at an end of their range: the planner's own, or one the route sets.
                nlohmann::json at_bounds = nlohmann::json::array(), held = nlohmann::json::array();
                RouteProblem own = problem;
                own.fix_sequence = c.fix_sequence;
                for (std::size_t i = 0; i < c.x.size(); i++)
                {
                    if (!route_at_range_end(own, c.x, i))
                        continue;
                    const RouteRange r = route_coordinate_range(own, c.x, i);
                    const bool top = c.x[i] > 0.5;
                    nlohmann::json end = {{"coordinate", coords[i].name}, {"end", top ? "top" : "bottom"},
                            {"value", r.at(c.x[i]) / coords[i].to_unit}, {"unit", coords[i].unit}};
                    const std::string holder = route_range_holder(own, c.x, i, top);
                    if (!holder.empty())
                        end["held_by"] = holder;
                    (holder.empty() ? at_bounds : held).push_back(end);
                }
                const nlohmann::json binding = binding_json(c.margins);
                const nlohmann::json by_day = by_day_json(l);
                // Rounded, flown and checked again.  A route on a limit (the best usually are) often fails
                // at the nearest values, so from there a coordinate search on the publishing grid, each
                // value a step either way at a time (at most three from the nearest), takes the best move
                // until none helps: the infeasible ranked by how far they miss, then the feasible by noise.
                nlohmann::json published;
                std::vector<std::string> published_warnings;
                {
                    const std::size_t knobs = route_published_values(c.design);
                    const auto better = [](const Candidate& a, const Candidate& b) {
                        return a.feasible ? !b.feasible || a.levels.score.objective < b.levels.score.objective
                                          : !b.feasible && a.key < b.key;
                    };
                    std::vector<int> at(knobs, 0);
                    Candidate r;
                    r.design = publish_route(problem, c.design, at);
                    assess(r, problem, 0.0, 0);
                    const bool nearest_feasible = r.feasible;
                    std::size_t steps = 0, tried = 1, feasible_rounds = 0;
                    constexpr std::size_t publish_budget = 200;
                    // Once feasible, two rounds more for the noise: the grid's steps are coarse, and the
                    // route was polished already.
                    while (tried < publish_budget && feasible_rounds < 2)
                    {
                        if (r.feasible)
                            feasible_rounds++;
                        std::vector<std::vector<int>> moves;
                        for (std::size_t k = 0; k < knobs; k++)
                            for (const int dir : {-1, 1})
                                if (std::abs(at[k] + dir) <= 3)
                                {
                                    moves.push_back(at);
                                    moves.back()[k] += dir;
                                }
                        if (moves.size() > publish_budget - tried)
                            moves.resize(publish_budget - tried);
                        std::vector<Candidate> next(moves.size());
                        side_by_side(moves.size(), [&](std::size_t i, std::size_t worker) {
                            next[i].design = publish_route(problem, c.design, moves[i]);
                            assess(next[i], problem, 0.0, worker);
                        });
                        tried += moves.size();
                        std::size_t best = moves.size();
                        for (std::size_t i = 0; i < moves.size(); i++)
                            if (better(next[i], best < moves.size() ? next[best] : r))
                                best = i;
                        if (best == moves.size())
                            break;
                        r = next[best];
                        at = moves[best];
                        steps++;
                    }
                    rescore(r);
                    published = {{"procedure", stem + "_published.json"}, {"feasible", r.feasible},
                            {"design", design_json(problem, r.design)}, {"nearest_values_feasible", nearest_feasible},
                            {"grid_steps", steps}, {"grid_candidates", tried}};
                    if (!r.feasible && !r.margins.empty())
                    {
                        auto tight = margins_json(r.margins);
                        if (tight.size() > 3)
                            tight.erase(tight.begin() + 3, tight.end());
                        published["tightest"] = tight;
                    }
                    if (r.feasible)
                    {
                        published["score"] = score_json(problem.metric, r.best_levels().score);
                        published["change_from_route_db"] = r.best_levels().score.energy_mean - l.score.energy_mean;
                        published["time_s"] = r.duration();
                        if (!problem.baseline.empty())
                            published["change_from_baseline"] = change_json(r.best_levels().score, r.duration());
                        const auto power = route_peak_power(problem, r.states, vehicle);
                        published["power"] = power_json(power);
                        published["source_coverage"] = coverage_json(r.best_levels().coverage);
                        published_warnings = route_warnings("Route " + std::to_string(rank) + " as published",
                                r.best_levels().coverage, power);
                        published["distance_nm"] = path_length(r.states) / 1852.0;
                        published["by_day"] = by_day_json(r.best_levels());
                        published["speed_changes"] = speed_changes(problem, r.design);
                        published["binding"] = binding_json(r.margins);
                        published["track"] = stem + "_published.csv";
                        write_procedure_track((out / (stem + "_published.csv")).string(), r.states, unit);
                        write_points((out / (stem + "_published_points.csv")).string(), points, r.best_levels().combined, level_name);
                        if (!guarded.empty())
                            published["places"] = places_json(r.best_levels());
                    }
                    else
                        published["rejected_by"] = r.failure.empty() ? r.rejected : r.failure;
                    if (!r.procedure.is_null())
                    {
                        std::ofstream f(out / (stem + "_published.json"));
                        f << r.procedure.dump(2) << '\n';
                    }
                }
                const auto power = route_peak_power(problem, c.states, vehicle);
                auto own_warnings = route_warnings("Route " + std::to_string(rank), l.coverage, power);
                own_warnings.insert(own_warnings.end(), published_warnings.begin(), published_warnings.end());
                warnings.insert(warnings.end(), own_warnings.begin(), own_warnings.end());
                nlohmann::json entry = {{"rank", rank}, {"procedure", stem + ".json"}, {"track", stem + ".csv"},
                        {"time_s", c.duration()}, {"distance_nm", path_length(c.states) / 1852.0},
                        {"score", score_json(problem.metric, l.score)}, {"objective", l.score.objective},
                        {"by_day", by_day}, {"design", design_json(problem, c.design)},
                        {"speed_changes", speed_changes(problem, c.design)}, {"at_range_ends", at_bounds},
                        {"held_by_route", held},
                        {"power", power_json(power)}, {"source_coverage", coverage_json(l.coverage)},
                        {"warnings", own_warnings},
                        {"binding", binding}, {"published", published}, {"margins", margins_json(c.margins)},
                        {"found_by", c.phase}};
                if (!c.fix_sequence.empty())
                {
                    nlohmann::json names = nlohmann::json::array();
                    for (const auto i : c.fix_sequence)
                        names.push_back(problem.allowed[i].first);
                    entry["fix_sequence"] = names;
                }
                if (!guarded.empty())
                    entry["places"] = places_json(l);
                if (rank == 1 && !sensitivity.empty())
                    entry["relaxations"] = sensitivity;
                if (!problem.baseline.empty())
                    entry["change_from_baseline"] = change_json(l.score, c.duration());
                list.push_back(entry);
                std::printf("Route %zu: %.2f dB energy mean, %.2f dB max, %.0f s, %.1f nm; tightest: %s (%.3g)\n", rank,
                        l.score.energy_mean, l.score.max, c.duration(), path_length(c.states) / 1852.0,
                        margins_json(c.margins)[0]["name"].get<std::string>().c_str(),
                        margins_json(c.margins)[0]["margin"].get<double>());
            }
            report["finalists"] = list;
            if (!front.empty())
                report["pareto"] = front;
            if (!sequences.empty())
                report["fix_sequences"] = sequences;
            report["candidates"] = {{"evaluated", evaluated}, {"screened_out_before_flying", screened},
                    {"scored_again_from_cache", score_hits},
                    {"unflyable", unflyable}, {"infeasible_when_flown", infeasible}, {"scored", scored},
                    {"rejected_by", rejected_by}};
            if (!problem.protect.empty())
                report["candidates"]["too_loud_at_a_protected_place"] = too_loud;
            report["seconds"] = elapsed();
            report["search"] = {{"method", method_name(s.method)}, {"seed", s.seed}, {"evaluations", budget},
                    {"restarts_used", restart + 1}, {"seconds", search_seconds}, {"workers", workers},
                    {"threads_per_worker", worker_threads}, {"points", search_points.size()},
                    {"clustered", clustered}, {"polish", s.polish}, {"sensitivity", s.sensitivity},
                    {"families_rescored", field_size}, {"by_sequence", by_sequence}};
            if (s.seeds > 1)
            {
                // Each search's best at the search's points (clusters, where given), and their spread: how
                // settled the search's answer is before the stages after it.
                nlohmann::json list = nlohmann::json::array();
                double lo = std::numeric_limits<double>::infinity(), hi = -lo;
                std::size_t found = 0;
                for (std::size_t k = 0; k < s.seeds; k++)
                {
                    const auto& q = seeded[k];
                    nlohmann::json e = {{"seed", q.problem.search.seed}, {"restarts_used", q.restart + 1},
                            {"evaluations", q.evaluated}};
                    if (std::isfinite(q.best))
                    {
                        e["best_objective"] = q.best;
                        lo = std::min(lo, q.best);
                        hi = std::max(hi, q.best);
                        found++;
                    }
                    else
                        e["best_objective"] = nullptr;
                    list.push_back(e);
                }
                report["search"]["seeds"] = list;
                report["search"]["seeds_feasible"] = found;
                if (found > 1) // one search agrees with nothing
                    report["search"]["seed_spread_db"] = hi - lo;
                std::fprintf(stderr, "seeds: %zu of %zu found a feasible route; best %.3f, spread %.3f dB\n", found,
                        s.seeds, found > 0 ? lo : not_a_number, found > 1 ? hi - lo : not_a_number);
            }
            if (!cluster_check.is_null())
                report["search"]["cluster_check"] = cluster_check;
            nlohmann::json day_list = nlohmann::json::array();
            for (const auto& d : days)
                day_list.push_back({{"name", d.name}, {"weight", d.weight}, {"niceops", d.args}});
            report["weather"] = {{"days", day_list}, {"robust", problem.worst_day ? "worst" : "mean"}};
            Logger::instance().set_level(saved);
            if (!std::isfinite(vehicle.takeoff_power) && !finalists.empty())
                info("Vehicle file ", vehicle_file, " gives no Vehicle.takeoff power: the routes' power is not checked against it.");
            for (const auto& text : warnings)
                warn(text);
            if (finalists.empty())
            {
                // Where routes can be flown and only a protected place refuses them, the nearest to its limits.
                if (have_least && least.too_loud)
                {
                    const Levels l = clustered ? score_procedure(least, true, 0) : least.levels;
                    {
                        std::ofstream f(out / "closest.json");
                        f << least.procedure.dump(2) << '\n';
                    }
                    write_procedure_track((out / "closest.csv").string(), least.states, unit);
                    write_points((out / "closest_points.csv").string(), points, l.combined, level_name);
                    const auto power = route_peak_power(problem, least.states, vehicle);
                    const auto told = route_warnings("The closest route", l.coverage, power);
                    report["closest"] = {{"procedure", "closest.json"}, {"track", "closest.csv"}, {"time_s", least.duration()},
                            {"distance_nm", path_length(least.states) / 1852.0}, {"by_day", by_day_json(l)},
                            {"score", score_json(problem.metric, l.score)}, {"design", design_json(problem, least.design)},
                            {"change_from_baseline", change_json(l.score, least.duration())},
                            {"margins", margins_json(least.margins)}, {"power", power_json(power)},
                            {"source_coverage", coverage_json(l.coverage)}, {"warnings", told}, {"places", places_json(l)}};
                    for (const auto& text : told)
                        warn(text);
                    warn("No route holds the protected places' limits: ", too_loud, " of ", evaluated,
                            " candidates held every flight limit and were too loud, the nearest at ",
                            least.rejected.substr(std::string("noise at ").size()),
                            ". Ease its limits.protect, or give the route more room (time, ranges, corridor).");
                }
                warn("No feasible route found among ", evaluated, " candidates (", screened, " screened out, ", unflyable,
                        " unflyable, ", infeasible, " infeasible when flown",
                        problem.protect.empty() ? std::string() : ", " + std::to_string(too_loud) + " too loud at a protected place",
                        "): widen the ranges or the limits.");
                status = 1;
            }
            return status;
        };

        // ---- The nested setups: each run's drive hook starts the next; the last runs the study.
        std::function<int(std::size_t)> nest = [&](std::size_t i) -> int {
            if (i == setups.size())
                return study();
            RunHooks hooks;
            hooks.drive = [&, i](TrajectoryEvaluator& evaluator) {
                setups[i].evaluator = &evaluator;
                return nest(i + 1);
            };
            std::vector<char*> argv_run;
            for (auto& a : setups[i].args)
                argv_run.push_back(a.data());
            return run_main(static_cast<int>(argv_run.size()), argv_run.data(), &hooks);
        };
        report["problem"] = problem_file;
        report["niceops"] = niceops_args;
        report["metric"] = {{"kind", nlohmann::json(problem.metric.kind == RouteMetric::Kind::energy_mean ? "energy_mean"
                                            : problem.metric.kind == RouteMetric::Kind::above            ? "above"
                                            : problem.metric.kind == RouteMetric::Kind::max              ? "max"
                                                                                                         : "energy_sum")},
                {"level", lamax ? "lamax" : "sel"}};
        const int run_status = nest(0);
        {
            std::ofstream f(out / "report.json");
            f << report.dump(2) << '\n';
        }
        return run_status != 0 ? run_status : status;
    }
    catch (const std::exception& problem)
    {
        report_again(problem, "Stopping: ");
        return 2;
    }
}
