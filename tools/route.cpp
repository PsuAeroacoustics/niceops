// Search for quieter routes under constraints (src/route.hpp).
//
//   niceops_route problem.json -o routes/ -- -d databases/S-76D_M3.nod -v databases/S-76D.json --humidity 73
//
// The problem (JSON) gives the start, the landing, the lateral freedom, the ranges, the operator's
// limits, the winds to check in, the metric and its weighted points; everything after -- is niceops's
// own command line for the noise, which is run in process (niceops.hpp) once: the database, the
// observers and the atmosphere load once, and every candidate is scored as that run's -t would be.
// The tool owns -t, -o, -b, --origin and --lamax_file.
//
// Writes, in the -o folder: report.json; route_<n>.json, the procedure of each finalist (fly it with
// niceops_procedure); route_<n>.csv, its track; route_<n>_points.csv, its level at each point;
// route_<n>_LAE.csv (or _LAmax.csv), those levels as niceops writes them, which niceops reproduces
// from the track at scratch/points.csv; and, with a baseline, the same for it as baseline*.

#include <CLI/CLI.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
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
#include "util/paths.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

constexpr double infeasible_key = 1.0e6;

// One evaluated candidate.
struct Candidate
{
    std::vector<double> x;
    RouteDesign design;
    nlohmann::json procedure;
    std::vector<ProcedureState> states;
    std::vector<RouteMargin> margins;
    std::vector<double> levels;
    RouteScore score;
    std::string failure; // why it could not be flown
    bool prescreened_out = false;
    bool flown = false;
    bool feasible = false;
    double key = 0.0;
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
    return {{"fixes", fixes}, {"intercept_fix", fix(d.intercept)}, {"final_approach_fix", fix(d.final_fix)},
            {"approach_speed_kt", d.approach_speed / knot}, {"approach_angle_deg", d.approach_angle * rad_to_deg},
            {"final_nm", d.final_length / 1852.0}, {"deceleration_kt_per_s", d.deceleration / knot}};
}

nlohmann::json score_json(const RouteMetric& metric, const RouteScore& s)
{
    nlohmann::json j = {{"energy_mean_db", s.energy_mean}, {"energy_sum_db", s.energy_sum}, {"max_db", s.max}};
    if (!std::isnan(metric.threshold))
        j["weight_above_threshold"] = s.above;
    return j;
}

void write_points(const std::string& path, const std::vector<RoutePoint>& points, const std::vector<double>& levels,
        const char* level_name)
{
    ensure_parent_directory(path);
    std::ofstream out(path);
    out.precision(10);
    out << "name,lat,lon,weight," << level_name << "_db\n";
    for (std::size_t i = 0; i < points.size(); i++)
        out << points[i].name << ',' << points[i].latitude << ',' << points[i].longitude << ',' << points[i].weight
            << ',' << levels[i] << '\n';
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
        const auto points = read_route_points(problem.observers);
        for (const char* owned : {"-t", "--trajectory", "-o", "--output", "-b", "--observer", "--origin", "--lamax_file",
                     "--operations"})
            if (has(niceops_args, {owned}))
                input_error("niceops_route sets ", owned, " itself; leave it out of niceops's command line.");
        const std::string vehicle_file = value_after(niceops_args, {"-v", "--vehicle"});
        if (vehicle_file.empty())
            input_error("niceops_route needs the vehicle file on niceops's command line (-v): the flight checks read it.");
        const RotorcraftPerformance vehicle = read_performance(vehicle_file);
        const std::string units_text = value_after(niceops_args, {"--units"});
        const LengthUnit unit = units_text == "m" ? meters : feet;

        namespace fs = std::filesystem;
        const fs::path out(out_dir), scratch = fs::path(out_dir) / "scratch";
        fs::create_directories(scratch);
        const std::string track_file = (scratch / "candidate.csv").string();
        const std::string level_file = (scratch / "candidate_LAE.csv").string();
        const std::string lamax_file = (scratch / "candidate_LAmax.csv").string();
        const std::string procedure_file = (scratch / "candidate.json").string();
        const std::string points_file = (scratch / "points.csv").string();

        // The observers at the points, in the frame about the landing site.
        const LocalFrame frame(problem.landing);
        {
            std::ofstream obs(points_file);
            obs.precision(17);
            obs << "id,x,y,z\n";
            for (std::size_t i = 0; i < points.size(); i++)
            {
                const Vec3 q = frame.to_local({points[i].latitude, points[i].longitude, 0.0});
                obs << i + 1 << ',' << q.x / unit.to_meters << ',' << q.y / unit.to_meters << ",0\n";
            }
        }

        const std::size_t n = route_dimension(problem);
        const auto fly_design = [&](Candidate& c) {
            const auto proc = route_procedure(problem, c.design);
            c.procedure = proc.json;
            {
                std::ofstream f(procedure_file);
                f << c.procedure.dump(2);
            }
            c.states = fly(read_procedure(procedure_file));
            return proc.final_segment;
        };

        // The baseline, or else the middle of the ranges, flown first: niceops needs a -t to set up with.
        Candidate baseline;
        double baseline_time = std::numeric_limits<double>::quiet_NaN();
        if (!problem.baseline.empty())
        {
            baseline.states = fly(read_procedure(problem.baseline));
            baseline_time = baseline.states.back().t;
        }
        else
        {
            Candidate middle;
            middle.design = decode_route(problem, std::vector<double>(n, 0.5));
            try
            {
                fly_design(middle);
            }
            catch (const std::exception&)
            {
                // A straight line from the start to the landing, level, then down: only to set niceops up.
                middle.states.clear();
            }
            if (middle.states.empty())
                input_error("The middle of the ranges cannot be flown, and there is no baseline to set niceops up "
                            "with: give a baseline procedure.");
            baseline.states = middle.states;
        }
        write_procedure_track(track_file, baseline.states, unit);

        std::vector<std::string> args = {"niceops"};
        args.insert(args.end(), niceops_args.begin(), niceops_args.end());
        char origin_lat[64], origin_lon[64];
        std::snprintf(origin_lat, sizeof origin_lat, "%.10f", problem.landing.latitude);
        std::snprintf(origin_lon, sizeof origin_lon, "%.10f", problem.landing.longitude);
        args.insert(args.end(), {"-t", track_file, "-o", level_file, "-b", points_file, "--origin", origin_lat, origin_lon});
        if (!has(niceops_args, {"--ground_elevation"}))
        {
            char g[64];
            std::snprintf(g, sizeof g, "%.10g", problem.ground_altitude / unit.to_meters);
            args.insert(args.end(), {"--ground_elevation", g});
        }
        const bool lamax = problem.metric.level == RouteMetric::Level::lamax;
        if (lamax)
            args.insert(args.end(), {"--lamax_file", lamax_file});

        nlohmann::json report;
        std::size_t evaluated = 0, screened = 0, unflyable = 0, infeasible = 0, scored = 0;
        std::vector<Candidate> archive;
        struct Evaluation
        {
            double seconds;
            std::size_t restart;
            double key;
            bool feasible;
            double objective, energy_mean, best;
        };
        std::vector<Evaluation> history;
        std::map<std::string, std::size_t> rejected_by; // the constraint furthest from met, per rejected candidate
        int status = 0;

        RunHooks hooks;
        hooks.drive = [&](TrajectoryEvaluator& evaluator) {
            if (evaluator.observer_count() != points.size())
                input_error("niceops evaluated ", evaluator.observer_count(), " observers of the ", points.size(),
                        " points: a point outside the run's terrain or a refused row?");
            const auto noise = [&](Candidate& c) {
                write_procedure_track(track_file, c.states, unit);
                auto levels = evaluator.evaluate(track_file);
                c.levels = lamax ? levels.lamax : levels.sel;
                c.score = score_route(problem.metric, c.levels, points);
                scored++;
            };
            const char* level_name = lamax ? "lamax" : "sel";
            const auto start_time = std::chrono::steady_clock::now();

            // The baseline, at the run's own log level, so its warnings are seen once.
            if (!problem.baseline.empty())
            {
                noise(baseline);
                baseline.margins = flown_margins(problem, baseline.states, 0, vehicle, baseline_time);
                report["baseline"] = {{"procedure", problem.baseline}, {"time_s", baseline_time},
                        {"distance_nm", path_length(baseline.states) / 1852.0},
                        {"score", score_json(problem.metric, baseline.score)},
                        {"margins", margins_json(baseline.margins)}};
                fs::copy_file(problem.baseline, out / "baseline.json", fs::copy_options::overwrite_existing);
                write_procedure_track((out / "baseline.csv").string(), baseline.states, unit);
                write_points((out / "baseline_points.csv").string(), points, baseline.levels, level_name);
                std::printf("Baseline %s: %.2f dB energy mean, %.2f dB max, %.0f s\n", problem.baseline.c_str(),
                        baseline.score.energy_mean, baseline.score.max, baseline_time);
            }
            const LogLevel saved = detail::min_level;
            Logger::instance().set_level(LogLevel::fatal);
            // niceops states each trajectory's physics on stdout; once, for the baseline, is enough.
            std::ostringstream discard;
            std::streambuf* const stdout_buffer = std::cout.rdbuf(discard.rdbuf());

            const auto tally = [&](const std::vector<RouteMargin>& margins) {
                const RouteMargin* worst = nullptr;
                for (const auto& m : margins)
                    if (!std::isnan(m.value) && (worst == nullptr || m.value / m.scale < worst->value / worst->scale))
                        worst = &m;
                if (worst != nullptr)
                {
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
                    rejected_by[name]++;
                }
            };
            const auto evaluate = [&](const std::vector<double>& raw) {
                Candidate c;
                double moved = 0.0;
                c.x = clip(raw, moved);
                c.design = decode_route(problem, c.x);
                evaluated++;
                const auto pre = prescreen(problem, c.design, vehicle);
                if (!feasible(pre))
                {
                    screened++;
                    c.prescreened_out = true;
                    c.margins = pre;
                    tally(pre);
                    c.key = infeasible_key + 1.0e3 * violation(pre) + 1.0e3 * moved;
                    return c;
                }
                std::size_t final_segment = 0;
                try
                {
                    final_segment = fly_design(c);
                }
                catch (const std::exception& e)
                {
                    unflyable++;
                    c.failure = e.what();
                    const std::string what = c.failure;
                    rejected_by["unflyable: " + (what.find("circles its fix") != std::string::npos ? std::string("circles a fix")
                                    : what.find("passes its fix") != std::string::npos ? std::string("misses the final course")
                                    : what.find("not its alt") != std::string::npos ? std::string("misses a fix's altitude")
                                    : what.find("below the ground") != std::string::npos ? std::string("below the ground")
                                                                                         : std::string("other"))]++;
                    c.key = infeasible_key + 1.0e4 + 1.0e3 * moved;
                    return c;
                }
                c.flown = true;
                c.margins = pre;
                const auto flown = flown_margins(problem, c.states, final_segment, vehicle, baseline_time);
                c.margins.insert(c.margins.end(), flown.begin(), flown.end());
                if (!feasible(c.margins))
                {
                    infeasible++;
                    tally(c.margins);
                    c.key = infeasible_key + 1.0e3 * violation(c.margins) + 1.0e3 * moved;
                    return c;
                }
                c.feasible = true;
                noise(c);
                c.key = c.score.objective + 1.0e2 * moved;
                return c;
            };

            const auto& s = problem.search;
            const std::size_t budget = route_budget(problem);
            std::size_t restart = 0, generation = 0, asks = 0;
            auto optimizer = make_route_optimizer(problem, n, restart);
            double best = std::numeric_limits<double>::infinity();
            while (evaluated < budget)
            {
                auto asked = optimizer->ask();
                const bool last = evaluated + asked.size() >= budget;
                if (evaluated + asked.size() > budget)
                    asked.resize(budget - evaluated);
                std::vector<RouteOutcome> outcomes;
                std::size_t ok = 0;
                for (const auto& x : asked)
                {
                    auto c = evaluate(x);
                    RouteOutcome o;
                    o.key = c.key;
                    o.feasible = c.feasible;
                    o.objective = c.feasible ? c.score.objective : 0.0;
                    o.margin = std::numeric_limits<double>::quiet_NaN();
                    for (const auto& m : c.margins)
                        if (!std::isnan(m.value))
                            o.margin = std::isnan(o.margin) ? m.value / m.scale : std::min(o.margin, m.value / m.scale);
                    outcomes.push_back(o);
                    if (c.feasible)
                        best = std::min(best, c.score.objective);
                    history.push_back({std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count(),
                            restart, c.key, c.feasible, c.feasible ? c.score.objective : std::nan(""),
                            c.feasible ? c.score.energy_mean : std::nan(""), best});
                    if (c.feasible)
                    {
                        ok++;
                        archive.push_back(std::move(c));
                    }
                }
                asks++;
                generation++;
                if (asked.size() > 1 || asks % 20 == 0 || last)
                {
                    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                    std::fprintf(stderr, "restart %zu, generation %zu: %zu of %zu feasible, best %.3f, %s, %zu of %zu evaluated, %.0f s\n",
                            restart + 1, generation, ok, asked.size(), best, optimizer->state().c_str(), evaluated, budget,
                            elapsed);
                }
                if (last)
                    break;
                optimizer->tell(asked, outcomes);
                if (optimizer->converged())
                {
                    restart++;
                    generation = 0;
                    optimizer = make_route_optimizer(problem, n, restart);
                }
            }
            Logger::instance().set_level(saved);
            std::cout.rdbuf(stdout_buffer);

            // Finalists: the best, then each next best far enough from every one taken.
            std::vector<std::size_t> order(archive.size());
            for (std::size_t i = 0; i < order.size(); i++)
                order[i] = i;
            std::stable_sort(order.begin(), order.end(),
                    [&](std::size_t a, std::size_t b) { return archive[a].score.objective < archive[b].score.objective; });
            std::vector<std::size_t> finalists;
            for (const auto i : order)
            {
                if (finalists.size() >= s.finalists)
                    break;
                bool apart = true;
                for (const auto f : finalists)
                    apart = apart && route_distance(archive[i].states, archive[f].states) >= s.separation;
                if (apart)
                    finalists.push_back(i);
            }
            nlohmann::json list = nlohmann::json::array();
            std::size_t rank = 0;
            for (const auto i : finalists)
            {
                auto& c = archive[i];
                rank++;
                const std::string stem = "route_" + std::to_string(rank);
                {
                    std::ofstream f(out / (stem + ".json"));
                    f << c.procedure.dump(2) << '\n';
                }
                write_procedure_track((out / (stem + ".csv")).string(), c.states, unit);
                write_points((out / (stem + "_points.csv")).string(), points, c.levels, level_name);
                // Its levels again, as niceops writes them: the run of its track at the points.
                write_procedure_track(track_file, c.states, unit);
                evaluator.evaluate(track_file);
                fs::copy_file(lamax ? lamax_file : level_file, out / (stem + (lamax ? "_LAmax.csv" : "_LAE.csv")),
                        fs::copy_options::overwrite_existing);
                nlohmann::json entry = {{"rank", rank}, {"procedure", stem + ".json"}, {"track", stem + ".csv"},
                        {"time_s", c.states.back().t}, {"distance_nm", path_length(c.states) / 1852.0},
                        {"score", score_json(problem.metric, c.score)}, {"design", design_json(problem, c.design)},
                        {"margins", margins_json(c.margins)}};
                if (!problem.baseline.empty())
                    entry["change_from_baseline"] = {{"energy_mean_db", c.score.energy_mean - baseline.score.energy_mean},
                            {"max_db", c.score.max - baseline.score.max}, {"time_s", c.states.back().t - baseline_time}};
                list.push_back(entry);
                std::printf("Route %zu: %.2f dB energy mean, %.2f dB max, %.0f s, %.1f nm; tightest: %s (%.3g)\n", rank,
                        c.score.energy_mean, c.score.max, c.states.back().t, path_length(c.states) / 1852.0,
                        margins_json(c.margins)[0]["name"].get<std::string>().c_str(),
                        margins_json(c.margins)[0]["margin"].get<double>());
            }
            report["finalists"] = list;
            report["candidates"] = {{"evaluated", evaluated}, {"screened_out_before_flying", screened},
                    {"unflyable", unflyable}, {"infeasible_when_flown", infeasible}, {"scored", scored},
                    {"rejected_by", rejected_by}};
            report["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
            report["search"] = {{"method", method_name(s.method)}, {"seed", s.seed}, {"evaluations", budget},
                    {"restarts_used", restart + 1}};
            {
                std::ofstream h(out / "history.csv");
                h.precision(10);
                h << "evaluation,seconds,restart,key,feasible,objective,energy_mean_db,best_objective\n";
                for (std::size_t i = 0; i < history.size(); i++)
                {
                    const auto& e = history[i];
                    h << i + 1 << ',' << e.seconds << ',' << e.restart + 1 << ',' << e.key << ',' << (e.feasible ? 1 : 0)
                      << ',' << e.objective << ',' << e.energy_mean << ',' << e.best << '\n';
                }
            }
            if (finalists.empty())
            {
                warn("No feasible route found among ", evaluated, " candidates (", screened, " screened out, ", unflyable,
                        " unflyable, ", infeasible, " infeasible when flown): widen the ranges or the limits.");
                status = 1;
            }
            return status;
        };
        report["problem"] = problem_file;
        report["niceops"] = niceops_args;
        report["metric"] = {{"kind", nlohmann::json(problem.metric.kind == RouteMetric::Kind::energy_mean ? "energy_mean"
                                            : problem.metric.kind == RouteMetric::Kind::above            ? "above"
                                            : problem.metric.kind == RouteMetric::Kind::max              ? "max"
                                                                                                         : "energy_sum")},
                {"level", lamax ? "lamax" : "sel"}};
        std::vector<char*> argv_run;
        for (auto& a : args)
            argv_run.push_back(a.data());
        const int run_status = run_main(static_cast<int>(argv_run.size()), argv_run.data(), &hooks);
        {
            std::ofstream f(out / "report.json");
            f << report.dump(2) << '\n';
        }
        return run_status;
    }
    catch (const std::exception& problem)
    {
        report_again(problem, "Stopping: ");
        return 2;
    }
}
