#pragma once

// Routes under constraints (niceops_route): a route problem -- where a flight starts, where it
// lands, how free its path is, the operator's limits and the metric the study minimizes -- and the
// pieces the search is made of.
//
// A candidate route is a point x of the unit cube, decoded into a procedure (procedure.hpp) that
// niceops_procedure flies as it is: up to a few free fixes between the start and the final
// approach, each placed in a corridor about the straight line, with its altitude and the speed
// flown to it; an intercept fix and a final approach fix on the landing's final course; and the
// final approach itself, a descent at a path angle at the approach speed, then a deceleration at
// that angle to a hover over the landing site.  The fixes may be restricted to a given set, each
// free fix taking the nearest.
//
// Every constraint is a margin, positive where it is met (RouteMargin): cheap ones from the decoded
// design before anything is flown (prescreen), and the rest from the flown states, the flight
// checks among them (flight_checks.hpp: the vortex ring state and the rotor overspeed, in calm air,
// in the tailwind on the final course and in each wind the problem names).  The noise is niceops's
// own, scored at weighted points (RoutePoint) by the metric the problem names.

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <optional>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "flight_checks.hpp"
#include "geodetic.hpp"
#include "procedure.hpp"

namespace niceops {

struct RouteRange
{
    double low = 0.0;
    double high = 0.0;
    double at(double u) const
    {
        return low + (high - low) * u;
    }
};

// A polygon of the problem's limits: a floor over it, or no overflight at all.
struct RouteArea
{
    std::string name;
    std::vector<Geodetic> ring;                                      // closed implicitly
    double min_altitude = std::numeric_limits<double>::quiet_NaN(); // m, the track's datum
    double max_altitude = std::numeric_limits<double>::quiet_NaN(); // m: a ceiling (airspace above)
    bool no_overflight = false;
};

// A place the route may not make louder than the baseline by more than a given change.
struct RouteProtected
{
    std::string name;
    double latitude = 0.0, longitude = 0.0;
    double max_increase = 0.0; // dB over the baseline's level there; negative asks for that much less
    double ignore_below = 0.0; // dB: a level under this is always allowed (0 dB is inaudible)
    // The highest level allowed there, given the baseline's.
    double limit(double baseline_level) const
    {
        return std::max(baseline_level + max_increase, ignore_below);
    }
};

// What the search minimizes, over the points' weights.
struct RouteMetric
{
    enum class Kind
    {
        energy_mean, // 10 log10 of the weighted mean of 10^(L/10): people-weighted, for a population
        above,       // the weight at or above the threshold (people above it)
        max,         // the loudest point
        energy_sum,  // 10 log10 of the weighted sum of 10^(L/10)
    };
    enum class Level
    {
        sel,
        lamax,
    };
    Kind kind = Kind::energy_mean;
    Level level = Level::sel;
    double threshold = std::numeric_limits<double>::quiet_NaN(); // dB, Kind::above
};

struct RouteSearch
{
    enum class Method
    {
        cmaes,
        random,
        de,
        mads,
        bo,
        cmaes_mads, // CMA-ES, then MADS from its best
    };
    Method method = Method::mads; // the default (route_search.hpp)
    std::uint32_t seed = 1;
    // Independent searches, each with the whole budget, their candidates scored side by side; the
    // stages after take the best of all of them.  Search k seeds its optimizer with seed + 104729 k
    // and starts its restarts k slots on, so the first search is the one-seed search.
    std::size_t seeds = 1;
    std::size_t population = 16;   // candidates per generation
    std::size_t generations = 40;  // per restart (CMA-ES)
    std::size_t restarts = 3;      // each from its own lateral start
    std::size_t evaluations = 0;   // the budget: restarts x generations x population where 0
    std::size_t workers = 0;       // candidates scored at once, each by its own niceops setup (0: route_default_workers)
    std::size_t cluster_points = 0; // > 0: the search scores this many weighted clusters of the points
    std::size_t polish = 100;      // evaluations polishing each distinct finalist (MADS); 0 none
    std::size_t sensitivity = 100; // evaluations re-solving the best route per binding limit relaxed; 0 none
    std::vector<double> pareto_added_time; // s: added-time limits for the noise-time front (needs a baseline)
    bool enumerate_fixes = true;   // with allowed fixes: every sequence of them polished in turn
    std::size_t sequence_evaluations = 200; // per sequence
    // With allowed fixes: in place of one search over all of them (each candidate's fixes snapped to
    // the nearest allowed), a search on each fix sequence, from its own start (route_sequence_start),
    // the budget shared by successive halving (each round the better half goes on with twice as many
    // evaluations each); each seed is a search per sequence.  Then no sequence stage.  Unset: on
    // with allowed fixes, enumerate_fixes and at most route_by_sequence_most sequences.
    std::optional<bool> by_sequence;
    std::size_t finalists = 4;
    double separation = 500.0;     // m: finalists differ by at least this (RouteDesign distance)
};

// A weather day the noise is scored in: niceops's own options for it (--wind, --atmosphere, --humidity,
// ...), and its share of the days.
struct RouteWeather
{
    std::string name;
    double weight = 1.0;
    std::vector<std::string> args;
};

// The default least time to the ground while descending (s).
inline constexpr double route_default_time_to_ground = 15.0;

struct RouteProblem
{
    std::string path; // where it was read from, for messages

    // The start, as a procedure's.
    Geodetic start {0.0, 0.0, 0.0};
    double start_altitude = 0.0; // m, the track's datum
    double start_speed = 0.0;    // m/s
    double start_course = 0.0;   // rad, compass
    double ground_altitude = 0.0; // m, the track's datum

    // The landing: a hover over the site after the final approach on its course.
    Geodetic landing {0.0, 0.0, 0.0};
    double landing_altitude = 0.0; // m, the site's surface on the track's datum
    double final_course = 0.0;     // rad, compass
    double hover_height = 50.0 * 0.3048; // m above the site
    double hover_time = 10.0;      // s
    // A curved final (landing "curved_final"): an RF arc onto the final course, ending tangent to it at
    // the final approach fix, turning right (+1) or left (-1); 0 is the straight intercept.
    int final_turn = 0;

    // The lateral freedom.
    std::size_t fixes = 1;
    double corridor = 3000.0; // m either side of the straight line
    std::vector<std::pair<std::string, Geodetic>> allowed; // when given, each free fix takes the nearest
    // When given (indices into allowed, one per free fix), the free fixes are these allowed fixes, whatever
    // x's position coordinates say (route_fix_sequences; the tool enumerates them).
    std::vector<std::size_t> fix_sequence;
    // fixes.intercept "allowed": the route's last allowed fix is its intercept fix, joined to the final
    // approach fix by the RF arc through it tangent to the final course (straight where it lies on the
    // extended final); the intercept distance coordinate then sets nothing.
    bool intercept_at_allowed = false;

    // The ranges the search spans.
    RouteRange altitude {300.0, 1067.0};       // m, the free fixes' and the intercept fix's
    RouteRange speed {30.0, 72.0};             // m/s, flown to each free fix and to the intercept fix
    RouteRange approach_speed {25.0, 41.0};    // m/s
    RouteRange approach_angle {0.05, 0.24};    // rad, the final descent, positive
    RouteRange final_length {1000.0, 6000.0};  // m, final approach fix to the landing site
    RouteRange intercept_length {1500.0, 4000.0}; // m, intercept fix to the final approach fix
    RouteRange deceleration {0.25, 0.75};      // m/s^2, on the final approach
    RouteRange final_radius {800.0, 2500.0};   // m, the curved final's arc (a coordinate only when curved)
    // A two-angle final: the braking flown on a second, shallower angle (at most the approach angle),
    // searched over this range; a coordinate (the last) only where given (two_angle_final).
    RouteRange lower_approach_angle {0.05, 0.24}; // rad
    bool two_angle_final = false;

    // The operator's limits: NaN where not given.
    double bank = 20.0 * 3.14159265358979323846 / 180.0; // rad, the most a fix leg banks
    double min_height = std::numeric_limits<double>::quiet_NaN();       // m above ground, before the final approach fix
    double max_path_angle = std::numeric_limits<double>::quiet_NaN();   // rad
    double max_descent_rate = std::numeric_limits<double>::quiet_NaN(); // m/s
    double max_added_time = std::numeric_limits<double>::quiet_NaN();   // s over the baseline
    double max_time = std::numeric_limits<double>::quiet_NaN();         // s
    // Each leg before the final approach holds its altitude and descends late, at the steepest the
    // limits allow (0.9 of max_path_angle and of max_descent; 5 degrees where neither is given), rather
    // than spreading the descent over the leg.
    bool late_descent = false;
    // The overspeed margin (THEORY 12.2's m_Omega) a route keeps unspent, in [0, 1): 0 refuses any overspeed
    // the power estimate predicts; more keeps a reserve.  Never negative (the user's decision: routes stay
    // within the limit, though flown test approaches went past the model's).
    double overspeed_margin = 0.0;
    // Flyability guards.
    // Never climb after a descent or speed up after slowing: each fix's, and the intercept fix's,
    // altitude and speed range capped at the fix before's (the start's for the first) and floored at
    // the final approach fix's (route_coordinate_range walks the chain), so every decoded route obeys.
    bool monotone = false;
    // A pilot's time to react: while descending, the height above the ground (the higher of
    // ground_altitude and the landing site's surface) over the sink rate is at least this (s).  The
    // overspeed limit is the only power limit: a torque floor is about the overspeed it would prevent.
    // On by default (the reaction and recovery timelines behind 15 s are in docs/internals/route.md);
    // NaN is off, which a problem file asks for with 0.
    double min_time_to_ground = route_default_time_to_ground;
    std::vector<RouteArea> areas;
    std::vector<RouteProtected> protect; // needs a baseline
    std::vector<RouteProtected> places;  // reported beside them and not limited (max_increase infinite)

    std::vector<std::string> check_winds;  // as --check_wind takes them
    std::string check_tailwind = "10kt";  // along the final course

    RouteMetric metric;
    // The days the noise is scored in (none: the run's own atmosphere alone).  The levels are averaged
    // over them in energy, by weight, before the metric (robust "mean"), or the worst day's metric is
    // the objective (robust "worst").
    std::vector<RouteWeather> weather;
    bool worst_day = false;
    std::string observers; // the points file, found beside the problem file unless absolute
    std::string baseline;  // a procedure to beat (optional): scored, and the reference for max_added_time
    RouteSearch search;
};

// Reads a route problem (JSON; MANUAL, "niceops_route").  Every length, speed and angle names its
// unit in its key, as in a procedure.  Throws input_error naming the problem.
RouteProblem read_route_problem(const std::string& path);

// The sequences of allowed fixes a route could fly as its free fixes: up to `fixes` distinct allowed
// fixes, each farther along the line from the start to the landing than the last, and within the
// corridor of it.  Indices into problem.allowed.
std::vector<std::vector<std::size_t>> route_fix_sequences(const RouteProblem& problem);

// Whether the search is one per fix sequence (RouteSearch::by_sequence, or its default).
constexpr std::size_t route_by_sequence_most = 32;
bool route_searches_by_sequence(const RouteProblem& problem);

// How far an allowed intercept fix must lie behind the final approach fix, along the final course, m
// (the prescreen's margin "intercept fix behind the final approach fix").
constexpr double route_intercept_behind = 200.0;

// The final length's range: the problem's, except that on a held fix sequence whose last fix is the
// intercept (fixes.intercept "allowed") it ends where that fix would no longer lie route_intercept_behind
// behind the final approach fix, so the search spends nothing on finals the prescreen refuses.
RouteRange route_final_range(const RouteProblem& problem);

// Whether a held fix sequence can be flown at all: false where its intercept fix (fixes.intercept
// "allowed") is not far enough behind the final approach fix at the shortest final.  A sequence without
// a held intercept is always possible.
bool route_sequence_possible(const RouteProblem& problem);

// The deceleration's range for an approach at this speed, path angle and final length: the problem's,
// starting no lower than the braking that fits the final (V^2 cos(gamma) / 2L, the prescreen's
// "deceleration fits the final approach"), so the search spends nothing on brakings that overrun it.
// Where even the range's top overruns, the whole range (the prescreen refuses it).
RouteRange route_deceleration_range(const RouteProblem& problem, double approach_speed, double approach_angle,
        double final_length);

// The coordinates that do not move the decoded route on a held fix sequence, to be frozen: every fix's
// position; the altitude and speed of a slot repeating the sequence's last fix (flown once); and with the
// intercept at the last fix, that fix's own altitude and speed (the intercept's are flown) and the
// intercept distance (the fix sets it).  All false without a held sequence.
std::vector<bool> route_dead_coordinates(const RouteProblem& problem);

// A start for a search on a held fix sequence: the middle of the ranges, with the fixes' and the
// intercept's altitudes on one steady descent from the start's altitude to the final approach fix, and
// their speeds easing from the start's to the approach speed, both in proportion to the distance flown
// (each clamped to its range).  The flight's own geometry, so each sequence starts where it can fly.
std::vector<double> route_sequence_start(const RouteProblem& problem);

// The number of coordinates of x.
std::size_t route_dimension(const RouteProblem& problem);
// The candidates scored at once where the problem does not say: half the threads, up to 8.  Each has a
// niceops setup of its own, which loads the database: past 8 the setups cost more than they gain
// (docs/internals/route.md).
inline std::size_t route_default_workers(unsigned threads)
{
    return std::clamp<std::size_t>(threads / 2, 1, 8);
}

// x decoded: positions in the frame about the start (east, north, meters), altitudes on the track's
// datum.
struct RouteDesign
{
    struct Fix
    {
        double east = 0.0, north = 0.0, altitude = 0.0;
        double speed = 0.0; // flown to this fix
        std::string name;   // an allowed fix's
    };
    std::vector<Fix> fixes;  // the free fixes, in order (an allowed fix chosen twice in a row once)
    Fix intercept;           // on the final course; with a curved final, the arc's start
    Fix final_fix;           // the final approach fix
    // A curved final: the lead-in fix (flown direct to, then the leg to the arc's start along its
    // tangent) and the arc (its center, radius and sense); arc_radius 0 where the final is straight.
    Fix lead_in;
    double arc_radius = 0.0, arc_center_east = 0.0, arc_center_north = 0.0;
    bool arc_right = true;
    bool intercept_allowed = false; // the intercept fix is an allowed fix (RouteProblem::intercept_at_allowed)
    double landing_east = 0.0, landing_north = 0.0;
    double approach_speed = 0.0, approach_angle = 0.0, deceleration = 0.0;
    // The angle the braking is flown on: the approach angle, or a two-angle final's lower angle.
    double braking_angle = 0.0;
    double final_length = 0.0;
    double intercept_length = 0.0; // m, the intercept fix to the final approach fix: along the arc where curved
};
RouteDesign decode_route(const RouteProblem& problem, const std::vector<double>& x);

// The final: the braking run (to the hover over the site, at `deceleration`, on `braking_angle`) and,
// before it, the rest of the final on `approach_angle`.  The run is at most the final's length.
double route_braking_run(double approach_speed, double braking_angle, double deceleration, double final_length);
// A two-angle final's run on its lower angle: the braking run, or with min_time_to_ground the run from
// the height where the steep part's time to the ground reaches it (min_time_to_ground x its sink rate),
// where that is higher.  At most the final's length.
double route_lower_run(const RouteProblem& problem, double approach_speed, double approach_angle, double braking_angle,
        double deceleration, double final_length);
// The final approach fix's altitude: the hover height, the lower run on its angle and the rest of the
// final on the approach angle.
double route_final_fix_altitude(const RouteProblem& problem, double approach_speed, double approach_angle,
        double braking_angle, double deceleration, double final_length);
// Where the searches start a two-angle final's lower angle coordinate: partway down its range, so the
// steep approach with a shallower braking (two coordinates moving together) is near the start.
inline constexpr double route_lower_angle_start = 0.7;
// The index of a two-angle final's lower angle coordinate (the last), and its range given the approach angle.
std::size_t route_lower_angle_index(const RouteProblem& problem);
RouteRange route_lower_angle_range(const RouteProblem& problem, double approach_angle);
// Places the intercept fix (and a curved final's lead-in and arc, d.arc_radius set) intercept_length
// back from d.final_fix, as decode_route does; the intercept's altitude and speed are left as they are.
// Where d.intercept_allowed, the intercept stays at its allowed fix and the join to d.final_fix (arc or
// straight) is placed instead, intercept_length ignored.
void place_intercept(const RouteProblem& problem, RouteDesign& d, double intercept_length);

// The design at the values a procedure would publish: altitudes to 100 ft, speeds to 5 kt, free fixes to
// 0.001 deg (about 100 m; allowed fixes stay where they are), the path angles to 0.5 deg, lengths to
// 0.1 nm (the arc's radius to 0.05 nm) and the deceleration to 0.1 kt/s, each the nearest plus `offsets`
// steps (none where empty), so a search can step along the publishing grid.  It stays a route the problem
// allows: a value off its range (decode_route's, limits.monotone's among them, at the published values
// before it) takes the range's end, and a free fix outside the corridor its edge.
RouteDesign publish_route(const RouteProblem& problem, RouteDesign design, const std::vector<int>& offsets = {});
// How many values `offsets` steps, in its order: each free fix's altitude and speed (and latitude and
// longitude, unless an allowed fix), the approach speed and angle, a two-angle final's lower angle, the
// final length, the deceleration, the intercept's speed and altitude, the arc's radius where there is
// one, and the intercept distance.
std::size_t route_published_values(const RouteDesign& design);

// The design as a procedure (the JSON niceops_procedure reads), and the index, from 1, of its final
// approach fix's segment: the states of later segments are the final approach.
struct RouteProcedure
{
    nlohmann::json json;
    std::size_t final_segment = 0;
};
RouteProcedure route_procedure(const RouteProblem& problem, const RouteDesign& design);

// A constraint's margin: met where value >= 0 (the vortex ring state's where > 0, as the flight check
// refuses at 1 of its boundary), in units of scale for the violation's sum.
struct RouteMargin
{
    std::string name;
    double value = 0.0;
    double scale = 1.0;
};
// The scale of a leg's "speed change" margin (1 less the distance the change needs over the leg's): a leg
// 3 % too short counts as much as any other limit missed whole, so the search leaves such routes before
// it trades them against the other limits (docs/internals/route.md).
inline constexpr double route_speed_change_scale = 0.03;
bool feasible(const std::vector<RouteMargin>& margins);
// Sum of the shortfalls, each over its scale: 0 when feasible.
double violation(const std::vector<RouteMargin>& margins);

// The margins found from the design alone: the turn onto each fix and the intercept of the final
// course (approximations of fly()'s refusals, for screening; fly() decides), the room on each leg to a fix
// to change to its speed (generous, to refuse none that fly() would accept), the steady vortex ring
// state on each leg and on the final approach (in calm air and in the tailwind), the path angle and
// descent rate limits, and the deceleration fitting the final approach.
// `baseline_time` is the baseline's duration (NaN without one): with a time limit, a lower bound on the
// flight time (each leg's chord at the faster of its two speeds, the braking and the hover) refuses only
// candidates that cannot meet it.
std::vector<RouteMargin> prescreen(const RouteProblem& problem, const RouteDesign& design,
        const RotorcraftPerformance& vehicle, double baseline_time = std::numeric_limits<double>::quiet_NaN());
// That lower bound on the flight time, s.
double route_time_bound(const RouteProblem& problem, const RouteDesign& design);

// The margins of the flown states: the flight checks in each wind, the height and area limits, the
// flown path angle and descent rate, the time limit, and reaching the landing site.
// `baseline_time` is the baseline's duration (NaN without one).
std::vector<RouteMargin> flown_margins(const RouteProblem& problem, const std::vector<ProcedureState>& states,
        std::size_t final_segment, const RotorcraftPerformance& vehicle, double baseline_time);

// The most engine power the flown states need in the winds of the flight checks: reported, not a limit
// (the overspeed margin is the only power limit).
struct RoutePower
{
    double of_hover = 0.0;                                       // fraction of hover power
    double of_takeoff = std::numeric_limits<double>::quiet_NaN(); // NaN where the vehicle file gives no takeoff power
    double t = 0.0;                                              // s
    std::string wind;                                            // CheckWind::label
};
RoutePower route_peak_power(const RouteProblem& problem, const std::vector<ProcedureState>& states,
        const RotorcraftPerformance& vehicle);

// Weighted points: name, lat, lon, weight (people, or 1 for a place).
struct RoutePoint
{
    std::string name;
    double latitude = 0.0, longitude = 0.0;
    double weight = 1.0;
};
// The protected places, then the reported ones, as points of weight 0: scored with the others and counted
// in no metric.
std::vector<RoutePoint> place_points(const RouteProblem& problem);
// Each protected place's margin: its limit (RouteProtected::limit) less the route's level there, dB; the
// smallest over the rows.  A row of `levels` and `baseline_levels` is one weather day, or the days combined,
// in place_points' order.
std::vector<RouteMargin> protected_margins(const RouteProblem& problem, const std::vector<std::vector<double>>& levels,
        const std::vector<std::vector<double>>& baseline_levels);
// Reads a CSV with a header naming name, lat, lon and optionally weight (or population).
std::vector<RoutePoint> read_route_points(const std::string& path);

// The points grouped into at most k clusters (weighted k-means in a local plane, k-means++ seeded): each
// at its members' weighted centroid with their summed weight.  For scoring the search faster; finalists
// are rescored at the points themselves.
std::vector<RoutePoint> cluster_route_points(const std::vector<RoutePoint>& points, std::size_t k, std::uint32_t seed);

// What each coordinate of x sets, and the range it spans: value = low + (high - low) x_i.  Ranges a
// planner sets are named by `range` (the problem's key: "altitude", "speed", "approach_speed",
// "approach_angle", "final_length", "intercept_length", "deceleration", "corridor"), the others
// (where along its share a fix lies) by "".
struct RouteCoordinate
{
    std::string name;   // "fix 1 altitude", "approach speed", ...
    std::string range;  // the problem's range key, or ""
    std::string unit;   // for reports: "ft", "kt", "deg", "nm", "kt/s"
    double to_unit = 1.0; // report value = value / to_unit
};
std::vector<RouteCoordinate> route_coordinates(const RouteProblem& problem);
// Coordinate i's range at x (the intercept altitude's low end is the final approach fix's altitude).
RouteRange route_coordinate_range(const RouteProblem& problem, const std::vector<double>& x, std::size_t i);
// The problem's own range that a RouteCoordinate::range names, or null ("corridor", "").
RouteRange RouteProblem::* route_planner_range(const std::string& range);
// Whether coordinate i sits at an end of its range at x (within half a percent) and the route flies it: a
// range without width has no ends to be at, and of a fix sequence the coordinates it does not use
// (route_dead_coordinates) say nothing about the route.
bool route_at_range_end(const RouteProblem& problem, const std::vector<double>& x, std::size_t i);
// What holds the top or bottom end of coordinate i's range at x short of the problem's own ("the final
// approach fix's altitude", ...); empty where that end is the problem's own, so that only widening the
// problem's range would let the coordinate go on.
std::string route_range_holder(const RouteProblem& problem, const std::vector<double>& x, std::size_t i, bool top);
// x re-expressed for another problem whose ranges differ, every coordinate keeping its value (within the
// new ranges).
std::vector<double> route_reencode(const RouteProblem& from, const RouteProblem& to, const std::vector<double>& x);

// Every metric of one candidate's levels at the points (dB, or weight for above), and the smooth
// objective the search ranks by: the metric itself, except above (a logistic of 1 dB in place of the
// step) and max (a soft maximum of 1 dB).
struct RouteScore
{
    double energy_mean = 0.0;
    double above = std::numeric_limits<double>::quiet_NaN();
    double max = 0.0;
    double energy_sum = 0.0;
    double objective = 0.0;
};
RouteScore score_route(const RouteMetric& metric, const std::vector<double>& levels,
        const std::vector<RoutePoint>& points);

// A feasible route's rank key: its objective, or for Kind::above the percent of the points' weight, so
// that the key stays far under an infeasible route's (which starts at route_infeasible_key) and the
// search does not depend on the weights' scale.
inline constexpr double route_infeasible_key = 1.0e6;
// Whether a protected place's limit holds a route: its margin is under 5 % of its scale.  By the place's whole
// name, since one place's may be part of another's.
bool route_place_binds(const std::vector<RouteMargin>& margins, const std::string& place);
// The key of a route that holds every flight limit and is too loud at a protected place, by the violation of
// those margins: after every feasible route and before every one that breaks a flight limit, whose noise is
// never found.  Ranked together, a route a second over its time hid a noise violation of any size, and the
// search settled there.
double route_too_loud_key(double violation);
double route_key(const RouteMetric& metric, double objective, const std::vector<RoutePoint>& points);

// A distance between two designs, in meters: the mean of their flown tracks' horizontal separation
// and of their altitude difference over the fraction of the way, each sampled at 50 points.  For
// telling finalists apart.
double route_distance(const std::vector<ProcedureState>& a, const std::vector<ProcedureState>& b);

// CMA-ES (Hansen 2016, "The CMA Evolution Strategy: A Tutorial") on the unit cube: ask for a
// generation, tell it each candidate's rank key (lower better).  Candidates are sampled freely and
// clipped to the cube by the caller (clip), the key carrying the distance clipped.
class RouteCmaes
{
public:
    RouteCmaes(std::size_t dimension, std::vector<double> mean, double sigma, std::size_t population, std::uint32_t seed);
    std::vector<std::vector<double>> ask();
    void tell(const std::vector<std::vector<double>>& candidates, const std::vector<double>& keys);
    double sigma() const
    {
        return sigma_;
    }
    const std::vector<double>& mean() const
    {
        return mean_;
    }

private:
    void decompose();
    std::size_t n_, lambda_, mu_;
    std::vector<double> weights_;
    double mueff_, cc_, cs_, c1_, cmu_, damps_, chi_n_;
    std::vector<double> mean_, pc_, ps_;
    std::vector<double> C_, B_, D_; // covariance, eigenvectors (columns), sqrt eigenvalues
    double sigma_;
    std::size_t generation_ = 0, decomposed_at_ = 0;
    std::mt19937 rng_;
};

// x clipped to the cube, and the squared distance it moved.
std::vector<double> clip(const std::vector<double>& x, double& moved);

} // namespace niceops
