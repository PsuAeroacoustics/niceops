#include "route.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <numeric>
#include <sstream>
#include <utility>

#include "atmosphere_profile.hpp"
#include "util/constants.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

const std::map<std::string, double> lengths = {{"ft", ft2m}, {"m", 1.0}, {"nm", 1852.0}};
const std::map<std::string, double> speeds = {{"kt", knot}, {"mps", 1.0}, {"fps", ft2m}};
const std::map<std::string, double> rates = {{"fpm", ft2m / 60.0}, {"mps", 1.0}};
const std::map<std::string, double> accelerations = {{"kt_per_s", knot}, {"mps2", 1.0}};
const std::map<std::string, double> angles = {{"deg", deg_to_rad}};
const std::map<std::string, double> times = {{"s", 1.0}};

// The key `name_unit` of object, one spelling of it: its JSON value and its scale, or null.
std::pair<const nlohmann::json*, double> find_quantity(const nlohmann::json& object, const std::string& where,
        const std::string& name, const std::map<std::string, double>& units)
{
    const nlohmann::json* found = nullptr;
    std::string found_key;
    double scale = 1.0;
    for (const auto& [suffix, s] : units)
    {
        const std::string key = name + "_" + suffix;
        if (!object.contains(key))
            continue;
        if (found != nullptr)
            input_error(where, " gives both ", found_key, " and ", key, "; give one.");
        found = &object[key];
        found_key = key;
        scale = s;
    }
    if (object.contains(name))
        input_error(where, ": ", name, " needs its unit in its name (", name, "_", units.begin()->first,
                ", ...); a bare number is refused.");
    return {found, scale};
}

double number(const nlohmann::json& value, const std::string& where, const std::string& name)
{
    if (!value.is_number() || !std::isfinite(value.get<double>()))
        input_error(where, ": ", name, " must be a finite number.");
    return value.get<double>();
}

double quantity(const nlohmann::json& object, const std::string& where, const std::string& name,
        const std::map<std::string, double>& units, bool required)
{
    const auto [value, scale] = find_quantity(object, where, name, units);
    if (value == nullptr)
    {
        if (required)
            input_error(where, " needs ", name, " (", name, "_", units.begin()->first, ", ...).");
        return std::numeric_limits<double>::quiet_NaN();
    }
    return number(*value, where, name) * scale;
}

// A range, [low, high] in one unit; left as `fallback` when absent.
RouteRange range(const nlohmann::json& object, const std::string& where, const std::string& name,
        const std::map<std::string, double>& units, RouteRange fallback)
{
    const auto [value, scale] = find_quantity(object, where, name, units);
    if (value == nullptr)
        return fallback;
    if (!value->is_array() || value->size() != 2)
        input_error(where, ": ", name, " must be a range, [low, high].");
    RouteRange r {number((*value)[0], where, name) * scale, number((*value)[1], where, name) * scale};
    if (!(r.low <= r.high))
        input_error(where, ": ", name, " must run from low to high.");
    return r;
}

void refuse_unknown(const nlohmann::json& object, const std::string& where, const std::vector<std::string>& plain,
        const std::vector<std::pair<std::string, const std::map<std::string, double>*>>& quantities)
{
    if (!object.is_object())
        input_error(where, " must be a JSON object.");
    for (const auto& item : object.items())
    {
        const std::string& key = item.key();
        bool known = std::find(plain.begin(), plain.end(), key) != plain.end();
        for (const auto& [name, units] : quantities)
            for (const auto& unit : *units)
                known = known || key == name + "_" + unit.first || key == name;
        if (!known)
            input_error(where, ": unknown key \"", key, "\".");
    }
}

Geodetic position(const nlohmann::json& object, const std::string& where)
{
    for (const char* key : {"lat", "lon"})
        if (!object.contains(key))
            input_error(where, " needs ", key, " (degrees).");
    Geodetic g {number(object["lat"], where, "lat"), number(object["lon"], where, "lon"), 0.0};
    if (!(std::fabs(g.latitude) <= 90.0) || !(std::fabs(g.longitude) <= 180.0))
        input_error(where, " is not a WGS84 position.");
    return g;
}

std::size_t whole(const nlohmann::json& object, const std::string& where, const char* key, std::size_t fallback,
        std::size_t low, std::size_t high)
{
    if (!object.contains(key))
        return fallback;
    if (!object[key].is_number_integer() || object[key].get<long long>() < static_cast<long long>(low)
            || object[key].get<long long>() > static_cast<long long>(high))
        input_error(where, ": ", key, " must be a whole number from ", low, " to ", high, ".");
    return static_cast<std::size_t>(object[key].get<long long>());
}

double wrap_angle(double a)
{
    return std::remainder(a, 2.0 * pi);
}

// Vortex ring metric of steady flight at airspeed V along path angle gamma (up positive), the disc
// level: in-plane V cos(gamma), through the disc V sin(gamma), both over v_h.
double steady_vortex_ring(double V, double gamma, double vh)
{
    return vortex_ring_metric(V * std::cos(gamma) / vh, V * std::sin(gamma) / vh);
}

// Even-odd point in polygon, and the distance to its boundary, in the plane.
struct Ring
{
    std::vector<double> x, y;
};
bool inside(const Ring& r, double px, double py)
{
    bool in = false;
    const std::size_t n = r.x.size();
    for (std::size_t i = 0, j = n - 1; i < n; j = i++)
        if ((r.y[i] > py) != (r.y[j] > py)
                && px < (r.x[j] - r.x[i]) * (py - r.y[i]) / (r.y[j] - r.y[i]) + r.x[i])
            in = !in;
    return in;
}
double boundary_distance(const Ring& r, double px, double py)
{
    double best = std::numeric_limits<double>::infinity();
    const std::size_t n = r.x.size();
    for (std::size_t i = 0, j = n - 1; i < n; j = i++)
    {
        const double ex = r.x[i] - r.x[j], ey = r.y[i] - r.y[j];
        const double len2 = ex * ex + ey * ey;
        const double t = len2 > 0.0 ? std::clamp(((px - r.x[j]) * ex + (py - r.y[j]) * ey) / len2, 0.0, 1.0) : 0.0;
        best = std::min(best, std::hypot(px - r.x[j] - t * ex, py - r.y[j] - t * ey));
    }
    return best;
}

double hover_induced_velocity(const RotorcraftPerformance& v)
{
    return std::sqrt(v.mass * standard_gravity / (2.0 * v.density * pi * v.radius * v.radius));
}

} // namespace

// ---------------------------------------------------------------------------------------------
// The problem

RouteProblem niceops::read_route_problem(const std::string& path)
{
    std::ifstream in(path);
    if (!in)
        input_error("Cannot open route problem ", path, ".");
    nlohmann::json doc;
    try
    {
        in >> doc;
    }
    catch (const std::exception& e)
    {
        input_error("Route problem ", path, " is not JSON: ", e.what());
    }
    const std::string w = "Route problem " + path;
    refuse_unknown(doc, w, {"start", "landing", "fixes", "ranges", "limits", "check_winds", "metric", "observers",
                                   "baseline", "search"},
            {{"ground_alt", &lengths}, {"check_tailwind", &speeds}});
    RouteProblem p;
    p.path = path;

    if (!doc.contains("start"))
        input_error(w, " needs a \"start\" object.");
    const auto& start = doc["start"];
    const std::string ws = w + ", start";
    refuse_unknown(start, ws, {"lat", "lon"}, {{"alt", &lengths}, {"speed", &speeds}, {"course", &angles}});
    p.start = position(start, ws);
    p.start_altitude = quantity(start, ws, "alt", lengths, true);
    p.start_speed = quantity(start, ws, "speed", speeds, true);
    p.start_course = quantity(start, ws, "course", angles, true);
    if (!(p.start_speed > 5.0))
        input_error(ws, ": the route starts in flight, above 10 kt.");
    const double ground = quantity(doc, w, "ground_alt", lengths, false);
    p.ground_altitude = std::isnan(ground) ? 0.0 : ground;

    if (!doc.contains("landing"))
        input_error(w, " needs a \"landing\" object.");
    const auto& landing = doc["landing"];
    const std::string wl = w + ", landing";
    refuse_unknown(landing, wl, {"lat", "lon"},
            {{"alt", &lengths}, {"course", &angles}, {"hover_height", &lengths}, {"hover", &times}});
    p.landing = position(landing, wl);
    p.landing_altitude = quantity(landing, wl, "alt", lengths, true);
    p.final_course = quantity(landing, wl, "course", angles, true);
    const double hh = quantity(landing, wl, "hover_height", lengths, false);
    if (!std::isnan(hh))
        p.hover_height = hh;
    const double ht = quantity(landing, wl, "hover", times, false);
    if (!std::isnan(ht))
        p.hover_time = ht;
    if (!(p.hover_height > 0.0) || !(p.hover_time > 0.0))
        input_error(wl, ": hover_height and hover must be positive.");
    if (p.landing_altitude < p.ground_altitude)
        input_error(wl, ": alt is below ground_alt.");

    if (doc.contains("fixes"))
    {
        const auto& fixes = doc["fixes"];
        const std::string wf = w + ", fixes";
        refuse_unknown(fixes, wf, {"count", "allowed"}, {{"corridor", &lengths}});
        p.fixes = whole(fixes, wf, "count", 1, 0, 6);
        const double corridor = quantity(fixes, wf, "corridor", lengths, false);
        if (!std::isnan(corridor))
            p.corridor = corridor;
        if (!(p.corridor >= 0.0))
            input_error(wf, ": corridor must not be negative.");
        if (fixes.contains("allowed"))
        {
            if (!fixes["allowed"].is_array() || fixes["allowed"].empty())
                input_error(wf, ": allowed must be a non-empty list of fixes.");
            std::size_t k = 0;
            for (const auto& f : fixes["allowed"])
            {
                const std::string wa = wf + ", allowed " + std::to_string(++k);
                refuse_unknown(f, wa, {"name", "lat", "lon"}, {});
                const std::string name = f.contains("name") && f["name"].is_string() ? f["name"].get<std::string>()
                                                                                     : "fix " + std::to_string(k);
                p.allowed.emplace_back(name, position(f, wa));
            }
        }
    }

    if (doc.contains("ranges"))
    {
        const auto& r = doc["ranges"];
        const std::string wr = w + ", ranges";
        refuse_unknown(r, wr, {},
                {{"alt", &lengths}, {"speed", &speeds}, {"approach_speed", &speeds}, {"approach_angle", &angles},
                        {"final", &lengths}, {"intercept", &lengths}, {"deceleration", &accelerations}});
        p.altitude = range(r, wr, "alt", lengths, p.altitude);
        p.speed = range(r, wr, "speed", speeds, p.speed);
        p.approach_speed = range(r, wr, "approach_speed", speeds, p.approach_speed);
        p.approach_angle = range(r, wr, "approach_angle", angles, p.approach_angle);
        p.final_length = range(r, wr, "final", lengths, p.final_length);
        p.intercept_length = range(r, wr, "intercept", lengths, p.intercept_length);
        p.deceleration = range(r, wr, "deceleration", accelerations, p.deceleration);
        if (!(p.speed.low > 5.0) || !(p.approach_speed.low > 5.0))
            input_error(wr, ": speeds must be above 10 kt.");
        if (!(p.approach_angle.low > 0.0) || !(p.approach_angle.high < 0.5))
            input_error(wr, ": approach_angle is a descent's, between 0 and 28 degrees.");
        if (!(p.final_length.low > 0.0) || !(p.intercept_length.low > 0.0) || !(p.deceleration.low > 0.0))
            input_error(wr, ": final, intercept and deceleration must be positive.");
    }
    if (p.altitude.low < p.ground_altitude)
        input_error(w, ": the altitude range reaches below ground_alt.");

    if (doc.contains("limits"))
    {
        const auto& l = doc["limits"];
        const std::string wl2 = w + ", limits";
        refuse_unknown(l, wl2, {"areas"},
                {{"bank", &angles}, {"min_height", &lengths}, {"max_path_angle", &angles}, {"max_descent", &rates},
                        {"max_added_time", &times}, {"max_time", &times}});
        const double bank = quantity(l, wl2, "bank", angles, false);
        if (!std::isnan(bank))
            p.bank = bank;
        if (!(p.bank > 0.0 && p.bank < 60.0 * deg_to_rad))
            input_error(wl2, ": bank must be between 0 and 60 degrees.");
        p.min_height = quantity(l, wl2, "min_height", lengths, false);
        p.max_path_angle = quantity(l, wl2, "max_path_angle", angles, false);
        p.max_descent_rate = quantity(l, wl2, "max_descent", rates, false);
        p.max_added_time = quantity(l, wl2, "max_added_time", times, false);
        p.max_time = quantity(l, wl2, "max_time", times, false);
        for (const double v : {p.max_path_angle, p.max_descent_rate, p.max_time})
            if (!std::isnan(v) && !(v > 0.0))
                input_error(wl2, ": max_path_angle, max_descent and max_time must be positive.");
        if (l.contains("areas"))
        {
            if (!l["areas"].is_array())
                input_error(wl2, ": areas must be a list.");
            std::size_t k = 0;
            for (const auto& a : l["areas"])
            {
                const std::string wa = wl2 + ", area " + std::to_string(++k);
                refuse_unknown(a, wa, {"name", "polygon", "no_overflight"}, {{"min_alt", &lengths}});
                RouteArea area;
                area.name = a.contains("name") && a["name"].is_string() ? a["name"].get<std::string>()
                                                                        : "area " + std::to_string(k);
                if (!a.contains("polygon") || !a["polygon"].is_array() || a["polygon"].size() < 3)
                    input_error(wa, ": polygon must list at least three [lat, lon] corners.");
                for (const auto& c : a["polygon"])
                {
                    if (!c.is_array() || c.size() != 2)
                        input_error(wa, ": each corner is [lat, lon].");
                    area.ring.push_back({number(c[0], wa, "lat"), number(c[1], wa, "lon"), 0.0});
                }
                area.min_altitude = quantity(a, wa, "min_alt", lengths, false);
                area.no_overflight = a.contains("no_overflight") && a["no_overflight"].is_boolean()
                        && a["no_overflight"].get<bool>();
                if (area.no_overflight == !std::isnan(area.min_altitude))
                    input_error(wa, " needs min_alt or no_overflight: true, one of them.");
                p.areas.push_back(area);
            }
        }
    }
    if (doc.contains("check_winds"))
    {
        if (!doc["check_winds"].is_array())
            input_error(w, ": check_winds must be a list of winds (\"12kt,270\").");
        for (const auto& c : doc["check_winds"])
        {
            if (!c.is_string())
                input_error(w, ": check_winds must be a list of winds (\"12kt,270\").");
            p.check_winds.push_back(c.get<std::string>());
        }
    }
    const double tailwind = quantity(doc, w, "check_tailwind", speeds, false);
    if (!std::isnan(tailwind))
    {
        if (!(tailwind >= 0.0))
            input_error(w, ": check_tailwind must not be negative.");
        std::ostringstream text;
        text.precision(17);
        text << tailwind << "mps";
        p.check_tailwind = text.str();
    }

    if (!doc.contains("metric"))
        input_error(w, " needs a \"metric\": {\"kind\": energy_mean, above, max or energy_sum, \"level\": sel or lamax}.");
    {
        const auto& m = doc["metric"];
        const std::string wm = w + ", metric";
        const std::map<std::string, double> db = {{"db", 1.0}};
        refuse_unknown(m, wm, {"kind", "level"}, {{"threshold", &db}});
        const std::map<std::string, RouteMetric::Kind> kinds = {{"energy_mean", RouteMetric::Kind::energy_mean},
                {"above", RouteMetric::Kind::above}, {"max", RouteMetric::Kind::max},
                {"energy_sum", RouteMetric::Kind::energy_sum}};
        if (!m.contains("kind") || !m["kind"].is_string() || kinds.count(m["kind"].get<std::string>()) == 0)
            input_error(wm, ": kind must be energy_mean, above, max or energy_sum.");
        p.metric.kind = kinds.at(m["kind"].get<std::string>());
        if (m.contains("level"))
        {
            if (!m["level"].is_string() || (m["level"] != "sel" && m["level"] != "lamax"))
                input_error(wm, ": level must be sel or lamax.");
            p.metric.level = m["level"] == "sel" ? RouteMetric::Level::sel : RouteMetric::Level::lamax;
        }
        p.metric.threshold = quantity(m, wm, "threshold", db, p.metric.kind == RouteMetric::Kind::above);
        if (p.metric.kind != RouteMetric::Kind::above && !std::isnan(p.metric.threshold))
            input_error(wm, ": threshold_db is for kind above.");
    }
    if (!doc.contains("observers") || !doc["observers"].is_string())
        input_error(w, " needs \"observers\", the points file (name, lat, lon, weight).");
    // Files the problem names are found beside it, unless absolute.
    const auto beside = [&](const std::string& file) {
        const std::filesystem::path f(file);
        return f.is_absolute() ? file : (std::filesystem::path(path).parent_path() / f).string();
    };
    p.observers = beside(doc["observers"].get<std::string>());
    if (doc.contains("baseline"))
    {
        if (!doc["baseline"].is_string())
            input_error(w, ": baseline must be a procedure file's path.");
        p.baseline = beside(doc["baseline"].get<std::string>());
    }
    if (!std::isnan(p.max_added_time) && p.baseline.empty())
        input_error(w, ": limits.max_added_time is over the baseline, which is not given.");

    if (doc.contains("search"))
    {
        const auto& s = doc["search"];
        const std::string wsr = w + ", search";
        refuse_unknown(s, wsr, {"method", "seed", "population", "generations", "restarts", "evaluations", "finalists"},
                {{"separation", &lengths}});
        if (s.contains("method"))
        {
            const std::string m = s["method"].is_string() ? s["method"].get<std::string>() : "";
            if (m == "cmaes")
                p.search.method = RouteSearch::Method::cmaes;
            else if (m == "random")
                p.search.method = RouteSearch::Method::random;
            else if (m == "de")
                p.search.method = RouteSearch::Method::de;
            else if (m == "mads")
                p.search.method = RouteSearch::Method::mads;
            else if (m == "bo")
                p.search.method = RouteSearch::Method::bo;
            else if (m == "cmaes_mads")
                p.search.method = RouteSearch::Method::cmaes_mads;
            else
                input_error(wsr, ": method must be one of cmaes, cmaes_mads, mads, de, bo and random.");
        }
        p.search.evaluations = whole(s, wsr, "evaluations", 0, 1, 10000000);
        p.search.seed = static_cast<std::uint32_t>(whole(s, wsr, "seed", p.search.seed, 0, 4294967295ULL));
        p.search.population = whole(s, wsr, "population", p.search.population, 4, 256);
        p.search.generations = whole(s, wsr, "generations", p.search.generations, 1, 10000);
        p.search.restarts = whole(s, wsr, "restarts", p.search.restarts, 1, 64);
        p.search.finalists = whole(s, wsr, "finalists", p.search.finalists, 1, 20);
        const double sep = quantity(s, wsr, "separation", lengths, false);
        if (!std::isnan(sep))
            p.search.separation = sep;
    }
    return p;
}

std::size_t niceops::route_dimension(const RouteProblem& p)
{
    return 4 * p.fixes + 3 + 4;
}

// ---------------------------------------------------------------------------------------------
// Decoding

RouteDesign niceops::decode_route(const RouteProblem& p, const std::vector<double>& x)
{
    assert(x.size() == route_dimension(p));
    const LocalFrame frame(p.start);
    RouteDesign d;
    const Vec3 pad = frame.to_local(p.landing);
    d.landing_east = pad.x;
    d.landing_north = pad.y;
    const double ue = std::sin(p.final_course), un = std::cos(p.final_course);
    std::size_t k = 4 * p.fixes;
    d.approach_speed = p.approach_speed.at(x[k + 3]);
    d.approach_angle = p.approach_angle.at(x[k + 4]);
    d.final_length = p.final_length.at(x[k + 5]);
    d.deceleration = p.deceleration.at(x[k + 6]);
    d.final_fix.east = pad.x - ue * d.final_length;
    d.final_fix.north = pad.y - un * d.final_length;
    d.final_fix.altitude = p.landing_altitude + p.hover_height + d.final_length * std::tan(d.approach_angle);
    d.final_fix.speed = d.approach_speed;
    const double intercept = p.intercept_length.at(x[k]);
    d.intercept.east = d.final_fix.east - ue * intercept;
    d.intercept.north = d.final_fix.north - un * intercept;
    const double low = std::max(p.altitude.low, d.final_fix.altitude);
    d.intercept.altitude = low + (std::max(low, p.altitude.high) - low) * x[k + 1];
    d.intercept.speed = p.speed.at(x[k + 2]);

    // Free fixes along the start-to-intercept line, each in its own share of it so they stay in order.
    const double le = d.intercept.east, ln = d.intercept.north;
    const double length = std::hypot(le, ln);
    const double ae = length > 0.0 ? le / length : 0.0, an = length > 0.0 ? ln / length : 1.0;
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        const double* v = &x[4 * i];
        const double along = (static_cast<double>(i) + 0.15 + 0.7 * v[0]) / static_cast<double>(p.fixes) * length;
        const double cross = (2.0 * v[1] - 1.0) * p.corridor;
        RouteDesign::Fix f;
        f.east = ae * along + an * cross; // right of the line, positive
        f.north = an * along - ae * cross;
        f.altitude = p.altitude.at(v[2]);
        f.speed = p.speed.at(v[3]);
        if (!p.allowed.empty())
        {
            double best = std::numeric_limits<double>::infinity();
            for (const auto& [name, g] : p.allowed)
            {
                const Vec3 q = frame.to_local(g);
                const double dist = std::hypot(q.x - f.east, q.y - f.north);
                if (dist < best)
                {
                    best = dist;
                    f.east = q.x;
                    f.north = q.y;
                    f.name = name;
                }
            }
            if (!d.fixes.empty() && d.fixes.back().name == f.name)
                continue;
        }
        d.fixes.push_back(f);
    }
    return d;
}

RouteProcedure niceops::route_procedure(const RouteProblem& p, const RouteDesign& d)
{
    const LocalFrame frame(p.start);
    nlohmann::json j;
    j["start"] = {{"lat", p.start.latitude}, {"lon", p.start.longitude}, {"alt_m", p.start_altitude},
            {"speed_mps", p.start_speed}, {"course_deg", p.start_course * rad_to_deg},
            {"ground_alt_m", p.ground_altitude}};
    auto& segs = j["segments"] = nlohmann::json::array();
    // Each leg changes to its speed on the way, guided (a speed segment would fly straight on).
    const auto fix_to = [&](const char* type, const RouteDesign::Fix& f, double speed) {
        const Geodetic g = frame.to_geodetic(Vec3(f.east, f.north, 0.0));
        segs.push_back({{"type", type}, {"lat", g.latitude}, {"lon", g.longitude}, {"alt_m", f.altitude},
                {"bank_deg", p.bank * rad_to_deg}, {"to_speed_mps", speed}});
    };
    for (const auto& f : d.fixes)
        fix_to("direct_to", f, f.speed);
    fix_to("direct_to", d.intercept, d.intercept.speed);
    fix_to("track_to", d.final_fix, d.approach_speed);
    RouteProcedure out;
    out.final_segment = segs.size();
    // The final approach: guided down the final course to the point where braking starts (track_to's
    // altitude guidance aims at that point, so the path angle holds), then decelerating along the path
    // angle to stop over the site at the hover height.
    const double cg = std::cos(d.approach_angle);
    const double braking = d.approach_speed * d.approach_speed * cg / (2.0 * d.deceleration);
    if (d.final_length - braking > 1.0)
    {
        RouteDesign::Fix brake;
        brake.east = d.landing_east - std::sin(p.final_course) * braking;
        brake.north = d.landing_north - std::cos(p.final_course) * braking;
        brake.altitude = p.landing_altitude + p.hover_height + braking * std::tan(d.approach_angle);
        fix_to("track_to", brake, d.approach_speed);
    }
    segs.push_back({{"type", "speed"}, {"to_speed_mps", 0.0}, {"rate_mps2", d.deceleration},
            {"angle_deg", -d.approach_angle * rad_to_deg}});
    segs.push_back({{"type", "hover"}, {"duration_s", p.hover_time}});
    out.json = std::move(j);
    return out;
}

// ---------------------------------------------------------------------------------------------
// Margins

bool niceops::feasible(const std::vector<RouteMargin>& margins)
{
    return violation(margins) == 0.0;
}

double niceops::violation(const std::vector<RouteMargin>& margins)
{
    double sum = 0.0;
    for (const auto& m : margins)
    {
        const bool vortex = m.name.rfind("vortex ring", 0) == 0;
        if (std::isnan(m.value))
            continue;
        if (m.value < 0.0 || (vortex && m.value <= 0.0))
            sum += std::max(-m.value, 1e-12) / m.scale;
    }
    return sum;
}

std::vector<RouteMargin> niceops::prescreen(const RouteProblem& p, const RouteDesign& d, const RotorcraftPerformance& v)
{
    std::vector<RouteMargin> out;
    const double vh = hover_induced_velocity(v);
    // The legs, in order: from the start through each fix to the intercept fix, then to the final fix.
    struct Point
    {
        double e, n, z, speed;
        const char* kind;
    };
    std::vector<Point> pts {{0.0, 0.0, p.start_altitude, p.start_speed, "start"}};
    for (const auto& f : d.fixes)
        pts.push_back({f.east, f.north, f.altitude, f.speed, "direct_to"});
    pts.push_back({d.intercept.east, d.intercept.north, d.intercept.altitude, d.intercept.speed, "direct_to"});
    pts.push_back({d.final_fix.east, d.final_fix.north, d.final_fix.altitude, d.approach_speed, "track_to"});
    double course = p.start_course;
    for (std::size_t i = 1; i < pts.size(); i++)
    {
        const auto& a = pts[i - 1];
        const auto& b = pts[i];
        const double de = b.e - a.e, dn = b.n - a.n;
        const double leg = std::hypot(de, dn);
        const double leg_course = std::atan2(de, dn);
        const double turn = wrap_angle(leg_course - course);
        const double radius = b.speed * b.speed / (standard_gravity * std::tan(p.bank));
        const std::string name = "leg " + std::to_string(i);
        if (std::string(b.kind) == "direct_to")
        {
            // The fix must lie outside the turn circle on its side, with room to roll in.
            const double side = turn >= 0.0 ? 1.0 : -1.0;
            const double ce = a.e + side * radius * std::cos(course), cn = a.n - side * radius * std::sin(course);
            out.push_back({name + " turn onto its fix", std::hypot(b.e - ce, b.n - cn) / radius - 1.3, 1.0});
        }
        else
        {
            // A track leg needs room to turn onto the final course and settle: about a radius per right
            // angle turned, and a radius more.
            const double onto = std::fabs(wrap_angle(p.final_course - course));
            out.push_back({"intercept of the final course", leg / (radius * (1.0 + onto / (0.5 * pi)) + radius) - 1.0, 1.0});
        }
        const double gamma = std::atan2(b.z - a.z, std::max(leg, 1.0));
        if (std::fabs(gamma) > 0.5)
            out.push_back({name + " path angle (fly() holds 28 deg)", 1.0 - std::fabs(gamma) / 0.5, 1.0});
        if (gamma < 0.0)
            out.push_back({"vortex ring state, " + name + " (steady, calm air)", steady_vortex_ring(b.speed, gamma, vh) - 1.0, 1.0});
        if (!std::isnan(p.max_path_angle))
            out.push_back({name + " path angle", 1.0 - std::fabs(gamma) / p.max_path_angle, 1.0});
        if (!std::isnan(p.max_descent_rate))
            out.push_back({name + " descent rate", 1.0 + b.speed * std::sin(gamma) / p.max_descent_rate, 1.0});
        course = leg_course;
    }
    // The final approach, steady at the approach speed, in calm air and in the tailwind.
    const double g = -d.approach_angle;
    out.push_back({"vortex ring state, final approach (steady, calm air)", steady_vortex_ring(d.approach_speed, g, vh) - 1.0, 1.0});
    const double tail = parse_surface_wind(p.check_tailwind + ",0", meters).speed;
    if (tail > 0.0)
    {
        // The ground path is flown as it is; through the air the tailwind slows it and steepens it.
        const double ge = d.approach_speed * std::cos(g) - tail, gu = d.approach_speed * std::sin(g);
        out.push_back({"vortex ring state, final approach (steady, tailwind)",
                steady_vortex_ring(std::hypot(ge, gu), std::atan2(gu, ge), vh) - 1.0, 1.0});
    }
    if (!std::isnan(p.max_path_angle))
        out.push_back({"final approach path angle", 1.0 - d.approach_angle / p.max_path_angle, 1.0});
    if (!std::isnan(p.max_descent_rate))
        out.push_back({"final approach descent rate", 1.0 - d.approach_speed * std::sin(d.approach_angle) / p.max_descent_rate, 1.0});
    const double braking = d.approach_speed * d.approach_speed * std::cos(d.approach_angle) / (2.0 * d.deceleration);
    out.push_back({"deceleration fits the final approach", 1.0 - braking / d.final_length, 1.0});
    return out;
}

std::vector<RouteMargin> niceops::flown_margins(const RouteProblem& p, const std::vector<ProcedureState>& states,
        std::size_t final_segment, const RotorcraftPerformance& v, double baseline_time)
{
    std::vector<RouteMargin> out;
    for (const auto& wind : check_winds(states, p.check_winds, p.check_tailwind))
    {
        const auto m = margins(check_flight(states, v, wind));
        out.push_back({"vortex ring state in " + wind.label, m.vortex_ring, 1.0});
        if (!std::isnan(m.rotor_energy))
            out.push_back({"rotor overspeed in " + wind.label, m.rotor_energy, 1.0});
    }
    const LocalFrame frame(p.start);
    std::vector<Ring> rings;
    for (const auto& a : p.areas)
    {
        Ring r;
        for (const auto& c : a.ring)
        {
            const Vec3 q = frame.to_local(c);
            r.x.push_back(q.x);
            r.y.push_back(q.y);
        }
        rings.push_back(std::move(r));
    }
    double low = std::numeric_limits<double>::infinity();
    std::vector<double> area_margin(p.areas.size(), std::numeric_limits<double>::infinity());
    double steepest = 0.0, fastest_sink = 0.0;
    for (const auto& s : states)
    {
        const bool final_approach = s.segment > final_segment;
        if (!final_approach)
            low = std::min(low, s.altitude - p.ground_altitude);
        const Vec3 q = frame.to_local(s.position);
        for (std::size_t a = 0; a < p.areas.size(); a++)
        {
            const bool in = inside(rings[a], q.x, q.y);
            if (p.areas[a].no_overflight)
            {
                const double dist = boundary_distance(rings[a], q.x, q.y);
                area_margin[a] = std::min(area_margin[a], in ? -dist : dist);
            }
            else if (in)
                area_margin[a] = std::min(area_margin[a], s.altitude - p.areas[a].min_altitude);
        }
        const double horizontal = std::hypot(s.east, s.north);
        if (horizontal > 5.0)
            steepest = std::max(steepest, std::fabs(std::atan2(s.up, horizontal)));
        fastest_sink = std::max(fastest_sink, -s.up);
    }
    if (!std::isnan(p.min_height))
        out.push_back({"height before the final approach", low - p.min_height, 100.0});
    for (std::size_t a = 0; a < p.areas.size(); a++)
        if (std::isfinite(area_margin[a]))
            out.push_back({p.areas[a].no_overflight ? "clear of " + p.areas[a].name : "floor over " + p.areas[a].name,
                    area_margin[a], p.areas[a].no_overflight ? 500.0 : 100.0});
    if (!std::isnan(p.max_path_angle))
        out.push_back({"flown path angle", 1.0 - steepest / p.max_path_angle, 1.0});
    if (!std::isnan(p.max_descent_rate))
        out.push_back({"flown descent rate", 1.0 - fastest_sink / p.max_descent_rate, 1.0});
    const double duration = states.empty() ? 0.0 : states.back().t;
    if (!std::isnan(p.max_time))
        out.push_back({"flight time", p.max_time - duration, 60.0});
    if (!std::isnan(p.max_added_time) && std::isfinite(baseline_time))
        out.push_back({"time added over the baseline", baseline_time + p.max_added_time - duration, 60.0});
    if (!states.empty())
    {
        const Vec3 end = frame.to_local(states.back().position);
        const Vec3 pad = frame.to_local(p.landing);
        out.push_back({"stops over the landing site", 100.0 - std::hypot(end.x - pad.x, end.y - pad.y), 100.0});
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Points and scores

std::vector<RoutePoint> niceops::read_route_points(const std::string& path)
{
    std::ifstream in(path);
    if (!in)
        input_error("Cannot open the route's points ", path, ".");
    std::string line;
    if (!std::getline(in, line))
        input_error("The route's points ", path, " are empty.");
    const auto split = [](const std::string& text) {
        std::vector<std::string> cells;
        std::stringstream ss(text);
        std::string cell;
        while (std::getline(ss, cell, ','))
        {
            cell.erase(0, cell.find_first_not_of(" \t\r"));
            cell.erase(cell.find_last_not_of(" \t\r") + 1);
            cells.push_back(cell);
        }
        return cells;
    };
    const auto header = split(line);
    const auto column = [&](std::initializer_list<const char*> names) -> long {
        for (std::size_t i = 0; i < header.size(); i++)
            for (const char* n : names)
                if (header[i] == n)
                    return static_cast<long>(i);
        return -1;
    };
    const long ci_name = column({"name", "id", "geoid"}), ci_lat = column({"lat", "latitude"}),
               ci_lon = column({"lon", "longitude"}), ci_w = column({"weight", "population", "people"});
    if (ci_lat < 0 || ci_lon < 0)
        input_error("The route's points ", path, " need lat and lon columns in their header.");
    std::vector<RoutePoint> points;
    std::size_t row = 1;
    while (std::getline(in, line))
    {
        row++;
        if (line.find_first_not_of(" \t\r") == std::string::npos)
            continue;
        const auto cells = split(line);
        const auto need = static_cast<std::size_t>(std::max({ci_lat, ci_lon, ci_w, ci_name})) + 1;
        if (cells.size() < need)
            input_error("The route's points ", path, ", row ", row, ": too few columns.");
        RoutePoint pt;
        try
        {
            pt.latitude = std::stod(cells[static_cast<std::size_t>(ci_lat)]);
            pt.longitude = std::stod(cells[static_cast<std::size_t>(ci_lon)]);
            if (ci_w >= 0)
                pt.weight = std::stod(cells[static_cast<std::size_t>(ci_w)]);
        }
        catch (const std::exception&)
        {
            input_error("The route's points ", path, ", row ", row, ": not a number.");
        }
        pt.name = ci_name >= 0 ? cells[static_cast<std::size_t>(ci_name)] : std::to_string(row - 1);
        if (!std::isfinite(pt.latitude) || !std::isfinite(pt.longitude) || std::fabs(pt.latitude) > 90.0
                || std::fabs(pt.longitude) > 180.0 || !std::isfinite(pt.weight) || pt.weight < 0.0)
            input_error("The route's points ", path, ", row ", row, ": not a WGS84 position with a weight >= 0.");
        points.push_back(pt);
    }
    if (points.empty())
        input_error("The route's points ", path, " hold no points.");
    double total = 0.0;
    for (const auto& pt : points)
        total += pt.weight;
    if (!(total > 0.0))
        input_error("The route's points ", path, " weigh nothing in all.");
    return points;
}

RouteScore niceops::score_route(const RouteMetric& metric, const std::vector<double>& levels,
        const std::vector<RoutePoint>& points)
{
    assert(levels.size() == points.size());
    RouteScore s;
    double energy = 0.0, weight = 0.0, smooth_above = 0.0, above = 0.0;
    double top = -std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < levels.size(); i++)
    {
        const double L = levels[i];
        if (points[i].weight > 0.0)
            top = std::max(top, L);
        weight += points[i].weight;
        if (std::isfinite(L))
            energy += points[i].weight * std::pow(10.0, 0.1 * L);
        if (!std::isnan(metric.threshold))
        {
            above += L >= metric.threshold ? points[i].weight : 0.0;
            smooth_above += points[i].weight / (1.0 + std::exp(-(L - metric.threshold)));
        }
    }
    s.energy_mean = 10.0 * std::log10(energy / weight);
    s.energy_sum = 10.0 * std::log10(energy);
    s.max = top;
    if (!std::isnan(metric.threshold))
        s.above = above;
    switch (metric.kind)
    {
    case RouteMetric::Kind::energy_mean:
        s.objective = s.energy_mean;
        break;
    case RouteMetric::Kind::energy_sum:
        s.objective = s.energy_sum;
        break;
    case RouteMetric::Kind::above:
        s.objective = smooth_above;
        break;
    case RouteMetric::Kind::max:
    {
        // A soft maximum, 1 dB wide: top + ln sum exp(L - top).
        double sum = 0.0;
        for (std::size_t i = 0; i < levels.size(); i++)
            if (points[i].weight > 0.0 && std::isfinite(levels[i]))
                sum += std::exp(levels[i] - top);
        s.objective = std::isfinite(top) ? top + std::log(sum) : top;
        break;
    }
    }
    return s;
}

double niceops::route_distance(const std::vector<ProcedureState>& a, const std::vector<ProcedureState>& b)
{
    if (a.empty() || b.empty())
        return std::numeric_limits<double>::infinity();
    // Each track sampled at 50 equal fractions of its own path length.
    const auto sample = [](const std::vector<ProcedureState>& s) {
        const LocalFrame frame(s.front().position);
        std::vector<Vec3> p;
        std::vector<double> along {0.0};
        for (const auto& st : s)
        {
            Vec3 q = frame.to_local(st.position);
            q.z = st.altitude;
            if (!p.empty())
                along.push_back(along.back() + std::hypot(q.x - p.back().x, q.y - p.back().y));
            p.push_back(q);
        }
        std::vector<Vec3> out;
        std::size_t j = 0;
        for (int k = 0; k < 50; k++)
        {
            const double target = along.back() * k / 49.0;
            while (j + 1 < p.size() && along[j + 1] < target)
                j++;
            const std::size_t j1 = std::min(j + 1, p.size() - 1);
            const double span = along[j1] - along[j];
            const double t = span > 0.0 ? (target - along[j]) / span : 0.0;
            out.push_back(Vec3(p[j].x + t * (p[j1].x - p[j].x), p[j].y + t * (p[j1].y - p[j].y),
                    p[j].z + t * (p[j1].z - p[j].z)));
        }
        return std::make_pair(out, frame);
    };
    auto [pa, fa] = sample(a);
    auto [pb, fb] = sample(b);
    // Both in a's frame.
    double lateral = 0.0, vertical = 0.0;
    for (int k = 0; k < 50; k++)
    {
        const Vec3 q = fa.to_local(fb.to_geodetic(Vec3(pb[k].x, pb[k].y, 0.0)));
        lateral += std::hypot(q.x - pa[k].x, q.y - pa[k].y);
        vertical += std::fabs(pb[k].z - pa[k].z);
    }
    return (lateral + vertical) / 50.0;
}

// ---------------------------------------------------------------------------------------------
// The search

std::vector<double> niceops::clip(const std::vector<double>& x, double& moved)
{
    std::vector<double> c(x.size());
    moved = 0.0;
    for (std::size_t i = 0; i < x.size(); i++)
    {
        c[i] = std::clamp(x[i], 0.0, 1.0);
        moved += (c[i] - x[i]) * (c[i] - x[i]);
    }
    return c;
}

RouteCmaes::RouteCmaes(std::size_t dimension, std::vector<double> mean, double sigma, std::size_t population,
        std::uint32_t seed)
    : n_(dimension), lambda_(population), mu_(population / 2), mean_(std::move(mean)), sigma_(sigma), rng_(seed)
{
    assert(mean_.size() == n_ && lambda_ >= 4);
    const double n = static_cast<double>(n_);
    weights_.resize(mu_);
    for (std::size_t i = 0; i < mu_; i++)
        weights_[i] = std::log(static_cast<double>(mu_) + 0.5) - std::log(static_cast<double>(i) + 1.0);
    const double wsum = std::accumulate(weights_.begin(), weights_.end(), 0.0);
    double w2 = 0.0;
    for (auto& w : weights_)
    {
        w /= wsum;
        w2 += w * w;
    }
    mueff_ = 1.0 / w2;
    cc_ = (4.0 + mueff_ / n) / (n + 4.0 + 2.0 * mueff_ / n);
    cs_ = (mueff_ + 2.0) / (n + mueff_ + 5.0);
    c1_ = 2.0 / ((n + 1.3) * (n + 1.3) + mueff_);
    cmu_ = std::min(1.0 - c1_, 2.0 * (mueff_ - 2.0 + 1.0 / mueff_) / ((n + 2.0) * (n + 2.0) + mueff_));
    damps_ = 1.0 + 2.0 * std::max(0.0, std::sqrt((mueff_ - 1.0) / (n + 1.0)) - 1.0) + cs_;
    chi_n_ = std::sqrt(n) * (1.0 - 1.0 / (4.0 * n) + 1.0 / (21.0 * n * n));
    pc_.assign(n_, 0.0);
    ps_.assign(n_, 0.0);
    C_.assign(n_ * n_, 0.0);
    B_.assign(n_ * n_, 0.0);
    D_.assign(n_, 1.0);
    for (std::size_t i = 0; i < n_; i++)
    {
        C_[i * n_ + i] = 1.0;
        B_[i * n_ + i] = 1.0;
    }
}

std::vector<std::vector<double>> RouteCmaes::ask()
{
    std::normal_distribution<double> normal(0.0, 1.0);
    std::vector<std::vector<double>> out(lambda_, std::vector<double>(n_));
    for (auto& x : out)
    {
        std::vector<double> z(n_);
        for (auto& zi : z)
            zi = normal(rng_);
        for (std::size_t i = 0; i < n_; i++)
        {
            double y = 0.0;
            for (std::size_t j = 0; j < n_; j++)
                y += B_[i * n_ + j] * D_[j] * z[j];
            x[i] = mean_[i] + sigma_ * y;
        }
    }
    return out;
}

void RouteCmaes::tell(const std::vector<std::vector<double>>& candidates, const std::vector<double>& keys)
{
    assert(candidates.size() == lambda_ && keys.size() == lambda_);
    std::vector<std::size_t> order(lambda_);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return keys[a] < keys[b]; });
    const std::vector<double> old = mean_;
    std::fill(mean_.begin(), mean_.end(), 0.0);
    for (std::size_t k = 0; k < mu_; k++)
        for (std::size_t i = 0; i < n_; i++)
            mean_[i] += weights_[k] * candidates[order[k]][i];
    // y = (m' - m) / sigma; C^(-1/2) y = B D^-1 B^T y.
    std::vector<double> y(n_), bty(n_, 0.0), invsqrt(n_, 0.0);
    for (std::size_t i = 0; i < n_; i++)
        y[i] = (mean_[i] - old[i]) / sigma_;
    for (std::size_t j = 0; j < n_; j++)
        for (std::size_t i = 0; i < n_; i++)
            bty[j] += B_[i * n_ + j] * y[i];
    for (std::size_t i = 0; i < n_; i++)
        for (std::size_t j = 0; j < n_; j++)
            invsqrt[i] += B_[i * n_ + j] * bty[j] / D_[j];
    double psnorm = 0.0;
    for (std::size_t i = 0; i < n_; i++)
    {
        ps_[i] = (1.0 - cs_) * ps_[i] + std::sqrt(cs_ * (2.0 - cs_) * mueff_) * invsqrt[i];
        psnorm += ps_[i] * ps_[i];
    }
    psnorm = std::sqrt(psnorm);
    generation_++;
    const double n = static_cast<double>(n_);
    const bool hsig = psnorm / std::sqrt(1.0 - std::pow(1.0 - cs_, 2.0 * static_cast<double>(generation_))) / chi_n_
            < 1.4 + 2.0 / (n + 1.0);
    for (std::size_t i = 0; i < n_; i++)
        pc_[i] = (1.0 - cc_) * pc_[i] + (hsig ? std::sqrt(cc_ * (2.0 - cc_) * mueff_) * y[i] : 0.0);
    for (std::size_t i = 0; i < n_; i++)
        for (std::size_t j = 0; j <= i; j++)
        {
            double rank_mu = 0.0;
            for (std::size_t k = 0; k < mu_; k++)
            {
                const auto& x = candidates[order[k]];
                rank_mu += weights_[k] * (x[i] - old[i]) / sigma_ * (x[j] - old[j]) / sigma_;
            }
            const double c = (1.0 - c1_ - cmu_) * C_[i * n_ + j]
                    + c1_ * (pc_[i] * pc_[j] + (hsig ? 0.0 : cc_ * (2.0 - cc_) * C_[i * n_ + j])) + cmu_ * rank_mu;
            C_[i * n_ + j] = c;
            C_[j * n_ + i] = c;
        }
    sigma_ *= std::exp((cs_ / damps_) * (psnorm / chi_n_ - 1.0));
    sigma_ = std::min(sigma_, 1.0);
    if (static_cast<double>(generation_ - decomposed_at_) > 1.0 / ((c1_ + cmu_) * n * 10.0))
        decompose();
}

// Jacobi's eigenvalue method on C: B its eigenvectors (columns), D the square roots of its eigenvalues.
void RouteCmaes::decompose()
{
    decomposed_at_ = generation_;
    std::vector<double> a = C_;
    std::vector<double> v(n_ * n_, 0.0);
    for (std::size_t i = 0; i < n_; i++)
        v[i * n_ + i] = 1.0;
    for (int sweep = 0; sweep < 100; sweep++)
    {
        double off = 0.0;
        for (std::size_t p = 0; p < n_; p++)
            for (std::size_t q = p + 1; q < n_; q++)
                off += a[p * n_ + q] * a[p * n_ + q];
        if (off < 1e-30)
            break;
        for (std::size_t p = 0; p < n_; p++)
            for (std::size_t q = p + 1; q < n_; q++)
            {
                const double apq = a[p * n_ + q];
                if (std::fabs(apq) < 1e-300)
                    continue;
                const double theta = (a[q * n_ + q] - a[p * n_ + p]) / (2.0 * apq);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (std::size_t k = 0; k < n_; k++)
                {
                    const double akp = a[k * n_ + p], akq = a[k * n_ + q];
                    a[k * n_ + p] = c * akp - s * akq;
                    a[k * n_ + q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n_; k++)
                {
                    const double apk = a[p * n_ + k], aqk = a[q * n_ + k];
                    a[p * n_ + k] = c * apk - s * aqk;
                    a[q * n_ + k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < n_; k++)
                {
                    const double vkp = v[k * n_ + p], vkq = v[k * n_ + q];
                    v[k * n_ + p] = c * vkp - s * vkq;
                    v[k * n_ + q] = s * vkp + c * vkq;
                }
            }
    }
    B_ = v;
    for (std::size_t i = 0; i < n_; i++)
        D_[i] = std::sqrt(std::max(a[i * n_ + i], 1e-20));
}
