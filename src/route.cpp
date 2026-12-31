#include "route.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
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

// limits.protect's places (`limited`: each with its max_increase) or the problem's places, reported only.
std::vector<RouteProtected> read_places(const nlohmann::json& list, const std::string& where, const char* key,
        const std::string& what, bool limited)
{
    if (!list.is_array())
        input_error(where, ": ", key, " must be a list of places.");
    const std::map<std::string, double> db = {{"db", 1.0}};
    std::vector<RouteProtected> out;
    for (const auto& a : list)
    {
        const std::string number = std::to_string(out.size() + 1);
        const std::string wa = where + ", " + what + " " + number;
        if (limited)
            refuse_unknown(a, wa, {"name", "lat", "lon"}, {{"max_increase", &db}, {"ignore_below", &db}});
        else
            refuse_unknown(a, wa, {"name", "lat", "lon"}, {});
        const Geodetic g = position(a, wa);
        RouteProtected place;
        if (a.contains("name") && !a["name"].is_string())
            input_error(wa, ": name must be text.");
        place.name = a.contains("name") ? a["name"].get<std::string>() : what + " " + number;
        if (place.name.find_first_of(",\"\r\n") != std::string::npos) // it is written to CSV files
            input_error(wa, ": a name must not hold a comma, a quote or a line break.");
        place.latitude = g.latitude;
        place.longitude = g.longitude;
        place.max_increase = std::numeric_limits<double>::infinity();
        if (limited)
        {
            place.max_increase = quantity(a, wa, "max_increase", db, true);
            const double quiet = quantity(a, wa, "ignore_below", db, false);
            if (!std::isnan(quiet))
                place.ignore_below = quiet;
        }
        out.push_back(place);
    }
    return out;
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
                                   "baseline", "search", "weather", "places"},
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
    refuse_unknown(landing, wl, {"lat", "lon", "curved_final"},
            {{"alt", &lengths}, {"course", &angles}, {"hover_height", &lengths}, {"hover", &times}});
    if (landing.contains("curved_final"))
    {
        const auto& c = landing["curved_final"];
        if (!c.is_string() || (c.get<std::string>() != "left" && c.get<std::string>() != "right"))
            input_error(wl, ": curved_final is \"left\" or \"right\", the way the arc onto the final course turns.");
        p.final_turn = c.get<std::string>() == "right" ? 1 : -1;
    }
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
        refuse_unknown(fixes, wf, {"count", "allowed", "intercept"}, {{"corridor", &lengths}});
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
        if (fixes.contains("intercept"))
        {
            if (!fixes["intercept"].is_string()
                    || (fixes["intercept"] != "allowed" && fixes["intercept"] != "on_final"))
                input_error(wf, ": intercept is \"on_final\" (the default: an intercept fix on the extended final) or "
                        "\"allowed\" (the route's last allowed fix).");
            p.intercept_at_allowed = fixes["intercept"] == "allowed";
            if (p.intercept_at_allowed && (p.allowed.empty() || p.fixes == 0))
                input_error(wf, ": intercept \"allowed\" needs allowed fixes and a count of at least 1.");
            if (p.intercept_at_allowed && p.final_turn != 0)
                input_error(wf, ": intercept \"allowed\" joins the final by the arc through the fix; leave out "
                        "landing curved_final.");
        }
    }

    if (doc.contains("ranges"))
    {
        const auto& r = doc["ranges"];
        const std::string wr = w + ", ranges";
        refuse_unknown(r, wr, {},
                {{"alt", &lengths}, {"speed", &speeds}, {"approach_speed", &speeds}, {"approach_angle", &angles},
                        {"final", &lengths}, {"intercept", &lengths}, {"deceleration", &accelerations},
                        {"final_radius", &lengths}, {"lower_approach_angle", &angles}});
        p.altitude = range(r, wr, "alt", lengths, p.altitude);
        p.speed = range(r, wr, "speed", speeds, p.speed);
        p.approach_speed = range(r, wr, "approach_speed", speeds, p.approach_speed);
        p.approach_angle = range(r, wr, "approach_angle", angles, p.approach_angle);
        p.final_length = range(r, wr, "final", lengths, p.final_length);
        p.intercept_length = range(r, wr, "intercept", lengths, p.intercept_length);
        p.deceleration = range(r, wr, "deceleration", accelerations, p.deceleration);
        if (find_quantity(r, wr, "lower_approach_angle", angles).first != nullptr)
        {
            p.lower_approach_angle = range(r, wr, "lower_approach_angle", angles, p.lower_approach_angle);
            p.two_angle_final = true;
            if (!(p.lower_approach_angle.low > 0.0) || !(p.lower_approach_angle.high < 0.5))
                input_error(wr, ": lower_approach_angle is a descent's, between 0 and 28 degrees.");
        }
        if (find_quantity(r, wr, "final_radius", lengths).first != nullptr)
        {
            if (p.final_turn == 0)
                input_error(wr, ": final_radius is the curved final's; give landing curved_final.");
            p.final_radius = range(r, wr, "final_radius", lengths, p.final_radius);
            if (!(p.final_radius.low >= 100.0))
                input_error(wr, ": final_radius must be at least 100 m.");
        }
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
        refuse_unknown(l, wl2, {"areas", "protect", "late_descent", "overspeed_margin", "monotone"},
                {{"bank", &angles}, {"min_height", &lengths}, {"max_path_angle", &angles}, {"max_descent", &rates},
                        {"min_time_to_ground", &times},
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
        if (l.contains("overspeed_margin"))
        {
            const auto& om = l["overspeed_margin"];
            if (!om.is_number() || !(om.get<double>() >= 0.0 && om.get<double>() < 1.0))
                input_error(wl2, ": overspeed_margin is the share of the rotor's energy margin to the power-off limit a "
                        "route must keep unspent, from 0 (the default) to under 1. A route never overspeeds the rotor: "
                        "the limit is not relaxed, though flown approaches have gone past the model's.");
            p.overspeed_margin = l["overspeed_margin"].get<double>();
        }
        if (l.contains("late_descent"))
        {
            if (!l["late_descent"].is_boolean())
                input_error(wl2, ": late_descent is true or false.");
            p.late_descent = l["late_descent"].get<bool>();
        }
        if (l.contains("monotone"))
        {
            if (!l["monotone"].is_boolean())
                input_error(wl2, ": monotone is true or false.");
            p.monotone = l["monotone"].get<bool>();
        }
        const double time_to_ground = quantity(l, wl2, "min_time_to_ground", times, false);
        for (const double v : {p.max_path_angle, p.max_descent_rate, p.max_time})
            if (!std::isnan(v) && !(v > 0.0))
                input_error(wl2, ": max_path_angle, max_descent and max_time must be positive.");
        if (!std::isnan(time_to_ground))
        {
            if (!(time_to_ground >= 0.0))
                input_error(wl2, ": min_time_to_ground is positive, or 0 for no limit (the default is "
                        + std::to_string(int(route_default_time_to_ground)) + " s).");
            p.min_time_to_ground = time_to_ground > 0.0 ? time_to_ground : std::numeric_limits<double>::quiet_NaN();
        }
        if (l.contains("areas"))
        {
            if (!l["areas"].is_array())
                input_error(wl2, ": areas must be a list.");
            std::size_t k = 0;
            for (const auto& a : l["areas"])
            {
                const std::string wa = wl2 + ", area " + std::to_string(++k);
                refuse_unknown(a, wa, {"name", "polygon", "no_overflight"}, {{"min_alt", &lengths}, {"max_alt", &lengths}});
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
                area.max_altitude = quantity(a, wa, "max_alt", lengths, false);
                area.no_overflight = a.contains("no_overflight") && a["no_overflight"].is_boolean()
                        && a["no_overflight"].get<bool>();
                const bool band = !std::isnan(area.min_altitude) || !std::isnan(area.max_altitude);
                if (area.no_overflight == band)
                    input_error(wa, " needs min_alt, max_alt (or both), or no_overflight: true.");
                if (!std::isnan(area.min_altitude) && !std::isnan(area.max_altitude)
                        && !(area.max_altitude > area.min_altitude))
                    input_error(wa, ": max_alt must be above min_alt.");
                p.areas.push_back(area);
            }
        }
        if (l.contains("protect"))
            p.protect = read_places(l["protect"], wl2, "protect", "protected place", true);
    }
    if (doc.contains("places"))
        p.places = read_places(doc["places"], w, "places", "place", false);
    {
        // The report, the binding limits and the relaxations tell places apart by name.
        std::set<std::string> names;
        for (const auto& place : place_points(p))
            if (!names.insert(place.name).second)
                input_error(w, ": two places are named \"", place.name, "\" (limits.protect and places); give each its own name.");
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
    if (!p.protect.empty() && p.baseline.empty())
        input_error(w, ": limits.protect is a change from the baseline's level, which is not given.");

    if (doc.contains("search"))
    {
        const auto& s = doc["search"];
        const std::string wsr = w + ", search";
        refuse_unknown(s, wsr, {"method", "seed", "seeds", "population", "generations", "restarts", "evaluations", "finalists",
                                       "workers", "cluster_points", "polish", "sensitivity", "pareto_added_time_s",
                                       "enumerate_fixes", "sequence_evaluations", "by_sequence"},
                {{"separation", &lengths}});
        p.search.workers = whole(s, wsr, "workers", 0, 1, 64);
        if (s.contains("enumerate_fixes"))
        {
            if (!s["enumerate_fixes"].is_boolean())
                input_error(wsr, ": enumerate_fixes is true or false.");
            p.search.enumerate_fixes = s["enumerate_fixes"].get<bool>();
        }
        if (s.contains("by_sequence"))
        {
            if (!s["by_sequence"].is_boolean())
                input_error(wsr, ": by_sequence is true or false.");
            p.search.by_sequence = s["by_sequence"].get<bool>();
            if (*p.search.by_sequence && (p.allowed.empty() || p.fixes == 0))
                input_error(wsr, ": by_sequence searches each sequence of allowed fixes, and there are none.");
        }
        p.search.sequence_evaluations = whole(s, wsr, "sequence_evaluations", p.search.sequence_evaluations, 10, 100000);
        p.search.cluster_points = whole(s, wsr, "cluster_points", 0, 10, 1000000);
        p.search.polish = whole(s, wsr, "polish", p.search.polish, 0, 100000);
        p.search.sensitivity = whole(s, wsr, "sensitivity", p.search.sensitivity, 0, 100000);
        if (s.contains("pareto_added_time_s"))
        {
            if (!s["pareto_added_time_s"].is_array() || s["pareto_added_time_s"].empty())
                input_error(wsr, ": pareto_added_time_s must be a list of added times in seconds.");
            for (const auto& v : s["pareto_added_time_s"])
            {
                p.search.pareto_added_time.push_back(number(v, wsr, "pareto_added_time_s"));
                if (p.search.pareto_added_time.back() < 0.0)
                    input_error(wsr, ": pareto_added_time_s holds ", p.search.pareto_added_time.back(),
                            " s; an added time must not be negative.");
            }
        }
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
        p.search.seeds = whole(s, wsr, "seeds", p.search.seeds, 1, 16);
        p.search.population = whole(s, wsr, "population", p.search.population, 4, 256);
        p.search.generations = whole(s, wsr, "generations", p.search.generations, 1, 10000);
        p.search.restarts = whole(s, wsr, "restarts", p.search.restarts, 1, 64);
        p.search.finalists = whole(s, wsr, "finalists", p.search.finalists, 1, 20);
        const double sep = quantity(s, wsr, "separation", lengths, false);
        if (!std::isnan(sep))
            p.search.separation = sep;
    }
    if (!p.search.pareto_added_time.empty() && p.baseline.empty())
        input_error(w, ": search.pareto_added_time_s is over the baseline, which is not given.");
    if (doc.contains("weather"))
    {
        const auto& wd = doc["weather"];
        const std::string ww = w + ", weather";
        refuse_unknown(wd, ww, {"robust", "days"}, {});
        if (wd.contains("robust"))
        {
            const std::string r = wd["robust"].is_string() ? wd["robust"].get<std::string>() : "";
            if (r != "mean" && r != "worst")
                input_error(ww, ": robust must be mean (the days' energy average) or worst (the worst day's metric).");
            p.worst_day = r == "worst";
        }
        if (!wd.contains("days") || !wd["days"].is_array() || wd["days"].empty())
            input_error(ww, " needs days: a list of {name, weight, niceops: [options]}.");
        std::size_t k = 0;
        for (const auto& d : wd["days"])
        {
            const std::string wdk = ww + ", day " + std::to_string(++k);
            refuse_unknown(d, wdk, {"name", "weight", "niceops"}, {});
            RouteWeather day;
            day.name = d.contains("name") && d["name"].is_string() ? d["name"].get<std::string>() : "day " + std::to_string(k);
            if (d.contains("weight"))
                day.weight = number(d["weight"], wdk, "weight");
            if (!(day.weight > 0.0))
                input_error(wdk, ": weight must be positive.");
            if (d.contains("niceops"))
            {
                if (!d["niceops"].is_array())
                    input_error(wdk, ": niceops must be a list of niceops options (\"--wind\", \"6kt,207\").");
                for (const auto& a : d["niceops"])
                {
                    if (!a.is_string())
                        input_error(wdk, ": niceops must be a list of strings.");
                    day.args.push_back(a.get<std::string>());
                }
            }
            p.weather.push_back(day);
        }
    }
    return p;
}

std::vector<std::vector<std::size_t>> niceops::route_fix_sequences(const RouteProblem& p)
{
    std::vector<std::vector<std::size_t>> out;
    if (p.allowed.empty() || p.fixes == 0)
        return out;
    const LocalFrame frame(p.start);
    const Vec3 pad = frame.to_local(p.landing);
    const double length = std::hypot(pad.x, pad.y);
    const double ae = length > 0.0 ? pad.x / length : 0.0, an = length > 0.0 ? pad.y / length : 1.0;
    std::vector<double> along, cross;
    for (const auto& [name, g] : p.allowed)
    {
        const Vec3 q = frame.to_local(g);
        along.push_back(q.x * ae + q.y * an);
        cross.push_back(q.x * an - q.y * ae);
    }
    std::vector<std::size_t> seq;
    std::function<void()> extend = [&]() {
        if (!seq.empty())
            out.push_back(seq);
        if (seq.size() == p.fixes)
            return;
        for (std::size_t i = 0; i < p.allowed.size(); i++)
        {
            const double last = seq.empty() ? 0.0 : along[seq.back()];
            if (!(along[i] > last) || along[i] >= length || std::fabs(cross[i]) > p.corridor)
                continue;
            seq.push_back(i);
            extend();
            seq.pop_back();
        }
    };
    extend();
    return out;
}

namespace {

// The capped top of the final length's range (route_final_range), or +inf where nothing caps it.
double final_cap(const RouteProblem& p)
{
    if (!p.intercept_at_allowed || p.fix_sequence.empty())
        return std::numeric_limits<double>::infinity();
    const LocalFrame frame(p.start);
    const Vec3 site = frame.to_local(p.landing);
    const Vec3 fix = frame.to_local(p.allowed[p.fix_sequence.back()].second);
    // The final approach fix is L back from the site, so the fix's distance along the course past it is
    // its distance past the site plus L; the prescreen needs that at most -route_intercept_behind.
    const double past_site = (fix.x - site.x) * std::sin(p.final_course) + (fix.y - site.y) * std::cos(p.final_course);
    return -route_intercept_behind - past_site;
}

} // namespace

RouteRange niceops::route_final_range(const RouteProblem& p)
{
    RouteRange r = p.final_length;
    const double cap = final_cap(p);
    // An impossible sequence (route_sequence_possible) keeps the whole range: it is not searched.
    if (cap >= r.low)
        r.high = std::min(r.high, cap);
    return r;
}

bool niceops::route_sequence_possible(const RouteProblem& p)
{
    return final_cap(p) >= p.final_length.low;
}

RouteRange niceops::route_deceleration_range(const RouteProblem& p, double v, double gamma, double length)
{
    RouteRange r = p.deceleration;
    // A hair above, so the margin at the range's foot is not negative by a rounding.
    const double fits = v * v * std::cos(gamma) / (2.0 * length) * (1.0 + 1e-9);
    if (fits <= r.high)
        r.low = std::max(r.low, fits);
    return r;
}

std::vector<double> niceops::route_sequence_start(const RouteProblem& p)
{
    std::vector<double> x(route_dimension(p), 0.5);
    if (p.two_angle_final)
        x[route_lower_angle_index(p)] = route_lower_angle_start; // as start_point
    const std::size_t k = 4 * p.fixes;
    const RouteDesign d = decode_route(p, x);
    // The points flown through and the distance to each, by chords.
    struct Point
    {
        double e, n;
    };
    std::vector<Point> path {{0.0, 0.0}};
    for (const auto& f : d.fixes)
        path.push_back({f.east, f.north});
    if (d.arc_radius > 0.0)
        path.push_back({d.lead_in.east, d.lead_in.north});
    path.push_back({d.intercept.east, d.intercept.north});
    path.push_back({d.final_fix.east, d.final_fix.north});
    std::vector<double> along {0.0};
    for (std::size_t i = 1; i < path.size(); i++)
        along.push_back(along.back() + std::hypot(path[i].e - path[i - 1].e, path[i].n - path[i - 1].n));
    const double total = std::max(along.back(), 1.0);
    const auto unit = [](const RouteRange& r, double v) {
        return r.high > r.low ? std::clamp((v - r.low) / (r.high - r.low), 0.0, 1.0) : 0.0;
    };
    const auto set = [&](std::size_t alt_i, std::size_t speed_i, double s) {
        const double share = s / total;
        x[alt_i] = unit(route_coordinate_range(p, x, alt_i), p.start_altitude + (d.final_fix.altitude - p.start_altitude) * share);
        x[speed_i] = unit(route_coordinate_range(p, x, speed_i), p.start_speed + (d.approach_speed - p.start_speed) * share);
    };
    // The fix slots in order: each flown slot at its own distance, a repeat at its fix's.
    std::size_t point = 0;
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        const bool flown = p.fix_sequence.empty() || i == 0 || p.fix_sequence[i] != p.fix_sequence[i - 1];
        if (flown && point + 1 < along.size())
            point++;
        set(4 * i + 2, 4 * i + 3, along[std::min(point, along.size() - 1)]);
    }
    // The intercept: the point before the final approach fix, or the lead-in's next.
    set(k + 1, k + 2, along[along.size() - 2]);
    return x;
}

bool niceops::route_searches_by_sequence(const RouteProblem& p)
{
    if (p.search.by_sequence)
        return *p.search.by_sequence;
    return !p.allowed.empty() && p.fixes > 0 && p.search.enumerate_fixes
            && route_fix_sequences(p).size() <= route_by_sequence_most;
}

std::vector<bool> niceops::route_dead_coordinates(const RouteProblem& p)
{
    std::vector<bool> dead(route_dimension(p), false);
    if (p.fix_sequence.empty())
        return dead;
    // The slots decode_route flies are each the first of a run of the same fix.
    std::size_t live = 0; // the last of them
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        dead[4 * i] = dead[4 * i + 1] = true;
        const bool flown = i == 0 || p.fix_sequence[i] != p.fix_sequence[i - 1];
        if (flown)
            live = i;
        if (!flown)
            dead[4 * i + 2] = dead[4 * i + 3] = true;
    }
    if (p.intercept_at_allowed)
    {
        dead[4 * live + 2] = dead[4 * live + 3] = true; // the last flown slot becomes the intercept
        dead[4 * p.fixes] = true;
    }
    return dead;
}

std::size_t niceops::route_dimension(const RouteProblem& p)
{
    return 4 * p.fixes + 3 + 4 + (p.final_turn != 0 ? 1 : 0) + (p.two_angle_final ? 1 : 0);
}

std::size_t niceops::route_lower_angle_index(const RouteProblem& p)
{
    assert(p.two_angle_final);
    return 4 * p.fixes + 7 + (p.final_turn != 0 ? 1 : 0);
}

RouteRange niceops::route_lower_angle_range(const RouteProblem& p, double approach_angle)
{
    const double low = p.lower_approach_angle.low;
    return {low, std::max(low, std::min(p.lower_approach_angle.high, approach_angle))};
}

double niceops::route_braking_run(double approach_speed, double braking_angle, double deceleration, double final_length)
{
    return std::min(approach_speed * approach_speed * std::cos(braking_angle) / (2.0 * deceleration), final_length);
}

double niceops::route_lower_run(const RouteProblem& p, double approach_speed, double approach_angle, double braking_angle,
        double deceleration, double final_length)
{
    double run = route_braking_run(approach_speed, braking_angle, deceleration, final_length);
    if (!std::isnan(p.min_time_to_ground))
    {
        const double change = p.min_time_to_ground * approach_speed * std::sin(approach_angle); // above the site
        if (change > p.hover_height)
            run = std::max(run, (change - p.hover_height) / std::tan(braking_angle));
    }
    return std::min(run, final_length);
}

double niceops::route_final_fix_altitude(const RouteProblem& p, double approach_speed, double approach_angle,
        double braking_angle, double deceleration, double final_length)
{
    if (braking_angle == approach_angle) // one angle: as it always was, to the bit
        return p.landing_altitude + p.hover_height + final_length * std::tan(approach_angle);
    const double run = route_lower_run(p, approach_speed, approach_angle, braking_angle, deceleration, final_length);
    return p.landing_altitude + p.hover_height + run * std::tan(braking_angle) + (final_length - run) * std::tan(approach_angle);
}

namespace {

// The final's values a coordinate vector gives, in their dependency order: approach speed, approach
// angle, braking angle, final length, deceleration.
struct FinalValues
{
    double speed, angle, braking, length, deceleration;
};
FinalValues final_values(const RouteProblem& p, const std::vector<double>& x)
{
    const std::size_t k = 4 * p.fixes;
    FinalValues f;
    f.speed = p.approach_speed.at(x[k + 3]);
    f.angle = p.approach_angle.at(x[k + 4]);
    f.braking = p.two_angle_final ? route_lower_angle_range(p, f.angle).at(x[route_lower_angle_index(p)]) : f.angle;
    f.length = route_final_range(p).at(x[k + 5]);
    f.deceleration = route_deceleration_range(p, f.speed, f.braking, f.length).at(x[k + 6]);
    return f;
}

double final_fix_altitude(const RouteProblem& p, const std::vector<double>& x)
{
    const auto f = final_values(p, x);
    return route_final_fix_altitude(p, f.speed, f.angle, f.braking, f.deceleration, f.length);
}

} // namespace

// ---------------------------------------------------------------------------------------------
// Decoding

void niceops::place_intercept(const RouteProblem& p, RouteDesign& d, double intercept)
{
    const double ue = std::sin(p.final_course), un = std::cos(p.final_course);
    if (d.intercept_allowed)
    {
        // The arc tangent to the final course at the final approach fix F through the fix P: its center is
        // on P's side of the course, R = |P - F|^2 / (2 |offset|).  Nearly on the extended final, straight.
        const double de = d.intercept.east - d.final_fix.east, dn = d.intercept.north - d.final_fix.north;
        const double off = de * un - dn * ue; // right of the final course, positive
        const double chord2 = de * de + dn * dn;
        d.arc_radius = std::fabs(off) > 1.0 ? chord2 / (2.0 * std::fabs(off)) : 0.0;
        if (d.arc_radius > 30000.0)
            d.arc_radius = 0.0;
        if (d.arc_radius > 0.0)
        {
            const double sense = off > 0.0 ? 1.0 : -1.0;
            d.arc_right = off > 0.0;
            d.arc_center_east = d.final_fix.east + sense * d.arc_radius * un;
            d.arc_center_north = d.final_fix.north - sense * d.arc_radius * ue;
            const double start = std::atan2(d.intercept.east - d.arc_center_east, d.intercept.north - d.arc_center_north);
            const double end = std::atan2(d.final_fix.east - d.arc_center_east, d.final_fix.north - d.arc_center_north);
            double sweep = sense * std::remainder(end - start, 2.0 * pi);
            if (sweep < 0.0)
                sweep += 2.0 * pi;
            d.intercept_length = sweep * d.arc_radius;
            const double tangent = start + sense * 0.5 * pi;
            const double turn_radius = d.intercept.speed * d.intercept.speed / (standard_gravity * std::tan(p.bank));
            const double lead = std::max(5.0 * turn_radius, 1000.0);
            d.lead_in = d.intercept;
            d.lead_in.name.clear();
            d.lead_in.east -= lead * std::sin(tangent);
            d.lead_in.north -= lead * std::cos(tangent);
        }
        else
            d.intercept_length = std::sqrt(chord2);
        return;
    }
    d.intercept_length = intercept;
    if (!(d.arc_radius > 0.0))
    {
        d.intercept.east = d.final_fix.east - ue * intercept;
        d.intercept.north = d.final_fix.north - un * intercept;
        return;
    }
    // The arc ends at the final approach fix on the final course; the intercept distance is its length
    // (at most 150 degrees of it).  The center is on the turn's side of the course.
    const double sense = d.arc_right ? 1.0 : -1.0;
    d.arc_center_east = d.final_fix.east + sense * d.arc_radius * un;
    d.arc_center_north = d.final_fix.north - sense * d.arc_radius * ue;
    const double theta = std::min(intercept / d.arc_radius, 150.0 * deg_to_rad);
    const double end = std::atan2(d.final_fix.east - d.arc_center_east, d.final_fix.north - d.arc_center_north);
    const double start = end - sense * theta;
    d.intercept.east = d.arc_center_east + d.arc_radius * std::sin(start);
    d.intercept.north = d.arc_center_north + d.arc_radius * std::cos(start);
    // The lead-in: back along the arc's tangent at its start, room for a track leg's intercept.
    const double tangent = start + sense * 0.5 * pi;
    const double turn_radius = d.intercept.speed * d.intercept.speed / (standard_gravity * std::tan(p.bank));
    const double lead = std::max(5.0 * turn_radius, 1000.0);
    d.lead_in = d.intercept;
    d.lead_in.east -= lead * std::sin(tangent);
    d.lead_in.north -= lead * std::cos(tangent);
}

namespace {

// fixes.intercept "allowed": the last allowed fix becomes the intercept fix (at the intercept
// coordinates' altitude and speed), joined to the final approach fix by place_intercept.
RouteDesign intercept_at_last_fix(const RouteProblem& p, RouteDesign d)
{
    if (!p.intercept_at_allowed || d.fixes.empty())
        return d;
    const RouteDesign::Fix last = d.fixes.back();
    d.fixes.pop_back();
    d.intercept.east = last.east;
    d.intercept.north = last.north;
    d.intercept.name = last.name;
    d.intercept_allowed = true;
    d.arc_radius = 0.0;
    place_intercept(p, d, 0.0);
    return d;
}

} // namespace

namespace {

// Under limits.monotone, the altitude and speed ranges of each fix slot and of the intercept fix, walked
// in order: from the floor (the final approach fix's altitude and the approach speed, or the range's low
// end if higher) to the range's high end capped at the last flown fix's value (the start's for the
// first).  A slot repeating its fix is not flown, nor, with the intercept at the last allowed fix, that
// fix's own altitude and speed (the intercept's are flown there): neither caps what follows.
struct MonotoneRanges
{
    std::vector<RouteRange> altitude, speed;
    RouteRange intercept_altitude, intercept_speed;
};

MonotoneRanges monotone_ranges(const RouteProblem& p, const std::vector<double>& x)
{
    const std::size_t k = 4 * p.fixes;
    const double approach_speed = p.approach_speed.at(x[k + 3]);
    const double altitude_floor = std::max(p.altitude.low, final_fix_altitude(p, x));
    const double speed_floor = std::max(p.speed.low, approach_speed);
    const auto capped = [](const RouteRange& r, double floor, double cap) {
        return RouteRange {floor, std::max(floor, std::min(r.high, cap))};
    };
    const auto repeats = [&](std::size_t i) {
        return !p.fix_sequence.empty() && i > 0 && p.fix_sequence[i] == p.fix_sequence[i - 1];
    };
    std::size_t intercept_slot = p.fixes; // the slot flown as the intercept, if any
    if (p.intercept_at_allowed && !p.fix_sequence.empty())
        for (std::size_t i = 0; i < p.fixes; i++)
            if (!repeats(i))
                intercept_slot = i;
    MonotoneRanges m;
    double altitude = p.start_altitude, speed = p.start_speed;
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        m.altitude.push_back(capped(p.altitude, altitude_floor, altitude));
        m.speed.push_back(capped(p.speed, speed_floor, speed));
        if (!repeats(i) && i != intercept_slot)
        {
            altitude = m.altitude.back().at(x[4 * i + 2]);
            speed = m.speed.back().at(x[4 * i + 3]);
        }
    }
    m.intercept_altitude = capped(p.altitude, altitude_floor, altitude);
    m.intercept_speed = capped(p.speed, speed_floor, speed);
    return m;
}

} // namespace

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
    const auto fv = final_values(p, x);
    d.approach_speed = fv.speed;
    d.approach_angle = fv.angle;
    d.braking_angle = fv.braking;
    d.final_length = fv.length;
    d.deceleration = fv.deceleration;
    d.final_fix.east = pad.x - ue * d.final_length;
    d.final_fix.north = pad.y - un * d.final_length;
    d.final_fix.altitude = route_final_fix_altitude(p, d.approach_speed, d.approach_angle, d.braking_angle,
            d.deceleration, d.final_length);
    d.final_fix.speed = d.approach_speed;
    const double intercept = p.intercept_length.at(x[k]);
    MonotoneRanges mono;
    if (p.monotone)
        mono = monotone_ranges(p, x);
    const auto fix_altitude = [&](std::size_t i) { return p.monotone ? mono.altitude[i].at(x[4 * i + 2]) : p.altitude.at(x[4 * i + 2]); };
    const auto fix_speed = [&](std::size_t i) { return p.monotone ? mono.speed[i].at(x[4 * i + 3]) : p.speed.at(x[4 * i + 3]); };
    if (p.monotone)
    {
        d.intercept.altitude = mono.intercept_altitude.at(x[k + 1]);
        d.intercept.speed = mono.intercept_speed.at(x[k + 2]);
    }
    else
    {
        const double low = std::max(p.altitude.low, d.final_fix.altitude);
        d.intercept.altitude = low + (std::max(low, p.altitude.high) - low) * x[k + 1];
        d.intercept.speed = p.speed.at(x[k + 2]);
    }
    if (p.final_turn != 0)
    {
        d.arc_radius = p.final_radius.at(x[k + 7]);
        d.arc_right = p.final_turn > 0;
    }
    place_intercept(p, d, intercept);

    // Free fixes along the start-to-intercept line, each in its own share of it so they stay in order.
    const RouteDesign::Fix& joined = d.arc_radius > 0.0 ? d.lead_in : d.intercept;
    const double le = joined.east, ln = joined.north;
    const double length = std::hypot(le, ln);
    const double ae = length > 0.0 ? le / length : 0.0, an = length > 0.0 ? ln / length : 1.0;
    if (!p.fix_sequence.empty())
    {
        assert(p.fix_sequence.size() == p.fixes);
        for (std::size_t i = 0; i < p.fixes; i++)
        {
            const auto& [name, g] = p.allowed[p.fix_sequence[i]];
            const Vec3 q = frame.to_local(g);
            RouteDesign::Fix f;
            f.east = q.x;
            f.north = q.y;
            f.altitude = fix_altitude(i);
            f.speed = fix_speed(i);
            f.name = name;
            if (!d.fixes.empty() && d.fixes.back().name == f.name)
                continue;
            d.fixes.push_back(f);
        }
        return intercept_at_last_fix(p, std::move(d));
    }
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        const double* v = &x[4 * i];
        const double along = (static_cast<double>(i) + 0.15 + 0.7 * v[0]) / static_cast<double>(p.fixes) * length;
        const double cross = (2.0 * v[1] - 1.0) * p.corridor;
        RouteDesign::Fix f;
        f.east = ae * along + an * cross; // right of the line, positive
        f.north = an * along - ae * cross;
        f.altitude = fix_altitude(i);
        f.speed = fix_speed(i);
        if (!p.allowed.empty())
        {
            const double east = f.east, north = f.north; // the free fix's own place, which every distance is from
            double best = std::numeric_limits<double>::infinity();
            for (const auto& [name, g] : p.allowed)
            {
                const Vec3 q = frame.to_local(g);
                const double dist = std::hypot(q.x - east, q.y - north);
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
    return intercept_at_last_fix(p, std::move(d));
}

std::size_t niceops::route_published_values(const RouteDesign& d)
{
    std::size_t n = 0;
    for (const auto& f : d.fixes)
        n += f.name.empty() ? 4 : 2;
    return n + 6 + (d.arc_radius > 0.0 ? 1 : 0) + 1 + (d.braking_angle != d.approach_angle ? 1 : 0);
}

RouteDesign niceops::publish_route(const RouteProblem& p, RouteDesign d, const std::vector<int>& offsets)
{
    // v, or the end of its range it is past (a rounding of the units is not past it).
    const auto held = [](double v, const RouteRange& r) {
        const double slack = 1e-9 * std::max(std::fabs(r.low), std::fabs(r.high));
        return v < r.low - slack ? r.low : v > r.high + slack ? r.high : v;
    };
    // The grid value k steps from the one nearest v, held to the range.  v is held first: a range that
    // follows the values before it (monotone's) may have moved off it, and the steps are from where it
    // is published.
    const auto on_grid = [&](double v, double unit, double step, const RouteRange& r, int k) {
        return held((std::round(held(v, r) / unit / step) + k) * step * unit, r);
    };
    std::size_t at = 0;
    const auto steps = [&] { return at < offsets.size() ? offsets[at++] : 0; }; // the next offset
    // The offsets come in the order the values are flown, but the fixes' ranges depend on the final's
    // values: the fixes' offsets are taken now and used after it.
    struct FixSteps
    {
        int altitude, speed, latitude, longitude;
    };
    std::vector<FixSteps> fix_steps;
    for (const auto& f : d.fixes)
    {
        FixSteps k {};
        k.altitude = steps();
        k.speed = steps();
        if (f.name.empty())
        {
            k.latitude = steps();
            k.longitude = steps();
        }
        fix_steps.push_back(k);
    }
    d.approach_speed = on_grid(d.approach_speed, 1.0, 5.0 * knot, p.approach_speed, steps());
    const bool two_angles = d.braking_angle != d.approach_angle;
    d.approach_angle = on_grid(d.approach_angle, deg_to_rad, 0.5, p.approach_angle, steps());
    // The lower angle's range is up to the approach angle, so a one-angle final whose approach angle
    // steps above it brakes at its top.
    const RouteRange lower = p.two_angle_final ? route_lower_angle_range(p, d.approach_angle)
                                               : RouteRange {d.approach_angle, d.approach_angle};
    d.braking_angle = two_angles ? on_grid(d.braking_angle, deg_to_rad, 0.5, lower, steps()) : held(d.approach_angle, lower);
    d.final_length = on_grid(d.final_length, 1852.0, 0.1, p.final_length, steps());
    d.deceleration = on_grid(d.deceleration, knot, 0.1, p.deceleration, steps());
    // The final approach fix and the intercept fix follow from the final course, as decode_route places them.
    const double ue = std::sin(p.final_course), un = std::cos(p.final_course);
    d.final_fix.east = d.landing_east - ue * d.final_length;
    d.final_fix.north = d.landing_north - un * d.final_length;
    d.final_fix.altitude = route_final_fix_altitude(p, d.approach_speed, d.approach_angle, d.braking_angle,
            d.deceleration, d.final_length);
    d.final_fix.speed = d.approach_speed;
    // The fixes' altitudes and speeds in their ranges, monotone's walked down the flown fixes as
    // monotone_ranges walks them.
    const double altitude_floor = std::max(p.altitude.low, d.final_fix.altitude);
    RouteRange altitude = p.altitude, speed = p.speed;
    const auto cap = [&](double z, double v) {
        if (!p.monotone)
            return;
        const double speed_floor = std::max(p.speed.low, d.approach_speed);
        altitude = {altitude_floor, std::max(altitude_floor, std::min(p.altitude.high, z))};
        speed = {speed_floor, std::max(speed_floor, std::min(p.speed.high, v))};
    };
    cap(p.start_altitude, p.start_speed);
    for (std::size_t i = 0; i < d.fixes.size(); i++)
    {
        auto& f = d.fixes[i];
        f.altitude = on_grid(f.altitude, 1.0, 100.0 * ft2m, altitude, fix_steps[i].altitude);
        f.speed = on_grid(f.speed, 1.0, 5.0 * knot, speed, fix_steps[i].speed);
        cap(f.altitude, f.speed);
    }
    d.intercept.speed = on_grid(d.intercept.speed, 1.0, 5.0 * knot, speed, steps());
    d.intercept.altitude = on_grid(d.intercept.altitude, 1.0, 100.0 * ft2m,
            {altitude_floor, std::max(altitude_floor, altitude.high)}, steps());
    if (d.arc_radius > 0.0) // an allowed intercept's arc is placed anew by place_intercept
        d.arc_radius = on_grid(d.arc_radius, 1852.0, 0.05,
                d.intercept_allowed ? RouteRange {d.arc_radius, d.arc_radius} : p.final_radius, steps());
    place_intercept(p, d, on_grid(d.intercept_length, 1852.0, 0.1, p.intercept_length, steps()));
    // The free fixes on the grid, within the corridor of the published line (decode_route's).
    const LocalFrame frame(p.start);
    const RouteDesign::Fix& joined = d.arc_radius > 0.0 ? d.lead_in : d.intercept;
    const double length = std::hypot(joined.east, joined.north);
    const double ae = length > 0.0 ? joined.east / length : 0.0, an = length > 0.0 ? joined.north / length : 1.0;
    for (std::size_t i = 0; i < d.fixes.size(); i++)
    {
        auto& f = d.fixes[i];
        if (!f.name.empty())
            continue;
        Geodetic g = frame.to_geodetic(Vec3(f.east, f.north, 0.0));
        g.latitude = (std::round(g.latitude / 1e-3) + fix_steps[i].latitude) * 1e-3;
        g.longitude = (std::round(g.longitude / 1e-3) + fix_steps[i].longitude) * 1e-3;
        const Vec3 q = frame.to_local(g);
        const double cross = q.x * an - q.y * ae; // right of the line, positive
        const double in = std::clamp(cross, -p.corridor, p.corridor);
        f.east = q.x + an * (in - cross);
        f.north = q.y - ae * (in - cross);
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
    double altitude = p.start_altitude, flown_speed = p.start_speed;
    // Late descent holds each leg's altitude until it can descend at the limits' angle; never on the
    // final, which keeps its own path angle.
    const auto fix_to = [&](const char* type, const RouteDesign::Fix& f, double speed, bool late = true) {
        const Geodetic g = frame.to_geodetic(Vec3(f.east, f.north, 0.0));
        segs.push_back({{"type", type}, {"lat", g.latitude}, {"lon", g.longitude}, {"alt_m", f.altitude},
                {"bank_deg", p.bank * rad_to_deg}, {"to_speed_mps", speed}});
        if (late && p.late_descent && f.altitude < altitude - 1.0)
        {
            double angle = 5.0 * deg_to_rad;
            if (!std::isnan(p.max_path_angle) || !std::isnan(p.max_descent_rate))
            {
                angle = 0.5;
                if (!std::isnan(p.max_path_angle))
                    angle = std::min(angle, 0.9 * p.max_path_angle);
                if (!std::isnan(p.max_descent_rate))
                    angle = std::min(angle, std::asin(std::min(0.9 * p.max_descent_rate / std::max(speed, 1.0), 1.0)));
            }
            // The run at that angle, and the pushover into it and the flare out of it at the procedure's
            // pull (0.1 g, fly()'s default), each about V^2 gamma / (g n) long at the faster speed.
            const double v = std::max(flown_speed, speed);
            const double pushover = v * v * angle / (standard_gravity * 0.1);
            segs.back()["descend_within_m"] = (altitude - f.altitude) / std::tan(angle) + pushover;
        }
        altitude = f.altitude;
        flown_speed = speed;
    };
    for (const auto& f : d.fixes)
        fix_to("direct_to", f, f.speed);
    if (d.arc_radius > 0.0)
    {
        fix_to("direct_to", d.lead_in, d.lead_in.speed);
        fix_to("track_to", d.intercept, d.intercept.speed);
        const Geodetic g = frame.to_geodetic(Vec3(d.final_fix.east, d.final_fix.north, 0.0));
        const Geodetic c = frame.to_geodetic(Vec3(d.arc_center_east, d.arc_center_north, 0.0));
        segs.push_back({{"type", "arc_to"}, {"lat", g.latitude}, {"lon", g.longitude}, {"center_lat", c.latitude},
                {"center_lon", c.longitude}, {"turn", d.arc_right ? "right" : "left"}, {"alt_m", d.final_fix.altitude},
                {"bank_deg", p.bank * rad_to_deg}, {"to_speed_mps", d.approach_speed}});
        altitude = d.final_fix.altitude; // the arc ends at the final approach fix
        flown_speed = d.approach_speed;
    }
    else
    {
        fix_to("direct_to", d.intercept, d.intercept.speed);
        fix_to("track_to", d.final_fix, d.approach_speed);
    }
    RouteProcedure out;
    out.final_segment = segs.size();
    // The final approach: guided down the final course to the point where braking starts (track_to's
    // altitude guidance aims at that point, so the path angle holds), then decelerating along the path
    // angle to stop over the site at the hover height.
    const double cg = std::cos(d.braking_angle);
    const double braking = d.approach_speed * d.approach_speed * cg / (2.0 * d.deceleration);
    // A two-angle final changing angle above the braking's start: guided to that point on the steep
    // path, then on along the lower path to the braking's start.
    const double lower = d.braking_angle != d.approach_angle
            ? route_lower_run(p, d.approach_speed, d.approach_angle, d.braking_angle, d.deceleration, d.final_length) : braking;
    const auto flare_loss = [&] {
        // The flare from the approach angle to the lower angle, at the procedure's pull (0.1 g, fly()'s
        // default), takes about V^2 dgamma / (g n) and flies the steeper path half of it, so the change
        // aims that much higher to end on the lower path.
        const double flare = d.approach_speed * d.approach_speed * (d.approach_angle - d.braking_angle) / (standard_gravity * 0.1);
        return 0.5 * flare * (std::tan(d.approach_angle) - std::tan(d.braking_angle));
    };
    if (lower > braking + 1.0 && d.final_length - lower > 1.0)
    {
        RouteDesign::Fix change;
        change.east = d.landing_east - std::sin(p.final_course) * lower;
        change.north = d.landing_north - std::cos(p.final_course) * lower;
        change.altitude = p.landing_altitude + p.hover_height + lower * std::tan(d.braking_angle) + flare_loss();
        fix_to("track_to", change, d.approach_speed, false);
    }
    if (d.final_length - braking > 1.0)
    {
        RouteDesign::Fix brake;
        brake.east = d.landing_east - std::sin(p.final_course) * braking;
        brake.north = d.landing_north - std::cos(p.final_course) * braking;
        brake.altitude = p.landing_altitude + p.hover_height + braking * std::tan(d.braking_angle);
        if (d.braking_angle != d.approach_angle && !(lower > braking + 1.0))
            brake.altitude += flare_loss(); // the angle changes here
        fix_to("track_to", brake, d.approach_speed, false);
    }
    segs.push_back({{"type", "speed"}, {"to_speed_mps", 0.0}, {"rate_mps2", d.deceleration},
            {"angle_deg", -d.braking_angle * rad_to_deg}});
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

double niceops::route_time_bound(const RouteProblem& p, const RouteDesign& d)
{
    // Each leg's ground path is at least its chord, and fly() moves the speed toward each leg's target
    // without overshooting it, so no speed exceeds the largest of the start's and the targets so far
    // (a target may not be reached by its fix); the horizontal speed is at most that.  Then the hover.
    // The braking is not counted: its time depends on the speed actually reached.
    double t = 0.0;
    double e = 0.0, n = 0.0, fastest = std::max(p.start_speed, 1.0);
    const auto leg = [&](double e1, double n1, double v1) {
        fastest = std::max(fastest, v1);
        t += std::hypot(e1 - e, n1 - n) / fastest;
        e = e1;
        n = n1;
    };
    for (const auto& f : d.fixes)
        leg(f.east, f.north, f.speed);
    if (d.arc_radius > 0.0)
        leg(d.lead_in.east, d.lead_in.north, d.lead_in.speed);
    leg(d.intercept.east, d.intercept.north, d.intercept.speed);
    leg(d.final_fix.east, d.final_fix.north, d.approach_speed);
    const double braking = d.approach_speed * d.approach_speed * std::cos(d.braking_angle) / (2.0 * d.deceleration);
    const double ue = std::sin(p.final_course), un = std::cos(p.final_course);
    leg(d.landing_east - ue * braking, d.landing_north - un * braking, d.approach_speed);
    leg(d.landing_east, d.landing_north, d.approach_speed);
    return t + p.hover_time;
}

namespace {

// The least distance a fix leg needs to come within fly()'s 1 kt of the speed asked for at its fix, at the
// acceleration a procedure flies where it names none (route_procedure's fix legs name none).  A leg after
// another may start 1 kt nearer, where the one before missed its own by as much.
double speed_change_distance(double from, double to, bool after_a_leg)
{
    const double change = to > from ? 1.0 : -1.0;
    if (after_a_leg)
        from += change * knot;
    to -= change * knot;
    return std::max(change * (to * to - from * from), 0.0) / (2.0 * Procedure {}.acceleration);
}

// The longest path fly() takes over a leg `length` long and `climb` high, begun `turn` off its course: the
// turn at the bank limit, back to the leg at 45 degrees (fly()'s intercept), 6 s to roll and settle, and
// 50 m for where and on what course the leg before ended; and a whole circle where the leg `circles` its
// fix, begun too fast to turn inside it.  Generous, so that no route fly() accepts is refused for it.
double longest_leg(double length, double climb, double speed, double radius, double turn, bool circles)
{
    const double t = std::fabs(turn), across = 1.0 - std::cos(t);
    return std::hypot(length, climb) + radius * (t - std::sin(t) + (std::sqrt(2.0) - 1.0) * across) + 6.0 * speed * across
            + 50.0 + (circles ? 2.0 * pi * radius : 0.0);
}

} // namespace

std::vector<RouteMargin> niceops::prescreen(const RouteProblem& p, const RouteDesign& d, const RotorcraftPerformance& v,
        double baseline_time)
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
    if (d.arc_radius > 0.0)
    {
        pts.push_back({d.lead_in.east, d.lead_in.north, d.lead_in.altitude, d.lead_in.speed, "direct_to"});
        pts.push_back({d.intercept.east, d.intercept.north, d.intercept.altitude, d.intercept.speed, "lead"});
        pts.push_back({d.final_fix.east, d.final_fix.north, d.final_fix.altitude, d.approach_speed, "arc"});
    }
    else
    {
        pts.push_back({d.intercept.east, d.intercept.north, d.intercept.altitude, d.intercept.speed, "direct_to"});
        pts.push_back({d.final_fix.east, d.final_fix.north, d.final_fix.altitude, d.approach_speed, "track_to"});
    }
    double course = p.start_course;
    // How far off the last leg's course it may have ended, still turning onto it.
    double off_course = 0.0;
    for (std::size_t i = 1; i < pts.size(); i++)
    {
        const auto& a = pts[i - 1];
        const auto& b = pts[i];
        const double de = b.e - a.e, dn = b.n - a.n;
        const bool arc = std::string(b.kind) == "arc";
        // An arc's length is its radius times its sweep; it ends on the final course.
        double leg = std::hypot(de, dn);
        if (arc)
            leg = 2.0 * d.arc_radius * std::asin(std::min(leg / (2.0 * d.arc_radius), 1.0));
        const double leg_course = arc ? p.final_course : std::atan2(de, dn);
        const double turn = wrap_angle(leg_course - course);
        const double radius = b.speed * b.speed / (standard_gravity * std::tan(p.bank));
        const std::string name = "leg " + std::to_string(i);
        const bool direct = std::string(b.kind) == "direct_to";
        if (direct)
        {
            // The fix must lie outside the turn circle on its side, with room to roll in.
            const double side = turn >= 0.0 ? 1.0 : -1.0;
            const double ce = a.e + side * radius * std::cos(course), cn = a.n - side * radius * std::sin(course);
            out.push_back({name + " turn onto its fix", std::hypot(b.e - ce, b.n - cn) / radius - 1.3, 1.0});
        }
        else if (arc)
        {
            // The arc's own bank, at the faster of its two speeds, within 85 % of the bank limit (the rest
            // holds it on the arc).
            const double v_arc = std::max(a.speed, b.speed);
            out.push_back({"curved final's bank",
                    1.0 - std::atan(v_arc * v_arc / (standard_gravity * d.arc_radius)) / (0.85 * p.bank), 1.0});
        }
        else
        {
            // A track leg needs room to turn onto its course and settle: about a radius per right angle
            // turned, and a radius more.
            const bool lead = std::string(b.kind) == "lead";
            const double onto = std::fabs(wrap_angle((lead ? leg_course : p.final_course) - course));
            out.push_back({lead ? "intercept of the curved final's lead-in" : "intercept of the final course",
                    leg / (radius * (1.0 + onto / (0.5 * pi)) + radius) - 1.0, 1.0});
        }
        // The speed flown to the fix has to be made on the way there.
        const double fastest = std::max(a.speed, b.speed);
        const double widest = fastest * fastest / (standard_gravity * std::tan(p.bank));
        // The turn onto it is within off_course of the one from the last leg's course; the fix is nearest the
        // turn circle's center for the turn nearest a right angle.
        const double least = std::max(std::fabs(turn) - off_course, 0.0), most = std::min(std::fabs(turn) + off_course, pi);
        const double abeam = std::sin(std::clamp(0.5 * pi, least, most));
        const double center = std::sqrt(std::max(widest * widest + leg * leg - 2.0 * widest * leg * abeam, 0.0));
        const bool inside = center < 1.3 * widest; // as the turn onto a fix, above
        const double room = longest_leg(leg, b.z - a.z, fastest, widest, arc ? 0.0 : most, direct && inside);
        // Seen from the fix, the turn circle, and so where the leg came from and the line it arrives on, is
        // this wide.  An arc ends on its tangent.
        off_course = arc ? 0.0 : inside ? pi : std::min(most, 2.0 * std::asin(widest / center));
        out.push_back({name + " speed change", 1.0 - speed_change_distance(a.speed, b.speed, i > 1) / room,
                route_speed_change_scale});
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
    // An allowed intercept fix must lie behind the final approach fix along the final course, or the arc
    // through it loops round.
    if (d.intercept_allowed)
    {
        const double along = (d.intercept.east - d.final_fix.east) * std::sin(p.final_course)
                + (d.intercept.north - d.final_fix.north) * std::cos(p.final_course);
        out.push_back({"intercept fix behind the final approach fix", -along - route_intercept_behind, 500.0});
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
    const double braking = d.approach_speed * d.approach_speed * std::cos(d.braking_angle) / (2.0 * d.deceleration);
    out.push_back({"deceleration fits the final approach", 1.0 - braking / d.final_length, 1.0});
    // A monotone route never climbs to its final approach fix: that fix at most the start's altitude.
    if (p.monotone)
        out.push_back({"final approach fix below the start", p.start_altitude - d.final_fix.altitude, 100.0});
    // The final's time to the ground: at the foot of its steady part (sinking at the approach angle) and
    // at the top of the lower part (sinking at the braking angle, at the approach speed), each the least
    // along its straight path.  (Braking, the sink falls with the speed; the flown margin has it.)
    if (!std::isnan(p.min_time_to_ground))
    {
        const double run = d.braking_angle != d.approach_angle
                ? route_lower_run(p, d.approach_speed, d.approach_angle, d.braking_angle, d.deceleration, d.final_length)
                : route_braking_run(d.approach_speed, d.braking_angle, d.deceleration, d.final_length);
        const double foot = p.hover_height + run * std::tan(d.braking_angle);
        double least = foot / std::max(d.approach_speed * std::sin(d.braking_angle), 1e-9);
        if (d.final_length > run)
            least = std::min(least, foot / std::max(d.approach_speed * std::sin(d.approach_angle), 1e-9));
        out.push_back({"final approach time to the ground", least - p.min_time_to_ground, 10.0});
    }
    // The time limits, against a lower bound: only a candidate that cannot meet them is refused here.
    if (!std::isnan(p.max_time) || (!std::isnan(p.max_added_time) && std::isfinite(baseline_time)))
    {
        const double bound = route_time_bound(p, d);
        if (!std::isnan(p.max_time))
            out.push_back({"flight time (lower bound)", p.max_time - bound, 60.0});
        if (!std::isnan(p.max_added_time) && std::isfinite(baseline_time))
            out.push_back({"time added over the baseline (lower bound)", baseline_time + p.max_added_time - bound, 60.0});
    }
    return out;
}

std::vector<RouteMargin> niceops::flown_margins(const RouteProblem& p, const std::vector<ProcedureState>& states,
        std::size_t final_segment, const RotorcraftPerformance& v, double baseline_time)
{
    std::vector<RouteMargin> out;
    for (const auto& wind : check_winds(states, p.check_winds, p.check_tailwind))
    {
        const auto checked = check_flight(states, v, wind);
        const auto m = margins(checked);
        out.push_back({"vortex ring state in " + wind.label, m.vortex_ring, 1.0});
        if (!std::isnan(m.rotor_energy))
            out.push_back({"rotor overspeed in " + wind.label, m.rotor_energy - p.overspeed_margin, 1.0});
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
    double steepest = 0.0, fastest_sink = 0.0, least_time_to_ground = std::numeric_limits<double>::infinity();
    const double surface = std::max(p.ground_altitude, p.landing_altitude);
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
            {
                if (!std::isnan(p.areas[a].min_altitude))
                    area_margin[a] = std::min(area_margin[a], s.altitude - p.areas[a].min_altitude);
                if (!std::isnan(p.areas[a].max_altitude))
                    area_margin[a] = std::min(area_margin[a], p.areas[a].max_altitude - s.altitude);
            }
        }
        const double horizontal = std::hypot(s.east, s.north);
        if (horizontal > 5.0)
            steepest = std::max(steepest, std::fabs(std::atan2(s.up, horizontal)));
        fastest_sink = std::max(fastest_sink, -s.up);
        if (-s.up > 0.05) // descending (more than 0.1 kt down)
            least_time_to_ground = std::min(least_time_to_ground, (s.altitude - surface) / -s.up);
    }
    if (!std::isnan(p.min_height))
        out.push_back({"height before the final approach", low - p.min_height, 100.0});
    for (std::size_t a = 0; a < p.areas.size(); a++)
        if (std::isfinite(area_margin[a]))
            out.push_back({p.areas[a].no_overflight ? "clear of " + p.areas[a].name
                            : std::isnan(p.areas[a].max_altitude) ? "floor over " + p.areas[a].name
                            : std::isnan(p.areas[a].min_altitude) ? "ceiling over " + p.areas[a].name
                                                                  : "altitudes over " + p.areas[a].name,
                    area_margin[a], p.areas[a].no_overflight ? 500.0 : 100.0});
    if (!std::isnan(p.max_path_angle))
        out.push_back({"flown path angle", 1.0 - steepest / p.max_path_angle, 1.0});
    if (!std::isnan(p.max_descent_rate))
        out.push_back({"flown descent rate", 1.0 - fastest_sink / p.max_descent_rate, 1.0});
    if (!std::isnan(p.min_time_to_ground) && std::isfinite(least_time_to_ground))
        out.push_back({"flown time to the ground", least_time_to_ground - p.min_time_to_ground, 10.0});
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

RoutePower niceops::route_peak_power(const RouteProblem& p, const std::vector<ProcedureState>& states,
        const RotorcraftPerformance& v)
{
    RoutePower most;
    double highest = -std::numeric_limits<double>::infinity();
    for (const auto& wind : check_winds(states, p.check_winds, p.check_tailwind))
    {
        const auto checked = check_flight(states, v, wind);
        for (const auto& s : checked.samples)
            if (s.engine_power > highest)
            {
                highest = s.engine_power;
                most = {highest / checked.hover_power, highest / checked.takeoff_power, s.t, wind.label};
            }
    }
    return most;
}

std::vector<RouteMargin> niceops::protected_margins(const RouteProblem& p, const std::vector<std::vector<double>>& levels,
        const std::vector<std::vector<double>>& baseline_levels)
{
    assert(levels.size() == baseline_levels.size());
    // A place no state reaches (-infinity) is within any limit; the margin stays finite for the search.
    constexpr double most = 1000.0;
    std::vector<RouteMargin> out;
    for (std::size_t i = 0; i < p.protect.size(); i++)
    {
        double margin = most;
        for (std::size_t d = 0; d < levels.size(); d++)
        {
            assert(levels[d].size() >= p.protect.size() && baseline_levels[d].size() == levels[d].size());
            if (std::isfinite(levels[d][i]))
                margin = std::min(margin, p.protect[i].limit(baseline_levels[d][i]) - levels[d][i]);
        }
        out.push_back({"noise at " + p.protect[i].name, std::max(margin, -most), 3.0});
    }
    return out;
}

// ---------------------------------------------------------------------------------------------
// Points and scores

std::vector<RoutePoint> niceops::place_points(const RouteProblem& p)
{
    std::vector<RoutePoint> out;
    for (const auto* places : {&p.protect, &p.places})
        for (const auto& place : *places)
            out.push_back({place.name, place.latitude, place.longitude, 0.0});
    return out;
}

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
        // Cells past the header are a comma inside a number ("1,200") or a shifted row; empty ones hold nothing.
        for (std::size_t i = header.size(); i < cells.size(); i++)
            if (!cells[i].empty())
                input_error("The route's points ", path, ", row ", row, ": more cells than the header's ", header.size(),
                        " columns (a comma inside a number?).");
        // The whole cell, or "72.25W" would read as +72.25 and "1 200" as 1.
        const auto value = [&](long column) {
            const auto& cell = cells[static_cast<std::size_t>(column)];
            std::size_t used = 0;
            double v = std::numeric_limits<double>::quiet_NaN();
            try
            {
                v = std::stod(cell, &used);
            }
            catch (const std::exception&)
            {
                used = 0;
            }
            if (used == 0 || used != cell.size() || !std::isfinite(v))
                input_error("The route's points ", path, ", row ", row, ", column ", header[static_cast<std::size_t>(column)],
                        ": \"", cell, "\" is not a number.");
            return v;
        };
        RoutePoint pt;
        pt.latitude = value(ci_lat);
        pt.longitude = value(ci_lon);
        if (ci_w >= 0)
            pt.weight = value(ci_w);
        pt.name = ci_name >= 0 ? cells[static_cast<std::size_t>(ci_name)] : std::to_string(row - 1);
        if (std::fabs(pt.latitude) > 90.0 || std::fabs(pt.longitude) > 180.0 || pt.weight < 0.0)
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

bool niceops::route_place_binds(const std::vector<RouteMargin>& margins, const std::string& place)
{
    return std::any_of(margins.begin(), margins.end(), [&](const RouteMargin& m) {
        return m.name == "noise at " + place && m.value / m.scale < 0.05;
    });
}

double niceops::route_too_loud_key(double violation)
{
    return 0.5 * route_infeasible_key * (1.0 + 0.5 * violation / (1.0 + violation));
}

double niceops::route_key(const RouteMetric& metric, double objective, const std::vector<RoutePoint>& points)
{
    if (metric.kind != RouteMetric::Kind::above)
        return objective;
    double weight = 0.0;
    for (const auto& p : points)
        weight += p.weight;
    return 100.0 * objective / weight;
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
// Clusters of points, and the coordinates' names and ranges

std::vector<RoutePoint> niceops::cluster_route_points(const std::vector<RoutePoint>& points, std::size_t k,
        std::uint32_t seed)
{
    if (k == 0 || points.size() <= k)
        return points;
    const LocalFrame frame({points.front().latitude, points.front().longitude, 0.0});
    const std::size_t m = points.size();
    std::vector<double> x(m), y(m), w(m);
    for (std::size_t i = 0; i < m; i++)
    {
        const Vec3 q = frame.to_local({points[i].latitude, points[i].longitude, 0.0});
        x[i] = q.x;
        y[i] = q.y;
        w[i] = std::max(points[i].weight, 1e-9);
    }
    // k-means++ seeding, by weight times squared distance.
    std::mt19937 rng(seed);
    std::vector<double> cx, cy, d2(m, std::numeric_limits<double>::infinity());
    {
        std::discrete_distribution<std::size_t> first(w.begin(), w.end());
        const std::size_t f = first(rng);
        cx.push_back(x[f]);
        cy.push_back(y[f]);
    }
    while (cx.size() < k)
    {
        std::vector<double> p(m);
        for (std::size_t i = 0; i < m; i++)
        {
            d2[i] = std::min(d2[i], (x[i] - cx.back()) * (x[i] - cx.back()) + (y[i] - cy.back()) * (y[i] - cy.back()));
            p[i] = w[i] * d2[i];
        }
        if (std::accumulate(p.begin(), p.end(), 0.0) <= 0.0)
            break; // fewer distinct places than k
        std::discrete_distribution<std::size_t> next(p.begin(), p.end());
        const std::size_t c = next(rng);
        cx.push_back(x[c]);
        cy.push_back(y[c]);
    }
    const std::size_t kk = cx.size();
    std::vector<std::size_t> label(m, 0);
    for (int iteration = 0; iteration < 100; iteration++)
    {
        bool moved = false;
        for (std::size_t i = 0; i < m; i++)
        {
            std::size_t best = 0;
            double bd = std::numeric_limits<double>::infinity();
            for (std::size_t c = 0; c < kk; c++)
            {
                const double dd = (x[i] - cx[c]) * (x[i] - cx[c]) + (y[i] - cy[c]) * (y[i] - cy[c]);
                if (dd < bd)
                {
                    bd = dd;
                    best = c;
                }
            }
            moved = moved || best != label[i];
            label[i] = best;
        }
        std::vector<double> sx(kk, 0.0), sy(kk, 0.0), sw(kk, 0.0);
        for (std::size_t i = 0; i < m; i++)
        {
            sx[label[i]] += w[i] * x[i];
            sy[label[i]] += w[i] * y[i];
            sw[label[i]] += w[i];
        }
        for (std::size_t c = 0; c < kk; c++)
            if (sw[c] > 0.0)
            {
                cx[c] = sx[c] / sw[c];
                cy[c] = sy[c] / sw[c];
            }
        if (!moved && iteration > 0)
            break;
    }
    std::vector<RoutePoint> out;
    std::vector<double> total(kk, 0.0);
    for (std::size_t i = 0; i < m; i++)
        total[label[i]] += points[i].weight;
    for (std::size_t c = 0; c < kk; c++)
    {
        if (!(total[c] > 0.0))
            continue;
        const Geodetic g = frame.to_geodetic(Vec3(cx[c], cy[c], 0.0));
        out.push_back({"cluster " + std::to_string(out.size() + 1), g.latitude, g.longitude, total[c]});
    }
    return out;
}

std::vector<RouteCoordinate> niceops::route_coordinates(const RouteProblem& p)
{
    std::vector<RouteCoordinate> out;
    for (std::size_t i = 0; i < p.fixes; i++)
    {
        const std::string f = "fix " + std::to_string(i + 1);
        out.push_back({f + " along the way", "", "", 1.0});
        out.push_back({f + " offset from the line", "corridor", "nm", 1852.0});
        out.push_back({f + " altitude", "altitude", "ft", ft2m});
        out.push_back({f + " speed", "speed", "kt", knot});
    }
    out.push_back({"intercept distance", "intercept_length", "nm", 1852.0});
    out.push_back({"intercept altitude", "altitude", "ft", ft2m});
    out.push_back({"intercept speed", "speed", "kt", knot});
    out.push_back({"approach speed", "approach_speed", "kt", knot});
    out.push_back({"approach angle", "approach_angle", "deg", deg_to_rad});
    out.push_back({"final length", "final_length", "nm", 1852.0});
    out.push_back({"deceleration", "deceleration", "kt/s", knot});
    if (p.final_turn != 0)
        out.push_back({"final arc radius", "final_radius", "nm", 1852.0});
    if (p.two_angle_final)
        out.push_back({"braking angle", "lower_approach_angle", "deg", deg_to_rad});
    return out;
}

RouteRange niceops::route_coordinate_range(const RouteProblem& p, const std::vector<double>& x, std::size_t i)
{
    const std::size_t k = 4 * p.fixes;
    if (p.monotone && ((i < k && i % 4 >= 2) || i == k + 1 || i == k + 2))
    {
        const auto m = monotone_ranges(p, x);
        if (i == k + 1)
            return m.intercept_altitude;
        if (i == k + 2)
            return m.intercept_speed;
        return i % 4 == 2 ? m.altitude[i / 4] : m.speed[i / 4];
    }
    if (i < k)
    {
        switch (i % 4)
        {
        case 0:
            return {0.0, 1.0};
        case 1:
            return {-p.corridor, p.corridor};
        case 2:
            return p.altitude;
        default:
            return p.speed;
        }
    }
    switch (i - k)
    {
    case 0:
        return p.intercept_length;
    case 1:
    {
        const double low = std::max(p.altitude.low, final_fix_altitude(p, x));
        return {low, std::max(low, p.altitude.high)};
    }
    case 2:
        return p.speed;
    case 3:
        return p.approach_speed;
    case 4:
        return p.approach_angle;
    case 5:
        return route_final_range(p);
    case 6:
    {
        const double angle = p.approach_angle.at(x[k + 4]);
        const double braking = p.two_angle_final ? route_lower_angle_range(p, angle).at(x[route_lower_angle_index(p)]) : angle;
        return route_deceleration_range(p, p.approach_speed.at(x[k + 3]), braking, route_final_range(p).at(x[k + 5]));
    }
    default:
        if (p.two_angle_final && i == route_lower_angle_index(p))
            return route_lower_angle_range(p, p.approach_angle.at(x[k + 4]));
        return p.final_radius;
    }
}

RouteRange RouteProblem::* niceops::route_planner_range(const std::string& range)
{
    static const std::map<std::string, RouteRange RouteProblem::*> ranges = {{"altitude", &RouteProblem::altitude},
            {"speed", &RouteProblem::speed}, {"approach_speed", &RouteProblem::approach_speed},
            {"approach_angle", &RouteProblem::approach_angle}, {"final_length", &RouteProblem::final_length},
            {"intercept_length", &RouteProblem::intercept_length}, {"deceleration", &RouteProblem::deceleration},
            {"final_radius", &RouteProblem::final_radius}, {"lower_approach_angle", &RouteProblem::lower_approach_angle}};
    const auto found = ranges.find(range);
    return found == ranges.end() ? nullptr : found->second;
}

bool niceops::route_at_range_end(const RouteProblem& p, const std::vector<double>& x, std::size_t i)
{
    const std::string range = route_coordinates(p)[i].range;
    // A fix on an allowed fix has no offset of its own.
    if (range.empty() || (range == "corridor" && !p.allowed.empty()) || route_dead_coordinates(p)[i])
        return false;
    const RouteRange r = route_coordinate_range(p, x, i);
    return r.high - r.low > 1e-9 && (x[i] < 0.005 || x[i] > 0.995);
}

std::string niceops::route_range_holder(const RouteProblem& p, const std::vector<double>& x, std::size_t i, bool top)
{
    const std::string range = route_coordinates(p)[i].range;
    const auto member = route_planner_range(range);
    if (member == nullptr)
        return "";
    const RouteRange own = p.*member, held = route_coordinate_range(p, x, i);
    const double short_of = top ? own.high - held.high : held.low - own.low;
    if (std::fabs(short_of) <= 1e-9 * (own.high - own.low))
        return "";
    // Every way route_coordinate_range departs from the problem's range.
    if (range == "altitude")
        return top ? "limits.monotone: the altitude flown before it" : "the final approach fix's altitude";
    if (range == "speed")
        return top ? "limits.monotone: the speed flown before it" : "limits.monotone: the approach speed";
    if (range == "final_length")
        return "the intercept fix, which must lie behind the final approach fix";
    if (range == "deceleration")
        return "the deceleration that stops within the final approach";
    if (range == "lower_approach_angle")
        return "the approach angle";
    return "the route's own geometry";
}

std::vector<double> niceops::route_reencode(const RouteProblem& from, const RouteProblem& to, const std::vector<double>& x)
{
    assert(route_dimension(from) == route_dimension(to) && x.size() == route_dimension(from));
    std::vector<double> y = x;
    const std::size_t k = 4 * from.fixes;
    const auto encode = [&](std::size_t i) {
        const RouteRange a = route_coordinate_range(from, x, i), b = route_coordinate_range(to, y, i);
        const double value = a.at(x[i]);
        y[i] = b.high > b.low ? std::clamp((value - b.low) / (b.high - b.low), 0.0, 1.0) : 0.0;
    };
    // The final approach's coordinates first: the intercept altitude's range depends on them; and in
    // their own order (a two-angle final's lower angle, last of all, after the approach angle and before
    // the deceleration, whose range it sets).
    encode(k + 3);
    encode(k + 4);
    if (from.two_angle_final)
        encode(route_lower_angle_index(from));
    for (std::size_t i = k + 5; i < x.size(); i++)
        if (!from.two_angle_final || i != route_lower_angle_index(from))
            encode(i);
    for (std::size_t i = 0; i < k + 3; i++)
        encode(i);
    return y;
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
