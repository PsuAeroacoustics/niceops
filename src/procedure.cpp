#include "procedure.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

#include "util/csv.hpp"
#include "util/logger.hpp"
#include "util/paths.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// A key with its unit: `name_ft` or `name_m` for a length, `name_kt`, `name_mps`
// or `name_fps` for a speed, `name_deg` for an angle, `name_s` for a time.
// Exactly one spelling may be given; none returns NaN when optional.
double read_quantity(const nlohmann::json& object, const std::string& where, const std::string& name,
        const std::map<std::string, double>& units, bool required)
{
    double value = std::numeric_limits<double>::quiet_NaN();
    std::string found;
    for (const auto& [suffix, scale] : units)
    {
        const std::string key = name + "_" + suffix;
        if (!object.contains(key))
            continue;
        if (!found.empty())
            input_error(where, " gives both ", found, " and ", key, "; give one.");
        if (!object[key].is_number())
            input_error(where, ": ", key, " must be a number.");
        value = object[key].get<double>() * scale;
        found = key;
    }
    if (object.contains(name))
        input_error(where, ": ", name, " needs its unit in its name (", name, "_", units.begin()->first,
                ", ...); a bare number is refused.");
    if (required && found.empty())
        input_error(where, " needs ", name, " (", name, "_", units.begin()->first, ", ...).");
    if (!found.empty() && !std::isfinite(value))
        input_error(where, ": ", found, " is not finite.");
    return value;
}

const std::map<std::string, double> lengths = {{"ft", ft2m}, {"m", 1.0}};
const std::map<std::string, double> speeds = {{"kt", knot}, {"mps", 1.0}, {"fps", ft2m}};
const std::map<std::string, double> accelerations = {{"kt_per_s", knot}, {"mps2", 1.0}};
const std::map<std::string, double> angles = {{"deg", deg_to_rad}};
const std::map<std::string, double> times = {{"s", 1.0}};

// A key no reader knows is a typo, and ignoring it flies the default
// instead, silently.  `quantities` are the names read with a unit suffix.
void refuse_unknown_keys(const nlohmann::json& object, const std::string& where,
        const std::vector<std::string>& plain, const std::vector<std::pair<std::string, const std::map<std::string, double>*>>& quantities)
{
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

// Past 90 degrees the path would run backward under a heading that points ahead.
void check_path_angle(const ProcedureSegment& s, const std::string& where, const std::string& type)
{
    if (!(std::fabs(s.path_angle) < 90.0 * deg_to_rad))
        input_error(where, " (", type, "): angle_deg must be between -90 and 90 degrees.");
}

} // namespace

Procedure niceops::read_procedure(const std::string& path)
{
    std::ifstream in(path);
    if (!in)
        input_error("Cannot open procedure ", path, ".");
    nlohmann::json doc;
    try
    {
        in >> doc;
    }
    catch (const std::exception& e)
    {
        input_error("Procedure ", path, " is not JSON: ", e.what());
    }
    return read_procedure(doc, path);
}

Procedure niceops::read_procedure(const nlohmann::json& doc, const std::string& path)
{
    Procedure p;
    if (!doc.is_object())
        input_error("Procedure ", path, " must be a JSON object.");
    refuse_unknown_keys(doc, "Procedure " + path, {"start", "step_s", "limits", "segments"}, {});
    if (!doc.contains("start") || !doc["start"].is_object())
        input_error("Procedure ", path, " needs a \"start\" object.");
    const auto& start = doc["start"];
    const std::string where = "Procedure " + path + ", start";
    for (const char* key : {"lat", "lon"})
        if (!start.contains(key) || !start[key].is_number())
            input_error(where, " needs ", key, " (degrees).");
    refuse_unknown_keys(start, where, {"lat", "lon"},
            {{"alt", &lengths}, {"speed", &speeds}, {"course", &angles}, {"ground_alt", &lengths}});
    p.start = Geodetic {start["lat"].get<double>(), start["lon"].get<double>(), 0.0};
    if (!(std::fabs(p.start.latitude) <= 90.0) || !(std::fabs(p.start.longitude) <= 180.0))
        input_error(where, " is not a WGS84 position.");
    p.altitude = read_quantity(start, where, "alt", lengths, true);
    p.speed = read_quantity(start, where, "speed", speeds, true);
    p.course = read_quantity(start, where, "course", angles, true);
    const double ground = read_quantity(start, where, "ground_alt", lengths, false);
    p.ground_altitude = std::isnan(ground) ? 0.0 : ground;
    if (p.altitude < p.ground_altitude)
        input_error(where, ": alt is below ground_alt.");
    if (!(p.speed >= 0.0))
        input_error(where, ": the speed must not be negative.");
    if (doc.contains("step_s"))
        p.step = doc["step_s"].get<double>();
    if (!(p.step > 0.0))
        input_error("Procedure ", path, ": step_s must be positive.");
    if (doc.contains("limits"))
    {
        const auto& limits = doc["limits"];
        const std::string lw = "Procedure " + path + ", limits";
        const std::map<std::string, double> roll_units = {{"deg_per_s", deg_to_rad}};
        refuse_unknown_keys(limits, lw, {"pull_g"}, {{"roll_rate", &roll_units}, {"acceleration", &accelerations}});
        if (limits.contains("pull_g"))
            p.pull = limits["pull_g"].get<double>();
        const double roll = read_quantity(limits, lw, "roll_rate", roll_units, false);
        if (!std::isnan(roll))
            p.roll_rate = roll;
        const double accel = read_quantity(limits, lw, "acceleration", accelerations, false);
        if (!std::isnan(accel))
            p.acceleration = accel;
        if (!(p.pull > 0.0) || !(p.roll_rate > 0.0) || !(p.acceleration > 0.0))
            input_error(lw, ": pull_g, roll_rate and acceleration must be positive.");
    }
    if (!doc.contains("segments") || !doc["segments"].is_array() || doc["segments"].empty())
        input_error("Procedure ", path, " needs a non-empty \"segments\" list.");
    std::size_t index = 0;
    for (const auto& item : doc["segments"])
    {
        index++;
        const std::string w = "Procedure " + path + ", segment " + std::to_string(index);
        if (!item.contains("type") || !item["type"].is_string())
            input_error(w, " needs a type: level, climb, descent, speed, turn, hover, direct_to, track_to or arc_to.");
        const std::string type = item["type"].get<std::string>();
        {
            // Only the segments that run for a time take duration_s: a speed
            // segment runs to its speed, a turn through its angle.
            std::vector<std::pair<std::string, const std::map<std::string, double>*>> keys;
            if (type == "level" || type == "climb" || type == "descent" || type == "hover")
                keys.push_back({"duration", &times});
            if (type == "level")
                keys.push_back({"distance", &lengths});
            else if (type == "climb" || type == "descent")
                keys.insert(keys.end(), {{"angle", &angles}, {"until_alt", &lengths}});
            else if (type == "speed")
                keys.insert(keys.end(), {{"to_speed", &speeds}, {"rate", &accelerations}, {"angle", &angles}});
            else if (type == "turn")
                keys.insert(keys.end(), {{"bank", &angles}, {"turn", &angles}, {"angle", &angles}});
            else if (type == "direct_to" || type == "track_to" || type == "arc_to")
                keys.insert(keys.end(), {{"bank", &angles}, {"alt", &lengths}, {"to_speed", &speeds}, {"rate", &accelerations},
                                                {"descend_within", &lengths}});
            const bool fix = type == "direct_to" || type == "track_to";
            refuse_unknown_keys(item, w, type == "arc_to" ? std::vector<std::string> {"type", "lat", "lon", "center_lat",
                                                                  "center_lon", "turn"}
                                         : fix ? std::vector<std::string> {"type", "lat", "lon"}
                                               : std::vector<std::string> {"type"}, keys);
        }
        ProcedureSegment s;
        s.duration = read_quantity(item, w, "duration", times, false);
        if (type == "level")
        {
            s.kind = ProcedureSegment::Kind::level;
            s.distance = read_quantity(item, w, "distance", lengths, false);
            if (std::isnan(s.duration) == std::isnan(s.distance))
                input_error(w, " (level) needs duration_s or distance, one of them.");
            if (!std::isnan(s.distance) && !(s.distance > 0.0))
                input_error(w, " (level): distance must be positive.");
        }
        else if (type == "climb" || type == "descent")
        {
            s.kind = ProcedureSegment::Kind::climb;
            s.path_angle = read_quantity(item, w, "angle", angles, true);
            if (type == "descent" && s.path_angle > 0.0)
                s.path_angle = -s.path_angle;
            s.until_altitude = read_quantity(item, w, "until_alt", lengths, false);
            if (std::isnan(s.duration) == std::isnan(s.until_altitude))
                input_error(w, " (", type, ") needs duration_s or until_alt, one of them.");
            if (s.path_angle == 0.0)
                input_error(w, " (", type, ") needs a path angle other than zero; use level.");
            check_path_angle(s, w, type);
        }
        else if (type == "speed")
        {
            s.kind = ProcedureSegment::Kind::speed;
            s.target_speed = read_quantity(item, w, "to_speed", speeds, true);
            s.acceleration = read_quantity(item, w, "rate", accelerations, false);
            const double angle = read_quantity(item, w, "angle", angles, false);
            s.path_angle = std::isnan(angle) ? 0.0 : angle;
            if (!(s.target_speed >= 0.0))
                input_error(w, " (speed): to_speed must not be negative.");
            check_path_angle(s, w, type);
        }
        else if (type == "turn")
        {
            s.kind = ProcedureSegment::Kind::turn;
            s.bank = read_quantity(item, w, "bank", angles, true);
            s.turn = read_quantity(item, w, "turn", angles, true);
            if (!(std::fabs(s.bank) > 0.0 && std::fabs(s.bank) < 60.0 * deg_to_rad))
                input_error(w, " (turn): bank_deg must be between 0 and 60 degrees, signed (+ right).");
            if (!(s.turn > 0.0))
                input_error(w, " (turn): turn_deg must be positive; the sign of bank_deg says which way.");
            // A climbing or descending turn: the path angle is flown as a speed segment's is, signed.
            const double angle = read_quantity(item, w, "angle", angles, false);
            s.path_angle = std::isnan(angle) ? 0.0 : angle;
            check_path_angle(s, w, type);
        }
        else if (type == "hover")
        {
            s.kind = ProcedureSegment::Kind::hover;
            if (std::isnan(s.duration))
                input_error(w, " (hover) needs duration_s.");
        }
        else if (type == "direct_to" || type == "track_to" || type == "arc_to")
        {
            s.kind = type == "direct_to" ? ProcedureSegment::Kind::direct_to
                     : type == "track_to" ? ProcedureSegment::Kind::track_to : ProcedureSegment::Kind::arc_to;
            if (s.kind == ProcedureSegment::Kind::arc_to)
            {
                for (const char* key : {"center_lat", "center_lon"})
                    if (!item.contains(key) || !item[key].is_number())
                        input_error(w, " (arc_to) needs the arc's ", key, " (degrees).");
                s.center = Geodetic {item["center_lat"].get<double>(), item["center_lon"].get<double>(), 0.0};
                if (!(std::fabs(s.center.latitude) <= 90.0) || !(std::fabs(s.center.longitude) <= 180.0))
                    input_error(w, " (arc_to): the center is not a WGS84 position.");
                if (!item.contains("turn") || !item["turn"].is_string()
                        || (item["turn"].get<std::string>() != "left" && item["turn"].get<std::string>() != "right"))
                    input_error(w, " (arc_to) needs turn: \"left\" or \"right\", the way the arc turns.");
                s.right = item["turn"].get<std::string>() == "right";
            }
            for (const char* key : {"lat", "lon"})
                if (!item.contains(key) || !item[key].is_number())
                    input_error(w, " (", type, ") needs the fix's ", key, " (degrees).");
            s.fix = Geodetic {item["lat"].get<double>(), item["lon"].get<double>(), 0.0};
            if (!(std::fabs(s.fix.latitude) <= 90.0) || !(std::fabs(s.fix.longitude) <= 180.0))
                input_error(w, " (", type, "): the fix is not a WGS84 position.");
            s.fix_altitude = read_quantity(item, w, "alt", lengths, false);
            const double bank = read_quantity(item, w, "bank", angles, false);
            s.bank = std::isnan(bank) ? 20.0 * deg_to_rad : bank;
            if (!(s.bank > 0.0 && s.bank < 60.0 * deg_to_rad))
                input_error(w, " (", type, "): bank_deg, the most it banks, must be between 0 and 60 degrees.");
            if (!std::isnan(s.fix_altitude) && s.fix_altitude < p.ground_altitude)
                input_error(w, " (", type, "): the fix's alt is below ground_alt.");
            // A change of speed on the way, guided as the leg is (a speed segment flies straight).
            s.target_speed = read_quantity(item, w, "to_speed", speeds, false);
            s.acceleration = read_quantity(item, w, "rate", accelerations, false);
            if (!std::isnan(s.target_speed) && !(s.target_speed >= 5.0 * knot))
                input_error(w, " (", type, "): to_speed must be at least 5 kt; a fix is flown to with way on.");
            if (!std::isnan(s.acceleration) && (std::isnan(s.target_speed) || !(s.acceleration > 0.0)))
                input_error(w, " (", type, "): rate is to_speed's, and must be positive.");
            s.descend_within = read_quantity(item, w, "descend_within", lengths, false);
            if (!std::isnan(s.descend_within) && (std::isnan(s.fix_altitude) || !(s.descend_within > 0.0)))
                input_error(w, " (", type, "): descend_within is alt's, and must be positive.");
        }
        else
        {
            input_error(w, ": unknown type \"", type, "\"; level, climb, descent, speed, turn, hover, direct_to, "
                    "track_to or arc_to.");
        }
        if (!std::isnan(s.duration) && !(s.duration > 0.0))
            input_error(w, ": duration_s must be positive.");
        p.segments.push_back(s);
    }
    return p;
}

std::vector<ProcedureState> niceops::fly(const Procedure& p)
{
    // Integrated at a fine internal step, east/north/up about the start; the
    // step divides the written one exactly, and time counts internal steps,
    // so the written states stay evenly spaced, which spares niceops
    // resampling them.
    const double h = p.step / std::ceil(p.step / 0.01);
    const auto every = static_cast<std::size_t>(std::llround(p.step / h));
    std::size_t steps = 0;
    const LocalFrame frame(p.start);
    double t = 0.0, east = 0.0, north = 0.0, z = p.altitude;
    double speed = p.speed, course = p.course, gamma = 0.0, bank = 0.0;
    std::vector<ProcedureState> states;
    std::size_t current_segment = 0;
    const auto write = [&]() {
        if (steps % every != 0)
            return;
        ProcedureState s;
        s.t = t;
        s.position = frame.to_geodetic(Vec3(east, north, 0.0));
        s.altitude = z;
        // + 0.0: a stationary state writes 0, not -0.
        s.east = speed * std::cos(gamma) * std::sin(course) + 0.0;
        s.north = speed * std::cos(gamma) * std::cos(course) + 0.0;
        s.up = speed * std::sin(gamma) + 0.0;
        double heading = std::fmod(course * rad_to_deg, 360.0);
        s.heading = heading < 0.0 ? heading + 360.0 : heading;
        s.segment = current_segment;
        states.push_back(s);
    };
    // Move a toward b by at most rate * h.
    const auto approach = [h](double a, double b, double rate) {
        const double change = rate * h;
        return b > a ? std::min(b, a + change) : std::max(b, a - change);
    };
    // One internal step toward the targets.
    const auto advance = [&](double target_gamma, double target_bank, double target_speed, double acceleration) {
        // The path angle turns at the limited pull: d gamma / dt = g n / V.
        const double gamma_rate = speed > 1.0 ? standard_gravity * p.pull / speed : 2.0 * deg_to_rad;
        gamma = approach(gamma, target_gamma, gamma_rate);
        bank = approach(bank, target_bank, p.roll_rate);
        speed = approach(speed, target_speed, acceleration);
        // At rest there is no path to have an angle, nor a turn to bank for.
        if (speed == 0.0)
        {
            gamma = 0.0;
            bank = 0.0;
        }
        if (speed > 1.0)
            course += standard_gravity * std::tan(bank) / speed * h;
        east += speed * std::cos(gamma) * std::sin(course) * h;
        north += speed * std::cos(gamma) * std::cos(course) * h;
        z += speed * std::sin(gamma) * h;
        steps++;
        t = static_cast<double>(steps) * h;
        write();
    };
    // The course a roll-out from bank phi turns, at the roll rate p and speed
    // V: the integral of g tan(phi) / V as phi falls linearly to zero, which
    // is (g / (V p)) (-ln cos phi).
    const auto roll_out_turn = [&](double phi) {
        return speed > 1.0 ? standard_gravity / (speed * p.roll_rate) * -std::log(std::cos(std::fabs(phi))) : 0.0;
    };
    // A fix leg's path angle: toward the fix's altitude over the distance to go, held level until
    // descend_within of the fix where given.
    const auto fix_gamma = [&](const ProcedureSegment& s, double to_go) {
        if (std::isnan(s.fix_altitude) || (!std::isnan(s.descend_within) && to_go > s.descend_within))
            return 0.0;
        return std::clamp(std::atan2(s.fix_altitude - z, std::max(to_go, 1.0)), -0.5, 0.5);
    };
    // What a fix leg must have made by its fix: its altitude and its speed.
    double leg_start_speed = speed;
    const auto check_at_fix = [&](const ProcedureSegment& s, const std::string& w) {
        if (!std::isnan(s.fix_altitude) && std::fabs(z - s.fix_altitude) > 3.0)
            input_error(w, " reaches its fix at ", z, " m, not its alt of ", s.fix_altitude, " m: the descent or climb "
                    "is too steep to fly at limits.pull_g. Start it from farther out.");
        if (!std::isnan(s.target_speed) && std::fabs(speed - s.target_speed) > 1.0 * knot)
        {
            const double rate = std::isnan(s.acceleration) ? p.acceleration : s.acceleration;
            const std::string message = detail::format_message(w, " reaches its fix at ", speed / knot,
                    " kt, not its to_speed of ", s.target_speed / knot, " kt: the leg is too short to change speed at ", rate / knot,
                    " kt/s. Give it a higher rate, a to_speed it can reach, or start the change on an earlier leg.");
            error(message);
            const auto distance_to = [&](double v) {
                return std::fabs(v * v - leg_start_speed * leg_start_speed) / (2.0 * rate);
            };
            const double enough = s.target_speed + (speed > s.target_speed ? knot : -knot);
            throw SpeedMissed(message, 1.0 - distance_to(enough) / std::max(distance_to(speed), 1.0));
        }
    };
    write();
    std::size_t index = 0;
    // Where the previous segment's fix was, if it flew to one: a track_to leg starts there.
    bool last_fix = false;
    double last_fix_east = 0.0, last_fix_north = 0.0;
    for (const auto& s : p.segments)
    {
        index++;
        current_segment = index;
        last_fix = index > 1 && (p.segments[index - 2].kind == ProcedureSegment::Kind::direct_to
                                       || p.segments[index - 2].kind == ProcedureSegment::Kind::track_to
                                       || p.segments[index - 2].kind == ProcedureSegment::Kind::arc_to);
        const std::string w = "Procedure segment " + std::to_string(index);
        const std::size_t before = states.size();
        const double start_t = t;
        leg_start_speed = speed;
        // A safety net: no segment flies longer than this.
        const double limit = 4.0 * 3600.0;
        switch (s.kind)
        {
        case ProcedureSegment::Kind::level:
        {
            double travelled = 0.0;
            if (!std::isnan(s.distance) && speed < 0.1)
                input_error(w, " (level) at rest never covers its distance.");
            while (std::isnan(s.duration) ? travelled < s.distance : t < start_t + s.duration - 0.5 * h)
            {
                const double before_e = east, before_n = north;
                advance(0.0, 0.0, speed, p.acceleration);
                travelled += std::hypot(east - before_e, north - before_n);
                if (t - start_t > limit)
                    input_error(w, " (level) never covers its distance.");
            }
            break;
        }
        case ProcedureSegment::Kind::climb:
        {
            if (speed < 0.1)
                input_error(w, " climbs or descends from rest: give it a speed first.");
            const bool up = s.path_angle > 0.0;
            if (!std::isnan(s.until_altitude) && (up ? s.until_altitude <= z : s.until_altitude >= z))
                input_error(w, up ? " climbs" : " descends", " to an altitude of ", s.until_altitude, " m, and "
                        "starts at ", z, " m, already past it.");
            while (std::isnan(s.duration) ? (up ? z < s.until_altitude : z > s.until_altitude)
                                          : t < start_t + s.duration - 0.5 * h)
            {
                advance(s.path_angle, 0.0, speed, p.acceleration);
                if (t - start_t > limit)
                    input_error(w, " never reaches its altitude.");
            }
            break;
        }
        case ProcedureSegment::Kind::speed:
        {
            const double rate = std::isnan(s.acceleration) ? p.acceleration : s.acceleration;
            if (!(rate > 0.0))
                input_error(w, " (speed): rate must be positive.");
            while (speed != s.target_speed)
            {
                advance(s.path_angle, 0.0, s.target_speed, rate);
                if (t - start_t > limit)
                    input_error(w, " never reaches its speed.");
            }
            break;
        }
        case ProcedureSegment::Kind::turn:
        {
            if (speed < 5.0)
                input_error(w, " turns at ", speed / knot, " kt; a coordinated turn needs way on.");
            // Measured in the commanded direction.  The bank builds toward the
            // segment's while more course is to go than the roll-out from the
            // bank reached would turn, then rolls out; a short turn so never
            // reaches full bank, and every turn ends level-winged.
            const double sense = s.bank > 0.0 ? 1.0 : -1.0;
            const double start_course = course;
            bool rolling_out = false;
            while (true)
            {
                const double to_go = s.turn - sense * (course - start_course);
                if (!rolling_out && to_go <= roll_out_turn(bank))
                    rolling_out = true;
                if (rolling_out && bank == 0.0)
                    break;
                advance(s.path_angle, rolling_out ? 0.0 : s.bank, speed, p.acceleration);
                if (t - start_t > limit)
                    input_error(w, " never completes its turn.");
            }
            break;
        }
        case ProcedureSegment::Kind::direct_to:
        case ProcedureSegment::Kind::track_to:
        {
            if (speed < 5.0)
                input_error(w, " flies to a fix at ", speed / knot, " kt; it needs way on.");
            const bool direct = s.kind == ProcedureSegment::Kind::direct_to;
            const Vec3 to = frame.to_local(s.fix);
            // A track leg runs from the previous segment's fix, or from where this one starts.
            const double from_e = last_fix ? last_fix_east : east, from_n = last_fix ? last_fix_north : north;
            const double leg = std::hypot(to.x - from_e, to.y - from_n);
            if (!direct && leg < 1.0)
                input_error(w, " (track_to) has no leg: its fix is where the leg starts.");
            const double leg_e = direct ? 0.0 : (to.x - from_e) / leg, leg_n = direct ? 0.0 : (to.y - from_n) / leg;
            const double leg_course = std::atan2(leg_e, leg_n);
            // The turn radius at the segment's bank; a track leg is intercepted at 45 degrees two radii off it.
            const double radius = speed * speed / (standard_gravity * std::tan(s.bank));
            double turned = 0.0;
            while (true)
            {
                const double de = to.x - east, dn = to.y - north;
                // Distance to go: to the fix, or along the leg to the line through it square to the leg.
                const double to_go = direct ? std::hypot(de, dn) : de * leg_e + dn * leg_n;
                const double ahead = de * std::sin(course) + dn * std::cos(course);
                if (direct ? ahead <= 0.0 && to_go < 2.0 * speed * h + 1.0 : to_go <= 0.0)
                    break;
                double wanted = std::atan2(de, dn);
                if (!direct)
                {
                    const double cross = -de * leg_n + dn * leg_e; // right of the leg, positive
                    wanted = leg_course - std::atan2(cross, radius);
                }
                const double error = std::remainder(wanted - course, 2.0 * pi);
                // Bank for the turn rate that closes the error in fixed_time, at most the segment's bank.
                const double fixed_time = 4.0;
                const double rate = error / fixed_time;
                const double target_bank = std::clamp(std::atan(speed * rate / standard_gravity), -s.bank, s.bank);
                const double target_gamma = fix_gamma(s, to_go);
                const double before_course = course;
                const double leg_speed = std::isnan(s.target_speed) ? speed : s.target_speed;
                advance(target_gamma, target_bank, leg_speed, std::isnan(s.acceleration) ? p.acceleration : s.acceleration);
                turned += std::fabs(course - before_course);
                if (turned > 3.0 * pi)
                    input_error(w, " (", direct ? "direct_to" : "track_to", ") circles its fix: at ", s.bank * rad_to_deg,
                            " degrees of bank the fix is inside the turn. Bank more, or fly away from it first.");
                if (t - start_t > limit)
                    input_error(w, " never reaches its fix.");
            }
            const double miss = direct ? std::hypot(to.x - east, to.y - north)
                                       : std::fabs(-(to.x - east) * leg_n + (to.y - north) * leg_e);
            if (miss > 30.0)
                input_error(w, " (track_to) passes its fix ", miss, " m off the leg: the leg is too short to intercept "
                        "at ", s.bank * rad_to_deg, " degrees of bank. Turn onto it first, or bank more.");
            check_at_fix(s, w);
            last_fix_east = to.x;
            last_fix_north = to.y;
            break;
        }
        case ProcedureSegment::Kind::arc_to:
        {
            if (speed < 5.0)
                input_error(w, " flies to a fix at ", speed / knot, " kt; it needs way on.");
            const Vec3 to = frame.to_local(s.fix);
            const Vec3 c = frame.to_local(s.center);
            const double radius = std::hypot(to.x - c.x, to.y - c.y);
            if (radius < 50.0)
                input_error(w, " (arc_to): the fix is ", radius, " m from the center; an arc needs a radius of at least 50 m.");
            // An RF leg starts on its arc: at the previous fix, or where the segment starts.
            const double off = std::hypot(east - c.x, north - c.y) - radius;
            if (std::fabs(off) > std::max(30.0, 0.02 * radius))
                input_error(w, " (arc_to) starts ", off, " m off its arc (radius ", radius, " m): an RF leg starts on its "
                        "arc, at the previous fix.");
            const double sense = s.right ? 1.0 : -1.0;
            // Bearings from the center, compass sense; the arc sweeps clockwise (right) or counterclockwise.
            const double start_bearing = std::atan2(east - c.x, north - c.y);
            const double end_bearing = std::atan2(to.x - c.x, to.y - c.y);
            double sweep = sense * std::remainder(end_bearing - start_bearing, 2.0 * pi);
            if (sweep < 0.0)
                sweep += 2.0 * pi;
            // A fix the aircraft is on, or has just passed, is no arc: a step's overshoot would make it a full
            // circle.  Behind it by more (30 m, or a tenth of a small radius), that circle is asked for.
            const double behind = (2.0 * pi - sweep) * radius;
            if ((last_fix && std::hypot(to.x - last_fix_east, to.y - last_fix_north) < 1.0) || sweep * radius < 1.0
                    || behind < std::min(30.0, 0.1 * radius))
                input_error(w, " (arc_to) has no arc: its fix is where the arc starts, or just behind it. Give the "
                        "fix at the arc's end.");
            const double tangent = start_bearing + sense * 0.5 * pi;
            if (std::fabs(std::remainder(tangent - course, 2.0 * pi)) > 10.0 * deg_to_rad)
                input_error(w, " (arc_to) starts on a course ", std::remainder(course - tangent, 2.0 * pi) * rad_to_deg,
                        " degrees off its arc's tangent: an RF leg joins its arc tangent to the leg before it.");
            // Swept so far, signed: a step back is not a turn flown.
            double swept = 0.0;
            while (true)
            {
                const double bearing = std::atan2(east - c.x, north - c.y);
                // The bearing gives it to within whole turns: the one nearest the last step's.
                const double within_turn = sense * std::remainder(bearing - start_bearing, 2.0 * pi);
                swept = within_turn + 2.0 * pi * std::round((swept - within_turn) / (2.0 * pi));
                const double to_go = (sweep - swept) * radius;
                if (to_go <= 0.0)
                    break;
                // The tangent course, turned toward the arc by the radial error over a 4 s lookahead.
                const double rho = std::hypot(east - c.x, north - c.y);
                const double error_out = rho - radius; // outside the arc, positive
                const double wanted = bearing + sense * (0.5 * pi + std::atan2(error_out, std::max(4.0 * speed, 1.0)));
                const double error = std::remainder(wanted - course, 2.0 * pi);
                // The arc's own bank, and the bank that closes the course error in 4 s.
                const double nominal = sense * std::atan(speed * speed / (standard_gravity * rho));
                if (std::fabs(nominal) > s.bank)
                    input_error(w, " (arc_to) needs ", std::fabs(nominal) * rad_to_deg, " degrees of bank at ", speed / knot,
                            " kt on its ", radius, " m radius, more than its bank_deg of ", s.bank * rad_to_deg,
                            ". Widen the arc, slow down, or bank more.");
                const double target_bank = std::clamp(
                        std::atan(std::tan(nominal) + speed * (error / 4.0) / standard_gravity), -s.bank, s.bank);
                const double leg_speed = std::isnan(s.target_speed) ? speed : s.target_speed;
                advance(fix_gamma(s, to_go), target_bank, leg_speed,
                        std::isnan(s.acceleration) ? p.acceleration : s.acceleration);
                if (t - start_t > limit)
                    input_error(w, " never reaches its fix.");
            }
            const double miss = std::hypot(to.x - east, to.y - north);
            if (miss > 30.0)
                input_error(w, " (arc_to) ends ", miss, " m from its fix: the arc is not flyable at ", s.bank * rad_to_deg,
                        " degrees of bank.");
            check_at_fix(s, w);
            last_fix_east = to.x;
            last_fix_north = to.y;
            break;
        }
        case ProcedureSegment::Kind::hover:
        {
            if (speed > 0.0)
                input_error(w, " (hover) starts at ", speed / knot, " kt: slow to 0 first (a speed segment).");
            while (t < start_t + s.duration - 0.5 * h)
                advance(0.0, 0.0, 0.0, p.acceleration);
            break;
        }
        }
        for (std::size_t k = before; k < states.size(); k++)
            if (states[k].altitude < p.ground_altitude - 1e-9)
                input_error(w, " goes below the ground (ground_alt) at t = ", states[k].t, " s.");
    }
    // Fly on as the last segment left it to the next written step, so the end
    // is written.
    while (steps % every != 0)
        advance(gamma, bank, speed, p.acceleration);
    if (states.back().altitude < p.ground_altitude - 1e-9)
        input_error("The procedure ends below the ground (ground_alt).");
    return states;
}

void niceops::write_procedure_track(const std::string& path, const std::vector<ProcedureState>& states,
        LengthUnit unit)
{
    ensure_parent_directory(path);
    std::ofstream out(path);
    if (!out)
        input_error("Cannot write ", path, ".");
    out << procedure_track_text(states, unit);
    if (!out.flush())
        input_error("Could not finish writing ", path, ".");
}

std::string niceops::procedure_track_text(const std::vector<ProcedureState>& states, LengthUnit unit)
{
    std::ostringstream out;
    const bool feet_unit = unit.to_meters != 1.0;
    out << "time,lat,lon," << (feet_unit ? "alt_ft" : "alt_m") << ",vE,vN,vUp,heading\n";
    out << std::setprecision(12);
    for (const auto& s : states)
    {
        out << s.t << "," << s.position.latitude << "," << s.position.longitude << ","
            << s.altitude / unit.to_meters << "," << s.east / unit.to_meters << "," << s.north / unit.to_meters
            << "," << s.up / unit.to_meters << "," << s.heading << "\n";
    }
    return out.str();
}

std::vector<ProcedureState> niceops::read_procedure_track(const std::string& path)
{
    LabeledCsv csv;
    CsvReport report;
    try
    {
        csv = read_labeled_csv(path, &report);
    }
    catch (const std::exception& problem)
    {
        input_error("Track ", path, ": ", problem.what());
    }
    // Text above the first row of data is a header or its units, unless a column read holds a number there:
    // then it is a broken first row, which would leave the start out of the checks.
    std::ifstream in(path);
    std::string line;
    bool header = true;
    std::vector<double> numbers;
    for (std::size_t number = 1; std::getline(in, line); number++)
    {
        detail::strip_carriage_return(line);
        if (detail::blank(line))
            continue;
        if (std::exchange(header, false))
            continue;
        if (detail::parse_numeric_row(line, numbers))
            break;
        std::istringstream fields(line);
        std::string field;
        for (std::size_t k = 0; std::getline(fields, field, ','); k++)
            if (k < csv.header.size() && csv.column_matches(k, {"time", "lat", "lon", "alt_ft", "alt_m", "vE", "vN", "vUp"})
                    && detail::parse_numeric_row(field, numbers))
                input_error("Track ", path, ": line ", number, " is not a row of numbers.");
    }
    if (report.dropped > 0)
        input_error("Track ", path, ": line ", report.first_dropped_line, " is not a row of numbers",
                report.dropped > 1 ? " (and " + std::to_string(report.dropped - 1) + " more are not)" : std::string(),
                ". A text line is only allowed above the first row of data.");
    const auto need = [&](const char* name) {
        const auto k = csv.column({name});
        if (k == LabeledCsv::npos)
            input_error("Track ", path, " has no ", name, " column: give time, lat, lon, alt_ft or alt_m, vE, vN and vUp, "
                    "as niceops_procedure writes them.");
        return k;
    };
    const auto feet_column = csv.column({"alt_ft"}), meters_column = csv.column({"alt_m"});
    if ((feet_column == LabeledCsv::npos) == (meters_column == LabeledCsv::npos))
        input_error("Track ", path, " needs exactly one of alt_ft and alt_m: its velocities are in that unit per second.");
    const double scale = feet_column != LabeledCsv::npos ? ft2m : 1.0;
    const std::size_t t = need("time"), lat = need("lat"), lon = need("lon"), e = need("vE"), n = need("vN"), u = need("vUp");
    const std::size_t alt = feet_column != LabeledCsv::npos ? feet_column : meters_column;
    if (csv.rows.size() < 3)
        input_error("Track ", path, " has ", csv.rows.size(), " states; the checks need at least 3.");
    std::vector<ProcedureState> states;
    for (std::size_t i = 0; i < csv.rows.size(); i++)
    {
        const auto& r = csv.rows[i];
        if (r.size() > csv.header.size())
            input_error("Track ", path, ", state ", i + 1, ": ", r.size(), " values under a header of ", csv.header.size(),
                    " columns (a comma inside a number?).");
        // An empty last cell is dropped, so an unread last column may be missing, but then in every row: one wider
        // than the rest has a comma inside a number, with its last cell empty.
        if (r.size() != csv.rows.front().size() || r.size() <= std::max({t, lat, lon, alt, e, n, u}))
            input_error("Track ", path, ", state ", i + 1, ": ", r.size(), " values, ",
                    r.size() != csv.rows.front().size() ? "not the first state's " + std::to_string(csv.rows.front().size())
                                                        : "too few for the columns read",
                    " (a value missing, or a comma inside a number?).");
        for (const std::size_t k : {t, lat, lon, alt, e, n, u})
            if (!std::isfinite(r[k]))
                input_error("Track ", path, ", state ", i + 1, ": a value is not finite.");
        if (!states.empty() && !(r[t] > states.back().t))
            input_error("Track ", path, ", state ", i + 1, ": time ", r[t], " does not increase.");
        ProcedureState s;
        s.t = r[t];
        s.position = Geodetic {r[lat], r[lon], 0.0};
        s.altitude = r[alt] * scale;
        s.east = r[e] * scale;
        s.north = r[n] * scale;
        s.up = r[u] * scale;
        states.push_back(s);
    }
    return states;
}
