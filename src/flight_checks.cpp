#include "flight_checks.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <utility>

#include <nlohmann/json.hpp>

#include "atmosphere_profile.hpp"
#include "trajectory.hpp"
#include "util/constants.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// The power build-up's constants (THEORY section 12).
constexpr double induced_power_factor = 1.15;  // kappa
// The blades' section drag at their mean angle of attack a = 6 C_T / (sigma a0): a NACA 0012 polar
// d0 + d1 |a| + d2 a^2 (Prouty), to which a trimmed blade-element integral collapses below stall.
constexpr double polar_d0 = 0.0081, polar_d1 = -0.0216, polar_d2 = 0.400;
constexpr double lift_slope = 5.73;            // per radian
constexpr double transmission_efficiency = 0.96; // main and tail gearboxes and shafting
constexpr double accessory_share = 0.015;      // accessories, as a share of the rotors' hover power
constexpr double tail_clearance = 0.3;         // m: the tail arm, where the file gives none, is R + r + this

double number(const nlohmann::json& value, const std::string& where)
{
    double v = std::numeric_limits<double>::quiet_NaN();
    if (value.is_string())
    {
        try
        {
            std::size_t used = 0;
            const auto text = value.get<std::string>();
            v = std::stod(text, &used);
            if (used != text.size())
                v = std::numeric_limits<double>::quiet_NaN();
        }
        catch (const std::exception&)
        {
            v = std::numeric_limits<double>::quiet_NaN();
        }
    }
    else if (value.is_number())
        v = value.get<double>();
    if (!(std::isfinite(v) && v > 0.0))
        input_error(where, " must be a positive number; got ", value.dump(), ".");
    return v;
}

double optional_number(const nlohmann::json& config, const std::string& section, const std::string& key,
        const std::string& file)
{
    if (!config.contains(section) || !config[section].contains(key))
        return std::numeric_limits<double>::quiet_NaN();
    return number(config[section][key], "Vehicle file " + file + ", " + section + "." + key);
}

// The spans of time over which `flagged` holds, as "t = a-b s; c-d s".
std::string spans(const std::vector<FlightCheckSample>& samples, const std::vector<bool>& flagged)
{
    std::ostringstream text;
    bool open = false;
    int count = 0;
    char buffer[64];
    for (std::size_t i = 0; i < samples.size(); i++)
    {
        if (flagged[i] && !open)
        {
            std::snprintf(buffer, sizeof buffer, "%s%.1f", count == 0 ? "t = " : "; ", samples[i].t);
            text << buffer;
            open = true;
            count++;
        }
        if (open && (i + 1 == samples.size() || !flagged[i + 1]))
        {
            std::snprintf(buffer, sizeof buffer, "-%.1f s", samples[i].t);
            text << buffer;
            open = false;
        }
    }
    return text.str();
}

// The first state past the rotor-speed limit, and the state where the surplus that took it there began
// (the last governed state before it); {n, n} when none is past it.
std::pair<std::size_t, std::size_t> overspeed(const std::vector<FlightCheckSample>& samples, double limit)
{
    const std::size_t n = samples.size();
    for (std::size_t i = 0; i < n; i++)
        if (samples[i].rotor_speed > limit)
        {
            std::size_t start = i;
            while (start > 0 && samples[start - 1].rotor_speed > 1.0)
                start--;
            return {i, start};
        }
    return {n, n};
}

} // namespace

namespace niceops {

RotorcraftPerformance read_performance(const std::string& vehicle_file)
{
    const auto vehicle = configure_vehicle(vehicle_file);
    RotorcraftPerformance p;
    p.radius = vehicle.radius;
    p.tip_speed = vehicle.tip_speed;
    p.mass = vehicle.weight / standard_gravity;
    p.density = vehicle.rho;
    std::ifstream in(vehicle_file);
    const auto config = nlohmann::json::parse(in);
    p.solidity = optional_number(config, "Main Rotor", "solidity", vehicle_file);
    p.rotor_inertia = optional_number(config, "Main Rotor", "inertia", vehicle_file);
    p.max_rotor_speed = optional_number(config, "Main Rotor", "maximum rotor speed", vehicle_file) / 100.0;
    if (std::isfinite(p.max_rotor_speed) && p.max_rotor_speed <= 1.0)
        input_error("Vehicle file ", vehicle_file, ", Main Rotor.maximum rotor speed is the power-off (autorotation) limit in percent "
                "of 100 % rotor speed, above 100; got ", p.max_rotor_speed * 100.0, ".");
    p.drag_area = optional_number(config, "Vehicle", "drag", vehicle_file);
    p.takeoff_power = optional_number(config, "Vehicle", "takeoff power", vehicle_file) * 1000.0;
    p.tail_radius = optional_number(config, "Tail Rotor", "radius", vehicle_file);
    p.tail_tip_speed = optional_number(config, "Tail Rotor", "tip speed", vehicle_file);
    p.tail_solidity = optional_number(config, "Tail Rotor", "solidity", vehicle_file);
    p.tail_arm = optional_number(config, "Tail Rotor", "arm", vehicle_file);
    if (config.contains("Tail Rotor") && config["Tail Rotor"].contains("ducted"))
    {
        const auto& d = config["Tail Rotor"]["ducted"];
        if (d.is_boolean())
            p.tail_ducted = d.get<bool>();
        else if (d.is_string() && (d.get<std::string>() == "true" || d.get<std::string>() == "false"))
            p.tail_ducted = d.get<std::string>() == "true";
        else
            input_error("Vehicle file ", vehicle_file, ", Tail Rotor.ducted must be true or false; got ", d.dump(), ".");
    }
    return p;
}

std::vector<std::string> missing_overspeed_keys(const RotorcraftPerformance& v)
{
    std::vector<std::string> missing;
    const std::pair<double, const char*> keys[] = {{v.solidity, "Main Rotor.solidity"}, {v.drag_area, "Vehicle.drag"},
            {v.rotor_inertia, "Main Rotor.inertia"}, {v.max_rotor_speed, "Main Rotor.maximum rotor speed"}};
    for (const auto& [value, key] : keys)
        if (!std::isfinite(value))
            missing.emplace_back(key);
    return missing;
}

double induced_velocity_ratio(double X, double Z)
{
    // The positive roots of g(x) = x^2 (X^2 + (Z + x)^2) - 1: one when Z >= 0, one or three when
    // Z < 0 (Descartes), all below |Z| + 2 (x (x + Z) <= 1 past x = -Z).  Bracketed on a scan and
    // bisected; the normal working state is the largest, the windmill-brake state the smallest.
    const auto g = [&](double x) { return x * x * (X * X + (Z + x) * (Z + x)) - 1.0; };
    const double top = std::abs(Z) + 2.0;
    constexpr int cells = 400;
    double smallest = std::numeric_limits<double>::quiet_NaN(), largest = smallest;
    double x0 = 0.0, g0 = g(0.0);
    for (int k = 1; k <= cells; k++)
    {
        const double x1 = top * k / cells, g1 = g(x1);
        if ((g0 < 0.0) != (g1 < 0.0))
        {
            double a = x0, b = x1, ga = g0;
            for (int it = 0; it < 80; it++)
            {
                const double m = 0.5 * (a + b), gm = g(m);
                if ((gm < 0.0) == (ga < 0.0))
                    a = m, ga = gm;
                else
                    b = m;
            }
            const double root = 0.5 * (a + b);
            if (!std::isfinite(smallest))
                smallest = root;
            largest = root;
        }
        x0 = x1;
        g0 = g1;
    }
    double glauert = Z <= -2.0 ? smallest : largest;
    if (!std::isfinite(glauert))
        glauert = 1.0;
    if (X < 1.0 && Z > -2.0 && Z < 0.0)
    {
        const double empirical = (1.15 - 1.125 * Z - 1.372 * Z * Z - 1.718 * Z * Z * Z - 0.655 * Z * Z * Z * Z) / 1.15;
        return (1.0 - X) * empirical + X * glauert;
    }
    return glauert;
}

double vortex_ring_metric(double X, double Z)
{
    return std::hypot(X / 0.95, (Z + 0.975) / 0.525);
}

FlightCheckResult check_flight(const std::vector<ProcedureState>& states, const RotorcraftPerformance& v,
        const CheckWind& wind)
{
    FlightCheckResult result;
    result.wind = wind;
    const double A = pi * v.radius * v.radius;
    const double W = v.mass * standard_gravity;
    const double rho = v.density;
    const double omega = v.tip_speed / v.radius;
    const double f = std::isfinite(v.drag_area) ? v.drag_area : 0.0;
    result.power_known = std::isfinite(v.solidity) && std::isfinite(v.drag_area);
    const bool tail_known = std::isfinite(v.tail_radius) && std::isfinite(v.tail_tip_speed) && std::isfinite(v.tail_solidity);
    const double arm = std::isfinite(v.tail_arm) ? v.tail_arm
                                                 : v.radius + (std::isfinite(v.tail_radius) ? v.tail_radius : 0.0) + tail_clearance;
    result.rotor_speed_known = result.power_known && std::isfinite(v.rotor_inertia) && std::isfinite(v.max_rotor_speed);
    result.max_rotor_speed = v.max_rotor_speed;
    result.takeoff_power = v.takeoff_power;
    if (!std::isfinite(v.solidity))
        result.missing_power_keys = std::isfinite(v.drag_area) ? "Main Rotor.solidity" : "Main Rotor.solidity or Vehicle.drag";
    else if (!std::isfinite(v.drag_area))
        result.missing_power_keys = "Vehicle.drag";
    result.tail_known = tail_known;
    result.tail_arm_estimated = !std::isfinite(v.tail_arm);

    const auto profile = [&](double solidity, double area, double tip, double mu, double thrust) {
        const double alpha = std::abs(6.0 * thrust / (rho * area * tip * tip * solidity) / lift_slope);
        const double cd = polar_d0 + polar_d1 * alpha + polar_d2 * alpha * alpha;
        return solidity * cd / 8.0 * rho * area * tip * tip * tip * (1.0 + 4.65 * mu * mu);
    };
    const auto tail = [&](double main_power, double edgewise) {
        if (!tail_known)
            return 0.0;
        const double area = pi * v.tail_radius * v.tail_radius;
        const double thrust = std::abs(main_power) / (omega * arm);
        double induced = 0.0;
        if (thrust > 0.0)
        {
            const double vh = std::sqrt(thrust / (2.0 * rho * area));
            induced = induced_power_factor * thrust * induced_velocity_ratio(edgewise / vh, 0.0) * vh;
            if (v.tail_ducted)
                induced /= std::sqrt(2.0);
        }
        return induced + profile(v.tail_solidity, area, v.tail_tip_speed, edgewise / v.tail_tip_speed, thrust);
    };
    // Hover out of ground effect, calm, at the vehicle's mass: the reference for the ratios and the
    // accessories' share.
    double accessories = 0.0;
    if (result.power_known)
    {
        const double vh = std::sqrt(W / (2.0 * rho * A));
        const double rotor = induced_power_factor * W * vh + profile(v.solidity, A, v.tip_speed, 0.0, W);
        const double rotors = rotor + tail(rotor, 0.0);
        accessories = accessory_share * rotors;
        result.hover_power = rotors / transmission_efficiency + accessories;
    }

    const std::size_t n = states.size();
    double surplus = 0.0; // J above the governed rotor's kinetic energy
    for (std::size_t i = 0; i < n; i++)
    {
        const auto& s = states[i];
        // Inertial acceleration, by central differences of the flown velocities (rate-limited, so smooth).
        const std::size_t lo = i == 0 ? 0 : i - 1, hi = i + 1 == n ? i : i + 1;
        const double span = states[hi].t - states[lo].t;
        const double ae = span > 0 ? (states[hi].east - states[lo].east) / span : 0.0;
        const double an = span > 0 ? (states[hi].north - states[lo].north) / span : 0.0;
        const double au = span > 0 ? (states[hi].up - states[lo].up) / span : 0.0;
        const double ve = s.east - wind.east, vn = s.north - wind.north, vu = s.up;
        const double V = std::sqrt(ve * ve + vn * vn + vu * vu);
        // Thrust from the force balance m a = T + m g + D, D = -1/2 rho f V v; the disc normal to it.
        const double drag = 0.5 * rho * f * V;
        const double te = v.mass * ae + drag * ve, tn = v.mass * an + drag * vn, tu = v.mass * (au + standard_gravity) + drag * vu;
        const double T = std::sqrt(te * te + tn * tn + tu * tu);
        const double ne = te / T, nn = tn / T, nu = tu / T;
        const double Zd = ve * ne + vn * nn + vu * nu;
        const double Xd = std::sqrt(std::max(0.0, V * V - Zd * Zd));
        const double vh = std::sqrt(T / (2.0 * rho * A));

        FlightCheckSample sample;
        sample.t = s.t;
        sample.airspeed = V;
        sample.sink_rate = -vu;
        sample.load_factor = T / W;
        sample.vortex_ring_metric = vortex_ring_metric(Xd / vh, Zd / vh);
        if (result.power_known)
        {
            const double induced = induced_power_factor * T * induced_velocity_ratio(Xd / vh, Zd / vh) * vh;
            const double main = induced + profile(v.solidity, A, v.tip_speed, Xd / v.tip_speed, T) + 0.5 * rho * f * V * V * V
                    + W * vu + v.mass * (ae * ve + an * vn + au * vu);
            const double tail_power = tail(main, std::hypot(ve, vn));
            const double rotors = main + tail_power;
            sample.main_rotor_power = main;
            sample.tail_rotor_power = tail_power;
            sample.engine_power = rotors + (1.0 / transmission_efficiency - 1.0) * std::abs(rotors) + accessories;
            if (result.rotor_speed_known)
            {
                // Power the engine cannot absorb goes into the rotor; once power is needed again the
                // rotor's surplus pays for it first.
                const double dt = i == 0 ? 0.0 : s.t - states[i - 1].t;
                surplus = std::max(0.0, surplus - sample.engine_power * dt);
                sample.rotor_speed = std::sqrt(1.0 + 2.0 * surplus / (v.rotor_inertia * omega * omega));
            }
        }
        result.samples.push_back(sample);
    }
    return result;
}

std::string describe(const FlightCheckResult& r, const FlightCheckOptions& options)
{
    std::ostringstream out;
    char line[512];
    const auto& s = r.samples;
    out << "Flight check in " << r.wind.label << ":\n";
    if (s.empty())
        return out.str();
    std::size_t closest = 0;
    std::vector<bool> inside(s.size()), near(s.size());
    for (std::size_t i = 0; i < s.size(); i++)
    {
        if (s[i].vortex_ring_metric < s[closest].vortex_ring_metric)
            closest = i;
        inside[i] = s[i].vortex_ring_metric <= 1.0;
        near[i] = s[i].vortex_ring_metric <= options.vortex_ring_margin;
    }
    std::snprintf(line, sizeof line, "  vortex ring state: closest %.2f of the boundary at t = %.1f s (%.0f kt, sinking %.0f ft/min)",
            s[closest].vortex_ring_metric, s[closest].t, s[closest].airspeed / knot, s[closest].sink_rate / ft2m * 60.0 + 0.0);
    out << line;
    const auto inside_spans = spans(s, inside);
    const auto near_spans = spans(s, near);
    if (!inside_spans.empty())
        out << "; inside: " << inside_spans;
    else if (!near_spans.empty())
        out << "; within " << options.vortex_ring_margin << ": " << near_spans;
    out << "\n";
    if (!r.power_known)
    {
        out << "  engine power: not estimated (the vehicle file gives no " << r.missing_power_keys << ")\n";
        return out.str();
    }
    std::size_t lowest = 0, highest = 0;
    std::vector<bool> negative(s.size());
    for (std::size_t i = 0; i < s.size(); i++)
    {
        if (s[i].engine_power < s[lowest].engine_power)
            lowest = i;
        if (s[i].engine_power > s[highest].engine_power)
            highest = i;
        negative[i] = s[i].engine_power <= 0.0;
    }
    std::snprintf(line, sizeof line, "  engine power: lowest %.2f of hover power at t = %.1f s, highest %.2f at t = %.1f s",
            s[lowest].engine_power / r.hover_power, s[lowest].t, s[highest].engine_power / r.hover_power, s[highest].t);
    out << line;
    const auto negative_spans = spans(s, negative);
    out << "; at or below zero: " << (negative_spans.empty() ? "none" : negative_spans);
    if (std::isfinite(r.takeoff_power))
    {
        std::snprintf(line, sizeof line, "; highest %.2f of takeoff power", s[highest].engine_power / r.takeoff_power);
        out << line;
    }
    if (!r.tail_known)
        out << " (no tail rotor: the vehicle file gives no Tail Rotor.solidity)";
    else if (r.tail_arm_estimated)
        out << " (tail arm taken as R + r + 0.3 m)";
    out << "\n";
    if (r.rotor_speed_known && !negative_spans.empty())
    {
        const auto [over, start] = overspeed(s, r.max_rotor_speed);
        std::size_t fastest = 0;
        for (std::size_t i = 0; i < s.size(); i++)
            if (s[i].rotor_speed > s[fastest].rotor_speed)
                fastest = i;
        if (over < s.size())
            std::snprintf(line, sizeof line,
                    "  rotor speed, with the surplus power going into the rotor: WARNING, reaches the %.0f %% power-off "
                    "limit at t = %.1f s, %.1f s after the surplus began, up to %.1f %% at t = %.1f s (not refused: the "
                    "power estimate reads low in descents)\n",
                    100.0 * r.max_rotor_speed, s[over].t, s[over].t - s[start].t, 100.0 * s[fastest].rotor_speed,
                    s[fastest].t);
        else
        {
            std::snprintf(line, sizeof line,
                    "  rotor speed, with the surplus power going into the rotor: up to %.1f %% at t = %.1f s (power-off "
                    "limit %.0f %%)\n",
                    100.0 * s[fastest].rotor_speed, s[fastest].t, 100.0 * r.max_rotor_speed);
        }
        out << line;
    }
    else if (!negative_spans.empty())
        out << "  rotor speed: not estimated (the vehicle file gives no Main Rotor.inertia or Main Rotor.maximum rotor "
               "speed), so a stretch of negative power is not checked for overspeed\n";
    return out.str();
}

std::vector<CheckWind> check_winds(const std::vector<ProcedureState>& states, const std::vector<std::string>& winds,
        const std::string& tailwind)
{
    std::vector<CheckWind> result {CheckWind {"calm air", 0.0, 0.0}};
    char label[128];
    for (const auto& text : winds)
    {
        const auto w = parse_surface_wind(text, meters);
        const double toward = (w.direction + 180.0) * deg_to_rad;
        std::snprintf(label, sizeof label, "a %.0f kt wind from %.0f deg", w.speed / knot, w.direction);
        result.push_back({label, w.speed * std::sin(toward), w.speed * std::cos(toward)});
    }
    const auto w = parse_surface_wind(tailwind + ",0", meters);
    if (w.speed > 0.0)
    {
        double course = std::numeric_limits<double>::quiet_NaN();
        for (auto s = states.rbegin(); s != states.rend(); ++s)
            if (std::hypot(s->east, s->north) > 1.0)
            {
                course = std::atan2(s->east, s->north);
                break;
            }
        if (!std::isfinite(course))
            input_error("--check_tailwind: the procedure never moves, so it has no final course.");
        std::snprintf(label, sizeof label, "a %.0f kt tailwind on the final course (%.0f deg)", w.speed / knot,
                std::fmod(course / deg_to_rad + 360.0, 360.0));
        result.push_back({label, w.speed * std::sin(course), w.speed * std::cos(course)});
    }
    return result;
}

FlightMargins margins(const FlightCheckResult& r)
{
    FlightMargins m;
    double fastest = 1.0;
    for (const auto& s : r.samples)
    {
        m.vortex_ring = std::min(m.vortex_ring, s.vortex_ring_metric - 1.0);
        fastest = std::max(fastest, s.rotor_speed);
    }
    if (r.rotor_speed_known)
    {
        const double room = r.max_rotor_speed * r.max_rotor_speed - 1.0;
        const double share = 1.0 - (fastest * fastest - 1.0) / room;
        // describe() warns where a sample's rotor speed exceeds the limit; the sign is taken from that
        // comparison, so the margin and the warning agree at the boundary whatever the rounding.
        const double tiny = std::numeric_limits<double>::denorm_min();
        m.rotor_energy = fastest > r.max_rotor_speed ? std::min(share, -tiny) : std::max(share, 0.0);
    }
    return m;
}

std::vector<std::string> refusals(const FlightCheckResult& r)
{
    std::vector<std::string> reasons;
    const auto& s = r.samples;
    std::vector<bool> inside(s.size());
    for (std::size_t i = 0; i < s.size(); i++)
        inside[i] = s[i].vortex_ring_metric <= 1.0;
    const auto inside_spans = spans(s, inside);
    if (!inside_spans.empty())
        reasons.push_back("in " + r.wind.label + " it enters the vortex ring state (" + inside_spans + ")");
    // An overspeed warns but does not refuse: the power estimate reads low in descents at 60-95 kt, and refused
    // about 5 % of the 2017 test flights, which were flown (FIDELITY, "Operational checks").
    return reasons;
}

} // namespace niceops
