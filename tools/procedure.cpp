// Fly a procedure into a track niceops reads (src/procedure.hpp).
//
//   niceops_procedure approach.json -o tracks/approach.csv
//   niceops -t tracks/approach.csv -d databases/B407_fixed_load_factor.nod ...
//
// The procedure is JSON: a start (lat, lon, alt, speed, course) and a list of
// segments, every length and speed naming its unit in its key.  The manual's
// Companion tools section has the format.  The track is WGS84 with velocity and
// heading columns, lengths in --units, its alt on the start's datum.
//
// --check DATABASE --vehicle VEHICLE reads the track back as niceops reads it
// and maps every state to the database's conditions as niceops maps them
// (state_condition, Database::blend_at), reporting the states the database
// clamps on each axis or holds at a load-factor limit, and when: a procedure
// can be tuned to its database before any acoustics are run.
//
// --flight_check --vehicle VEHICLE checks the flown states in calm air and in
// each --check_wind and --check_tailwind (src/flight_checks.hpp): how close they
// come to the vortex ring state, the engine power they need, and whether negative
// power would overspeed the rotor.  A procedure that enters the vortex ring state
// is refused and no track is written; an overspeed is warned of.

#include <CLI/CLI.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <cstdio>
#include <exception>
#include <string>
#include <utility>
#include <vector>

#include "atmosphere_profile.hpp"
#include "condition_selection.hpp"
#include "flight_checks.hpp"
#include "procedure.hpp"
#include "sphere_database.hpp"
#include "state_condition.hpp"
#include "trajectory.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// The spans of time, [first, last] state times, over which `flagged` holds.
std::vector<std::pair<double, double>> spans(const std::vector<State>& states, const std::vector<unsigned>& flags,
        unsigned flag)
{
    std::vector<std::pair<double, double>> result;
    for (std::size_t i = 0; i < states.size(); i++)
    {
        if (!(flags[i] & flag))
            continue;
        if (i > 0 && (flags[i - 1] & flag))
            result.back().second = states[i].t;
        else
            result.emplace_back(states[i].t, states[i].t);
    }
    return result;
}

// Reads `track` back as niceops would (WGS84, at -s's default, which never
// coarsens the track's own step) and
// reports, per axis, the states `database` clamps.
void check_envelope(const std::string& track, LengthUnit unit, const std::string& database_file,
        const std::string& vehicle_file, double max_load_factor, bool qsam, bool accept_vehicle_mismatch)
{
    GeodeticInput geodetic;
    geodetic.resample_dt = 0.5;
    const Database database(database_file);
    if (database.multirotor())
        input_error("niceops_procedure --check maps states to advance ratio, flight path angle and C_T, and ",
                database_file, " is in multirotor axes (x, z, M_h). Refused.");
    // The vehicle niceops would take (choose_vehicle): the file given, else the
    // database's root vehicle, so the two map a state the same way.
    const auto chosen = choose_vehicle(database, database_file, vehicle_file, !vehicle_file.empty());
    Trajectory trajectory(track, chosen.vehicle, geodetic, unit);
    check_vehicle(trajectory.vehicle, database, chosen.source, accept_vehicle_mismatch);
    BlendOptions blend;
    blend.tip_speed = trajectory.vehicle.tip_speed;
    const auto& states = trajectory.states;
    // The flags reported, in order; the --min_load_factor floor is not one.
    const std::pair<unsigned, const char*> reported[] = {
            {advance_ratio_clamped, "advance ratio clamped to the database's range"},
            {flight_path_angle_clamped, "flight path angle clamped to the database's range"},
            {thrust_coefficient_clamped, "thrust coefficient clamped to the database's range"},
            {load_held_at_max, "load factor held at --max_load_factor"}};
    const unsigned any_reported = advance_ratio_clamped | flight_path_angle_clamped | thrust_coefficient_clamped
            | load_held_at_max;
    std::vector<unsigned> flags(states.size());
    std::size_t any = 0;
    for (std::size_t i = 0; i < states.size(); i++)
    {
        const auto condition = state_condition(states[i], database, qsam, max_load_factor, blend);
        const auto at = database.blend_at(condition.advance_ratio, condition.flight_path_angle,
                condition.thrust_coefficient, blend);
        flags[i] = condition_flags(condition, at);
        any += (flags[i] & any_reported) != 0;
    }
    std::printf("Envelope of %s: %zu of %zu states (every %.2f s) clamped or held.\n", database_file.c_str(), any,
            states.size(), states.size() > 1 ? states[1].t - states[0].t : 0.0);
    for (const auto& [flag, name] : reported)
    {
        if (flag == load_held_at_max && !database.fixed_load_factor())
            continue;
        const auto found = spans(states, flags, flag);
        std::size_t count = 0;
        for (const unsigned f : flags)
            count += (f & flag) != 0;
        std::printf("  %s: %zu states", name, count);
        for (std::size_t k = 0; k < found.size(); k++)
            std::printf("%s t = %.1f-%.1f s", k == 0 ? "," : ";", found[k].first, found[k].second);
        std::printf("\n");
    }

}

// The winds the flight check is made in: calm air, each --check_wind, and a
// tailwind on the final course (the course of the last moving state).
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

// --wind: the procedure is flown over the ground, so a uniform wind changes the airspeed and heading
// each segment needs, not the track.  Reports each segment's ground speed, airspeed, tailwind (along
// the ground track, negative a headwind), crosswind and crab, and warns of a descent flown with a
// tailwind, which steepens the descent through the air at the same sink rate.
void report_wind(const std::vector<ProcedureState>& states, const SurfaceWind& wind)
{
    const double toward = (wind.direction + 180.0) * deg_to_rad;
    const double we = wind.speed * std::sin(toward), wn = wind.speed * std::cos(toward);
    std::printf("In a %.0f kt wind from %03.0f deg (uniform; the track is flown over the ground as written):\n",
            wind.speed / knot, wind.direction);
    std::size_t k = 0;
    while (k < states.size())
    {
        // The start state is the first segment's.
        const auto segment_of = [](const ProcedureState& s) { return std::max<std::size_t>(s.segment, 1); };
        const std::size_t segment = segment_of(states[k]);
        double gs_lo = 1e30, gs_hi = -1e30, as_lo = 1e30, as_hi = -1e30;
        double tail_lo = 1e30, tail_hi = -1e30, cross_max = 0.0, crab_max = 0.0;
        double steepest_ground = 0.0, steepest_air = 0.0, tail_at_steepest = 0.0, air_at_steepest = 0.0;
        const double t0 = states[k].t;
        double t1 = t0;
        for (; k < states.size() && segment_of(states[k]) == segment; k++)
        {
            const auto& s = states[k];
            t1 = s.t;
            const double gs = std::hypot(s.east, s.north);
            const double ae = s.east - we, an = s.north - wn;
            const double as = std::hypot(ae, an);
            gs_lo = std::min(gs_lo, gs);
            gs_hi = std::max(gs_hi, gs);
            as_lo = std::min(as_lo, as);
            as_hi = std::max(as_hi, as);
            if (gs > 1.0)
            {
                // Along and across the ground track, the crosswind positive from the left.
                const double tail = (we * s.east + wn * s.north) / gs;
                const double cross = (we * s.north - wn * s.east) / gs;
                tail_lo = std::min(tail_lo, tail);
                tail_hi = std::max(tail_hi, tail);
                cross_max = std::max(cross_max, std::fabs(cross));
                // Crab means something only while flying: slow over the ground, the nose goes into the wind.
                if (gs > 10.0 * knot && as > 10.0 * knot)
                    crab_max = std::max(crab_max,
                            std::fabs(std::remainder(std::atan2(ae, an) - std::atan2(s.east, s.north), 2.0 * pi)));
                const double ground_angle = std::atan2(-s.up, gs), air_angle = std::atan2(-s.up, as);
                if (s.up < 0.0 && ground_angle > steepest_ground)
                {
                    steepest_ground = ground_angle;
                    steepest_air = air_angle;
                    tail_at_steepest = tail;
                    air_at_steepest = as;
                }
            }
        }
        std::printf("  segment %zu, t = %.1f-%.1f s: ground speed %.0f-%.0f kt, airspeed %.0f-%.0f kt", segment, t0, t1, gs_lo / knot, gs_hi / knot,
                as_lo / knot, as_hi / knot);
        if (tail_hi >= tail_lo)
        {
            const auto component = [](double v) {
                char text[48];
                std::snprintf(text, sizeof text, "%.0f kt %s", std::fabs(v) / knot, v >= 0.0 ? "tail" : "head");
                return std::string(text);
            };
            const bool one = std::fabs(tail_hi - tail_lo) < 0.5 * knot;
            std::printf(", %s%s%s, crosswind up to %.0f kt, crab up to %.0f deg", component(tail_lo).c_str(),
                    one ? "" : " to ", one ? "" : component(tail_hi).c_str(), cross_max / knot, crab_max * rad_to_deg);
        }
        std::printf("\n");
        // A descent with a tailwind: the same sink at a lower airspeed is a steeper descent through the air,
        // nearer the vortex ring state.  Pilots fly approaches into the wind where they can.
        if (steepest_ground > 3.0 * deg_to_rad && tail_at_steepest > 5.0 * knot)
            std::printf("    WARNING, descends at %.1f deg over the ground with a %.0f kt tailwind: %.1f deg through the "
                        "air at %.0f kt airspeed. An into-wind or shallower descent is usual; --flight_check measures "
                        "the vortex ring margin in this wind.\n",
                    steepest_ground * rad_to_deg, tail_at_steepest / knot, steepest_air * rad_to_deg,
                    air_at_steepest / knot);
    }
}

} // namespace

int main(int argc, char* argv[])
{
    CLI::App app {"Fly a procedure into a WGS84 track for niceops."};
    std::string input, output;
    std::string unit_name = "ft";
    std::string track_input;
    auto* procedure_option = app.add_option("procedure", input, "Procedure file (JSON).");
    auto* output_option = app.add_option("-o,--output", output, "Track to write (CSV).");
    auto* track_option = app.add_option("--track", track_input,
            "Instead of a procedure, check this track (as niceops_procedure writes them: time, lat, lon, alt_ft or "
            "alt_m, vE, vN, vUp) with --flight_check. Nothing is written.");
    track_option->excludes(procedure_option)->excludes(output_option);
    app.add_option("--units", unit_name, "Length unit of the track: ft (default) or m.")
            ->check(CLI::IsMember({"ft", "m"}));
    std::string check_database, vehicle;
    double max_load_factor = 2.0;
    bool qsam = true;
    bool accept_vehicle_mismatch = false;
    app.add_option("--check", check_database,
            "Report the states this database (.nod) would clamp on each axis, or hold at "
            "--max_load_factor, as niceops maps them. Needs --vehicle unless the database records its own.");
    app.add_option("--vehicle", vehicle,
            "Vehicle file (JSON) for --check; without it, the vehicle the database records at its root.");
    app.add_option("--max_load_factor", max_load_factor,
            "For --check: niceops's --max_load_factor, in g (default 2).")
            ->check(CLI::PositiveNumber);
    app.add_flag("--qsam,!--no-qsam", qsam, "For --check: niceops's --qsam (default on).");
    app.add_flag("--accept_vehicle_mismatch", accept_vehicle_mismatch,
            "For --check: map the states through a vehicle file that disagrees with the database, "
            "as niceops's --accept_vehicle_mismatch.");
    bool flight_check = false;
    std::vector<std::string> check_wind;
    std::string check_tailwind = "10kt";
    FlightCheckOptions flight_options;
    app.add_flag("--flight_check", flight_check,
            "Check the flown states for the vortex ring state, engine power and rotor overspeed, in calm air "
            "and in each --check_wind and --check_tailwind; a procedure that enters the vortex ring state is "
            "refused, and an overspeed is warned of. Needs --vehicle.");
    app.add_option("--check_wind", check_wind,
            "For --flight_check: a uniform wind, SPEED,DIRECTION (12kt or 6.2mps, and the bearing it blows "
            "from). May be repeated.");
    auto* tailwind_option = app.add_option("--check_tailwind", check_tailwind,
            "For --flight_check: a tailwind on the final course, SPEED (default 10kt; 0kt checks calm air "
            "and the --check_wind winds only).");
    std::string wind_text;
    app.add_option("--wind", wind_text,
            "SPEED,DIRECTION: a uniform wind (e.g. 15kt,270, the bearing it blows from). Reports each segment's "
            "airspeed, tailwind or headwind and crosswind, warns of a descent with a tailwind, and adds the wind "
            "to --flight_check's. The track is flown over the ground as written either way.");
    app.add_option("--vortex_ring_margin", flight_options.vortex_ring_margin,
            "For --flight_check: report states within this multiple of Johnson's vortex-ring boundary "
            "(default 1.3; 1 is the boundary).")
            ->check(CLI::Range(1.0, 10.0));
    CLI11_PARSE(app, argc, argv);
    // The database and track readers narrate at info; the tool's own report
    // is on stdout.
    Logger::instance().set_level(LogLevel::warn);
    try
    {
        if (track_input.empty() && (input.empty() || output.empty()))
            input_error("Give a procedure and -o OUTPUT, or --track TRACK with --flight_check.");
        if (!track_input.empty() && (!flight_check || !check_database.empty()))
            input_error("--track is checked with --flight_check only (not --check, which reads a written track).");
        if (!track_input.empty() && !wind_text.empty())
            input_error("--wind reports a procedure's segments; check a track in a wind with --check_wind.");
        const auto states = track_input.empty() ? fly(read_procedure(input)) : read_procedure_track(track_input);
        if (!wind_text.empty())
        {
            report_wind(states, parse_surface_wind(wind_text, meters));
            check_wind.push_back(wind_text);
        }
        const LengthUnit unit = unit_name == "m" ? meters : feet;
        if (!flight_check && (check_wind.size() > (wind_text.empty() ? 0U : 1U) || tailwind_option->count() > 0))
            input_error("--check_wind and --check_tailwind shape --flight_check, which is not given.");
        if (flight_check)
        {
            if (vehicle.empty())
                input_error("--flight_check needs --vehicle: the checks need the rotor, the mass and the air density.");
            const auto performance = read_performance(vehicle);
            std::vector<std::string> reasons;
            for (const auto& wind : check_winds(states, check_wind, check_tailwind))
            {
                const auto result = check_flight(states, performance, wind);
                std::printf("%s", describe(result, flight_options).c_str());
                for (auto& r : refusals(result))
                    reasons.push_back(std::move(r));
            }
            if (!reasons.empty())
            {
                std::string joined;
                for (std::size_t k = 0; k < reasons.size(); k++)
                    joined += (k ? "; " : "") + reasons[k];
                input_error(track_input.empty() ? "The procedure is refused: " : "The track fails the flight check: ",
                        joined, track_input.empty() ? ". No track was written." : ".");
            }
        }
        if (!track_input.empty())
            return 0;
        write_procedure_track(output, states, unit);
        std::printf("Wrote %s: %zu states over %.1f s.\n", output.c_str(), states.size(),
                states.empty() ? 0.0 : states.back().t);
        if (!check_database.empty())
            check_envelope(output, unit, check_database, vehicle, max_load_factor, qsam, accept_vehicle_mismatch);
    }
    catch (const std::exception& problem)
    {
        report_again(problem, "Stopping: ");
        return 2;
    }
    return 0;
}
