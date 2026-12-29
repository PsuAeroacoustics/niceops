#pragma once

// Operational checks of a flown procedure (niceops_procedure --flight_check): how close each state
// comes to the vortex ring state, the engine power it requires, and whether a stretch of negative
// power would overspeed the rotor.  A procedure is flown over the ground; in a wind its airspeed is
// the ground velocity less the wind, so each check is made in calm air and in each wind asked for.
//
// The power is a momentum and blade-element build-up (THEORY section 12): induced power at the
// thrust the state's own acceleration needs, profile, parasite, climb and kinetic power, a tail
// rotor reacting the main rotor's torque, gearbox losses and accessories.  It is meant for the
// low-speed, low-power flight of approaches and steep descents; it neglects nonuniform inflow,
// compressibility and stall, so it reads low at high speed (FIDELITY, "Operational checks").

#include <limits>
#include <string>
#include <vector>

#include "procedure.hpp"

namespace niceops {

// What the checks need of the aircraft: the vehicle file's rotor, mass and air density, and its
// optional performance keys.  NaN marks a key the file does not give; the check that needs it is
// then skipped, and the report says so.
struct RotorcraftPerformance
{
    double radius = 0.0;    // m, main rotor
    double tip_speed = 0.0; // m/s, main rotor at 100 % rotor speed
    double mass = 0.0;      // kg
    double density = 0.0;   // kg/m^3
    double solidity = std::numeric_limits<double>::quiet_NaN();            // main rotor
    double drag_area = std::numeric_limits<double>::quiet_NaN();           // m^2, effective flat plate
    double tail_radius = std::numeric_limits<double>::quiet_NaN();         // m
    double tail_tip_speed = std::numeric_limits<double>::quiet_NaN();      // m/s
    double tail_solidity = std::numeric_limits<double>::quiet_NaN();
    double tail_arm = std::numeric_limits<double>::quiet_NaN();            // m, main rotor shaft to tail rotor hub
    bool tail_ducted = false;                                             // a fan in a fin (Fenestron)
    double takeoff_power = std::numeric_limits<double>::quiet_NaN();       // W, the 5-minute rating
    double rotor_inertia = std::numeric_limits<double>::quiet_NaN();       // kg m^2, main rotor polar moment
    double max_rotor_speed = std::numeric_limits<double>::quiet_NaN();     // fraction of 100 %, the power-off (autorotation) limit
};

// Reads the vehicle file's rotor, mass and density and its performance keys (MANUAL, "Vehicle file").
// Throws input_error for a key that is not a positive number.
RotorcraftPerformance read_performance(const std::string& vehicle_file);
// The vehicle-file keys the rotor overspeed check needs and `vehicle` lacks ("Main Rotor.inertia", ...).
std::vector<std::string> missing_overspeed_keys(const RotorcraftPerformance& vehicle);

// v_i / v_h at in-plane speed X = V_x / v_h >= 0 and axial speed Z = V_z / v_h through the disc (climb
// positive): Glauert's relation, x^2 (X^2 + (Z + x)^2) = 1, on its normal working branch, or below
// Z = -2 its windmill-brake branch; for X < 1 and -2 < Z < 0, blended linearly in X into Leishman's
// empirical vortex-ring curve (its induced-power factor divided out).
double induced_velocity_ratio(double X, double Z);

// The ellipse through Johnson's vortex-ring boundary corners (NASA/TP-2005-213477): Z from -0.45 to
// -1.5, X up to 0.95 at its middle.  1 on the boundary, under 1 inside.
double vortex_ring_metric(double X, double Z);

struct FlightCheckOptions
{
    // A state whose vortex_ring_metric is at most this is reported as near the vortex ring state.
    double vortex_ring_margin = 1.3;
};

// One wind the checks are made in: uniform, at every height.
struct CheckWind
{
    std::string label;          // "calm air", "a 10 kt tailwind", ...
    double east = 0.0;          // m/s, the air's velocity
    double north = 0.0;
};

struct FlightCheckSample
{
    double t = 0.0;
    double airspeed = 0.0;          // m/s
    double sink_rate = 0.0;         // m/s, down positive
    double load_factor = 1.0;       // thrust over weight
    double vortex_ring_metric = 0.0;
    double main_rotor_power = 0.0;  // W
    double tail_rotor_power = 0.0;  // W
    double engine_power = 0.0;      // W
    double rotor_speed = 1.0;       // fraction of 100 %
};

struct FlightCheckResult
{
    CheckWind wind;
    std::vector<FlightCheckSample> samples;
    double hover_power = 0.0; // W: engine power in hover out of ground effect, calm, at the vehicle's mass
    bool power_known = false; // the vehicle gives solidity and drag
    bool rotor_speed_known = false; // ... and the rotor's inertia and power-off limit
    double max_rotor_speed = std::numeric_limits<double>::quiet_NaN(); // fraction of 100 %
    bool tail_known = false;        // the vehicle gives the tail rotor's radius, tip speed and solidity
    bool tail_arm_estimated = false; // its arm taken as R + r + 0.3 m
    double takeoff_power = std::numeric_limits<double>::quiet_NaN(); // W
    std::string missing_power_keys; // what the power check lacks, when !power_known
};

// The winds the checks are made in (niceops_procedure's --check_wind and --check_tailwind): calm air,
// each of `winds` ("12kt,270", as --wind takes them), and `tailwind` ("10kt") along the final course,
// the course of the last moving state.  Throws input_error for a tailwind on a procedure that never moves.
std::vector<CheckWind> check_winds(const std::vector<ProcedureState>& states, const std::vector<std::string>& winds,
        const std::string& tailwind);

// The checks of `states` (from fly()) in `wind`.
FlightCheckResult check_flight(const std::vector<ProcedureState>& states, const RotorcraftPerformance& vehicle,
        const CheckWind& wind);

// The checks as margins, for an optimizer (niceops_route): continuous in the flown states, and
// signed so that a procedure passes where each is positive.
struct FlightMargins
{
    // The smallest vortex_ring_metric less 1: refused (refusals()) exactly where it is <= 0.
    double vortex_ring = std::numeric_limits<double>::infinity();
    // The share of the rotor's energy to its power-off limit, 1/2 I Omega^2 ((Omega_max/Omega)^2 - 1),
    // that the largest surplus leaves unspent: the overspeed warning is given exactly where it is < 0.
    // NaN where the rotor speed is not estimated (rotor_speed_known false).
    double rotor_energy = std::numeric_limits<double>::quiet_NaN();
};
FlightMargins margins(const FlightCheckResult& result);

// The report of one result, lines ending in newlines, and the reasons the procedure is refused
// (entering the vortex ring state): empty when it is not.  An overspeed is reported, not refused.
std::string describe(const FlightCheckResult& result, const FlightCheckOptions& options);
std::vector<std::string> refusals(const FlightCheckResult& result);

} // namespace niceops
