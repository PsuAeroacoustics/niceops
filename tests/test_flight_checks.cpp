#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <vector>

#include "flight_checks.hpp"
#include "util/constants.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

// A light single: B407's rotor, mass and air, with the performance keys.
RotorcraftPerformance light_single()
{
    RotorcraftPerformance v;
    v.radius = 5.334;
    v.tip_speed = 230.7;
    v.mass = 2250.0;
    v.density = 1.070;
    v.solidity = 0.065;
    v.drag_area = 0.67;
    v.tail_radius = 0.8255;
    v.tail_tip_speed = 216.1;
    v.tail_solidity = 0.12;
    v.takeoff_power = 502.6e3;
    v.rotor_inertia = 1500.0;
    v.max_rotor_speed = 1.07;
    return v;
}

// States at rest for `seconds`, then moving at constant velocity (east, up) for `seconds`.
std::vector<ProcedureState> constant(double east, double up, double seconds, double step = 0.2)
{
    std::vector<ProcedureState> states;
    for (int n = 0; n * step <= seconds + 1e-9; n++)
    {
        ProcedureState s;
        s.t = n * step;
        s.east = east;
        s.up = up;
        states.push_back(s);
    }
    return states;
}

} // namespace

TEST_CASE("induced velocity matches the harness's Glauert and vortex-ring blend", "[flight_checks]")
{
    // Values from the validation harness's flight/as_flown.py induced_ratio (numpy's companion roots).
    const struct
    {
        double X, Z, expected;
    } cases[] = {{0.0, 0.5, 0.7807764064044151}, {0.0, 0.0, 1.0000000000000004}, {0.0, -0.5, 1.3420108695652173},
            {0.0, -1.0, 1.709565217391304}, {0.0, -1.5, 1.9415760869565213}, {0.0, -2.5, 0.5000000000000002},
            {0.5, -1.0, 1.5871898173311934}, {2.0, 0.0, 0.4858682717566456}, {3.0, -0.5, 0.33281693995251427},
            {1.0, -1.0, 1.0}, {0.3, -3.0, 0.3790685895833992}};
    for (const auto& c : cases)
    {
        INFO("X = " << c.X << ", Z = " << c.Z);
        CHECK(induced_velocity_ratio(c.X, c.Z) == Catch::Approx(c.expected).epsilon(1e-9));
    }
}

TEST_CASE("the vortex-ring metric is 1 on Johnson's corners and below inside", "[flight_checks]")
{
    CHECK(vortex_ring_metric(0.0, -0.45) == Catch::Approx(1.0));
    CHECK(vortex_ring_metric(0.0, -1.5) == Catch::Approx(1.0));
    CHECK(vortex_ring_metric(0.95, -0.975) == Catch::Approx(1.0));
    CHECK(vortex_ring_metric(0.0, -0.975) == 0.0);
}

TEST_CASE("hover in calm air needs the closed-form hover power", "[flight_checks]")
{
    const auto v = light_single();
    const auto r = check_flight(constant(0.0, 0.0, 4.0), v, CheckWind {"calm air", 0.0, 0.0});
    REQUIRE(r.power_known);
    const double W = v.mass * standard_gravity, A = pi * v.radius * v.radius;
    const double vh = std::sqrt(W / (2.0 * v.density * A));
    const double alpha = 6.0 * W / (v.density * A * v.tip_speed * v.tip_speed * v.solidity) / 5.73;
    const double cd = 0.0081 - 0.0216 * alpha + 0.400 * alpha * alpha;
    const double main = 1.15 * W * vh + v.solidity * cd / 8.0 * v.density * A * std::pow(v.tip_speed, 3);
    CHECK(r.samples[5].main_rotor_power == Catch::Approx(main).epsilon(1e-12));
    CHECK(r.samples[5].engine_power == Catch::Approx(r.hover_power).epsilon(1e-12));
    CHECK(r.samples[5].tail_rotor_power > 0.0);
    CHECK(r.samples[5].vortex_ring_metric == Catch::Approx(0.975 / 0.525));
}

TEST_CASE("the tail rotor's power is its closed form, in a duct and at speed", "[flight_checks]")
{
    // Thrust Q / arm, 1.15 T v_i / sqrt(2) in a duct, whose wake does not contract, and a profile
    // power that grows with the edgewise speed while v_i falls.
    auto v = light_single();
    const double omega = v.tip_speed / v.radius, arm = v.radius + v.tail_radius + 0.3;
    const double area = pi * v.tail_radius * v.tail_radius;
    const auto expected = [&](double main, double speed, bool ducted) {
        const double T = main / (omega * arm), vh = std::sqrt(T / (2.0 * v.density * area)), x = speed / vh;
        // Glauert's edgewise inflow: (v_i / v_h)^4 + x^2 (v_i / v_h)^2 = 1.
        const double inflow = std::sqrt(0.5 * (std::sqrt(x * x * x * x + 4.0) - x * x)) * vh;
        const double mu = speed / v.tail_tip_speed;
        const double alpha
                = 6.0 * T / (v.density * area * v.tail_tip_speed * v.tail_tip_speed * v.tail_solidity) / 5.73;
        const double cd = 0.0081 - 0.0216 * alpha + 0.400 * alpha * alpha;
        return 1.15 * T * inflow / (ducted ? std::sqrt(2.0) : 1.0)
                + v.tail_solidity * cd / 8.0 * v.density * area * std::pow(v.tail_tip_speed, 3) * (1.0 + 4.65 * mu * mu);
    };
    const CheckWind calm {"calm air", 0.0, 0.0};
    for (const double speed : {0.0, 60.0 * 0.514444})
        for (const bool ducted : {false, true})
        {
            INFO("speed " << speed << " m/s, ducted " << ducted);
            v.tail_ducted = ducted;
            const auto s = check_flight(constant(speed, 0.0, 4.0), v, calm).samples[5];
            CHECK(s.tail_rotor_power == Catch::Approx(expected(s.main_rotor_power, speed, ducted)).epsilon(1e-9));
        }
    // The duct's saving is not lost in the rest of the hover power.
    v.tail_ducted = false;
    const double open = check_flight(constant(0.0, 0.0, 4.0), v, calm).hover_power;
    v.tail_ducted = true;
    CHECK(check_flight(constant(0.0, 0.0, 4.0), v, calm).hover_power < open * 0.99);
}

TEST_CASE("negative power goes into the rotor's kinetic energy", "[flight_checks]")
{
    // A steady autorotative descent: no tail rotor or accessories, so the surplus is the main rotor's alone,
    // and the rotor speed follows 1/2 I Omega^2 (n^2 - 1) = integral of -P dt.
    auto v = light_single();
    v.tail_solidity = std::numeric_limits<double>::quiet_NaN();
    v.rotor_inertia = 1.0e6; // large, so the overspeed stays short of the limit and the test reads the integral
    const auto states = constant(0.0, -25.0, 10.0);
    const auto r = check_flight(states, v, CheckWind {"calm air", 0.0, 0.0});
    REQUIRE(r.rotor_speed_known);
    const double P = r.samples[10].engine_power;
    REQUIRE(P < 0.0);
    const double omega = v.tip_speed / v.radius;
    double surplus = 0.0;
    for (std::size_t i = 1; i < r.samples.size(); i++)
        surplus -= r.samples[i].engine_power * (r.samples[i].t - r.samples[i - 1].t);
    CHECK(r.samples.back().rotor_speed
            == Catch::Approx(std::sqrt(1.0 + 2.0 * surplus / (v.rotor_inertia * omega * omega))).epsilon(1e-12));
    CHECK(refusals(r).empty());
    // At the light single's own inertia the same descent overspeeds it: warned of in the report, not refused.
    v.rotor_inertia = 1500.0;
    const auto fast = check_flight(states, v, CheckWind {"calm air", 0.0, 0.0});
    REQUIRE(fast.samples.back().rotor_speed > v.max_rotor_speed);
    CHECK(refusals(fast).empty());
    CHECK(describe(fast, FlightCheckOptions {}).find("WARNING, reaches the 107 % power-off limit") != std::string::npos);
}

TEST_CASE("a vertical descent at v_h is refused for the vortex ring state", "[flight_checks]")
{
    const auto v = light_single();
    const double vh = std::sqrt(v.mass * standard_gravity / (2.0 * v.density * pi * v.radius * v.radius));
    const auto r = check_flight(constant(0.0, -vh, 4.0), v, CheckWind {"calm air", 0.0, 0.0});
    CHECK(r.samples[5].vortex_ring_metric < 1.0);
    const auto reasons = refusals(r);
    REQUIRE(!reasons.empty());
    CHECK(reasons.front().find("vortex ring state") != std::string::npos);
    // The same descent moving forward at 3 v_h is far outside it.
    const auto forward = check_flight(constant(3.0 * vh, -vh, 4.0), v, CheckWind {"calm air", 0.0, 0.0});
    CHECK(forward.samples[5].vortex_ring_metric > 2.0);
}

TEST_CASE("a tailwind is the air moving with the aircraft", "[flight_checks]")
{
    // 20 m/s east over the ground in a 20 m/s wind toward the east is hover in the air.
    const auto v = light_single();
    const auto r = check_flight(constant(20.0, 0.0, 4.0), v, CheckWind {"tailwind", 20.0, 0.0});
    CHECK(r.samples[5].airspeed == Catch::Approx(0.0).margin(1e-12));
    CHECK(r.samples[5].engine_power == Catch::Approx(r.hover_power).epsilon(1e-9));
}

TEST_CASE("the margins are positive exactly where the checks pass", "[flight_checks]")
{
    auto v = light_single();
    const double vh = std::sqrt(v.mass * standard_gravity / (2.0 * v.density * pi * v.radius * v.radius));
    for (const double inertia : {800.0, 1500.0, 4000.0, 1.0e6})
        for (const double forward : {0.0, 0.5, 1.0, 2.0, 4.0})
            for (const double sink : {0.2, 0.6, 1.0, 1.6, 3.0})
            {
                v.rotor_inertia = inertia;
                const auto r = check_flight(constant(forward * vh, -sink * vh, 20.0), v, CheckWind {"calm air", 0.0, 0.0});
                const auto m = margins(r);
                CHECK((m.vortex_ring <= 0.0) == !refusals(r).empty());
                const bool warned = describe(r, FlightCheckOptions {}).find("WARNING") != std::string::npos;
                CHECK((m.rotor_energy < 0.0) == warned);
                CHECK(m.rotor_energy <= 1.0);
            }
    // Without the rotor's inertia there is no overspeed margin.
    v.rotor_inertia = std::numeric_limits<double>::quiet_NaN();
    CHECK(std::isnan(margins(check_flight(constant(0.0, -25.0, 10.0), v, CheckWind {"calm air", 0.0, 0.0})).rotor_energy));
}
