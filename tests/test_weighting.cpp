// A-weighting and band-limited integration.
//
// The reference values are panam's own dBAw(), extracted from
// flight_acoustics.py and evaluated directly rather than retyped, so this
// checks the port rather than checking the formula against itself.

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#include "util/lanes_math.hpp"
#include "weighting.hpp"

using namespace niceops;

namespace {

struct Reference
{
    double frequency;
    double weight;
};

void check_close(double got, double expected, double tolerance)
{
    REQUIRE(std::fabs(got - expected) <= tolerance);
}

} // namespace

TEST_CASE("A-weighting matches panam", "[weighting]")
{
    const std::vector<Reference> reference = {
        {     10.0, -7.043036976900915e+01},
        {     50.0, -3.027161818696229e+01},
        {    100.0, -1.914277845996175e+01},
        {    200.0, -1.084611992692391e+01},
        {    500.0, -3.247677543915642e+00},
        {   1000.0, -1.487616528087614e-06},
        {   2000.0, +1.201400801961097e+00},
        {   4000.0, +9.632997918558588e-01},
        {   8000.0, -1.147126570799637e+00},
        {  10000.0, -2.491786529170330e+00},
        {  20000.0, -9.346910546198494e+00},
    };

    for (const auto& r : reference)
        check_close(a_weighting(r.frequency), r.weight, 1e-12);

    // The curve's defining property: 0 dB at 1 kHz.
    check_close(a_weighting(1000.0), 0.0, 1e-5);

    // Non-positive frequencies are floored rather than allowed to go to -inf,
    // so a band center of zero cannot poison a sum.
    REQUIRE(a_weighting(0.0) == -300.0);
    REQUIRE(a_weighting(-5.0) == -300.0);
}

TEST_CASE("band limits exclude bands outright", "[weighting]")
{
    const std::vector<double> bands = {10.0, 50.0, 500.0, 5000.0, 30000.0};

    BandLimits wide;
    REQUIRE(bands_in_range(bands, wide) == 3); // 50, 500, 5000: 10 and 30k are outside 20..20k

    BandLimits narrow;
    narrow.low = 100.0;
    narrow.high = 1000.0;
    REQUIRE(bands_in_range(bands, narrow) == 1); // 500 only

    const auto gains = a_weighting_gains(bands, narrow);
    REQUIRE(gains.size() == bands.size());
    // Excluded bands are exactly zero, not merely small: an excluded band must
    // contribute nothing whatever its level.
    REQUIRE(gains[0] == 0.0);
    REQUIRE(gains[1] == 0.0);
    REQUIRE(gains[2] > 0.0);
    REQUIRE(gains[3] == 0.0);
    REQUIRE(gains[4] == 0.0);

    // Inclusive at the edges.
    BandLimits edge;
    edge.low = 50.0;
    edge.high = 5000.0;
    REQUIRE(bands_in_range(bands, edge) == 3);
}

TEST_CASE("weighted_level integrates bands on an energy basis", "[weighting]")
{
    // A single band at 1 kHz comes back as the level plus the A-weight there.
    // That weight is not identically zero: the pole-zero form gives -1.49e-6 dB
    // at 1 kHz rather than the 0 dB the curve is defined to have, and carrying
    // it explicitly is what keeps the tolerances below meaningful.
    const double at_1k = a_weighting(1000.0);
    const std::vector<double> one_band = {1000.0};
    const auto gains = a_weighting_gains(one_band, BandLimits{});
    const double level = 87.3;
    check_close(weighted_level(&level, gains), 87.3 + at_1k, 1e-12);

    // Two equal bands at 1 kHz sum to +3.01 dB, the energy sum rather than the
    // arithmetic one.
    const std::vector<double> two_bands = {1000.0, 1000.0};
    const auto two_gains = a_weighting_gains(two_bands, BandLimits{});
    const double levels[2] = {87.3, 87.3};
    check_close(weighted_level(levels, two_gains), 87.3 + at_1k + 10.0 * std::log10(2.0), 1e-12);

    // A band well below the A-weighting's reach barely moves the total: 50 Hz
    // is 30 dB down, so an equal-level band there adds under 0.005 dB.
    const std::vector<double> split = {1000.0, 50.0};
    const auto split_gains = a_weighting_gains(split, BandLimits{});
    const double split_levels[2] = {87.3, 87.3};
    const double got = weighted_level(split_levels, split_gains);
    REQUIRE(got > 87.3);
    REQUIRE(got < 87.31);

    // Everything excluded is silence, and silence is -inf rather than 0 dB --
    // 0 dB would read as a real (quiet) level and survive an energy sum.
    BandLimits nothing;
    nothing.low = 1e5;
    nothing.high = 2e5;
    const auto empty_gains = a_weighting_gains(split, nothing);
    REQUIRE(weighted_level(split_levels, empty_gains)
            == -std::numeric_limits<double>::infinity());

    REQUIRE(weighted_level(nullptr, {}) == -std::numeric_limits<double>::infinity());
}

TEST_CASE("C-weighting matches IEC 61672-1", "[weighting]")
{
    // IEC 61672-1:2013 Table 3, the C-weighting at the base-ten band centers
    // f = 1000 * 10^(n/10), given to 0.1 dB; the closed form is within rounding.
    const std::vector<std::pair<int, double>> table = {{-20, -14.3}, {-19, -11.2}, {-18, -8.5},
            {-17, -6.2}, {-16, -4.4}, {-15, -3.0}, {-14, -2.0}, {-13, -1.3}, {-12, -0.8},
            {-11, -0.5}, {-10, -0.3}, {-9, -0.2}, {-8, -0.1}, {-7, 0.0}, {-3, 0.0}, {0, 0.0},
            {1, 0.0}, {2, -0.1}, {3, -0.2}, {4, -0.3}, {5, -0.5}, {6, -0.8}, {7, -1.3}, {8, -2.0},
            {9, -3.0}, {10, -4.4}, {11, -6.2}, {12, -8.5}, {13, -11.2}};
    for (const auto& [n, weight] : table)
        check_close(c_weighting(1000.0 * std::pow(10.0, 0.1 * n)), weight, 0.05);

    // 0 dB at 1 kHz, to the normalization constant's six figures.
    check_close(c_weighting(1000.0), 0.0, 1e-5);

    // The A curve is the C curve times its two inner pole pairs, so their
    // difference is those alone -- the shared constants cannot drift apart.
    for (const double f : {31.5, 63.0, 250.0, 1000.0, 4000.0, 12500.0})
    {
        const double f2 = f * f;
        const double inner = 1.562339 * f2 * f2
                / ((f2 + 107.65265 * 107.65265) * (f2 + 737.86223 * 737.86223));
        check_close(a_weighting(f) - c_weighting(f), 10.0 * std::log10(inner), 1e-12);
    }

    REQUIRE(c_weighting(0.0) == -300.0);

    // The gains carry the band limits exactly as the A gains do.
    const std::vector<double> bands = {10.0, 50.0, 500.0, 5000.0, 30000.0};
    const auto gains = c_weighting_gains(bands, BandLimits {});
    REQUIRE(gains[0] == 0.0);
    REQUIRE(gains[4] == 0.0);
    check_close(10.0 * std::log10(gains[1]), c_weighting(50.0), 1e-12);
    // A band at 50 Hz, 30 dB down under A, is 1.3 dB down under C.
    check_close(10.0 * std::log10(gains[1]), -1.300, 0.001);
}

TEST_CASE("two lanes' powers and levels are libm's to round-off, and libm's outside their range", "[weighting][lanes]")
{
    constexpr double ln10_over_10 = 0.23025850929940456840;
    constexpr double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    std::mt19937_64 random(3);
    std::uniform_real_distribution<double> any(-3030.0, 3030.0), level(-200.0, 200.0), small(-1.0, 1.0);
    double worst_power = 0.0, worst_level = 0.0;
    for (int trial = 0; trial < 200000; trial++)
    {
        const double x[2] = {trial % 2 == 0 ? any(random) : small(random), level(random)};
        const Lanes power = power_of_level(Lanes {x[0], x[1]});
        for (int lane = 0; lane < 2; lane++)
        {
            const double expected = std::exp(x[lane] * ln10_over_10);
            worst_power = std::max(worst_power, std::fabs(power[lane] / expected - 1.0));
        }
        // Any size, and near 1, where the logarithm goes through 0.
        const double r[2] = {std::pow(10.0, any(random) / 10.5), 1.0 + 0.3 * small(random)};
        const Lanes decibels = level_of_power(Lanes {r[0], r[1]});
        for (int lane = 0; lane < 2; lane++)
        {
            const double expected = 10.0 * std::log10(r[lane]);
            worst_level = std::max(worst_level, std::fabs(decibels[lane] - expected) / std::max(std::fabs(expected), 1.0));
        }
    }
    INFO("worst " << worst_power / epsilon << " and " << worst_level / epsilon << " epsilon");
    CHECK(worst_power < 4.0 * epsilon);
    CHECK(worst_level < 4.0 * epsilon);

    const auto same = [](double a, double b) { return a == b || (std::isnan(a) && std::isnan(b)); };
    for (const double odd : {nan, inf, -inf, 5000.0, -5000.0, 3041.0, -3041.0, 0.0, -1.0, 1e-310, 1e308})
        for (const bool first : {true, false})
        {
            const int lane = first ? 0 : 1;
            const Lanes x {first ? odd : 7.0, first ? 7.0 : odd};
            CHECK(same(power_of_level(x)[lane], std::exp(odd * ln10_over_10)));
            CHECK(same(level_of_power(x)[lane], 10.0 * std::log10(odd)));
        }
}

TEST_CASE("weighted_level is the plain sum over the bands with a gain, wherever they start and end", "[weighting][lanes]")
{
    // The sum pairs bands; an odd one, a gap, an empty band or an excluded one that holds
    // no number must not change what it says.
    std::mt19937_64 random(4);
    std::uniform_real_distribution<double> level(-120.0, 140.0), unit(0.0, 1.0);
    for (int trial = 0; trial < 20000; trial++)
    {
        const std::size_t n = random() % 34;
        std::vector<double> levels(n), gains(n), ratios(n);
        double plain = 0.0, scaled = 0.0;
        for (std::size_t band = 0; band < n; band++)
        {
            gains[band] = random() % 5 == 0 ? 0.0 : unit(random);
            ratios[band] = 4.0 * unit(random);
            levels[band] = random() % 6 == 0 ? -1000.0 : level(random);
            if (gains[band] == 0.0)
                levels[band] = ratios[band] = std::numeric_limits<double>::quiet_NaN();
            else
            {
                plain += gains[band] * std::pow(10.0, levels[band] / 10.0);
                scaled += gains[band] * ratios[band] * std::pow(10.0, levels[band] / 10.0);
            }
        }
        const double got = weighted_level(levels.data(), gains);
        const double got_scaled = weighted_level(levels.data(), gains, ratios.data());
        if (plain == 0.0)
        {
            REQUIRE(got == -std::numeric_limits<double>::infinity());
            continue;
        }
        check_close(got, 10.0 * std::log10(plain), 1e-12 * std::max(1.0, std::fabs(got)));
        check_close(got_scaled, 10.0 * std::log10(scaled), 1e-12 * std::max(1.0, std::fabs(got_scaled)));
    }
}
