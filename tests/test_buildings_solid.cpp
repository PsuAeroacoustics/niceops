// A district is one solid however its buildings are cut up: the same block as
// one footprint or several, turned, with vertices in line, or with buildings
// touching.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <random>
#include <utility>
#include <vector>

#include "buildings.hpp"
#include "util/constants.hpp"

using namespace niceops; // NOLINT

namespace {

Footprint polygon(std::vector<std::pair<double, double>> points, double top, std::vector<RoofPlane> roof = {})
{
    Footprint f;
    for (const auto& [x, y] : points)
    {
        f.x.push_back(x);
        f.y.push_back(y);
    }
    f.top = top;
    f.roof = std::move(roof);
    return f;
}

// A footprint turned by `angle` about the origin, its roof with it.
Footprint turned(Footprint f, double angle)
{
    const double c = std::cos(angle), s = std::sin(angle);
    for (std::size_t i = 0; i < f.x.size(); i++)
    {
        const double x = f.x[i], y = f.y[i];
        f.x[i] = c * x - s * y;
        f.y[i] = s * x + c * y;
    }
    for (RoofPlane& p : f.roof)
        p = {c * p.a - s * p.b, s * p.a + c * p.b, p.c};
    return f;
}

double area(const Footprint& f)
{
    double sum = 0.0;
    for (std::size_t i = 0, n = f.x.size(); i < n; i++)
        sum += f.x[i] * f.y[(i + 1) % n] - f.x[(i + 1) % n] * f.y[i];
    return 0.5 * std::abs(sum);
}

} // namespace

// An L whose notch lies on the diagonal between its neighboring corners, its
// coordinates rounded and turned: round-off puts the notch either side of the
// diagonal, and an ear cut across it took in open air, which the pruning proof
// then took for solid (up to 8 dB at a microphone by the notch).
TEST_CASE("an L's convex pieces never cover its notch", "[buildings][solid]")
{
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> size(4.0, 40.0), angle(0.0, 2.0 * pi), at(-500.0, 500.0);
    for (int k = 0; k < 600; k++)
    {
        double w = size(rng), d = size(rng);
        const double x = at(rng), y = at(rng);
        if (k % 3 == 1)
        {
            w = 0.2 * std::round(5.0 * w);
            d = 0.2 * std::round(5.0 * d);
        }
        Footprint l = polygon({{x, y}, {x + w, y}, {x + w, y + 0.5 * d}, {x + 0.5 * w, y + 0.5 * d},
                                      {x + 0.5 * w, y + d}, {x, y + d}}, 8.0);
        if (k % 3 == 2)
            l = turned(l, angle(rng));
        const Buildings city({l});
        double pieces = 0.0;
        for (const Footprint& piece : city.convex_pieces(0))
            pieces += area(piece);
        INFO("shape " << k);
        REQUIRE(pieces <= area(city.footprints()[0]) * (1.0 + 1e-6));
        REQUIRE(pieces >= area(city.footprints()[0]) * (1.0 - 1e-6));
    }
}

// A gable's end wall over a lower flat neighbor stands above that roof whole,
// whatever its heading: a round-off sliver of it once took the place of one of
// its pieces.
TEST_CASE("a gable's end wall over a lower neighbor is whole at any heading", "[buildings][solid]")
{
    const Footprint gable = polygon({{0.0, 0.0}, {11.0, 0.0}, {11.0, 9.0}, {0.0, 9.0}}, 9.0,
            {{0.0, 0.6, 5.0}, {0.0, -0.6, 10.4}});
    const Footprint shed = polygon({{11.0, 0.0}, {18.0, 0.0}, {18.0, 9.0}, {11.0, 9.0}}, 3.0);
    std::mt19937 rng(6);
    std::uniform_real_distribution<double> angle(0.0, 2.0 * pi);
    for (int k = 0; k < 200; k++)
    {
        const double heading = k < 8 ? 0.25 * k * pi : angle(rng);
        const Buildings city({turned(gable, heading), turned(shed, heading)});
        const Vec3 along(std::cos(heading), std::sin(heading), 0.0);
        double wall = 0.0;
        for (std::size_t f = 0; f < city.facades().size(); f++)
        {
            const auto& frame = city.frame(f);
            if (city.facade_building(f) == 0 && frame.nx * along.x + frame.ny * along.y > 0.999)
            {
                wall += frame.length;
                REQUIRE(city.facades()[f].bottom == Catch::Approx(3.0));
            }
        }
        INFO("heading " << heading);
        REQUIRE(wall == Catch::Approx(9.0));
    }
}

// A flat house whose roof lies between a gable's eave and its ridge leaves the
// gable's end partly exposed.  The pieces of its roof's edges stand with their
// building's others, which every walk over a building's edges counts on.
TEST_CASE("the edges of a partly exposed side stay with their building", "[buildings][solid]")
{
    const Footprint gable = polygon({{0.0, 0.0}, {11.0, 0.0}, {11.0, 9.0}, {0.0, 9.0}}, 9.0,
            {{0.0, 0.7, 5.5}, {0.0, -0.7, 11.8}});
    const Footprint flat = polygon({{11.0, 0.0}, {18.0, 0.0}, {18.0, 9.0}, {11.0, 9.0}}, 7.0);
    for (const auto& pair : {std::vector<Footprint> {gable, flat}, std::vector<Footprint> {flat, gable}})
    {
        const Buildings city(pair);
        for (std::size_t b = 0; b < city.size(); b++)
            for (std::size_t e = city.edge_begin(b); e < city.edge_begin(b + 1); e++)
                REQUIRE(city.edges()[e].building == b);
    }
}
