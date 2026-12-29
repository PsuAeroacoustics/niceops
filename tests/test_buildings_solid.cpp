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
#include "point_paths.hpp"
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

// The point-source field's band levels, every wall and the floor reflecting 0.9.
std::vector<double> levels(const std::vector<Footprint>& footprints, const Vec3& source, const Vec3& microphone,
        std::size_t* rays = nullptr)
{
    const std::vector<double> bands {63.0, 250.0, 1000.0, 4000.0};
    const Buildings city(footprints);
    PointPathOptions options;
    options.profile_pe = false;
    const PointSourceField field(city, source, microphone, options);
    if (rays != nullptr)
        *rays = field.rays().size();
    std::vector<double> out(bands.size());
    field.band_levels(std::vector<double>(city.facades().size() * bands.size(), 0.9), 0.9, bands, 340.0, out.data());
    return out;
}

double largest_difference(const std::vector<double>& a, const std::vector<double>& b)
{
    double most = 0.0;
    for (std::size_t i = 0; i < a.size(); i++)
        most = std::max(most, std::abs(a[i] - b[i]));
    return most;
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
        std::size_t edges = 0;
        for (std::size_t b = 0; b < city.size(); b++)
        {
            for (const std::uint32_t e : city.edges_of(b))
                REQUIRE(city.edges()[e].building == b);
            edges += city.edges_of(b).size();
        }
        REQUIRE(edges == city.edges().size());
        for (std::size_t e = 0; e + 1 < city.edges().size(); e++)
            REQUIRE(city.edges()[e].building <= city.edges()[e + 1].building);
    }
}

// A corner or a ridge that two buildings make together is an edge of the
// solid, though neither has it alone: a box cut on its diagonal, a gable
// entered as two sheds back to back, and a block cut in four about a point
// inside it all give the whole's field.  Without those edges the box was up to
// 21 dB too quiet behind, and the gable silent.
TEST_CASE("buildings cut through a corner or a ridge are the whole they make", "[buildings][solid]")
{
    const double w = 12.0, d = 10.0;
    const std::vector<RoofPlane> gable {{0.0, 0.6, 6.0}, {0.0, -0.6, 12.0}};
    struct Cut
    {
        Footprint whole;
        std::vector<Footprint> parts;
    };
    const std::vector<Cut> cuts {
            {polygon({{0, 0}, {w, 0}, {w, d}, {0, d}}, 8.0),
                    {polygon({{0, 0}, {w, 0}, {w, d}}, 8.0), polygon({{0, 0}, {w, d}, {0, d}}, 8.0)}},
            {polygon({{0, 0}, {w, 0}, {w, d}, {0, d}}, 9.0, gable),
                    {polygon({{0, 0}, {w, 0}, {w, 5}, {0, 5}}, 9.0, {gable[0]}),
                            polygon({{0, 5}, {w, 5}, {w, d}, {0, d}}, 9.0, {gable[1]})}},
            {polygon({{0, 0}, {w, 0}, {w, d}, {0, d}}, 8.0),
                    {polygon({{0, 0}, {4, 0}, {4, 6}, {0, 6}}, 8.0), polygon({{4, 0}, {w, 0}, {w, 6}, {4, 6}}, 8.0),
                            polygon({{0, 6}, {4, 6}, {4, d}, {0, d}}, 8.0),
                            polygon({{4, 6}, {w, 6}, {w, d}, {4, d}}, 8.0)}},
            // Each half with both slopes: its other one begins at the cut.
            {polygon({{0, 0}, {w, 0}, {w, d}, {0, d}}, 9.0, gable),
                    {polygon({{0, 0}, {w, 0}, {w, 5}, {0, 5}}, 9.0, gable),
                            polygon({{0, 5}, {w, 5}, {w, d}, {0, d}}, 9.0, gable)}}};
    for (std::size_t k = 0; k < cuts.size(); k++)
        for (const double heading : {0.0, 0.61, 1.7, 2.9, 4.4, 5.3})
        {
            std::vector<Footprint> parts;
            for (const Footprint& f : cuts[k].parts)
                parts.push_back(turned(f, heading));
            const Buildings one({turned(cuts[k].whole, heading)}), several(parts);
            INFO("cut " << k << " at " << heading);
            REQUIRE(several.edges().size() == one.edges().size());
            for (const auto& [source, microphone] : {std::pair {Vec3(-15.0, 3.0, 2.0), Vec3(25.0, 4.0, 1.5)},
                         std::pair {Vec3(7.0, -30.0, 20.0), Vec3(8.0, 20.0, 1.5)}})
            {
                const double c = std::cos(heading), s = std::sin(heading);
                const Vec3 a(c * source.x - s * source.y, s * source.x + c * source.y, source.z);
                const Vec3 b(c * microphone.x - s * microphone.y, s * microphone.x + c * microphone.y, microphone.z);
                REQUIRE(largest_difference(levels({turned(cuts[k].whole, heading)}, a, b), levels(parts, a, b)) < 1e-6);
            }
        }
}

// The union's corners stand between the roofs that make them: where three
// blocks of different heights fill 210 degrees about a point there is no
// corner; where they fill 135, one as high as the lowest of them, and above it
// one of the next two, then of the highest alone.
TEST_CASE("a corner several buildings make stands in layers", "[buildings][solid]")
{
    const auto wedge = [](double from, double to, double top) {
        const double a = from * pi / 180.0, b = to * pi / 180.0;
        return polygon({{0.0, 0.0}, {10.0 * std::cos(a), 10.0 * std::sin(a)}, {10.0 * std::cos(b), 10.0 * std::sin(b)}},
                top);
    };
    const auto corners = [](const Buildings& city) {
        std::vector<Edge> out;
        for (const Edge& e : city.edges())
            if (e.vertical && std::hypot(e.start.x, e.start.y) < 1e-9)
                out.push_back(e);
        std::sort(out.begin(), out.end(), [](const Edge& u, const Edge& v) { return u.start.z < v.start.z; });
        return out;
    };
    REQUIRE(corners(Buildings({wedge(0, 70, 5), wedge(70, 140, 5), wedge(140, 210, 5)})).empty());
    const std::vector<Edge> layers = corners(Buildings({wedge(0, 45, 5), wedge(45, 90, 12), wedge(90, 135, 8)}));
    REQUIRE(layers.size() == 3);
    const double z[] = {0.0, 5.0, 8.0, 12.0}, inside[] = {135.0, 90.0, 45.0};
    for (std::size_t k = 0; k < 3; k++)
    {
        REQUIRE(layers[k].start.z == Catch::Approx(z[k]).margin(1e-12));
        REQUIRE(layers[k].start.z + layers[k].length == Catch::Approx(z[k + 1]));
        REQUIRE(layers[k].n == Catch::Approx(2.0 - inside[k] / 180.0));
    }
}

// A vertex in line on a side, or a row of touching houses, changes nothing: its
// eaves are one edge.  The last piece of a run once had a round-off length
// beyond it and lost the rays past its end (up to 6.5 dB), and a ray whose
// point lay on the join of two pieces was traced once by each (9 dB).
TEST_CASE("a side cut in line is one edge", "[buildings][solid]")
{
    const Footprint whole = polygon({{0, -8}, {10, -8}, {10, 8}, {0, 8}}, 9.0);
    const Footprint in_line = polygon({{0, -8}, {4, -8}, {10, -8}, {10, 0}, {10, 8}, {3, 8}, {0, 8}, {0, 0}}, 9.0);
    std::mt19937 rng(9);
    std::uniform_real_distribution<double> x(-60.0, 60.0), y(-40.0, 40.0);
    for (int k = 0; k < 40; k++)
    {
        // The first pair is on the line of symmetry, its points on the joins.
        const double heading = k == 0 ? 0.0 : 0.17 * k;
        Vec3 source(-60.0, 0.0, 4.0), microphone(20.0, 0.0, 1.5);
        if (k > 0)
        {
            do
                source = Vec3(x(rng), y(rng), 6.0);
            while (std::hypot(source.x, source.y) < 15.0);
            do
                microphone = Vec3(x(rng), y(rng), 1.5);
            while (std::hypot(microphone.x, microphone.y) < 15.0);
        }
        std::size_t rays = 0, cut_rays = 0;
        const std::vector<double> a = levels({turned(whole, heading)}, source, microphone, &rays);
        const std::vector<double> b = levels({turned(in_line, heading)}, source, microphone, &cut_rays);
        INFO("pair " << k);
        REQUIRE(cut_rays == rays);
        REQUIRE(largest_difference(a, b) < 1e-6);
    }
}

// Houses whose fronts are a centimeter out of line, as a map's rounding leaves
// a terrace: their eaves go on one from the next, with no ends between them.
TEST_CASE("the eaves of a terrace a hair out of line go on one as the next", "[buildings][solid]")
{
    const Buildings city({polygon({{0, 0}, {15, -0.01}, {15, 10.01}, {0, 10}}, 8.0),
            polygon({{15, -0.01}, {30, 0}, {30, 10}, {15, 10.01}}, 8.0)});
    std::size_t pieces = 0;
    for (const Edge& e : city.edges())
        if (!e.vertical && std::abs(e.direction.x) > 0.9)
        {
            pieces++;
            const bool first = e.start.x == 0.0 || e.start.x == 30.0;
            REQUIRE(e.beyond[first ? 0 : 1] == 0.0);
            REQUIRE(e.beyond[first ? 1 : 0] == Catch::Approx(15.0).epsilon(1e-6));
        }
    REQUIRE(pieces == 4);
}

// A party wall whose two buildings' vertices differ by less than contact, on
// either side of a half micrometer, is still one wall.
TEST_CASE("vertices a hair apart are one", "[buildings][solid]")
{
    const double y = 5.0000005;
    for (const double off : {0.0, 1e-10, 1e-7, 9e-7})
    {
        const Buildings city({polygon({{0, 0}, {10, 0}, {10, y}, {0, y}}, 9.0),
                polygon({{0, y + off}, {10, y + off}, {10, 11}, {0, 11}}, 9.0)});
        REQUIRE(city.shared_sides() == 2);
        REQUIRE(city.edges().size() == 8);
    }
}

// A round roof drawn in small bends is one edge closed on itself,
// with no end: a run was looked for from a piece that none leads to, and each
// of its pieces was left with two.
TEST_CASE("a round roof's edge has no end", "[buildings][solid]")
{
    for (const int sides : {24, 181})
    {
        std::vector<std::pair<double, double>> ring;
        for (int i = 0; i < sides; i++)
            ring.emplace_back(40.0 * std::cos(2.0 * pi * i / sides), 40.0 * std::sin(2.0 * pi * i / sides));
        const Buildings city({polygon(ring, 12.0)});
        for (const Edge& e : city.edges())
            if (!e.vertical)
                REQUIRE((std::isinf(e.beyond[0]) && std::isinf(e.beyond[1])));
    }
}

// The last two go round their corner, and the first, which overlaps the third,
// leads into them: the search for the arc they fill went on for ever.
TEST_CASE("buildings that overlap at a corner of others are taken as given", "[buildings][solid]")
{
    const Buildings city({polygon({{0, 0}, {10, 0}, {10, 10}, {0, 10}}, 9.0),
            polygon({{-10, 0}, {0, 0}, {0, 10}, {-10, 10}}, 9.0),
            polygon({{-10, 0}, {-10, -10}, {10, -10}, {10, 10}, {0, 10}, {0, 0}}, 9.0)});
    REQUIRE(city.edges().size() > 8);
}

// A party wall is no opening.  Along the plane two houses touch on, every leg
// was open: a microphone behind the terrace heard the source through it (20 dB
// at 1 kHz), and one standing in the wall was accepted.
TEST_CASE("a ray does not run between two buildings that touch", "[buildings][solid]")
{
    const std::vector<Footprint> houses {polygon({{0, -8}, {10, -8}, {10, 0}, {0, 0}}, 9.0),
            polygon({{0, 0}, {10, 0}, {10, 8}, {0, 8}}, 7.0)};
    const Buildings city(houses);
    REQUIRE(city.blocked(Vec3(-20, 0, 2), Vec3(20, 0, 2)));
    REQUIRE(city.blocked(Vec3(2, 0, 2), Vec3(8, 0, 2)));
    REQUIRE(city.blocked(Vec3(-20, 0, -2), Vec3(20, 0, -2), true));
    // Over the lower roof it runs along the higher house's wall.
    REQUIRE_FALSE(city.blocked(Vec3(-20, 0, 8), Vec3(20, 0, 8)));
    // Two that share part of a side: the leg goes on along the bare walls
    // before the shared part and behind it, and over the lower roof.
    const Buildings staggered({polygon({{0, 0}, {10, 0}, {10, 10}, {0, 10}}, 6.0),
            polygon({{10, -8}, {20, -8}, {20, 2}, {10, 2}}, 4.0)});
    REQUIRE(staggered.blocked(Vec3(10, -9, 3), Vec3(10, 11, 3)));
    REQUIRE(staggered.blocked(Vec3(10, -2, 1.9), Vec3(10, 10, 13)));
    REQUIRE_FALSE(staggered.blocked(Vec3(10, -9, 3), Vec3(10, 0, 3)));
    REQUIRE_FALSE(staggered.blocked(Vec3(10, 2, 3), Vec3(10, 11, 3)));
    REQUIRE_FALSE(staggered.blocked(Vec3(10, -9, 5), Vec3(10, 11, 5)));
    // Beside a wall that is no other's.
    REQUIRE_FALSE(city.blocked(Vec3(-20, 8, 2), Vec3(20, 8, 2)));
    REQUIRE(city.solid_at(Vec3(5, 0, 2)) == 0);
    REQUIRE(city.solid_at(Vec3(5, 0, 0)) == 0);
    REQUIRE(city.solid_at(Vec3(5, 0, 7.5)) == 2);
    REQUIRE(city.solid_at(Vec3(0, 0, 2)) == 2); // on the front, in line with it

    // Where four blocks meet is inside all round; where three meet at an open
    // corner it is not, though the middle one's sides are both shared.
    const Buildings four({polygon({{0, 0}, {5, 0}, {5, 5}, {0, 5}}, 9.0), polygon({{5, 0}, {9, 0}, {9, 5}, {5, 5}}, 9.0),
            polygon({{0, 5}, {5, 5}, {5, 9}, {0, 9}}, 9.0), polygon({{5, 5}, {9, 5}, {9, 9}, {5, 9}}, 9.0)});
    REQUIRE(four.solid_at(Vec3(5, 5, 2)) == 0);
    REQUIRE(four.blocked(Vec3(-3, -3, 2), Vec3(12, 12, 2)));
    const auto wedge = [](double from, double to) {
        const double a = from * pi / 180.0, b = to * pi / 180.0;
        return polygon({{0.0, 0.0}, {10.0 * std::cos(a), 10.0 * std::sin(a)}, {10.0 * std::cos(b), 10.0 * std::sin(b)}},
                9.0);
    };
    const Buildings fan({wedge(0, 45), wedge(45, 90), wedge(90, 135)});
    REQUIRE(fan.solid_at(Vec3(0, 0, 2)) == 3);
    REQUIRE_FALSE(fan.blocked(Vec3(0, 0, 2), Vec3(0, -10, 2)));

    // The whole's field, on the plane and a hair off it.
    const std::vector<Footprint> even {polygon({{0, -8}, {10, -8}, {10, 0}, {0, 0}}, 9.0),
            polygon({{0, 0}, {10, 0}, {10, 8}, {0, 8}}, 9.0)};
    const std::vector<Footprint> whole {polygon({{0, -8}, {10, -8}, {10, 8}, {0, 8}}, 9.0)};
    for (const double y : {0.0, 1e-7, 1e-3})
        REQUIRE(largest_difference(levels(even, Vec3(-60, y, 4), Vec3(20, y, 1.5)),
                        levels(whole, Vec3(-60, y, 4), Vec3(20, y, 1.5)))
                < 1e-6);
}

// A source and a microphone both on the floor: buildings stand on it, and each
// ray round a corner has one floor partner, not three.  The same as a tenth of
// a millimeter up.
TEST_CASE("both ends on the floor are as a hair above it", "[buildings][solid]")
{
    const std::vector<Footprint> block {polygon({{0, -8}, {10, -8}, {10, 8}, {0, 8}}, 9.0)};
    for (const auto& [source, microphone] : {std::pair {Vec3(-40, 3, 0), Vec3(25, -2, 0)},
                 std::pair {Vec3(-40, 3, 0), Vec3(5, 20, 0)}, std::pair {Vec3(-10, -30, 0), Vec3(-15, 25, 0)}})
    {
        const Vec3 up(0.0, 0.0, 1e-4);
        std::size_t rays = 0, above = 0;
        const std::vector<double> on = levels(block, source, microphone, &rays);
        const std::vector<double> over = levels(block, source + up, microphone + up, &above);
        REQUIRE(rays == above);
        REQUIRE(largest_difference(on, over) < 0.01);
    }
}

// A microphone or a source exactly in the plane of a wall, off the wall itself
// (EDGE's stepped terrace, whose microphones stand in line with its party
// walls): the field a hair to the wall's air side.  The legs along the wall
// had some rays pass and others not, up to 8 dB off both sides.
TEST_CASE("an end in a wall's plane is one a hair before it", "[buildings][solid]")
{
    const Footprint high = polygon({{0.0, -18.0}, {11.5, -18.0}, {11.5, -6.0}, {0.0, -6.0}}, 8.9);
    const Footprint low = polygon({{0.0, -6.0}, {11.5, -6.0}, {11.5, 6.0}, {0.0, 6.0}}, 5.9);
    for (const std::vector<Footprint>& district : {std::vector<Footprint> {high}, std::vector<Footprint> {high, low}})
        for (const Vec3& source : {Vec3(-24.0, 0.0, 18.0), Vec3(-18.0, 0.0, 0.35)})
            for (const double x : {26.5, 17.0})
                for (const double turn : {0.0, 0.7})
                {
                    const auto at = [&](double y) {
                        const Vec3 p(x, y, 0.08);
                        return Vec3(std::cos(turn) * p.x - std::sin(turn) * p.y, std::sin(turn) * p.x + std::cos(turn) * p.y,
                                p.z);
                    };
                    const Vec3 s(std::cos(turn) * source.x, std::sin(turn) * source.x, source.z);
                    std::vector<Footprint> city;
                    for (const Footprint& f : district)
                        city.push_back(turned(f, turn));
                    const std::vector<double> before = levels(city, s, at(-6.0 + 1e-4));
                    for (const double off : {0.0, 1e-9, -1e-9, -2e-6})
                    {
                        CAPTURE(district.size(), source.z, x, turn, off);
                        REQUIRE(largest_difference(levels(city, s, at(-6.0 + off)), before) < 0.01);
                        REQUIRE(largest_difference(levels(city, at(-6.0 + off), s), levels(city, at(-6.0 + 1e-4), s)) < 0.01);
                    }
                }
}
