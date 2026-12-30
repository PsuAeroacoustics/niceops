#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#include "buildings.hpp"
#include "util/constants.hpp"

using namespace niceops; // NOLINT

namespace {

Footprint box(double x0, double y0, double x1, double y1, double top)
{
    Footprint f;
    f.x = {x0, x1, x1, x0};
    f.y = {y0, y0, y1, y1};
    f.top = top;
    return f;
}

} // namespace

TEST_CASE("footprints are oriented, and their facades face out", "[buildings]")
{
    Footprint clockwise = box(0.0, 0.0, 10.0, 20.0, 15.0);
    std::reverse(clockwise.x.begin(), clockwise.x.end());
    std::reverse(clockwise.y.begin(), clockwise.y.end());
    const Buildings city({clockwise});
    REQUIRE(city.facades().size() == 4);
    const Vec3 outside(-5.0, 10.0, 2.0), outside_far(30.0, 10.0, 2.0);
    int facing = 0;
    for (const auto& facade : city.facades())
    {
        // Every point of the box is behind every facade.
        REQUIRE(facade_side(facade, Vec3(5.0, 10.0, 2.0)) < 0.0);
        REQUIRE(facade.bottom == 0.0);
        REQUIRE(facade.top == 15.0);
        if (facade_side(facade, outside) > 0.0 || facade_side(facade, outside_far) > 0.0)
            facing++;
    }
    REQUIRE(facing >= 2);
    // Four roof edges and four convex corners, every one a right angle.
    REQUIRE(city.edges().size() == 8);
    for (const auto& edge : city.edges())
        REQUIRE(edge.n == Catch::Approx(1.5).epsilon(1e-12));
}

TEST_CASE("an edge's angles run from its first face through the air", "[buildings]")
{
    const Buildings city({box(0.0, 0.0, 10.0, 10.0, 20.0)});
    for (const auto& edge : city.edges())
    {
        REQUIRE(edge.angle(edge.face0) == Catch::Approx(0.0).margin(1e-12));
        REQUIRE(edge.angle(edge.air) == Catch::Approx(pi / 2.0).epsilon(1e-12));
        // Straight away from the building is in the air, in the middle of it.
        Vec3 mid = edge.start + 0.5 * edge.length * edge.direction;
        const Vec3 center(5.0, 5.0, mid.z);
        Vec3 away = mid - center;
        away = away - away.dot(edge.direction) * edge.direction;
        if (!edge.vertical)
            away = away + Vec3(0.0, 0.0, away.horizontal_norm()); // up and out
        const double theta = edge.angle(away.normalized());
        REQUIRE(theta > 0.0);
        REQUIRE(theta < edge.n * pi);
        REQUIRE(theta == Catch::Approx(edge.n * pi / 2.0).epsilon(1e-9));
    }
}

TEST_CASE("an L-shaped footprint diffracts at its five convex corners only", "[buildings]")
{
    Footprint l;
    l.x = {0.0, 20.0, 20.0, 10.0, 10.0, 0.0};
    l.y = {0.0, 0.0, 10.0, 10.0, 20.0, 20.0};
    l.top = 12.0;
    const Buildings city({l});
    int corners = 0;
    for (const auto& edge : city.edges())
        if (edge.vertical)
        {
            corners++;
            REQUIRE(edge.n == Catch::Approx(1.5).epsilon(1e-12));
            REQUIRE(!(edge.start.x == 10.0 && edge.start.y == 10.0)); // the reentrant corner
        }
    REQUIRE(corners == 5);
    // A triangle's corners are sharper: n = 2 - angle / pi.
    Footprint triangle;
    triangle.x = {0.0, 10.0, 0.0};
    triangle.y = {0.0, 0.0, 10.0};
    triangle.top = 5.0;
    const Buildings t({triangle});
    std::vector<double> n;
    for (const auto& edge : t.edges())
        if (edge.vertical)
            n.push_back(edge.n);
    std::sort(n.begin(), n.end());
    REQUIRE(n.size() == 3);
    REQUIRE(n[0] == Catch::Approx(1.5).epsilon(1e-12));
    REQUIRE(n[1] == Catch::Approx(1.75).epsilon(1e-12));
    REQUIRE(n[2] == Catch::Approx(1.75).epsilon(1e-12));
}

TEST_CASE("blocking: through, over, touching and grazing", "[buildings]")
{
    const Buildings city({box(0.0, 0.0, 10.0, 10.0, 20.0)});
    // Straight through, below the roof.
    REQUIRE(city.blocked(Vec3(-5.0, 5.0, 5.0), Vec3(15.0, 5.0, 5.0)));
    // Over the roof.
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, 25.0), Vec3(15.0, 5.0, 25.0)));
    // In through a wall and out through the roof.
    REQUIRE(city.blocked(Vec3(-5.0, 5.0, 5.0), Vec3(15.0, 5.0, 35.0)));
    // Clipping a corner of the footprint by a metre.
    REQUIRE(city.blocked(Vec3(-1.0, 0.0, 5.0), Vec3(1.0, 2.0, 5.0)));
    // Ending on a wall, as a reflection does.
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, 5.0), Vec3(0.0, 5.0, 5.0)));
    // Starting on a roof edge and leaving into the air.
    REQUIRE(!city.blocked(Vec3(0.0, 5.0, 20.0), Vec3(-10.0, 5.0, 2.0)));
    // ... and into the building.
    REQUIRE(city.blocked(Vec3(0.0, 5.0, 20.0), Vec3(10.0, 5.0, 2.0)));
    // Grazing along a wall, and across the roof's plane.
    REQUIRE(!city.blocked(Vec3(0.0, -5.0, 5.0), Vec3(0.0, 15.0, 5.0)));
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, 20.0), Vec3(15.0, 5.0, 20.0)));
    // Through a vertex exactly.
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, 5.0), Vec3(5.0, -5.0, 5.0)));
    // Below the floor only in its mirror world.
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, -5.0), Vec3(15.0, 5.0, -5.0)));
    REQUIRE(city.blocked(Vec3(-5.0, 5.0, -5.0), Vec3(15.0, 5.0, -5.0), true));
    REQUIRE(!city.blocked(Vec3(-5.0, 5.0, -25.0), Vec3(15.0, 5.0, -25.0), true));
}

TEST_CASE("escaping to infinity", "[buildings]")
{
    const Buildings city({box(0.0, 0.0, 10.0, 10.0, 20.0), box(30.0, 0.0, 40.0, 10.0, 50.0)});
    const Vec3 street(20.0, 5.0, 1.5);
    // Up the street's axis, at any elevation.
    REQUIRE(city.escapes(street, Vec3(0.0, 1.0, 0.0)));
    REQUIRE(city.escapes(street, Vec3(0.0, 1.0, 1.0).normalized()));
    // Toward the lower building: blocked below the line over its roof edge.
    const double clear = std::atan2(20.0 - 1.5, 10.0);
    REQUIRE(!city.escapes(street, Vec3(-std::cos(clear - 0.01), 0.0, std::sin(clear - 0.01))));
    REQUIRE(city.escapes(street, Vec3(-std::cos(clear + 0.01), 0.0, std::sin(clear + 0.01))));
    // Straight up from the street, and from the roof.
    REQUIRE(city.escapes(street, Vec3(0.0, 0.0, 1.0)));
    REQUIRE(city.escapes(Vec3(5.0, 5.0, 20.0), Vec3(0.0, 0.0, 1.0)));
    // From the floor's image the mirrored buildings block too: the ray has
    // to climb from 1.5 m below the floor to clear the same roof.
    const Vec3 image(20.0, 5.0, -1.5);
    const double image_clear = std::atan2(20.0 + 1.5, 10.0);
    REQUIRE(!city.escapes(image, Vec3(-std::cos(image_clear - 0.01), 0.0, std::sin(image_clear - 0.01)), true));
    REQUIRE(city.escapes(image, Vec3(-std::cos(image_clear + 0.01), 0.0, std::sin(image_clear + 0.01)), true));
    REQUIRE(!city.escapes(image, Vec3(-1.0, 0.0, 0.05).normalized(), true));
}

TEST_CASE("bad footprints are refused", "[buildings]")
{
    Footprint two;
    two.x = {0.0, 1.0};
    two.y = {0.0, 1.0};
    two.top = 5.0;
    REQUIRE_THROWS_AS(Buildings({two}), std::invalid_argument);
    Footprint bow;
    bow.x = {0.0, 10.0, 0.0, 10.0};
    bow.y = {0.0, 10.0, 10.0, 0.0};
    bow.top = 5.0;
    REQUIRE_THROWS_AS(Buildings({bow}), std::invalid_argument);
    Footprint flat = box(0.0, 0.0, 1.0, 1.0, 0.0);
    REQUIRE_THROWS_AS(Buildings({flat}), std::invalid_argument);
}

TEST_CASE("the plan grid finds what trying everything finds", "[buildings]")
{
    // A random district: rectangles and skewed quadrilaterals of random
    // heights, some touching.
    std::mt19937 rng(11);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::vector<Footprint> footprints;
    for (int i = 0; i < 60; i++)
    {
        const double cx = 400.0 * unit(rng), cy = 400.0 * unit(rng);
        const double a = 5.0 + 30.0 * unit(rng), b = 5.0 + 30.0 * unit(rng), turn = unit(rng) * pi;
        Footprint f;
        for (int k = 0; k < 4; k++)
        {
            const double px = (k == 1 || k == 2 ? a : -a) * (0.7 + 0.3 * unit(rng));
            const double py = (k >= 2 ? b : -b) * (0.7 + 0.3 * unit(rng));
            f.x.push_back(cx + px * std::cos(turn) - py * std::sin(turn));
            f.y.push_back(cy + px * std::sin(turn) + py * std::cos(turn));
        }
        f.top = 5.0 + 45.0 * unit(rng);
        footprints.push_back(f);
    }
    const Buildings city(footprints);
    std::vector<Buildings> alone;
    for (const auto& f : city.footprints())
        alone.emplace_back(std::vector<Footprint> {f});
    auto random_point = [&](double z_low, double z_high) {
        return Vec3(-50.0 + 500.0 * unit(rng), -50.0 + 500.0 * unit(rng), z_low + (z_high - z_low) * unit(rng));
    };
    std::size_t blocked = 0, hits = 0;
    for (int trial = 0; trial < 4000; trial++)
    {
        const bool below = trial % 3 == 0;
        const Vec3 a = random_point(below ? -40.0 : 0.0, 60.0), b = random_point(0.0, 60.0);
        bool any = false;
        for (const auto& one : alone)
            any = any || one.blocked(a, b, below);
        REQUIRE(city.blocked(a, b, below) == any);
        blocked += any;

        // A rising ray, against every facade tried in turn.
        Vec3 dir = Vec3(unit(rng) - 0.5, unit(rng) - 0.5, 0.3 * unit(rng));
        dir.normalize();
        Vec3 hit;
        const std::size_t found = city.first_hit(a, dir, below, hit);
        std::size_t best = city.facades().size();
        double best_t = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < city.facades().size(); i++)
        {
            const Facade& f = city.facades()[i];
            const double side = facade_side(f, a);
            const double length = std::hypot(f.x1 - f.x0, f.y1 - f.y0);
            const double nx = -(f.y1 - f.y0) / length, ny = (f.x1 - f.x0) / length;
            const double approach = dir.x * nx + dir.y * ny;
            if (side <= Buildings::contact || approach >= 0.0)
                continue;
            const double t = side / -approach;
            const Vec3 p = a + t * dir;
            const double along = ((p.x - f.x0) * (f.x1 - f.x0) + (p.y - f.y0) * (f.y1 - f.y0)) / length;
            const double bottom = below ? -f.top : f.bottom;
            if (t < best_t && along >= -1e-9 && along <= length + 1e-9 && p.z >= bottom - 1e-9 && p.z <= f.top + 1e-9)
            {
                best = i;
                best_t = t;
            }
        }
        REQUIRE(found == best);
        hits += found < city.facades().size();
    }
    // Both kinds of answer were exercised.
    REQUIRE(blocked > 400);
    REQUIRE(blocked < 3600);
    REQUIRE(hits > 400);
}

TEST_CASE("the facades in a box are those whose cells meet the box's", "[buildings]")
{
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::vector<Footprint> footprints;
    for (int i = 0; i < 40; i++)
    {
        const double cx = 300.0 * unit(rng), cy = 300.0 * unit(rng), a = 4.0 + 20.0 * unit(rng);
        const double b = 4.0 + 20.0 * unit(rng);
        footprints.push_back(box(cx - a, cy - b, cx + a, cy + b, 10.0));
    }
    const Buildings city(footprints);
    std::vector<std::uint32_t> listed;
    std::size_t kinds[3] = {0, 0, 0};
    for (int trial = 0; trial < 3000; trial++)
    {
        // Boxes from a few metres to past the whole district, some off it.
        double x0 = -400.0 + 800.0 * unit(rng), y0 = -400.0 + 800.0 * unit(rng);
        const double size = std::pow(10.0, 3.2 * unit(rng));
        double x1 = x0 + size * unit(rng), y1 = y0 + size * unit(rng);
        if (trial % 10 == 0)
        {
            x0 = -50.0 - 100.0 * unit(rng);
            y0 = -50.0 - 100.0 * unit(rng);
            x1 = 400.0 + 100.0 * unit(rng);
            y1 = 400.0;
        }
        city.facades_in_box(x0, x1, y0, y1, listed);
        PlanGrid::Cells cells;
        const Buildings::FacadesInBox which = city.facades_in_box(x0, x1, y0, y1, cells);
        kinds[static_cast<int>(which)]++;
        std::vector<std::uint32_t> met;
        for (std::uint32_t f = 0; f < city.facades().size(); f++)
            if (which == Buildings::FacadesInBox::all
                    || (which == Buildings::FacadesInBox::cells && city.facade_cells(f).meets(cells)))
                met.push_back(f);
        REQUIRE(met == listed);
    }
    REQUIRE(kinds[0] > 100);
    REQUIRE(kinds[1] > 100);
    REQUIRE(kinds[2] > 100);
}

TEST_CASE("a courtyard is open to the sky and walled from inside", "[buildings]")
{
    Footprint block = box(0.0, 0.0, 60.0, 60.0, 15.0);
    Ring yard; // given counterclockwise; Buildings turns it clockwise
    yard.x = {20.0, 40.0, 40.0, 20.0};
    yard.y = {20.0, 20.0, 40.0, 40.0};
    block.holes.push_back(yard);
    const Buildings city({block});
    REQUIRE(city.facades().size() == 8);
    const Vec3 middle(30.0, 30.0, 1.5);
    std::size_t facing_in = 0;
    for (const auto& facade : city.facades())
        facing_in += facade_side(facade, middle) > 0.0;
    REQUIRE(facing_in == 4);
    // Four outer corners diffract; the courtyard's corners are reentrant.
    std::size_t corners = 0;
    for (const auto& edge : city.edges())
        corners += edge.vertical;
    REQUIRE(corners == 4);
    REQUIRE(city.edges().size() == 12);
    REQUIRE(city.inside(30.0, 30.0) == city.size());
    REQUIRE(city.inside(10.0, 30.0) == 0);
    REQUIRE(!city.buried(middle));
    REQUIRE(city.buried(Vec3(10.0, 30.0, 5.0)));
    // Within the courtyard, out through the block, and over its roof.
    REQUIRE(!city.blocked(Vec3(25.0, 30.0, 1.5), Vec3(35.0, 30.0, 1.5)));
    REQUIRE(city.blocked(middle, Vec3(-10.0, 30.0, 1.5)));
    REQUIRE(!city.blocked(middle, Vec3(-10.0, 30.0, 60.0)));
    REQUIRE(city.escapes(middle, Vec3(0.0, 0.0, 1.0)));
    REQUIRE(!city.escapes(middle, Vec3(-1.0, 0.0, 0.3).normalized()));
}

TEST_CASE("terraced buildings stand against each other where they share a side", "[buildings]")
{
    // A taller house and a lower one sharing the side x = 10, as OpenStreetMap
    // gives terraces: the same two vertices, run the other way.
    const Buildings unequal({box(0.0, 0.0, 10.0, 10.0, 20.0), box(10.0, 0.0, 20.0, 10.0, 12.0)});
    REQUIRE(unequal.shared_sides() == 2);
    REQUIRE(unequal.facades().size() == 7);
    std::size_t raised = 0;
    for (const auto& facade : unequal.facades())
        if (facade.x0 == 10.0 && facade.x1 == 10.0)
        {
            raised++;
            REQUIRE(facade.bottom == 12.0); // the taller house's wall above the lower roof
            REQUIRE(facade.top == 20.0);
        }
    REQUIRE(raised == 1);
    std::size_t roof = 0, corner = 0, raised_corners = 0;
    for (const auto& edge : unequal.edges())
    {
        if (!edge.vertical)
        {
            roof++;
            // The lower roof meets the taller wall there: a reentrant junction.
            REQUIRE(!(edge.start.x == 10.0 && edge.direction.x == 0.0 && edge.start.z == 12.0));
            continue;
        }
        corner++;
        if (edge.start.x == 10.0)
        {
            raised_corners++;
            REQUIRE(edge.start.z == 12.0);
            REQUIRE(edge.length == 8.0);
        }
    }
    REQUIRE(roof == 7);
    REQUIRE(corner == 6);
    REQUIRE(raised_corners == 2);
    // As tall as each other they are one block there.
    const Buildings equal({box(0.0, 0.0, 10.0, 10.0, 15.0), box(10.0, 0.0, 20.0, 10.0, 15.0)});
    REQUIRE(equal.facades().size() == 6);
    REQUIRE(equal.edges().size() == 8); // the eaves of the two are one's
    REQUIRE(equal.blocked(Vec3(-5.0, 5.0, 5.0), Vec3(25.0, 5.0, 5.0)));
    REQUIRE(equal.buried(Vec3(15.0, 5.0, 5.0)));
    REQUIRE(!equal.buried(Vec3(10.0, 5.0, 5.0) + Vec3(0.0, 5.0, 0.0) + Vec3(0.0, 0.0, 20.0)));
}

// A wall against part of another's -- a T-junction -- is split there, so the
// part they share is shared exactly: the lower (or later, as tall) building's
// facade, roof edge and corners there go, the taller's stand above the lower
// roof, and the vertices the split adds are no corners.
TEST_CASE("a wall against part of another's stands against it there", "[buildings]")
{
    // A house against the middle of a long block's north wall, as tall.
    const Buildings equal({box(0.0, 0.0, 30.0, 10.0, 10.0), box(10.0, 10.0, 20.0, 20.0, 10.0)});
    REQUIRE(equal.footprints()[0].x.size() == 6);
    REQUIRE(equal.footprints()[1].x.size() == 4);
    REQUIRE(equal.shared_sides() == 2);
    REQUIRE(equal.facades().size() == 8);
    for (const auto& facade : equal.facades())
        REQUIRE(!(facade.y0 == 10.0 && facade.y1 == 10.0 && std::min(facade.x0, facade.x1) >= 10.0
                && std::max(facade.x0, facade.x1) <= 20.0));
    std::size_t corners = 0, roofs = 0;
    for (const auto& edge : equal.edges())
    {
        if (!edge.vertical)
        {
            roofs++;
            continue;
        }
        corners++;
        // At (10, 10) and (20, 10) the walls meet reentrant: no corner there.
        REQUIRE(!(edge.start.y == 10.0 && edge.start.x > 5.0 && edge.start.x < 25.0));
    }
    REQUIRE(corners == 6);
    REQUIRE(roofs == 8);

    // The house taller: the block's wall under it goes, the house's stands
    // above the block's roof, its corners there with it.
    const Buildings taller({box(0.0, 0.0, 30.0, 10.0, 10.0), box(10.0, 10.0, 20.0, 20.0, 16.0)});
    REQUIRE(taller.facades().size() == 9);
    std::size_t raised = 0;
    for (const auto& facade : taller.facades())
        if (facade.y0 == 10.0 && facade.y1 == 10.0 && std::min(facade.x0, facade.x1) >= 10.0
                && std::max(facade.x0, facade.x1) <= 20.0)
        {
            raised++;
            REQUIRE(facade.bottom == 10.0);
            REQUIRE(facade.top == 16.0);
        }
    REQUIRE(raised == 1);
    std::size_t raised_corners = 0;
    for (const auto& edge : taller.edges())
        if (edge.vertical && edge.start.y == 10.0 && edge.start.x > 5.0 && edge.start.x < 25.0)
        {
            raised_corners++;
            REQUIRE(edge.start.z == 10.0);
            REQUIRE(edge.length == 6.0);
        }
    REQUIRE(raised_corners == 2);

    // Walls staggered along one line share their overlap.
    const Buildings staggered({box(0.0, 0.0, 10.0, 10.0, 8.0), box(5.0, 10.0, 15.0, 20.0, 8.0)});
    REQUIRE(staggered.shared_sides() == 2);
    REQUIRE(staggered.footprints()[0].x.size() == 5);
    REQUIRE(staggered.footprints()[1].x.size() == 5);

    // A building touching a wall at one vertex leaves it whole.
    Footprint diamond;
    diamond.x = {15.0, 20.0, 15.0, 10.0};
    diamond.y = {10.0, 15.0, 20.0, 15.0};
    diamond.top = 10.0;
    const Buildings touching({box(0.0, 0.0, 30.0, 10.0, 10.0), diamond});
    REQUIRE(touching.footprints()[0].x.size() == 4);
    REQUIRE(touching.shared_sides() == 0);
}

TEST_CASE("holes must lie inside their footprint, apart", "[buildings]")
{
    Footprint outside = box(0.0, 0.0, 10.0, 10.0, 5.0);
    Ring away;
    away.x = {20.0, 25.0, 25.0, 20.0};
    away.y = {0.0, 0.0, 5.0, 5.0};
    outside.holes.push_back(away);
    REQUIRE_THROWS_AS(Buildings({outside}), std::invalid_argument);
    Footprint crossing = box(0.0, 0.0, 10.0, 10.0, 5.0);
    Ring across;
    across.x = {5.0, 15.0, 15.0, 5.0};
    across.y = {2.0, 2.0, 8.0, 8.0};
    crossing.holes.push_back(across);
    REQUIRE_THROWS_AS(Buildings({crossing}), std::invalid_argument);
}

// Where an edge's line goes on (Edge::beyond): a corner standing on the floor
// and an eave running square into a taller neighbour's wall go on as their
// images, their whole lines mirrored, where the wall covers the edge's wedge
// about its end; a side a junction cut in two is one edge again; and an edge
// between two such walls goes on for ever.  Its true ends -- a roof's
// corner, an eave against a wall that stands only behind its facade -- are
// where it stops.
TEST_CASE("an edge goes on past a junction, and in its image at a wall or the floor", "[buildings]")
{
    Footprint wall = box(-400.0, -400.0, 400.0, 0.0, 300.0);
    Footprint low = box(0.0, 0.0, 10.0, 30.0, 5.0);
    const Buildings city({wall, low});
    const double inf = std::numeric_limits<double>::infinity();
    const auto find = [&](const Buildings& c, const Vec3& start, const Vec3& direction) -> const Edge& {
        for (const Edge& e : c.edges())
            if ((e.start - start).norm() < 1e-9 && (e.direction - direction).norm() < 1e-9)
                return e;
        FAIL("no edge from " << start.x << ", " << start.y << ", " << start.z);
        return c.edges().front();
    };
    // The low roof's sides run into the wall at y = 0: mirrored there.
    const Edge& side = find(city, Vec3(10.0, 0.0, 5.0), Vec3(0.0, 1.0, 0.0));
    REQUIRE(side.beyond[0] == Catch::Approx(30.0));
    REQUIRE(side.beyond[1] == 0.0);
    const Edge whole = continued(side);
    REQUIRE((whole.start - Vec3(10.0, -30.0, 5.0)).norm() < 1e-9);
    REQUIRE(whole.length == Catch::Approx(60.0));
    // A corner on the floor.
    const Edge& corner = find(city, Vec3(10.0, 30.0, 0.0), Vec3(0.0, 0.0, 1.0));
    REQUIRE(corner.beyond[0] == Catch::Approx(5.0));
    REQUIRE(corner.beyond[1] == 0.0);
    // The wall's eave, its side cut where the low roof meets its face, is whole.
    const Edge& eave = find(city, Vec3(400.0, 0.0, 300.0), Vec3(-1.0, 0.0, 0.0));
    REQUIRE(eave.length == Catch::Approx(800.0));
    REQUIRE(eave.beyond[0] == 0.0);
    REQUIRE(eave.beyond[1] == 0.0);
    // The low roof's front, its corners true ends.
    const Edge& front = find(city, Vec3(10.0, 30.0, 5.0), Vec3(-1.0, 0.0, 0.0));
    REQUIRE(front.beyond[0] == 0.0);
    REQUIRE(front.beyond[1] == 0.0);
    // A low house set back between two taller ones: its eaves go on for ever,
    // and continued() caps them.
    const Buildings row({box(-20.0, -5.0, 0.0, 35.0, 12.0), box(0.0, 0.0, 10.0, 30.0, 5.0), box(10.0, -5.0, 30.0, 35.0, 9.0)});
    const Edge& between = find(row, Vec3(10.0, 30.0, 5.0), Vec3(-1.0, 0.0, 0.0));
    REQUIRE(between.beyond[0] == inf);
    REQUIRE(between.beyond[1] == inf);
    const Edge capped = continued(between, 100.0);
    REQUIRE(capped.length == Catch::Approx(210.0));
    REQUIRE(capped.beyond[0] == inf);
    // Flush with them, the neighbours' walls stand only behind its front:
    // no image for a wave from the street, and the eave's ends are vertices.
    const Buildings flush({box(-20.0, 0.0, 0.0, 30.0, 12.0), box(0.0, 0.0, 10.0, 30.0, 5.0), box(10.0, 0.0, 30.0, 30.0, 9.0)});
    const Edge& front_flush = find(flush, Vec3(10.0, 30.0, 5.0), Vec3(-1.0, 0.0, 0.0));
    REQUIRE(front_flush.beyond[0] == 0.0);
    REQUIRE(front_flush.beyond[1] == 0.0);
    // A terrace of one height: its eaves are one, on each house in turn.
    const Buildings terrace({box(0.0, 0.0, 10.0, 8.0, 6.0), box(10.0, 0.0, 25.0, 8.0, 6.0)});
    const Edge& first = find(terrace, Vec3(0.0, 0.0, 6.0), Vec3(1.0, 0.0, 0.0));
    REQUIRE(first.length == Catch::Approx(25.0));
    REQUIRE(first.beyond[0] == 0.0);
    REQUIRE(first.beyond[1] == 0.0);
    const std::size_t e = static_cast<std::size_t>(&first - terrace.edges().data());
    REQUIRE(terrace.building_at(e, 9.0) == 0);
    REQUIRE(terrace.building_at(e, 11.0) == 1);
    for (std::size_t b : {0, 1})
        REQUIRE(std::count(terrace.edges_of(b).begin(), terrace.edges_of(b).end(), e) == 1);
}
