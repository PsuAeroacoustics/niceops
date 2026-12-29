// Footprints as maps give them -- neighbors a centimeter apart, vertices a
// centimeter out of line, buildings given twice -- read into one solid.

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "building_input.hpp"
#include "buildings.hpp"
#include "plan_grid.hpp"
#include "point_paths.hpp"
#include "util/logger.hpp"

using namespace niceops; // NOLINT

namespace {

using Points = std::vector<std::pair<double, double>>;

struct House
{
    Points points;
    double top;
};

std::string write_file(const std::string& name, const std::string& text)
{
    const auto path = (std::filesystem::temp_directory_path() / name).string();
    std::ofstream(path) << text;
    return path;
}

BuildingInput read(const std::vector<House>& houses)
{
    std::string text = "building,x,y,top\n";
    char row[128];
    for (std::size_t b = 0; b < houses.size(); b++)
        for (const auto& [x, y] : houses[b].points)
        {
            std::snprintf(row, sizeof row, "%zu,%.9f,%.9f,%.9f\n", b + 1, x, y, houses[b].top);
            text += row;
        }
    BuildingInputOptions options;
    options.units = "m";
    options.to_meters = 1.0;
    return read_buildings(write_file("niceops_footprint_cleanup.csv", text), options);
}

House box(double x0, double x1, double y0, double y1, double top)
{
    return {{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}, top};
}

// The point-source field's band levels, every wall and the floor reflecting 0.9.
std::vector<double> levels(const std::vector<Footprint>& footprints, const Vec3& source, const Vec3& microphone)
{
    const std::vector<double> bands {63.0, 125.0, 250.0, 500.0};
    const Buildings city(footprints);
    PointPathOptions options;
    options.profile_pe = false;
    const PointSourceField field(city, source, microphone, options);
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

std::size_t vertices(const BuildingInput& in)
{
    std::size_t n = 0;
    for (const Footprint& f : in.footprints)
        n += f.x.size();
    return n;
}

} // namespace

// Three houses that touch at a T-junction and one apart, a vertex in the middle
// of every side, each vertex of each house rounded on its own, as a map's are:
// the walls the houses share came a few millimeters apart or over each other,
// and sound ran between them and diffracted at every vertex.
TEST_CASE("a map's rounding leaves a terrace one solid", "[building_input][solid]")
{
    const std::vector<House> exact {box(0, 6, 0, 8, 9), box(6, 11, 0, 8, 9), box(0, 11, 8, 15.5, 9),
            box(18, 26, 1, 13, 7)};
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> off(-0.006, 0.006);
    const std::vector<Footprint> straight = read(exact).footprints;
    for (int k = 0; k < 6; k++)
    {
        std::vector<House> rounded = exact;
        for (House& house : rounded)
        {
            Points points;
            for (std::size_t i = 0; i < 4; i++)
            {
                const auto [ax, ay] = house.points[i];
                const auto [bx, by] = house.points[(i + 1) % 4];
                points.emplace_back(ax + off(rng), ay + off(rng));
                points.emplace_back(0.5 * (ax + bx) + off(rng), 0.5 * (ay + by) + off(rng));
            }
            house.points = points;
        }
        const BuildingInput in = read(rounded);
        INFO("rounding " << k);
        REQUIRE(Buildings(in.footprints).shared_sides() == 6);
        for (const Vec3& microphone : {Vec3(14, 6, 1.5), Vec3(15, 11, 1.5), Vec3(32, 7, 1.5)})
            REQUIRE(largest_difference(levels(in.footprints, Vec3(-60, 9, 5), microphone),
                            levels(straight, Vec3(-60, 9, 5), microphone))
                    < 0.5);
    }
}

// What is meant stays: an arc's vertices, a step of 20 cm, a scale model's
// corners, and a neighbor's corner on a longer wall.
TEST_CASE("cleaning footprints keeps their shape", "[building_input][solid]")
{
    House round {{}, 10.0};
    for (int i = 0; i < 24; i++)
        round.points.emplace_back(60.0 + 6.0 * std::cos(i * pi / 12.0), 6.0 * std::sin(i * pi / 12.0));
    const House step {{{0, 0}, {20, 0}, {20, 8}, {10, 8}, {10, 8.2}, {0, 8.2}}, 10.0};
    const House behind = box(4, 12, -8, 0, 8.0);
    const BuildingInput in = read({round, step, behind});
    REQUIRE(in.footprints[0].x.size() == 24);
    REQUIRE(in.footprints[1].x.size() == 6);
    REQUIRE(in.footprints[2].x.size() == 4);

    // At 1/50 a step of 20 cm is 4 mm, and two houses 30 cm apart stand 6 mm
    // apart.
    std::vector<House> model {step, box(4, 12, -8, -0.3, 8.0)};
    for (House& house : model)
    {
        house.top /= 50.0;
        for (auto& [x, y] : house.points)
        {
            x /= 50.0;
            y /= 50.0;
        }
    }
    const BuildingInput small = read(model);
    REQUIRE(small.footprints[0].x.size() == 6);
    REQUIRE(Buildings(small.footprints).shared_sides() == 0);

    // A fine arc sheds vertices, none of them farther than 5 cm from what is
    // left.
    House fine {{}, 10.0};
    for (int i = 0; i < 180; i++)
        fine.points.emplace_back(8.0 * std::cos(i * pi / 90.0), 8.0 * std::sin(i * pi / 90.0));
    const Footprint kept = read({fine}).footprints[0];
    REQUIRE(kept.x.size() < 60);
    for (const auto& [x, y] : fine.points)
    {
        double least = 1e9;
        for (std::size_t i = 0, n = kept.x.size(); i < n; i++)
        {
            const double ax = kept.x[i], ay = kept.y[i], dx = kept.x[(i + 1) % n] - ax, dy = kept.y[(i + 1) % n] - ay;
            const double t = std::clamp(((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy), 0.0, 1.0);
            least = std::min(least, std::hypot(x - ax - t * dx, y - ay - t * dy));
        }
        REQUIRE(least <= 0.05 + 1e-9);
    }
}

// The districts in the repository are clean already, and stay as they are.
TEST_CASE("the shipped districts are read as given", "[building_input][solid]")
{
    std::size_t read_any = 0;
    for (const auto& entry : std::filesystem::directory_iterator("tests/data"))
    {
        const std::string name = entry.path().filename().string();
        if (entry.path().extension() != ".csv")
            continue;
        const LabeledCsv csv = read_labeled_csv(entry.path().string());
        if (csv.column({"building"}) == LabeledCsv::npos || csv.column({"top", "top_ft", "top_m"}) == LabeledCsv::npos)
            continue;
        BuildingInputOptions options;
        options.units = "m"; // each as if in meters: only shapes matter here
        options.to_meters = 1.0;
        if (csv.column({"top_ft"}) != LabeledCsv::npos)
            options.units = "ft";
        INFO(name);
        BuildingInput in;
        try
        {
            in = read_buildings(entry.path().string(), options);
        }
        catch (const std::exception& e)
        {
            const std::string what = e.what();
            REQUIRE(what.find("overlap") == std::string::npos);
            continue;
        }
        REQUIRE(vertices(in) == csv.rows.size());
        read_any++;
    }
    REQUIRE(read_any >= 5);
}

// A building within another no lower adds nothing to the solid, but doubled
// its walls and edges.
TEST_CASE("a building within another is left out", "[building_input][solid]")
{
    const House block = box(0, 20, 0, 12, 9), other = box(30, 40, 0, 12, 7);
    const Vec3 source(-50, 4, 3), microphone(25, 7, 1.5);
    const BuildingInput alone = read({block, other});
    REQUIRE(alone.footprints.size() == 2);
    const std::vector<double> clean = levels(alone.footprints, source, microphone);
    // Given twice; a part along one side, as high and lower; a part inside.
    for (const House& part : {block, box(0, 8, 0, 5, 9), box(0, 8, 0, 5, 6), box(3, 8, 2, 5, 6)})
    {
        const std::size_t before = Logger::instance().warning_count();
        const BuildingInput in = read({block, part, other});
        REQUIRE(in.ids == std::vector<std::string> {"1", "3"});
        REQUIRE(in.absorption.size() == 2);
        REQUIRE(in.relief.size() == 2);
        REQUIRE(largest_difference(levels(in.footprints, source, microphone), clean) < 1e-9);
        REQUIRE(Logger::instance().warning_count() == before + 1);
    }
    // The larger given last.
    REQUIRE(read({box(3, 8, 2, 5, 6), other, block}).ids == std::vector<std::string> {"2", "3"});

    // Touching at a side, a corner, or a hair apart is no overlap.
    REQUIRE(read({block, box(20, 28, 3, 15, 9), box(-9, 0, 12, 20, 5), box(20.005, 25, -8, 2.997, 4)}).ids.size() == 4);
}

// Maps draw a tower inside the outline of the block it stands on, and houses
// over their neighbors' walls.  The lower is cut round the higher, one solid:
// the same levels as the ground divided by hand.
TEST_CASE("the lower of two buildings that overlap is cut round the higher", "[building_input][solid]")
{
    const Vec3 source(-50, 4, 3), microphone(25, 7, 1.5), behind(9, 30, 1.5);
    const House block = box(0, 20, 0, 12, 6);
    struct Case
    {
        const char* what;
        std::vector<House> given, divided;
        std::vector<std::string> ids; // read as
    };
    const std::vector<Case> cases {
            {"a tower inside", {block, box(5, 9, 3, 8, 15)},
                    {box(0, 20, 0, 3, 6), box(0, 20, 8, 12, 6), box(0, 5, 3, 8, 6), box(9, 20, 3, 8, 6),
                            box(5, 9, 3, 8, 15)},
                    {"1", "2"}},
            {"a tower on the front, given first", {box(5, 9, 0, 8, 15), block},
                    {box(0, 5, 0, 12, 6), box(9, 20, 0, 12, 6), box(5, 9, 8, 12, 6), box(5, 9, 0, 8, 15)}, {"1", "2"}},
            {"a tower across the block", {block, box(5, 9, -2, 14, 15)},
                    {box(0, 5, 0, 12, 6), box(9, 20, 0, 12, 6), box(5, 9, -2, 14, 15)}, {"1", "1", "2"}},
            {"over a corner", {block, box(15, 28, 5, 20, 9)},
                    {box(0, 15, 0, 12, 6), box(15, 20, 0, 5, 6), box(15, 28, 5, 20, 9)}, {"1", "2"}},
            {"as high as each other", {block, box(15, 28, 5, 20, 6)},
                    {box(0, 20, 0, 12, 6), box(20, 28, 5, 12, 6), box(15, 28, 12, 20, 6)}, {"1", "2"}},
            {"a tower on a tower", {block, box(3, 12, 2, 9, 10), box(5, 9, 4, 11, 15)},
                    {box(0, 20, 0, 2, 6), box(0, 3, 2, 12, 6), box(12, 20, 2, 12, 6), box(3, 5, 9, 12, 6),
                            box(9, 12, 9, 12, 6), box(5, 9, 11, 12, 6), box(3, 12, 2, 4, 10), box(3, 5, 4, 9, 10),
                            box(9, 12, 4, 9, 10), box(5, 9, 4, 11, 15)},
                    {"1", "2", "3"}},
            {"a neighbor 4 cm over the wall", {block, box(19.96, 28, 0, 12, 9)},
                    {box(0, 19.96, 0, 12, 6), box(19.96, 28, 0, 12, 9)}, {"1", "2"}},
            {"a rim no wider than a wall's error", {block, box(0.04, 19.96, 0.04, 11.96, 9)},
                    {box(0.04, 19.96, 0.04, 11.96, 9)}, {"2"}}};
    for (const Case& c : cases)
        for (const double angle : {0.0, 0.7})
        {
            const auto turned = [&](std::vector<House> houses) {
                for (House& house : houses)
                    for (auto& [x, y] : house.points)
                        std::tie(x, y) = std::pair(x * std::cos(angle) - y * std::sin(angle),
                                x * std::sin(angle) + y * std::cos(angle));
                return houses;
            };
            INFO(c.what << ", turned by " << angle);
            const std::size_t before = Logger::instance().warning_count();
            const BuildingInput in = read(turned(c.given)), hand = read(turned(c.divided));
            CHECK(Logger::instance().warning_count() == before + 1);
            CHECK(in.ids == c.ids);
            CHECK(in.absorption.size() == in.footprints.size());
            CHECK(in.relief.size() == in.footprints.size());
            CHECK(overlapping_footprints(in.footprints).crossing.empty());
            for (const Vec3& at : {microphone, behind})
                CHECK(largest_difference(levels(in.footprints, source, at), levels(hand.footprints, source, at))
                        < 1e-4);
        }
}

// Where the outlines will not divide, the district still runs, with a warning
// that names them.
TEST_CASE("overlaps that cannot be cut are left with a warning", "[building_input][solid]")
{
    // A tower's corner on the block's front from inside: the block round it
    // would touch itself there.
    const std::size_t before = Logger::instance().warning_count();
    const BuildingInput in = read({box(0, 20, 0, 12, 6), {{{10, 0}, {13, 3}, {10, 6}, {7, 3}}, 15}});
    REQUIRE(in.ids.size() == 2);
    REQUIRE(Logger::instance().warning_count() == before + 1);
    for (double level : levels(in.footprints, Vec3(-50, 4, 3), Vec3(25, 7, 1.5)))
        REQUIRE(std::isfinite(level));
    // Two gables across each other, neither the higher.  (A tower on one's
    // slope cuts it, and what is left keeps its planes and its own top.)
    Footprint a, b;
    a.x = {0, 20, 20, 0};
    a.y = {0, 0, 8, 8};
    a.roof = {{0.0, 0.8, 5.0}, {0.0, -0.8, 11.4}};
    a.top = roof_top(a);
    b.x = {6, 14, 14, 6};
    b.y = {-6, -6, 14, 14};
    b.roof = {{0.8, 0.0, 0.2}, {-0.8, 0.0, 16.2}};
    b.top = roof_top(b);
    std::vector<Footprint> gables {a, b};
    const Cuts cuts = cut_overlaps(gables, {{0, 1}});
    REQUIRE(cuts.cut.empty());
    REQUIRE(cuts.left.size() == 1);
    REQUIRE(gables.size() == 2);

    Footprint tower;
    tower.x = {-1, 21, 21, -1};
    tower.y = {3, 3, 9, 9};
    tower.top = 15.0;
    std::vector<Footprint> on_slope {a, tower};
    REQUIRE(cut_overlaps(on_slope, {{0, 1}}).left.empty());
    REQUIRE(on_slope.size() == 2);
    REQUIRE(on_slope[0].top == Catch::Approx(7.4));
    Footprint half = a;
    half.y = {0, 0, 3, 3};
    half.top = 7.4;
    REQUIRE(largest_difference(levels(on_slope, Vec3(-20, -40, 3), Vec3(30, 20, 1.5)),
                    levels({half, tower}, Vec3(-20, -40, 3), Vec3(30, 20, 1.5)))
            < 1e-6);
}

TEST_CASE("a round building draws a warning", "[building_input][solid]")
{
    const auto drawn = [](int sides, bool half) {
        House house;
        house.top = 9;
        const int corners = half ? sides / 2 + 1 : sides;
        for (int i = 0; i < corners; i++)
            house.points.emplace_back(8 * std::cos(2 * pi * i / sides), 8 * std::sin(2 * pi * i / sides));
        if (half) // a hall behind the half round
            for (const auto& corner : {std::pair(-8.0, -20.0), std::pair(8.0, -20.0)})
                house.points.push_back(corner);
        return house;
    };
    const auto warned = [&](const House& house) {
        const std::size_t before = Logger::instance().warning_count();
        read({house});
        return Logger::instance().warning_count() - before;
    };
    CHECK(warned(drawn(8, false)) == 0);
    CHECK(warned(drawn(24, false)) == 1);
    CHECK(warned(drawn(24, true)) == 1);
    CHECK(warned({{{0, 0}, {20, 0}, {20, 9}, {19, 11}, {17, 12}, {0, 12}}, 9}) == 0); // a rounded corner
}

TEST_CASE("a building far from every other draws a warning", "[building_input][solid]")
{
    const std::size_t before = Logger::instance().warning_count();
    REQUIRE(read({box(0, 10, 0, 10, 8)}).ids.size() == 1);
    REQUIRE(read({box(0, 10, 0, 10, 8), box(3000, 3010, 0, 10, 8)}).ids.size() == 2);
    REQUIRE(Logger::instance().warning_count() == before);
    REQUIRE(read({box(0, 10, 0, 10, 8), box(30, 40, 0, 10, 8), box(100000, 100010, 0, 10, 8)}).ids.size() == 3);
    REQUIRE(Logger::instance().warning_count() == before + 1);
}

// One item far from the rest: the cells grow, and memory does not.
TEST_CASE("the plan grid's cells are few however far its items lie", "[buildings][plan_grid]")
{
    std::vector<double> boxes;
    for (int i = 0; i < 5; i++)
    {
        const double at = i < 4 ? 20.0 * i : 30000.0;
        boxes.insert(boxes.end(), {at, at + 10.0, at, at + 10.0});
    }
    const PlanGrid grid(boxes, 15.0);
    REQUIRE(grid.cell_count() <= 4096);
    for (std::uint32_t i = 0; i < 5; i++)
    {
        bool found = false;
        grid.box(boxes[4 * i], boxes[4 * i + 1], boxes[4 * i + 2], boxes[4 * i + 3],
                [&](const std::uint32_t* first, const std::uint32_t* last) {
                    found = found || std::find(first, last, i) != last;
                });
        REQUIRE(found);
    }
    // Near one another, the cells asked for.
    boxes.resize(16);
    REQUIRE(PlanGrid(boxes, 15.0).cell_count() == 49);
}
