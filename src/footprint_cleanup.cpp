#include "footprint_cleanup.hpp"
#include "util/constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>

#include "plan_grid.hpp"

namespace niceops {

namespace {

// Points by cell of the plane, for finding those within `cell` of another.
class PointHash
{
public:
    explicit PointHash(double cell)
        : cell_(cell)
    {
    }
    void insert(double x, double y, std::size_t item)
    {
        cells_[key(column(x), column(y))].push_back(item);
    }
    // visit(item) for the items of the cells about (x, y): every one within
    // `cell` of it, and some farther off.
    template <typename Visit>
    void about(double x, double y, Visit visit) const
    {
        for (std::int64_t i = column(x) - 1; i <= column(x) + 1; i++)
            for (std::int64_t j = column(y) - 1; j <= column(y) + 1; j++)
                if (const auto found = cells_.find(key(i, j)); found != cells_.end())
                    for (const std::size_t item : found->second)
                        visit(item);
    }

private:
    std::int64_t column(double v) const
    {
        return static_cast<std::int64_t>(std::floor(v / cell_));
    }
    static std::uint64_t key(std::int64_t i, std::int64_t j)
    {
        return (static_cast<std::uint64_t>(i) * 73856093u) ^ (static_cast<std::uint64_t>(j) * 19349663u);
    }
    double cell_;
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;
};

// fn(x, y) for each ring of a footprint, the outline first.
template <typename F, typename Fn>
void for_rings(F& f, Fn fn)
{
    fn(f.x, f.y);
    for (auto& hole : f.holes)
        fn(hole.x, hole.y);
}

struct Box
{
    double x0, x1, y0, y1;
    double shorter() const
    {
        return std::min(x1 - x0, y1 - y0);
    }
};
Box box_of(const Footprint& f)
{
    if (f.x.empty() || f.y.empty())
        return {0.0, 0.0, 0.0, 0.0};
    const auto [x0, x1] = std::minmax_element(f.x.begin(), f.x.end());
    const auto [y0, y1] = std::minmax_element(f.y.begin(), f.y.end());
    return {*x0, *x1, *y0, *y1};
}

double distance(double px, double py, double ax, double ay, double bx, double by, double* along = nullptr)
{
    const double dx = bx - ax, dy = by - ay, l2 = dx * dx + dy * dy;
    const double t = l2 > 0.0 ? std::clamp(((px - ax) * dx + (py - ay) * dy) / l2, 0.0, 1.0) : 0.0;
    if (along != nullptr)
        *along = t;
    return std::hypot(px - (ax + t * dx), py - (ay + t * dy));
}

bool in_ring(const std::vector<double>& x, const std::vector<double>& y, double px, double py)
{
    bool in = false;
    for (std::size_t i = 0, n = x.size(), h = n - 1; i < n; h = i++)
        if ((y[i] > py) != (y[h] > py) && px < x[h] + (py - y[h]) * (x[i] - x[h]) / (y[i] - y[h]))
            in = !in;
    return in;
}

bool in_footprint(const Footprint& f, double px, double py)
{
    return in_ring(f.x, f.y, px, py)
            && std::none_of(f.holes.begin(), f.holes.end(), [&](const Ring& h) { return in_ring(h.x, h.y, px, py); });
}

// The footprints' outlines by the places their vertices are at, so that what
// buildings share moves for all of them.
class Outlines
{
public:
    explicit Outlines(const std::vector<Footprint>& footprints)
    {
        std::map<std::array<double, 2>, std::size_t> at;
        std::vector<double> boxes;
        double total = 0.0;
        for (std::size_t b = 0; b < footprints.size(); b++)
            for_rings(footprints[b], [&](const std::vector<double>& x, const std::vector<double>& y) {
                const std::size_t n = std::min(x.size(), y.size());
                std::vector<std::size_t> ring;
                for (std::size_t i = 0; i < n; i++)
                {
                    const auto [found, fresh] = at.try_emplace({x[i], y[i]}, places_.size());
                    if (fresh)
                        places_.push_back({x[i], y[i], {}});
                    ring.push_back(found->second);
                    own(ring.back(), b);
                }
                for (std::size_t i = 0; i < n; i++)
                {
                    const std::size_t j = (i + 1) % n;
                    sides_.push_back({b, {ring[i], ring[j]}});
                    boxes.insert(boxes.end(), {std::min(x[i], x[j]) - margin, std::max(x[i], x[j]) + margin,
                                                      std::min(y[i], y[j]) - margin, std::max(y[i], y[j]) + margin});
                    total += std::hypot(x[j] - x[i], y[j] - y[i]);
                }
            });
        if (!sides_.empty())
            grid_ = PlanGrid(boxes, std::max(1.0, total / static_cast<double>(sides_.size())));
    }

    // Moves each vertex onto the sides of other buildings within reach[b], one
    // by one, and gives the side that vertex: whatever moves either later
    // takes both along.  Returns the number moved.
    std::size_t settle(const std::vector<double>& reach)
    {
        std::size_t moved = 0;
        for (std::size_t k = 0; k < places_.size(); k++)
        {
            double largest = 0.0;
            for (;;)
            {
                const Place& p = places_[k];
                double own_reach = std::numeric_limits<double>::infinity();
                for (const std::size_t b : p.buildings)
                    own_reach = std::min(own_reach, reach[b]);
                double least = std::numeric_limits<double>::infinity(), to = 0.0;
                std::size_t side = sides_.size(), piece = 0;
                about(p.x, p.y, [&](std::size_t s) {
                    if (owns(k, sides_[s].building))
                        return;
                    const std::vector<std::size_t>& points = sides_[s].points;
                    for (std::size_t i = 0; i + 1 < points.size(); i++)
                    {
                        double t;
                        const double d = off(k, points[i], points[i + 1], &t);
                        if (d <= std::min(own_reach, reach[sides_[s].building]) && d < least && t > 0.0 && t < 1.0)
                        {
                            least = d;
                            to = t;
                            side = s;
                            piece = i;
                        }
                    }
                });
                if (side == sides_.size())
                    break;
                std::vector<std::size_t>& points = sides_[side].points;
                move(k, points[piece], points[piece + 1], to);
                points.insert(points.begin() + static_cast<std::ptrdiff_t>(piece) + 1, k);
                own(k, sides_[side].building);
                largest = std::max(largest, least);
            }
            moved += largest > Buildings::contact;
        }
        return moved;
    }

    // Brings walls drawn out of line into it: each run of vertices, one after
    // another along the buildings' sides, onto the line between the run's ends
    // where all of it is within `tolerance` (by building) of that line, or in
    // two parts at the vertex farthest off.  Returns the number moved.
    std::size_t straighten(const std::vector<double>& tolerance);

    // The outlines as they now are, without the vertices a ring does not need:
    // those in line, and copies of the one before.
    void write(std::vector<Footprint>& footprints) const
    {
        std::size_t side = 0;
        for (Footprint& f : footprints)
            for_rings(f, [&](std::vector<double>& x, std::vector<double>& y) {
                std::vector<std::size_t> ring;
                for (std::size_t i = 0, n = std::min(x.size(), y.size()); i < n; i++, side++)
                    ring.insert(ring.end(), sides_[side].points.begin(), sides_[side].points.end() - 1);
                for (std::size_t i = 0; i < ring.size() && ring.size() > 3;)
                {
                    const std::size_t n = ring.size();
                    if (off(ring[i], ring[(i + n - 1) % n], ring[(i + 1) % n]) > 0.1 * Buildings::contact)
                        i++;
                    else
                        ring.erase(ring.begin() + static_cast<std::ptrdiff_t>(i));
                }
                x.clear();
                y.clear();
                for (const std::size_t k : ring)
                {
                    x.push_back(places_[k].x);
                    y.push_back(places_[k].y);
                }
            });
    }

private:
    // How far a side may have come from where the grid has it (m).
    static constexpr double margin = 2.0 * line_tolerance;

    struct Place
    {
        double x, y;
        std::vector<std::size_t> buildings;
    };
    // From one vertex to the next, and other buildings' vertices on it.
    struct Side
    {
        std::size_t building;
        std::vector<std::size_t> points;
    };

    void own(std::size_t k, std::size_t building)
    {
        if (!owns(k, building))
            places_[k].buildings.push_back(building);
    }
    bool owns(std::size_t k, std::size_t building) const
    {
        const std::vector<std::size_t>& all = places_[k].buildings;
        return std::find(all.begin(), all.end(), building) != all.end();
    }
    // Place k's distance from the segment from a to b, and where along it.
    double off(std::size_t k, std::size_t a, std::size_t b, double* along = nullptr) const
    {
        return distance(places_[k].x, places_[k].y, places_[a].x, places_[a].y, places_[b].x, places_[b].y, along);
    }
    void move(std::size_t k, std::size_t a, std::size_t b, double t)
    {
        const Place &p = places_[a], &q = places_[b];
        places_[k].x = p.x + t * (q.x - p.x);
        places_[k].y = p.y + t * (q.y - p.y);
    }
    // visit(side) for those that may come within `margin` of (x, y).
    template <typename Visit>
    void about(double x, double y, Visit visit) const
    {
        grid_.walk(x, y, 0.0, 0.0, 0.0, [&](const std::uint32_t* first, const std::uint32_t* last, double) {
            for (const std::uint32_t* i = first; i != last; i++)
                visit(*i);
            return false;
        });
    }

    std::vector<Place> places_;
    std::vector<Side> sides_; // ring by ring, in the footprints' order
    PlanGrid grid_;
};

std::size_t Outlines::straighten(const std::vector<double>& tolerance)
{
    const std::size_t n = places_.size(), none = n;
    // Each place's neighbors along the sides.
    std::vector<std::vector<std::size_t>> beside(n);
    const auto link = [&](std::size_t a, std::size_t b) {
        if (a != b && std::find(beside[a].begin(), beside[a].end(), b) == beside[a].end())
            beside[a].push_back(b);
    };
    for (const Side& s : sides_)
        for (std::size_t i = 0; i + 1 < s.points.size(); i++)
        {
            link(s.points[i], s.points[i + 1]);
            link(s.points[i + 1], s.points[i]);
        }

    // The two neighbors each lies between, near their line: where only one
    // pair is so (a crossing of two walls stays put), and no other building
    // stands a gap away that a move could close.
    std::vector<double> limit(n, line_tolerance);
    std::vector<std::array<std::size_t, 2>> between(n, {none, none});
    for (std::size_t k = 0; k < n; k++)
    {
        for (const std::size_t b : places_[k].buildings)
            limit[k] = std::min(limit[k], tolerance[b]);
        std::size_t pairs = 0;
        for (std::size_t i = 0; i < beside[k].size(); i++)
            for (std::size_t j = i + 1; j < beside[k].size(); j++)
                if (off(k, beside[k][i], beside[k][j]) <= limit[k])
                {
                    between[k] = {beside[k][i], beside[k][j]};
                    pairs++;
                }
        bool stays = pairs != 1;
        if (!stays)
            about(places_[k].x, places_[k].y, [&](std::size_t s) {
                const std::vector<std::size_t>& points = sides_[s].points;
                for (std::size_t i = 0; i + 1 < points.size() && !stays && !owns(k, sides_[s].building); i++)
                    stays = off(k, points[i], points[i + 1]) < line_tolerance;
            });
        if (stays)
            between[k] = {none, none};
    }

    // The places from `from` on past `through` as far as they lie in line.
    const auto follow = [&](std::size_t from, std::size_t through) {
        std::vector<std::size_t> run {from};
        while (run.size() < n + 1)
        {
            const std::size_t last = run.back();
            run.push_back(through);
            const auto& [a, b] = between[through];
            if (through == run.front() || a == none || (a != last && b != last))
                break;
            through = a == last ? b : a;
        }
        return run;
    };
    std::size_t moved = 0;
    const auto align = [&](const std::vector<std::size_t>& run) {
        // Parts still to judge, by their ends' places in the run.
        std::vector<std::array<std::size_t, 2>> parts {{0, run.size() - 1}};
        while (!parts.empty())
        {
            const auto [first, last] = parts.back();
            parts.pop_back();
            std::size_t worst = first;
            double most = 1.0;
            for (std::size_t i = first + 1; i < last; i++)
                if (const double d = off(run[i], run[first], run[last]) / limit[run[i]]; d > most)
                {
                    most = d;
                    worst = i;
                }
            if (worst != first)
            {
                parts.push_back({first, worst});
                parts.push_back({worst, last});
                continue;
            }
            // In their order along the line, whatever a step's depth did.
            double reached = 0.0;
            for (std::size_t i = first + 1; i < last; i++)
            {
                double t;
                moved += off(run[i], run[first], run[last], &t) > Buildings::contact;
                reached = std::max(reached, t);
                move(run[i], run[first], run[last], reached);
            }
        }
    };
    std::vector<char> seen(n, 0);
    std::vector<std::vector<std::size_t>> runs;
    for (std::size_t k = 0; k < n; k++)
    {
        if (seen[k] || between[k][0] == none)
            continue;
        // Back to where the line begins, then all along it.
        std::vector<std::size_t> run = follow(k, between[k][0]);
        if (run.back() != k)
            run = follow(run.back(), run[run.size() - 2]);
        // The run's own, not its ends, which another may pass through.
        for (std::size_t i = 1; i + 1 < run.size(); i++)
            seen[run[i]] = 1;
        if (run.front() != run.back())
        {
            runs.push_back(std::move(run));
            continue;
        }
        // All round a building with no corner: in halves.
        const auto half = static_cast<std::ptrdiff_t>(run.size() / 2);
        align({run.begin(), run.begin() + half + 1});
        align({run.begin() + half, run.end()});
    }
    // A party wall that ends on a front follows it, so a run waits for those
    // its ends lie within.
    std::vector<char> waits(n, 0);
    for (const std::vector<std::size_t>& run : runs)
        for (std::size_t i = 1; i + 1 < run.size(); i++)
            waits[run[i]] = 1;
    while (!runs.empty())
    {
        auto ready = std::stable_partition(runs.begin(), runs.end(), [&](const std::vector<std::size_t>& run) {
            return waits[run.front()] || waits[run.back()];
        });
        if (ready == runs.end())
            ready = runs.begin(); // each on another, all round
        for (auto run = ready; run != runs.end(); ++run)
        {
            align(*run);
            for (std::size_t i = 1; i + 1 < run->size(); i++)
                waits[(*run)[i]] = 0;
        }
        runs.erase(ready, runs.end());
    }
    return moved;
}

struct Point2
{
    double x, y;
};

// Positive counterclockwise.
double signed_area(const std::vector<double>& x, const std::vector<double>& y)
{
    double sum = 0.0;
    for (std::size_t i = 0, n = x.size(); i < n; i++)
        sum += (x[i] - x[0]) * (y[(i + 1) % n] - y[0]) - (x[(i + 1) % n] - x[0]) * (y[i] - y[0]);
    return 0.5 * sum;
}

double perimeter(const Footprint& f)
{
    double sum = 0.0;
    for_rings(f, [&](const std::vector<double>& x, const std::vector<double>& y) {
        for (std::size_t i = 0, n = x.size(); i < n; i++)
            sum += std::hypot(x[(i + 1) % n] - x[i], y[(i + 1) % n] - y[i]);
    });
    return sum;
}

// The parts of `f`'s sides between where `other`'s cross or meet them: the
// middle of each, and a point `depth` into f from there; visit(middle, in).
template <typename Visit>
void side_pieces(const Footprint& f, const Footprint& other, double depth, const Visit& visit)
{
    std::vector<double> cuts;
    const auto one = [&](const std::vector<double>& x, const std::vector<double>& y) {
        for (std::size_t i = 0, n = x.size(); i < n; i++)
        {
            const std::size_t j = (i + 1) % n;
            const double dx = x[j] - x[i], dy = y[j] - y[i], length = std::hypot(dx, dy);
            if (!(length > 2.0 * depth))
                continue;
            cuts.assign({0.0, 1.0});
            const auto cross = [&](const std::vector<double>& ox, const std::vector<double>& oy) {
                for (std::size_t k = 0, m = ox.size(); k < m; k++)
                {
                    const std::size_t l = (k + 1) % m;
                    const double ex = ox[l] - ox[k], ey = oy[l] - oy[k], denominator = dx * ey - dy * ex;
                    if (denominator == 0.0)
                        continue;
                    const double px = ox[k] - x[i], py = oy[k] - y[i];
                    const double t = (px * ey - py * ex) / denominator, s = (px * dy - py * dx) / denominator;
                    if (t > 0.0 && t < 1.0 && s >= -1e-9 && s <= 1.0 + 1e-9)
                        cuts.push_back(t);
                }
            };
            cross(other.x, other.y);
            for (const Ring& h : other.holes)
                cross(h.x, h.y);
            std::sort(cuts.begin(), cuts.end());
            for (std::size_t k = 0; k + 1 < cuts.size(); k++)
            {
                if (!((cuts[k + 1] - cuts[k]) * length > 2.0 * depth))
                    continue;
                const double t = 0.5 * (cuts[k] + cuts[k + 1]);
                const Point2 middle {x[i] + t * dx, y[i] + t * dy};
                const Point2 left {middle.x - depth * dy / length, middle.y + depth * dx / length};
                const Point2 right {middle.x + depth * dy / length, middle.y - depth * dx / length};
                visit(middle, in_footprint(f, left.x, left.y) ? left : right);
            }
        }
    };
    one(f.x, f.y);
    for (const Ring& h : f.holes)
        one(h.x, h.y);
}

// Two footprints' sides cut where they meet, on one set of points: every side
// of either is a chain of directed pieces, its solid on the left, and what the
// two share is the same pieces.
class Overlay
{
public:
    Overlay(const Footprint& f, const Footprint& g)
        : f_(f)
        , g_(g)
    {
        // g's own points first: f takes them where the two agree.
        for (const Footprint* p : {&g, &f})
            each_side(*p, [&](double ax, double ay, double, double) { point(ax, ay); });
        each_side(f, [&](double ax, double ay, double bx, double by) {
            each_side(g, [&](double cx, double cy, double dx, double dy) {
                const double ux = bx - ax, uy = by - ay, vx = dx - cx, vy = dy - cy, det = ux * vy - uy * vx;
                if (std::abs(det) <= 1e-12 * std::hypot(ux, uy) * std::hypot(vx, vy))
                    return;
                const double t = ((cx - ax) * vy - (cy - ay) * vx) / det, s = ((cx - ax) * uy - (cy - ay) * ux) / det;
                if (t > 0.0 && t < 1.0 && s > 0.0 && s < 1.0)
                    point(cx + s * vx, cy + s * vy);
            });
        });
        pieces(f, of_f_);
        pieces(g, of_g_);
    }

    // The rings of f without g, the solid on their left; empty optional where
    // a ring does not close.
    std::optional<std::vector<Ring>> difference() const
    {
        return rings(of_f_, of_g_, g_, f_);
    }
    // And of g without f.
    std::optional<std::vector<Ring>> reverse_difference() const
    {
        return rings(of_g_, of_f_, f_, g_);
    }

private:
    using Piece = std::pair<std::size_t, std::size_t>;

    template <typename Fn>
    static void each_side(const Footprint& f, Fn fn)
    {
        bool outer = true;
        for_rings(f, [&](const std::vector<double>& x, const std::vector<double>& y) {
            const std::size_t n = x.size();
            const bool forward = (signed_area(x, y) > 0.0) == outer;
            outer = false;
            for (std::size_t i = 0; i < n; i++)
            {
                const std::size_t j = (i + 1) % n;
                if (forward)
                    fn(x[i], y[i], x[j], y[j]);
                else
                    fn(x[j], y[j], x[i], y[i]);
            }
        });
    }
    std::size_t point(double x, double y)
    {
        for (std::size_t k = 0; k < points_.size(); k++)
            if (std::hypot(points_[k].x - x, points_[k].y - y) < Buildings::contact)
                return k;
        points_.push_back({x, y});
        return points_.size() - 1;
    }
    void pieces(const Footprint& f, std::set<Piece>& out)
    {
        each_side(f, [&](double ax, double ay, double bx, double by) {
            std::vector<std::pair<double, std::size_t>> on;
            const std::size_t a = point(ax, ay), b = point(bx, by);
            for (std::size_t k = 0; k < points_.size(); k++)
            {
                double t;
                if (k != a && k != b && distance(points_[k].x, points_[k].y, ax, ay, bx, by, &t) < Buildings::contact)
                    on.emplace_back(t, k);
            }
            on.emplace_back(-1.0, a);
            on.emplace_back(2.0, b);
            std::sort(on.begin(), on.end());
            for (std::size_t i = 0; i + 1 < on.size(); i++)
                if (on[i].second != on[i + 1].second)
                    out.insert({on[i].second, on[i + 1].second});
        });
    }
    // The outline of `mine`'s solid, `own`, without that of `others`.
    std::optional<std::vector<Ring>> rings(const std::set<Piece>& mine, const std::set<Piece>& others,
            const Footprint& other, const Footprint& own) const
    {
        const auto inside = [&](const Footprint& f, const Piece& p) {
            const Point2 &a = points_[p.first], &b = points_[p.second];
            return in_footprint(f, 0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
        };
        std::map<std::size_t, std::vector<std::size_t>> leaving;
        std::size_t left = 0;
        const auto keep = [&](std::size_t a, std::size_t b) {
            leaving[a].push_back(b);
            left++;
        };
        for (const Piece& p : mine)
        {
            if (others.count(p) != 0)
                continue;
            if (others.count({p.second, p.first}) != 0 || !inside(other, p))
                keep(p.first, p.second);
        }
        for (const Piece& p : others)
            if (mine.count(p) == 0 && mine.count({p.second, p.first}) == 0 && inside(own, p))
                keep(p.second, p.first);
        std::vector<Ring> out;
        while (left > 0)
        {
            std::size_t from = leaving.begin()->first, at = leaving.begin()->second.back();
            const std::size_t first = from;
            leaving.begin()->second.pop_back();
            left--;
            Ring ring;
            ring.x.push_back(points_[from].x);
            ring.y.push_back(points_[from].y);
            while (at != first)
            {
                ring.x.push_back(points_[at].x);
                ring.y.push_back(points_[at].y);
                const auto next = leaving.find(at);
                // Two rings through one point: not one of Buildings' outlines.
                if (next == leaving.end() || next->second.size() != 1)
                    return std::nullopt;
                from = at;
                at = next->second.back();
                leaving.erase(next);
                left--;
            }
            if (!leaving.empty() && leaving.count(first) != 0)
            {
                if (!leaving[first].empty())
                    return std::nullopt;
                leaving.erase(first);
            }
            if (ring.x.size() < 3)
                return std::nullopt;
            out.push_back(std::move(ring));
        }
        return out;
    }

    const Footprint &f_, &g_;
    std::vector<Point2> points_;
    std::set<Piece> of_f_, of_g_;
};

// Whether a's solid is all within b's: over a, b's roof nowhere lower.  A
// roof is concave, so its least over a is at a vertex of a's.
bool no_higher(const Footprint& a, const Footprint& b)
{
    const bool alike = a.top == b.top && a.roof.size() == b.roof.size()
            && std::equal(a.roof.begin(), a.roof.end(), b.roof.begin(),
                    [](const RoofPlane& p, const RoofPlane& q) { return p.a == q.a && p.b == q.b && p.c == q.c; });
    if (alike)
        return true;
    const double top = a.roof.empty() ? a.top : std::min(a.top, roof_top(a));
    for (std::size_t i = 0; i < a.x.size(); i++)
        if (std::min(b.top, roof_height(b, a.x[i], a.y[i])) < top - Buildings::contact)
            return false;
    return true;
}

// Every pair of footprints whose boxes overlap, the earlier first.
template <typename Visit>
void box_pairs(const std::vector<Footprint>& footprints, const Visit& visit)
{
    std::vector<double> boxes;
    double total = 0.0;
    for (const Footprint& f : footprints)
    {
        const Box b = box_of(f);
        boxes.insert(boxes.end(), {b.x0, b.x1, b.y0, b.y1});
        total += std::max(b.x1 - b.x0, b.y1 - b.y0);
    }
    if (footprints.size() < 2)
        return;
    const PlanGrid grid(boxes, std::max(1.0, 1.5 * total / static_cast<double>(footprints.size())));
    std::vector<std::size_t> met(footprints.size(), footprints.size());
    for (std::size_t a = 0; a < footprints.size(); a++)
    {
        const double* p = &boxes[4 * a];
        std::vector<std::size_t> others;
        grid.box(p[0], p[1], p[2], p[3], [&](const std::uint32_t* first, const std::uint32_t* last) {
            for (const std::uint32_t* i = first; i != last; i++)
                if (*i > a && met[*i] != a)
                {
                    met[*i] = a;
                    const double* q = &boxes[4 * *i];
                    if (p[0] < q[1] && q[0] < p[1] && p[2] < q[3] && q[2] < p[3])
                        others.push_back(*i);
                }
        });
        std::sort(others.begin(), others.end());
        for (const std::size_t b : others)
            visit(a, b);
    }
}

double area(const Footprint& f)
{
    double out = std::abs(signed_area(f.x, f.y));
    for (const Ring& h : f.holes)
        out -= std::abs(signed_area(h.x, h.y));
    return out;
}

// How two footprints lie: whether any of either is in the other, and whether
// all of a is in b, or b in a.
struct Lie
{
    bool overlap = false, a_in_b = true, b_in_a = true;
};
Lie lie(const Footprint& a, const Footprint& b)
{
    Lie out;
    const double depth = std::min(0.01, line_share * std::min(box_of(a).shorter(), box_of(b).shorter()));
    const auto one = [&](const Footprint& f, const Footprint& g, bool& f_in_g, bool& g_in_f) {
        side_pieces(f, g, depth, [&](const Point2& middle, const Point2& in) {
            const bool inside = in_footprint(g, in.x, in.y);
            out.overlap = out.overlap || inside;
            f_in_g = f_in_g && inside;
            // Both sides of f's outline in g: some of g is outside f.
            if (inside && in_footprint(g, 2.0 * middle.x - in.x, 2.0 * middle.y - in.y))
                g_in_f = false;
        });
    };
    one(a, b, out.a_in_b, out.b_in_a);
    one(b, a, out.b_in_a, out.a_in_b);
    return out;
}

} // namespace

std::size_t weld_vertices(std::vector<Footprint>& footprints, double tolerance, double share)
{
    // The vertices kept so far, the reach of the building each is from, and
    // the last building to have each.
    struct Kept
    {
        double x, y, reach;
        std::size_t by;
    };
    std::vector<Kept> kept;
    PointHash hash(tolerance);
    std::size_t moved = 0;
    for (std::size_t b = 0; b < footprints.size(); b++)
    {
        const std::size_t earlier = kept.size();
        const double reach
                = std::isfinite(share) ? std::min(tolerance, share * box_of(footprints[b]).shorter()) : tolerance;
        for_rings(footprints[b], [&](std::vector<double>& xs, std::vector<double>& ys) {
            for (std::size_t i = 0, n = std::min(xs.size(), ys.size()); i < n; i++)
            {
                double &x = xs[i], &y = ys[i];
                if (!(std::abs(x) < 1e9 && std::abs(y) < 1e9))
                    continue; // not a place: the reader's or Buildings' to refuse
                std::size_t best = earlier;
                double least = reach;
                hash.about(x, y, [&](std::size_t k) {
                    const double d = std::hypot(kept[k].x - x, kept[k].y - y);
                    if (k < earlier && kept[k].by != b && d <= kept[k].reach
                            && (d < least || (d == least && k < best)))
                    {
                        best = k;
                        least = d;
                    }
                });
                if (best == earlier)
                {
                    hash.insert(x, y, kept.size());
                    kept.push_back({x, y, reach, b});
                    continue;
                }
                moved += least > Buildings::contact;
                x = kept[best].x;
                y = kept[best].y;
                kept[best].by = b;
            }
        });
    }
    return moved;
}

TidyCounts tidy_footprints(std::vector<Footprint>& footprints)
{
    TidyCounts counts;
    std::vector<double> reach, line;
    for (const Footprint& f : footprints)
    {
        const double extent = box_of(f).shorter();
        reach.push_back(std::min(weld_tolerance, weld_share * extent));
        line.push_back(std::min(line_tolerance, line_share * extent));
    }
    counts.welded = weld_vertices(footprints, weld_tolerance, weld_share);
    Outlines outlines(footprints);
    counts.welded += outlines.settle(reach);
    counts.straightened = outlines.straighten(line);
    outlines.write(footprints);
    return counts;
}

Overlaps overlapping_footprints(const std::vector<Footprint>& footprints)
{
    Overlaps out;
    box_pairs(footprints, [&](std::size_t a, std::size_t b) {
        const Footprint &f = footprints[a], &g = footprints[b];
        const Lie how = lie(f, g);
        if (!how.overlap)
            return;
        if (how.b_in_a && no_higher(g, f))
            out.within.emplace_back(b, a);
        else if (how.a_in_b && no_higher(f, g))
            out.within.emplace_back(a, b);
        else
            out.crossing.emplace_back(a, b);
    });
    return out;
}

std::optional<std::vector<Footprint>> cut_round(const Footprint& f, const Footprint& by)
{
    const Overlay overlay(f, by);
    const auto mine = overlay.difference(), theirs = overlay.reverse_difference();
    if (!mine || !theirs)
        return std::nullopt;
    // What either loses is the ground they share.
    const auto total = [](const std::vector<Ring>& rings) {
        double sum = 0.0;
        for (const Ring& r : rings)
            sum += signed_area(r.x, r.y);
        return sum;
    };
    if (std::abs((area(f) - total(*mine)) - (area(by) - total(*theirs)))
            > 10.0 * Buildings::contact * (perimeter(f) + perimeter(by)))
        return std::nullopt;
    std::vector<Footprint> out;
    for (const Ring& r : *mine)
        if (signed_area(r.x, r.y) > 0.0)
        {
            Footprint piece;
            piece.x = r.x;
            piece.y = r.y;
            piece.roof = f.roof;
            piece.top = f.roof.empty() ? f.top : std::min(f.top, roof_top(piece));
            out.push_back(std::move(piece));
        }
    for (const Ring& r : *mine)
        if (!(signed_area(r.x, r.y) > 0.0))
        {
            // Rings neither cross nor touch, so one vertex settles it.
            Footprint* in = nullptr;
            for (Footprint& p : out)
                if (in_ring(p.x, p.y, r.x[0], r.y[0])
                        && (in == nullptr || signed_area(p.x, p.y) < signed_area(in->x, in->y)))
                    in = &p;
            if (in == nullptr)
                return std::nullopt;
            in->holes.push_back(r);
        }
    const double thin = std::min(line_tolerance, line_share * box_of(f).shorter());
    out.erase(std::remove_if(out.begin(), out.end(),
                      [&](const Footprint& p) { return 2.0 * area(p) < thin * perimeter(p); }),
            out.end());
    return out;
}

Cuts cut_overlaps(std::vector<Footprint>& footprints, const std::vector<std::pair<std::size_t, std::size_t>>& crossing)
{
    constexpr double strip = 0.5; // m
    Cuts out;
    const auto lowest = [](const Footprint& f) {
        double z = f.top;
        for_rings(f, [&](const std::vector<double>& x, const std::vector<double>& y) {
            for (std::size_t i = 0; i < x.size(); i++)
                z = std::min(z, roof_height(f, x[i], y[i]));
        });
        return z;
    };
    const auto highest = [](const Footprint& f) { return f.roof.empty() ? f.top : std::min(f.top, roof_top(f)); };
    // The higher ones by the building they cut, whose outlines as given serve:
    // what one of them loses, a higher one still covers.
    std::map<std::size_t, std::vector<std::size_t>> above;
    for (const auto& [a, b] : crossing)
    {
        const Footprint &f = footprints[a], &g = footprints[b];
        if (lowest(f) >= highest(g) - Buildings::contact)
            above[b].push_back(a);
        else if (lowest(g) >= highest(f) - Buildings::contact)
            above[a].push_back(b);
        else if (const auto rest = cut_round(f, g))
        {
            double shared = area(f);
            for (const Footprint& p : *rest)
                shared -= area(p);
            if (shared < strip * std::min(box_of(f).shorter(), box_of(g).shorter()))
                (highest(f) < highest(g) ? above[a] : above[b]).push_back(highest(f) < highest(g) ? b : a);
            else
                out.left.emplace_back(a, b);
        }
        else
            out.left.emplace_back(a, b);
    }
    std::vector<Footprint> cut;
    for (std::size_t b = 0; b < footprints.size(); b++)
    {
        std::vector<Footprint> pieces {footprints[b]};
        if (const auto found = above.find(b); found != above.end())
            for (const std::size_t by : found->second)
            {
                std::vector<Footprint> next;
                bool clean = true;
                for (const Footprint& p : pieces)
                {
                    auto rest = cut_round(p, footprints[by]);
                    // Whatever this has missed that Buildings would refuse.
                    try
                    {
                        if (rest && !rest->empty())
                            Buildings {*rest};
                    }
                    catch (const std::invalid_argument&)
                    {
                        rest.reset();
                    }
                    clean = clean && rest;
                    if (rest)
                        next.insert(next.end(), rest->begin(), rest->end());
                }
                if (clean)
                    pieces = std::move(next);
                (clean ? out.cut : out.left).emplace_back(b, by);
            }
        for (Footprint& p : pieces)
        {
            cut.push_back(std::move(p));
            out.from.push_back(b);
        }
    }
    footprints = std::move(cut);
    return out;
}

std::vector<std::size_t> round_footprints(const std::vector<Footprint>& footprints)
{
    std::vector<std::size_t> out;
    for (std::size_t b = 0; b < footprints.size(); b++)
    {
        const std::vector<double>&x = footprints[b].x, &y = footprints[b].y;
        const std::size_t n = x.size();
        const double way = signed_area(x, y) > 0.0 ? 1.0 : -1.0;
        // Twice about, for a run over the first vertex.
        double turned = 0.0, most = 0.0;
        for (std::size_t k = 0; k < 2 * n; k++)
        {
            const std::size_t i = k % n, h = (i + n - 1) % n, j = (i + 1) % n;
            const double ux = x[i] - x[h], uy = y[i] - y[h], vx = x[j] - x[i], vy = y[j] - y[i];
            const double turn = way * std::atan2(ux * vy - uy * vx, ux * vx + uy * vy);
            turned = turn > -1e-9 && turn < 40.0 * pi / 180.0 ? turned + turn : 0.0;
            most = std::max(most, turned);
        }
        if (most > pi - 1e-6)
            out.push_back(b);
    }
    return out;
}

std::vector<std::size_t> outlines_of_parts(const std::vector<Footprint>& footprints, const std::vector<char>& part)
{
    std::vector<double> covered(footprints.size(), 0.0);
    if (std::count(part.begin(), part.end(), 1) > 0)
        box_pairs(footprints, [&](std::size_t a, std::size_t b) {
            if (part[a] == part[b])
                return;
            if (part[a])
                std::swap(a, b);
            const Lie how = lie(footprints[a], footprints[b]);
            if (how.overlap && how.b_in_a)
                covered[a] += area(footprints[b]);
        });
    std::vector<std::size_t> out;
    for (std::size_t b = 0; b < footprints.size(); b++)
        if (covered[b] > 0.0 && covered[b] >= 0.9 * area(footprints[b]))
            out.push_back(b);
    return out;
}

std::vector<std::size_t> isolated_footprints(const std::vector<Footprint>& footprints, double distance)
{
    std::vector<std::size_t> out;
    if (footprints.size() < 2)
        return out;
    std::vector<double> boxes;
    for (const Footprint& f : footprints)
    {
        const Box b = box_of(f);
        boxes.insert(boxes.end(), {b.x0, b.x1, b.y0, b.y1});
    }
    const PlanGrid grid(boxes, distance);
    for (std::size_t b = 0; b < footprints.size(); b++)
    {
        const double* f = &boxes[4 * b];
        bool near = false;
        grid.box(f[0] - distance, f[1] + distance, f[2] - distance, f[3] + distance,
                [&](const std::uint32_t* first, const std::uint32_t* last) {
                    for (const std::uint32_t* i = first; i != last && !near; i++)
                    {
                        const double* g = &boxes[4 * *i];
                        near = *i != b
                                && std::hypot(std::max({0.0, g[0] - f[1], f[0] - g[1]}),
                                           std::max({0.0, g[2] - f[3], f[2] - g[3]}))
                                        <= distance;
                    }
                });
        if (!near)
            out.push_back(b);
    }
    return out;
}

} // namespace niceops
