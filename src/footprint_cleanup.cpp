#include "footprint_cleanup.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <unordered_map>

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

} // namespace

std::size_t weld_vertices(std::vector<Footprint>& footprints, double tolerance)
{
    // The vertices kept so far, and the last building to have each.
    struct Kept
    {
        double x, y;
        std::size_t by;
    };
    std::vector<Kept> kept;
    PointHash hash(tolerance);
    std::size_t moved = 0;
    for (std::size_t b = 0; b < footprints.size(); b++)
    {
        const std::size_t earlier = kept.size();
        const auto weld = [&](std::vector<double>& x, std::vector<double>& y) {
            for (std::size_t i = 0; i < std::min(x.size(), y.size()); i++)
            {
                if (!(std::abs(x[i]) < 1e9 && std::abs(y[i]) < 1e9))
                    continue; // not a place: the reader's or Buildings' to refuse
                std::size_t best = earlier;
                double least = tolerance;
                hash.about(x[i], y[i], [&](std::size_t k) {
                    const double d = std::hypot(kept[k].x - x[i], kept[k].y - y[i]);
                    if (k < earlier && kept[k].by != b && (d < least || (d == least && k < best)))
                    {
                        best = k;
                        least = d;
                    }
                });
                if (best == earlier)
                {
                    hash.insert(x[i], y[i], kept.size());
                    kept.push_back({x[i], y[i], b});
                    continue;
                }
                moved += least > 0.0;
                x[i] = kept[best].x;
                y[i] = kept[best].y;
                kept[best].by = b;
            }
        };
        weld(footprints[b].x, footprints[b].y);
        for (Ring& hole : footprints[b].holes)
            weld(hole.x, hole.y);
    }
    return moved;
}

} // namespace niceops
