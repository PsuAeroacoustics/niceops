#pragma once

// A uniform grid over the plane, for finding what a segment or a ray may meet
// without trying everything (buildings.hpp): each item is registered in every
// cell its box overlaps, and a query walks the cells its line crosses, in
// order (Amanatides and Woo's traversal), so that a caller looking for the
// first thing it meets can stop at the cell that holds it.  It only prunes:
// the caller still tests each item exactly, and registering by box, a little
// enlarged, can only add candidates.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace niceops {

class PlanGrid
{
public:
    PlanGrid() = default;

    // `boxes` holds each item's x min, x max, y min, y max; cells are `cell`
    // metres square, or larger where items lie far apart.
    PlanGrid(const std::vector<double>& boxes, double cell)
        : cell_(cell)
    {
        const std::size_t n = boxes.size() / 4;
        if (n == 0)
            return;
        double x1 = -std::numeric_limits<double>::infinity(), y1 = x1;
        x0_ = y0_ = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < n; i++)
        {
            x0_ = std::min(x0_, boxes[4 * i]);
            x1 = std::max(x1, boxes[4 * i + 1]);
            y0_ = std::min(y0_, boxes[4 * i + 2]);
            y1 = std::max(y1, boxes[4 * i + 3]);
        }
        // At most 64 cells an item, and never held below 4096: one item far
        // from the rest must not set the memory.
        const double most = std::max(4096.0, 64.0 * static_cast<double>(n));
        while ((x1 - x0_ + 3.0 * cell_) / cell_ * ((y1 - y0_ + 3.0 * cell_) / cell_) > most)
            cell_ *= 1.25;
        x0_ -= cell_;
        y0_ -= cell_;
        nx_ = static_cast<std::size_t>((x1 - x0_) / cell_) + 2;
        ny_ = static_cast<std::size_t>((y1 - y0_) / cell_) + 2;
        // Counted, then filled in the items' order.
        const auto each_cell = [&](std::size_t i, auto at) {
            const Cells c = item_cells(boxes[4 * i], boxes[4 * i + 1], boxes[4 * i + 2], boxes[4 * i + 3]);
            for (std::size_t b = c.ja; b <= c.jb; b++)
                for (std::size_t a = c.ia; a <= c.ib; a++)
                    at(b * nx_ + a);
        };
        start_.assign(nx_ * ny_ + 1, 0);
        for (std::size_t i = 0; i < n; i++)
            each_cell(i, [&](std::size_t c) { start_[c + 1]++; });
        for (std::size_t c = 0; c < nx_ * ny_; c++)
            start_[c + 1] += start_[c];
        items_.resize(start_.back());
        std::vector<std::uint32_t> next(start_.begin(), start_.end() - 1);
        for (std::size_t i = 0; i < n; i++)
            each_cell(i, [&](std::size_t c) { items_[next[c]++] = static_cast<std::uint32_t>(i); });
    }

    // The cells the line (x, y) + t (dx, dy), 0 <= t <= t_max, crosses, in
    // order of t: visit(begin, end, t_exit) for each with its items, the line
    // leaving the cell at t_exit; a visit returning false ends the walk.  An
    // item spans several cells, so it can be visited more than once.
    template <typename Visit>
    void walk(double x, double y, double dx, double dy, double t_max, Visit visit) const
    {
        if (start_.empty())
            return;
        const double inf = std::numeric_limits<double>::infinity();
        const double x1 = x0_ + nx_ * cell_, y1 = y0_ + ny_ * cell_;
        // Where the line is within the grid.
        double t_in = 0.0, t_out = t_max;
        auto slab = [&](double p, double d, double lo, double hi) {
            if (d == 0.0)
                return p >= lo && p < hi;
            double ta = (lo - p) / d, tb = (hi - p) / d;
            if (ta > tb)
                std::swap(ta, tb);
            t_in = std::max(t_in, ta);
            t_out = std::min(t_out, tb);
            return true;
        };
        if (!slab(x, dx, x0_, x1) || !slab(y, dy, y0_, y1) || t_in > t_out)
            return;
        std::size_t ix = column(x + t_in * dx), iy = row(y + t_in * dy);
        const int sx = dx > 0.0 ? 1 : -1, sy = dy > 0.0 ? 1 : -1;
        double next_x = dx == 0.0 ? inf : (x0_ + (ix + (dx > 0.0 ? 1 : 0)) * cell_ - x) / dx;
        double next_y = dy == 0.0 ? inf : (y0_ + (iy + (dy > 0.0 ? 1 : 0)) * cell_ - y) / dy;
        const double step_x = dx == 0.0 ? inf : cell_ / std::abs(dx), step_y = dy == 0.0 ? inf : cell_ / std::abs(dy);
        for (;;)
        {
            const double t_exit = std::min({next_x, next_y, t_out});
            const std::size_t c = iy * nx_ + ix;
            if (!visit(items_.data() + start_[c], items_.data() + start_[c + 1], t_exit) || t_exit >= t_out)
                return;
            if (next_x <= next_y)
            {
                if ((sx < 0 && ix == 0) || (sx > 0 && ix + 1 == nx_))
                    return;
                ix += sx;
                next_x += step_x;
            }
            else
            {
                if ((sy < 0 && iy == 0) || (sy > 0 && iy + 1 == ny_))
                    return;
                iy += sy;
                next_y += step_y;
            }
        }
    }

    // A rectangle of cells: columns ia to ib and rows ja to jb, inclusive.
    struct Cells
    {
        std::uint32_t ia = 0, ib = 0, ja = 0, jb = 0;

        bool meets(const Cells& o) const
        {
            return ia <= o.ib && o.ia <= ib && ja <= o.jb && o.ja <= jb;
        }
    };

    // The cells the box [x_min, x_max] by [y_min, y_max] overlaps:
    // visit(begin, end) for each with its items.  An item spans several
    // cells, so it can be visited more than once.
    template <typename Visit>
    void box(double x_min, double x_max, double y_min, double y_max, Visit visit) const
    {
        Cells q;
        if (box_cells(x_min, x_max, y_min, y_max, q))
            cells(q, visit);
    }

    // The same for cells box_cells has already found.
    template <typename Visit>
    void cells(const Cells& q, Visit visit) const
    {
        for (std::size_t b = q.ja; b <= q.jb; b++)
            for (std::size_t a = q.ia; a <= q.ib; a++)
            {
                const std::size_t c = b * nx_ + a;
                visit(items_.data() + start_[c], items_.data() + start_[c + 1]);
            }
    }

    // The cells an item with this box is registered in.
    Cells item_cells(double x_min, double x_max, double y_min, double y_max) const
    {
        const double slack = 1e-6;
        return {narrow(column(x_min - slack)), narrow(column(x_max + slack)), narrow(row(y_min - slack)),
                narrow(row(y_max + slack))};
    }

    // The cells box() visits for this box, or false where it visits none:
    // an item is among box()'s exactly when its item_cells meet these.
    bool box_cells(double x_min, double x_max, double y_min, double y_max, Cells& out) const
    {
        if (start_.empty() || x_max < x0_ || y_max < y0_ || x_min > x0_ + nx_ * cell_ || y_min > y0_ + ny_ * cell_)
            return false;
        out = {narrow(column(x_min)), narrow(column(x_max)), narrow(row(y_min)), narrow(row(y_max))};
        return true;
    }

    std::size_t cell_count() const
    {
        return nx_ * ny_;
    }

private:
    static std::uint32_t narrow(std::size_t i)
    {
        return static_cast<std::uint32_t>(i);
    }

    std::size_t column(double x) const
    {
        const double c = std::floor((x - x0_) / cell_);
        return static_cast<std::size_t>(std::clamp(c, 0.0, static_cast<double>(nx_ - 1)));
    }
    std::size_t row(double y) const
    {
        const double c = std::floor((y - y0_) / cell_);
        return static_cast<std::size_t>(std::clamp(c, 0.0, static_cast<double>(ny_ - 1)));
    }

    double x0_ = 0.0, y0_ = 0.0, cell_ = 1.0;
    std::size_t nx_ = 0, ny_ = 0;
    std::vector<std::uint32_t> start_;
    std::vector<std::uint32_t> items_;
};

} // namespace niceops
