#include "route_search.hpp"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <random>

#include "route.hpp"

using namespace niceops; // NOLINT(google-build-using-namespace) -- ported code reads like the D original

namespace {

constexpr double inf = std::numeric_limits<double>::infinity();

// The restart's start: the middle of the cube, the free fixes' cross-track coordinates on its side.
std::vector<double> start_point(const RouteProblem& p, std::size_t n, std::size_t restart)
{
    std::vector<double> mean(n, 0.5);
    const std::size_t sides = std::max<std::size_t>(p.search.restarts, 1);
    for (std::size_t k = 0; k < p.fixes; k++)
        mean[4 * k + 1] = (static_cast<double>(restart % sides) + 0.5) / static_cast<double>(sides);
    // A two-angle final starts as the one-angle final (its lower angle at the approach angle), so the
    // search leaves it only where a shallower braking pays.
    if (p.two_angle_final)
        mean[route_lower_angle_index(p)] = 1.0;
    return mean;
}

std::uint32_t restart_seed(const RouteProblem& p, std::size_t restart)
{
    return p.search.seed + static_cast<std::uint32_t>(restart);
}

// A Latin hypercube of m points in n coordinates.
std::vector<std::vector<double>> latin_hypercube(std::size_t m, std::size_t n, std::mt19937& rng)
{
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<std::vector<double>> out(m, std::vector<double>(n));
    std::vector<std::size_t> strata(m);
    for (std::size_t j = 0; j < n; j++)
    {
        std::iota(strata.begin(), strata.end(), 0);
        std::shuffle(strata.begin(), strata.end(), rng);
        for (std::size_t i = 0; i < m; i++)
            out[i][j] = (static_cast<double>(strata[i]) + u(rng)) / static_cast<double>(m);
    }
    return out;
}

// ---------------------------------------------------------------------------------------------

class CmaesSearch final : public RouteOptimizer
{
public:
    CmaesSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : es_(n, start_point(p, n, restart), 0.25, p.search.population, restart_seed(p, restart)),
          generations_(p.search.generations)
    {
    }
    std::vector<std::vector<double>> ask() override
    {
        return es_.ask();
    }
    void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) override
    {
        std::vector<double> keys;
        for (const auto& o : outcomes)
            keys.push_back(o.key);
        es_.tell(points, keys);
        generation_++;
    }
    bool converged() const override
    {
        return generation_ >= generations_ || es_.sigma() < 1e-3;
    }
    std::string state() const override
    {
        char s[64];
        std::snprintf(s, sizeof s, "step %.3f", es_.sigma());
        return s;
    }

private:
    RouteCmaes es_;
    std::size_t generations_, generation_ = 0;
};

class RandomSearch final : public RouteOptimizer
{
public:
    RandomSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : n_(n), batch_(p.search.population), rng_(restart_seed(p, restart))
    {
    }
    std::vector<std::vector<double>> ask() override
    {
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::vector<std::vector<double>> out(batch_, std::vector<double>(n_));
        for (auto& x : out)
            for (auto& xi : x)
                xi = u(rng_);
        return out;
    }
    void tell(const std::vector<std::vector<double>>&, const std::vector<RouteOutcome>&) override {}
    bool converged() const override
    {
        return false;
    }
    std::string state() const override
    {
        return "uniform";
    }

private:
    std::size_t n_, batch_;
    std::mt19937 rng_;
};

// DE/rand/1/bin, F dithered per generation in [0.5, 1], CR 0.9; a trial replaces its target where its
// key is no worse (so feasible beats infeasible, then the objective or the violation decides: Deb's
// rules).  A coordinate leaving the cube is put halfway between the target's and the bound.
class DeSearch final : public RouteOptimizer
{
public:
    DeSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : n_(n), np_(std::max(p.search.population, 3 * n)), rng_(restart_seed(p, restart))
    {
    }
    std::vector<std::vector<double>> ask() override
    {
        if (keys_.empty())
        {
            pop_ = latin_hypercube(np_, n_, rng_);
            return pop_;
        }
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::uniform_int_distribution<std::size_t> pick(0, np_ - 1), coordinate(0, n_ - 1);
        const double F = 0.5 + 0.5 * u(rng_);
        trials_.assign(np_, std::vector<double>(n_));
        for (std::size_t i = 0; i < np_; i++)
        {
            std::size_t r1, r2, r3;
            do
                r1 = pick(rng_);
            while (r1 == i);
            do
                r2 = pick(rng_);
            while (r2 == i || r2 == r1);
            do
                r3 = pick(rng_);
            while (r3 == i || r3 == r1 || r3 == r2);
            const std::size_t forced = coordinate(rng_);
            for (std::size_t j = 0; j < n_; j++)
            {
                double v = pop_[i][j];
                if (j == forced || u(rng_) < 0.9)
                {
                    v = pop_[r1][j] + F * (pop_[r2][j] - pop_[r3][j]);
                    if (v < 0.0)
                        v = 0.5 * pop_[i][j];
                    else if (v > 1.0)
                        v = 0.5 * (pop_[i][j] + 1.0);
                }
                trials_[i][j] = v;
            }
        }
        return trials_;
    }
    void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) override
    {
        assert(points.size() == np_ && outcomes.size() == np_);
        if (keys_.empty())
        {
            for (const auto& o : outcomes)
                keys_.push_back(o.key);
            return;
        }
        for (std::size_t i = 0; i < np_; i++)
            if (outcomes[i].key <= keys_[i])
            {
                pop_[i] = points[i];
                keys_[i] = outcomes[i].key;
            }
    }
    bool converged() const override
    {
        return !keys_.empty() && spread() < 1e-3;
    }
    std::string state() const override
    {
        char s[64];
        std::snprintf(s, sizeof s, "spread %.3f", keys_.empty() ? 1.0 : spread());
        return s;
    }

private:
    double spread() const
    {
        double widest = 0.0;
        for (std::size_t j = 0; j < n_; j++)
        {
            double lo = inf, hi = -inf;
            for (const auto& x : pop_)
            {
                lo = std::min(lo, x[j]);
                hi = std::max(hi, x[j]);
            }
            widest = std::max(widest, hi - lo);
        }
        return widest;
    }
    std::size_t n_, np_;
    std::mt19937 rng_;
    std::vector<std::vector<double>> pop_, trials_;
    std::vector<double> keys_;
};

// Mesh adaptive direct search: the poll is the 2n directions +-h_j of a Householder basis
// H = I - 2 u u^T (u random), each scaled to the poll size and rounded to the mesh (mesh size the
// poll size squared, as OrthoMADS's).  The whole poll is one generation (no opportunism: the tool
// evaluates a generation in turn), with one more point a successful direction further.  Success
// doubles the poll size (to 0.5), failure halves it; points outside the cube are not evaluated.
class MadsSearch final : public RouteOptimizer
{
public:
    MadsSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : n_(n), x0_(start_point(p, n, restart)), rng_(restart_seed(p, restart))
    {
    }
    // From a point already evaluated (its key known), at a given poll size: a polish, in the coordinates
    // not frozen.
    MadsSearch(std::size_t n, std::vector<double> x0, double key0, double poll, std::uint32_t seed,
            std::vector<bool> frozen = {})
        : n_(n), x0_(std::move(x0)), key0_(key0), poll_(poll), started_(true), rng_(seed), frozen_(std::move(frozen))
    {
    }
    // A search from x0, not yet evaluated, at the search's poll size.
    MadsSearch(std::size_t n, std::vector<double> x0, std::uint32_t seed, std::vector<bool> frozen)
        : n_(n), x0_(std::move(x0)), rng_(seed), frozen_(std::move(frozen))
    {
    }
    std::vector<std::vector<double>> ask() override
    {
        if (!started_)
            return {x0_};
        std::vector<std::vector<double>> out;
        const auto inside = [](const std::vector<double>& x) {
            return std::all_of(x.begin(), x.end(), [](double v) { return v >= 0.0 && v <= 1.0; });
        };
        if (!last_.empty())
        {
            std::vector<double> x = x0_;
            for (std::size_t i = 0; i < n_; i++)
                x[i] += last_[i];
            if (inside(x))
                out.push_back(x);
        }
        while (out.empty())
        {
            std::normal_distribution<double> normal(0.0, 1.0);
            // The polled coordinates: all, or those not frozen.
            std::vector<std::size_t> free;
            for (std::size_t i = 0; i < n_; i++)
                if (frozen_.empty() || !frozen_[i])
                    free.push_back(i);
            const std::size_t m = free.size();
            if (m == 0)
            {
                poll_ = 0.0; // nothing to poll: converged
                return {x0_};
            }
            std::vector<double> u(m);
            double norm = 0.0;
            for (auto& ui : u)
            {
                ui = normal(rng_);
                norm += ui * ui;
            }
            norm = std::sqrt(norm);
            for (auto& ui : u)
                ui /= norm;
            const double mesh = poll_ * poll_;
            for (std::size_t j = 0; j < m; j++)
            {
                std::vector<double> h(m);
                double biggest = 0.0;
                for (std::size_t i = 0; i < m; i++)
                {
                    h[i] = (i == j ? 1.0 : 0.0) - 2.0 * u[i] * u[j];
                    biggest = std::max(biggest, std::fabs(h[i]));
                }
                for (const double sign : {1.0, -1.0})
                {
                    std::vector<double> x = x0_;
                    for (std::size_t i = 0; i < m; i++)
                        x[free[i]] += sign * std::round(h[i] / biggest * poll_ / mesh) * mesh;
                    if (inside(x))
                        out.push_back(x);
                }
            }
            if (out.empty())
                poll_ *= 0.5;
        }
        return out;
    }
    void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) override
    {
        std::size_t best = 0;
        for (std::size_t i = 1; i < outcomes.size(); i++)
            if (outcomes[i].key < outcomes[best].key)
                best = i;
        if (!started_)
        {
            started_ = true;
            key0_ = outcomes[best].key;
            return;
        }
        if (outcomes[best].key < key0_)
        {
            last_.assign(n_, 0.0);
            for (std::size_t i = 0; i < n_; i++)
                last_[i] = points[best][i] - x0_[i];
            x0_ = points[best];
            key0_ = outcomes[best].key;
            poll_ = std::min(2.0 * poll_, 0.5);
        }
        else
        {
            last_.clear();
            poll_ *= 0.5;
        }
    }
    bool converged() const override
    {
        return poll_ < 1e-3;
    }
    std::string state() const override
    {
        char s[64];
        std::snprintf(s, sizeof s, "poll %.4f", poll_);
        return s;
    }

private:
    std::size_t n_;
    std::vector<double> x0_, last_;
    double key0_ = inf, poll_ = 0.25;
    bool started_ = false;
    std::mt19937 rng_;
    std::vector<bool> frozen_;
};

// CMA-ES, then MADS: the restarts of CMA-ES take 80 % of the budget (each its share of it, in whole
// generations, or until its step falls under 1e-3), and MADS polishes the best candidate of them all
// with the rest, from a poll size of 1/16.  CMA-ES finds the family of routes; MADS settles it against
// the bounds and the limits, which CMA-ES's clipping penalty keeps it off.
class CmaesMadsSearch final : public RouteOptimizer
{
public:
    CmaesMadsSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : p_(p), n_(n), restart_(restart), budget_(route_budget(p))
    {
        RouteProblem q = p;
        const std::size_t share = budget_ * 4 / 5 / std::max<std::size_t>(p.search.restarts, 1);
        q.search.generations = std::max<std::size_t>(share / p.search.population, 1);
        cmaes_problem_ = q;
        cmaes_ = std::make_unique<CmaesSearch>(cmaes_problem_, n, restart_ * p.search.restarts);
        cmaes_budget_ = q.search.generations * p.search.population * p.search.restarts;
    }
    std::vector<std::vector<double>> ask() override
    {
        return mads_ ? mads_->ask() : cmaes_->ask();
    }
    void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) override
    {
        for (std::size_t i = 0; i < points.size(); i++)
            if (outcomes[i].key < best_key_)
            {
                best_key_ = outcomes[i].key;
                double moved = 0.0;
                best_ = clip(points[i], moved);
            }
        used_ += points.size();
        if (mads_)
        {
            mads_->tell(points, outcomes);
            return;
        }
        cmaes_->tell(points, outcomes);
        if (!cmaes_->converged())
            return;
        cmaes_restarts_++;
        if (cmaes_restarts_ < p_.search.restarts && used_ < cmaes_budget_)
            cmaes_ = std::make_unique<CmaesSearch>(cmaes_problem_, n_, restart_ * p_.search.restarts + cmaes_restarts_);
        else
            // The clipped best is evaluated already, under the same key but for its clipping penalty.
            mads_ = std::make_unique<MadsSearch>(n_, best_, best_key_, 1.0 / 16.0,
                    restart_seed(p_, restart_) + 1000003U);
    }
    bool converged() const override
    {
        return mads_ && mads_->converged();
    }
    std::string state() const override
    {
        return mads_ ? "polish, " + mads_->state() : "explore, " + cmaes_->state();
    }

private:
    const RouteProblem& p_;
    RouteProblem cmaes_problem_;
    std::size_t n_, restart_, budget_, cmaes_budget_ = 0, used_ = 0, cmaes_restarts_ = 0;
    std::unique_ptr<CmaesSearch> cmaes_;
    std::unique_ptr<MadsSearch> mads_;
    std::vector<double> best_;
    double best_key_ = inf;
};

// ---------------------------------------------------------------------------------------------
// Bayesian optimization

double log_normal_cdf(double t)
{
    if (t > -8.0)
        return std::log(0.5 * std::erfc(-t / std::sqrt(2.0)));
    // Mills: Phi(t) ~ phi(t) / -t.
    return -0.5 * t * t - 0.5 * std::log(2.0 * 3.14159265358979323846) - std::log(-t);
}

// log of the expected improvement below best of N(mean, sd^2).
double log_expected_improvement(double mean, double sd, double best)
{
    const double z = (best - mean) / sd;
    const double log_phi = -0.5 * z * z - 0.5 * std::log(2.0 * 3.14159265358979323846);
    if (z > -6.0)
    {
        const double Phi = 0.5 * std::erfc(-z / std::sqrt(2.0));
        return std::log(sd) + std::log(std::max(z * Phi + std::exp(log_phi), 1e-300));
    }
    // z Phi(z) + phi(z) ~ phi(z) / z^2.
    return std::log(sd) + log_phi - 2.0 * std::log(-z);
}

// Expected improvement in the objective times the probability that the smallest margin is positive;
// before any feasible point, the probability alone.  The first points are a Latin hypercube of
// 2 (n + 1); each GP is refitted every tenth point and conditioned on the nearest 300 points to the
// incumbent (a local model where the data is dense); the acquisition is maximized over 1000 uniform
// points and 400 about each of the five best, then polished by a small CMA-ES.
class BoSearch final : public RouteOptimizer
{
public:
    BoSearch(const RouteProblem& p, std::size_t n, std::size_t restart)
        : n_(n), initial_(2 * (n + 1)), seed_(restart_seed(p, restart)), rng_(seed_)
    {
    }
    std::vector<std::vector<double>> ask() override
    {
        if (x_.empty())
            return latin_hypercube(initial_, n_, rng_);
        model();
        return {acquire()};
    }
    void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) override
    {
        for (std::size_t i = 0; i < points.size(); i++)
        {
            x_.push_back(points[i]);
            const double m = std::isnan(outcomes[i].margin) ? -1.0 : std::clamp(outcomes[i].margin, -2.0, 2.0);
            margin_.push_back(m);
            feasible_.push_back(outcomes[i].feasible);
            objective_.push_back(outcomes[i].feasible ? outcomes[i].objective : inf);
            key_.push_back(outcomes[i].key);
        }
        told_++;
    }
    bool converged() const override
    {
        return false;
    }
    std::string state() const override
    {
        char s[96];
        std::snprintf(s, sizeof s, "%zu points, %zu feasible", x_.size(),
                static_cast<std::size_t>(std::count(feasible_.begin(), feasible_.end(), true)));
        return s;
    }

private:
    static constexpr std::size_t local = 300, fit_points = 150;

    std::size_t incumbent() const
    {
        return static_cast<std::size_t>(std::min_element(key_.begin(), key_.end()) - key_.begin());
    }
    // The indices, of those that pass, nearest to the incumbent, at most `local`.
    template <class Pass>
    std::vector<std::size_t> nearest(Pass pass) const
    {
        const auto& c = x_[incumbent()];
        std::vector<std::pair<double, std::size_t>> d;
        for (std::size_t i = 0; i < x_.size(); i++)
            if (pass(i))
            {
                double s = 0.0;
                for (std::size_t j = 0; j < n_; j++)
                    s += (x_[i][j] - c[j]) * (x_[i][j] - c[j]);
                d.emplace_back(s, i);
            }
        std::sort(d.begin(), d.end());
        if (d.size() > local)
            d.resize(local);
        std::vector<std::size_t> out;
        for (const auto& e : d)
            out.push_back(e.second);
        return out;
    }
    void model()
    {
        const bool refit = told_ - fitted_at_ >= 10 || !margin_gp_.ready();
        {
            const auto idx = nearest([](std::size_t) { return true; });
            std::vector<std::vector<double>> x;
            std::vector<double> y;
            for (const auto i : idx)
            {
                x.push_back(x_[i]);
                y.push_back(margin_[i]);
            }
            if (refit)
                margin_gp_.fit(x, y, fit_points, seed_ + static_cast<std::uint32_t>(told_));
            else
                margin_gp_.condition(x, y);
        }
        const auto idx = nearest([&](std::size_t i) { return static_cast<bool>(feasible_[i]); });
        best_ = inf;
        for (std::size_t i = 0; i < x_.size(); i++)
            best_ = std::min(best_, objective_[i]);
        if (idx.size() >= 3)
        {
            std::vector<std::vector<double>> x;
            std::vector<double> y;
            for (const auto i : idx)
            {
                x.push_back(x_[i]);
                y.push_back(objective_[i]);
            }
            if (refit || !objective_gp_.ready())
                objective_gp_.fit(x, y, fit_points, seed_ + 7919U + static_cast<std::uint32_t>(told_));
            else
                objective_gp_.condition(x, y);
        }
        if (refit)
            fitted_at_ = told_;
    }
    double acquisition(const std::vector<double>& x) const
    {
        double m, s;
        margin_gp_.predict(x, m, s);
        const double log_pf = log_normal_cdf(m / std::max(s, 1e-9));
        if (!objective_gp_.ready() || !std::isfinite(best_))
            return log_pf;
        double mo, so;
        objective_gp_.predict(x, mo, so);
        return log_expected_improvement(mo, std::max(so, 1e-9), best_) + log_pf;
    }
    std::vector<double> acquire()
    {
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::vector<std::vector<double>> pool;
        for (int i = 0; i < 1000; i++)
        {
            std::vector<double> x(n_);
            for (auto& xi : x)
                xi = u(rng_);
            pool.push_back(x);
        }
        // About the five best: by objective among the feasible, else by key.
        std::vector<std::size_t> order(x_.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            if (feasible_[a] != feasible_[b])
                return static_cast<bool>(feasible_[a]);
            return feasible_[a] ? objective_[a] < objective_[b] : key_[a] < key_[b];
        });
        std::normal_distribution<double> normal(0.0, 1.0);
        for (std::size_t k = 0; k < std::min<std::size_t>(5, order.size()); k++)
            for (const double width : {0.1, 0.02})
                for (int i = 0; i < 200; i++)
                {
                    std::vector<double> x = x_[order[k]];
                    for (auto& xi : x)
                        xi = std::clamp(xi + width * normal(rng_), 0.0, 1.0);
                    pool.push_back(x);
                }
        std::size_t top = 0;
        double top_value = -inf;
        for (std::size_t i = 0; i < pool.size(); i++)
        {
            const double a = acquisition(pool[i]);
            if (a > top_value)
            {
                top_value = a;
                top = i;
            }
        }
        std::vector<double> best = pool[top];
        // Polish.
        RouteCmaes es(n_, best, 0.02, 10, seed_ + static_cast<std::uint32_t>(told_) * 31U);
        for (int g = 0; g < 8; g++)
        {
            const auto asked = es.ask();
            std::vector<double> keys;
            for (const auto& raw : asked)
            {
                double moved = 0.0;
                const auto x = clip(raw, moved);
                const double a = acquisition(x);
                keys.push_back(-a + 1e3 * moved);
                if (moved == 0.0 && a > top_value)
                {
                    top_value = a;
                    best = x;
                }
            }
            es.tell(asked, keys);
        }
        // Never the same point twice.
        for (const auto& x : x_)
        {
            double s = 0.0;
            for (std::size_t j = 0; j < n_; j++)
                s += (x[j] - best[j]) * (x[j] - best[j]);
            if (s < 1e-14)
            {
                for (auto& b : best)
                    b = u(rng_);
                break;
            }
        }
        return best;
    }

    std::size_t n_, initial_;
    std::uint32_t seed_;
    std::mt19937 rng_;
    std::vector<std::vector<double>> x_;
    std::vector<double> margin_, objective_, key_;
    std::vector<char> feasible_;
    RouteGp margin_gp_, objective_gp_;
    std::size_t told_ = 0, fitted_at_ = 0;
    double best_ = inf;
};

// Cholesky of the m x m row-major matrix a in place (lower); false where not positive definite.
bool cholesky(std::vector<double>& a, std::size_t m)
{
    for (std::size_t j = 0; j < m; j++)
    {
        double d = a[j * m + j];
        for (std::size_t k = 0; k < j; k++)
            d -= a[j * m + k] * a[j * m + k];
        if (!(d > 0.0))
            return false;
        d = std::sqrt(d);
        a[j * m + j] = d;
        for (std::size_t i = j + 1; i < m; i++)
        {
            double s = a[i * m + j];
            for (std::size_t k = 0; k < j; k++)
                s -= a[i * m + k] * a[j * m + k];
            a[i * m + j] = s / d;
        }
        for (std::size_t k = j + 1; k < m; k++)
            a[j * m + k] = 0.0;
    }
    return true;
}

// Solves L L^T x = b in place.
void cholesky_solve(const std::vector<double>& l, std::size_t m, std::vector<double>& b)
{
    for (std::size_t i = 0; i < m; i++)
    {
        double s = b[i];
        for (std::size_t k = 0; k < i; k++)
            s -= l[i * m + k] * b[k];
        b[i] = s / l[i * m + i];
    }
    for (std::size_t i = m; i-- > 0;)
    {
        double s = b[i];
        for (std::size_t k = i + 1; k < m; k++)
            s -= l[k * m + i] * b[k];
        b[i] = s / l[i * m + i];
    }
}

double matern52(double r)
{
    const double s = std::sqrt(5.0) * r;
    return (1.0 + s + s * s / 3.0) * std::exp(-s);
}

} // namespace

// ---------------------------------------------------------------------------------------------

double RouteGp::kernel(const std::vector<double>& a, const std::vector<double>& b) const
{
    double r2 = 0.0;
    for (std::size_t j = 0; j < a.size(); j++)
    {
        const double d = (a[j] - b[j]) / lengths_[j];
        r2 += d * d;
    }
    return signal_ * matern52(std::sqrt(r2));
}

void RouteGp::condition(const std::vector<std::vector<double>>& x, const std::vector<double>& y)
{
    assert(!x.empty() && x.size() == y.size() && !lengths_.empty());
    const std::size_t m = x.size();
    x_ = x;
    y_mean_ = std::accumulate(y.begin(), y.end(), 0.0) / static_cast<double>(m);
    double var = 0.0;
    for (const double v : y)
        var += (v - y_mean_) * (v - y_mean_);
    y_scale_ = m > 1 && var > 0.0 ? std::sqrt(var / static_cast<double>(m - 1)) : 1.0;
    for (double jitter = 0.0;; jitter = jitter == 0.0 ? 1e-8 : jitter * 10.0)
    {
        chol_.assign(m * m, 0.0);
        for (std::size_t i = 0; i < m; i++)
            for (std::size_t j = 0; j <= i; j++)
            {
                const double k = kernel(x[i], x[j]) + (i == j ? noise_ + jitter : 0.0);
                chol_[i * m + j] = k;
                chol_[j * m + i] = k;
            }
        if (cholesky(chol_, m))
            break;
        assert(jitter < 1.0);
    }
    alpha_.resize(m);
    for (std::size_t i = 0; i < m; i++)
        alpha_[i] = (y[i] - y_mean_) / y_scale_;
    cholesky_solve(chol_, m, alpha_);
}

void RouteGp::fit(const std::vector<std::vector<double>>& x, const std::vector<double>& y, std::size_t fit_points,
        std::uint32_t seed)
{
    assert(!x.empty() && x.size() == y.size());
    const std::size_t n = x.front().size();
    const std::size_t m = std::min(x.size(), fit_points);
    // The first m points (the caller orders them nearest the incumbent first).
    std::vector<std::vector<double>> xs(x.begin(), x.begin() + static_cast<std::ptrdiff_t>(m));
    std::vector<double> ys(y.begin(), y.begin() + static_cast<std::ptrdiff_t>(m));
    const double mean = std::accumulate(ys.begin(), ys.end(), 0.0) / static_cast<double>(m);
    double var = 0.0;
    for (const double v : ys)
        var += (v - mean) * (v - mean);
    const double scale = m > 1 && var > 0.0 ? std::sqrt(var / static_cast<double>(m - 1)) : 1.0;
    std::vector<double> z(m);
    for (std::size_t i = 0; i < m; i++)
        z[i] = (ys[i] - mean) / scale;

    // Hyperparameters in the cube: lengths 10^(-2 + 3u), signal 10^(-1 + 2u), noise 10^(-6 + 5u).
    const auto unpack = [&](const std::vector<double>& u) {
        lengths_.resize(n);
        for (std::size_t j = 0; j < n; j++)
            lengths_[j] = std::pow(10.0, -2.0 + 3.0 * u[j]);
        signal_ = std::pow(10.0, -1.0 + 2.0 * u[n]);
        noise_ = std::pow(10.0, -6.0 + 5.0 * u[n + 1]);
    };
    const auto negative_log_likelihood = [&](const std::vector<double>& u) {
        unpack(u);
        std::vector<double> k(m * m);
        for (std::size_t i = 0; i < m; i++)
            for (std::size_t j = 0; j <= i; j++)
            {
                const double v = kernel(xs[i], xs[j]) + (i == j ? noise_ : 0.0);
                k[i * m + j] = v;
                k[j * m + i] = v;
            }
        if (!cholesky(k, m))
            return 1e300;
        std::vector<double> a = z;
        cholesky_solve(k, m, a);
        double nll = 0.0;
        for (std::size_t i = 0; i < m; i++)
            nll += 0.5 * z[i] * a[i] + std::log(k[i * m + i]);
        return nll;
    };
    std::vector<double> start = previous_;
    if (start.size() != n + 2)
    {
        start.assign(n + 2, 0.0);
        for (std::size_t j = 0; j < n; j++)
            start[j] = (std::log10(0.3) + 2.0) / 3.0;
        start[n] = 0.5;
        start[n + 1] = 0.4;
    }
    RouteCmaes es(n + 2, start, 0.2, 10, seed);
    std::vector<double> best = start;
    double best_value = negative_log_likelihood(start);
    for (int g = 0; g < 20; g++)
    {
        const auto asked = es.ask();
        std::vector<double> keys;
        for (const auto& raw : asked)
        {
            double moved = 0.0;
            const auto u = clip(raw, moved);
            const double v = negative_log_likelihood(u);
            keys.push_back(v + 1e3 * moved);
            if (v < best_value)
            {
                best_value = v;
                best = u;
            }
        }
        es.tell(asked, keys);
    }
    previous_ = best;
    unpack(best);
    condition(x, y);
}

void RouteGp::predict(const std::vector<double>& x, double& mean, double& sd) const
{
    assert(ready());
    const std::size_t m = x_.size();
    std::vector<double> k(m);
    for (std::size_t i = 0; i < m; i++)
        k[i] = kernel(x, x_[i]);
    double mu = 0.0;
    for (std::size_t i = 0; i < m; i++)
        mu += k[i] * alpha_[i];
    // v = L^-1 k; variance = signal - v.v.
    double vv = 0.0;
    for (std::size_t i = 0; i < m; i++)
    {
        double s = k[i];
        for (std::size_t j = 0; j < i; j++)
            s -= chol_[i * m + j] * k[j];
        k[i] = s / chol_[i * m + i];
        vv += k[i] * k[i];
    }
    mean = y_mean_ + y_scale_ * mu;
    sd = y_scale_ * std::sqrt(std::max(signal_ - vv, 1e-12));
}

std::unique_ptr<RouteOptimizer> niceops::make_route_polish(std::size_t n, std::vector<double> x0, double key0,
        double poll, std::uint32_t seed, std::vector<bool> frozen)
{
    return std::make_unique<MadsSearch>(n, std::move(x0), key0, poll, seed, std::move(frozen));
}

std::size_t niceops::route_budget(const RouteProblem& p)
{
    return p.search.evaluations > 0 ? p.search.evaluations : p.search.restarts * p.search.generations * p.search.population;
}

std::unique_ptr<RouteOptimizer> niceops::make_route_search_from(std::size_t n, std::vector<double> x0,
        std::uint32_t seed, std::vector<bool> frozen)
{
    return std::make_unique<MadsSearch>(n, std::move(x0), seed, std::move(frozen));
}

std::unique_ptr<RouteOptimizer> niceops::make_route_optimizer(const RouteProblem& problem, std::size_t n,
        std::size_t restart)
{
    switch (problem.search.method)
    {
    case RouteSearch::Method::cmaes:
        return std::make_unique<CmaesSearch>(problem, n, restart);
    case RouteSearch::Method::random:
        return std::make_unique<RandomSearch>(problem, n, restart);
    case RouteSearch::Method::de:
        return std::make_unique<DeSearch>(problem, n, restart);
    case RouteSearch::Method::mads:
        return std::make_unique<MadsSearch>(problem, n, restart);
    case RouteSearch::Method::bo:
        return std::make_unique<BoSearch>(problem, n, restart);
    case RouteSearch::Method::cmaes_mads:
        return std::make_unique<CmaesMadsSearch>(problem, n, restart);
    }
    return nullptr;
}
