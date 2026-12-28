#pragma once

// The route search's optimizers (niceops_route; route.hpp): each proposes points of the unit cube and
// is told how each fared, through one interface, so the tool drives any of them to the same budget of
// evaluations.  MADS is the default; CMA-ES (RouteCmaes, route.hpp) and the others are there to be
// compared with it (docs/internals/route.md, "Optimizers"):
//
//   random  uniform points: the floor any method must beat;
//   de      differential evolution, DE/rand/1/bin with a dithered F (Storn and Price 1997);
//   mads    mesh adaptive direct search with orthogonal polls (Audet and Dennis 2006; Abramson et al.
//           2009), its directions from a random Householder basis;
//   bo      Bayesian optimization: Gaussian processes (Matern 5/2, automatic relevance) for the
//           objective and the smallest margin, expected improvement times the probability of
//           feasibility (Jones et al. 1998; Gardner et al. 2014), one point at a time;
//   cmaes_mads  CMA-ES on 80 % of the budget, then MADS from its best candidate: a polish.

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace niceops {

struct RouteProblem;

// How one candidate fared.
struct RouteOutcome
{
    double key = 0.0;       // the rank key (lower better): feasible < infeasible < unflyable
    bool feasible = false;
    double objective = 0.0; // the smooth objective, where feasible
    double margin = 0.0;    // the smallest margin over its scale (> 0 where feasible); NaN where unflyable (but for a missed speed)
};

class RouteOptimizer
{
public:
    virtual ~RouteOptimizer() = default;
    // The next points to evaluate (may lie outside the cube for CMA-ES; the caller clips).
    virtual std::vector<std::vector<double>> ask() = 0;
    virtual void tell(const std::vector<std::vector<double>>& points, const std::vector<RouteOutcome>& outcomes) = 0;
    // Nothing more to try from here: the tool restarts.
    virtual bool converged() const = 0;
    // A short progress phrase for the log.
    virtual std::string state() const = 0;
};

// The search's budget of evaluations: RouteSearch::evaluations, or restarts x generations x population.
std::size_t route_budget(const RouteProblem& problem);

// The problem's optimizer (RouteSearch::method) for restart r, in n coordinates.  Restart r starts
// the free fixes' cross-track coordinates at (r mod R + 1/2)/R, R the problem's restarts, where the
// method has a start.
std::unique_ptr<RouteOptimizer> make_route_optimizer(const RouteProblem& problem, std::size_t n, std::size_t restart);

// A MADS search from x0 (not yet evaluated: its first ask is x0 alone) at the search's first poll size,
// 0.25, coordinates `frozen` not polled: a held fix sequence's search (search.by_sequence).
std::unique_ptr<RouteOptimizer> make_route_search_from(std::size_t n, std::vector<double> x0, std::uint32_t seed,
        std::vector<bool> frozen);

// A MADS polish from x0, already evaluated with key key0, at poll size `poll` (route_search.cpp's MADS:
// orthogonal polls, success doubles the poll to 0.5, failure halves it, converged under 1e-3).
// Coordinates `frozen` (where given) are not polled.
std::unique_ptr<RouteOptimizer> make_route_polish(std::size_t n, std::vector<double> x0, double key0, double poll,
        std::uint32_t seed, std::vector<bool> frozen = {});

// Gaussian-process regression with a Matern 5/2 kernel and a length per coordinate, for the Bayesian
// optimizer (exposed for its tests).
class RouteGp
{
public:
    // Fits the lengths, the signal variance and the noise by maximizing the marginal likelihood (on at
    // most fit_points of the data), then conditions on all of it.  Targets are standardized inside.
    void fit(const std::vector<std::vector<double>>& x, const std::vector<double>& y, std::size_t fit_points,
            std::uint32_t seed);
    // Conditions on new data with the hyperparameters of the last fit.
    void condition(const std::vector<std::vector<double>>& x, const std::vector<double>& y);
    void predict(const std::vector<double>& x, double& mean, double& sd) const;
    bool ready() const
    {
        return !alpha_.empty();
    }
    const std::vector<double>& lengths() const
    {
        return lengths_;
    }

private:
    double kernel(const std::vector<double>& a, const std::vector<double>& b) const;
    std::vector<std::vector<double>> x_;
    std::vector<double> lengths_;
    double signal_ = 1.0, noise_ = 1e-4, y_mean_ = 0.0, y_scale_ = 1.0;
    std::vector<double> chol_, alpha_; // lower Cholesky factor (row major) and K^-1 (y - mean)
    std::vector<double> previous_;     // the last fit's hyperparameters in the cube: the next fit starts there
};

} // namespace niceops
