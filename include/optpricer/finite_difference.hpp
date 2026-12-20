#pragma once

#include <cstddef>   // std::size_t

#include <optpricer/option_type.hpp>

namespace optpricer {

// European options can only be exercised at maturity; American options at any time.
enum class ExerciseStyle { European, American };

// Time-stepping scheme for the Black-Scholes PDE (all are theta-schemes):
//   Explicit       theta = 0    cheap per step, but only stable for small time steps
//   Implicit       theta = 1    unconditionally stable, first order in time
//   CrankNicolson  theta = 1/2  unconditionally stable, second order in time
//                               (started with 2 implicit "Rannacher" steps to damp the
//                               oscillations caused by the kink in the payoff)
enum class FdScheme { Explicit, Implicit, CrankNicolson };

// Price and the two Greeks that come for free from the grid.
struct FdResult {
    double price;
    double delta;   // central difference on the grid
    double gamma;   // central second difference on the grid
};

// Prices a European or American option by solving the Black-Scholes PDE on a grid of
// n_space price intervals and n_time time steps. The grid is aligned so that the spot S
// falls exactly on a node. Same units as black_scholes.hpp.
// Throws std::invalid_argument if S, K, sigma or T <= 0, n_space < 3 or n_time < 1.
// With FdScheme::Explicit, too few time steps make the scheme unstable (see
// fd_explicit_min_time_steps): the result is then meaningless, by design of the scheme.
FdResult fd_price(double S, double K, double r, double sigma, double T,
                  OptionType type, ExerciseStyle style, FdScheme scheme,
                  std::size_t n_space, std::size_t n_time);

// Smallest number of time steps for which the explicit scheme is stable on the grid that
// fd_price builds for these inputs (condition: dt <= 1 / (sigma^2 * M^2 + r), M = n_space).
std::size_t fd_explicit_min_time_steps(double S, double K, double r, double sigma, double T,
                                       std::size_t n_space);

}  // namespace optpricer
