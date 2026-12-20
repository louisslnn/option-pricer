#include <optpricer/finite_difference.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace optpricer {

namespace {

// The spatial grid: S_j = j * dS for j = 0..M, built so that the spot is exactly node j0.
struct Grid {
    std::size_t M;    // number of intervals (M + 1 nodes)
    std::size_t j0;   // index of the node equal to the spot
    double dS;
};

void validate(double S, double K, double sigma, double T, std::size_t n_space) {
    if (S <= 0 || K <= 0 || sigma <= 0 || T <= 0)
        throw std::invalid_argument("S, K, sigma and T should be strictly positive.");
    if (n_space < 3)
        throw std::invalid_argument("n_space should be at least 3.");
}

Grid make_grid(double S, double K, double sigma, double T, std::size_t M) {
    // Far boundary: 4 standard deviations of ln(S_T) above the larger of S and K,
    // where the option's value is known (call ~ S - K e^{-rt}, put ~ 0).
    const double s_max_target = std::max(S, K) * std::exp(4.0 * sigma * std::sqrt(T));
    // Put the spot on a node, strictly inside the grid.
    const double ratio = S / s_max_target * static_cast<double>(M);
    const std::size_t j0 = std::min<std::size_t>(
        std::max<std::size_t>(1, static_cast<std::size_t>(std::lround(ratio))), M - 1);
    return {M, j0, S / static_cast<double>(j0)};
}

double payoff(OptionType type, double spot, double K) {
    return (type == OptionType::Call) ? std::max(spot - K, 0.0) : std::max(K - spot, 0.0);
}

// Solves a tridiagonal system with the Thomas algorithm (Gaussian elimination specialised
// to three diagonals, O(n)). lower[i] multiplies x[i-1], diag[i] x[i], upper[i] x[i+1].
// rhs is overwritten with the solution.
void solve_tridiagonal(const std::vector<double>& lower, const std::vector<double>& diag,
                       const std::vector<double>& upper, std::vector<double>& rhs) {
    const std::size_t n = diag.size();
    std::vector<double> c_prime(n);
    double denom = diag[0];
    c_prime[0] = upper[0] / denom;
    rhs[0] /= denom;
    for (std::size_t i = 1; i < n; ++i) {
        denom = diag[i] - lower[i] * c_prime[i - 1];
        c_prime[i] = upper[i] / denom;
        rhs[i] = (rhs[i] - lower[i] * rhs[i - 1]) / denom;
    }
    for (std::size_t i = n - 1; i-- > 0;) {
        rhs[i] -= c_prime[i] * rhs[i + 1];
    }
}

}  // namespace

std::size_t fd_explicit_min_time_steps(double S, double K, double r, double sigma, double T,
                                       std::size_t n_space) {
    validate(S, K, sigma, T, n_space);
    const double M = static_cast<double>(n_space);
    // Stability of the explicit scheme at the top node j = M: dt <= 1 / (sigma^2 M^2 + r).
    return static_cast<std::size_t>(std::ceil(T * (sigma * sigma * M * M + std::max(r, 0.0))));
}

FdResult fd_price(double S, double K, double r, double sigma, double T,
                  OptionType type, ExerciseStyle style, FdScheme scheme,
                  std::size_t n_space, std::size_t n_time) {
    validate(S, K, sigma, T, n_space);
    if (n_time < 1)
        throw std::invalid_argument("n_time should be at least 1.");

    const Grid g = make_grid(S, K, sigma, T, n_space);
    const std::size_t M = g.M;
    const double dt = T / static_cast<double>(n_time);
    const bool american = (style == ExerciseStyle::American);

    // We march in tau = time to maturity, from tau = 0 (the payoff) to tau = T (today).
    // In tau the Black-Scholes PDE reads  V_tau = 0.5 sigma^2 S^2 V_SS + r S V_S - r V.
    // With S_j = j dS, central differences give, at interior node j,
    //   (L V)_j = a_j V_{j-1} + b_j V_j + c_j V_{j+1}     (already multiplied by dt)
    std::vector<double> a(M + 1), b(M + 1), c(M + 1);
    for (std::size_t j = 1; j < M; ++j) {
        const double jd = static_cast<double>(j);
        a[j] = 0.5 * dt * (sigma * sigma * jd * jd - r * jd);
        b[j] = -dt * (sigma * sigma * jd * jd + r);
        c[j] = 0.5 * dt * (sigma * sigma * jd * jd + r * jd);
    }

    // Terminal condition: the payoff (also the early-exercise value for American options).
    std::vector<double> V(M + 1), exercise(M + 1);
    for (std::size_t j = 0; j <= M; ++j) {
        exercise[j] = payoff(type, static_cast<double>(j) * g.dS, K);
        V[j] = exercise[j];
    }

    // Boundary values at time-to-maturity tau.
    const double s_max = static_cast<double>(M) * g.dS;
    auto lower_boundary = [&](double tau) {
        if (type == OptionType::Call) return 0.0;              // a call is worthless at S = 0
        return american ? K : K * std::exp(-r * tau);          // a put pays K (or its PV)
    };
    auto upper_boundary = [&](double tau) {
        if (type == OptionType::Put) return 0.0;               // a put is worthless for large S
        return s_max - K * std::exp(-r * tau);                 // deep ITM call ~ forward
    };

    std::vector<double> lower(M - 1), diag(M - 1), upper(M - 1), rhs(M - 1);
    std::vector<double> V_new(M + 1);

    for (std::size_t n = 0; n < n_time; ++n) {
        const double tau_new = static_cast<double>(n + 1) * dt;

        // theta = 0 explicit, 1 implicit, 1/2 Crank-Nicolson. Rannacher start: the first two
        // Crank-Nicolson steps are implicit, which damps the spurious oscillations that the
        // payoff's kink otherwise creates (visible mostly in gamma).
        double theta = 0.5;
        if (scheme == FdScheme::Explicit) theta = 0.0;
        else if (scheme == FdScheme::Implicit) theta = 1.0;
        else if (n < 2) theta = 1.0;

        V_new[0] = lower_boundary(tau_new);
        V_new[M] = upper_boundary(tau_new);

        if (theta == 0.0) {
            // Explicit: V_new = (I + L) V, node by node.
            for (std::size_t j = 1; j < M; ++j)
                V_new[j] = a[j] * V[j - 1] + (1.0 + b[j]) * V[j] + c[j] * V[j + 1];
        } else {
            // (I - theta L) V_new = (I + (1 - theta) L) V, a tridiagonal system for the
            // interior nodes j = 1..M-1; known boundary values move to the right-hand side.
            for (std::size_t j = 1; j < M; ++j) {
                const std::size_t i = j - 1;
                lower[i] = -theta * a[j];
                diag[i] = 1.0 - theta * b[j];
                upper[i] = -theta * c[j];
                rhs[i] = V[j] + (1.0 - theta) * (a[j] * V[j - 1] + b[j] * V[j] + c[j] * V[j + 1]);
            }
            rhs[0] += theta * a[1] * V_new[0];
            rhs[M - 2] += theta * c[M - 1] * V_new[M];
            solve_tridiagonal(lower, diag, upper, rhs);
            for (std::size_t j = 1; j < M; ++j) V_new[j] = rhs[j - 1];
        }

        // American: the holder exercises whenever that is worth more than continuing.
        // (Projection after each step; PSOR would solve this exactly at each step.)
        if (american)
            for (std::size_t j = 0; j <= M; ++j) V_new[j] = std::max(V_new[j], exercise[j]);

        V.swap(V_new);
    }

    const std::size_t j = g.j0;
    const double delta = (V[j + 1] - V[j - 1]) / (2.0 * g.dS);
    const double gamma = (V[j + 1] - 2.0 * V[j] + V[j - 1]) / (g.dS * g.dS);
    return {V[j], delta, gamma};
}

}  // namespace optpricer
