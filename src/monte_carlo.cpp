#include <optpricer/monte_carlo.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <stdexcept>

namespace optpricer {

namespace {

// Payoff of a European option at maturity, given the terminal price.
double payoff(OptionType type, double spot, double K) {
    return (type == OptionType::Call) ? std::max(spot - K, 0.0) : std::max(K - spot, 0.0);
}

}  

McResult mc_european_price(double S, double K, double r, double sigma, double T,
                           OptionType type, std::size_t n_paths, std::uint64_t seed,
                           VarianceReduction vr) {
    if (S <= 0 || K <= 0 || sigma <= 0 || T <= 0)
        throw std::invalid_argument("S, K, sigma and T should be strictly positive.");

    const bool antithetic = (vr == VarianceReduction::Antithetic ||
                             vr == VarianceReduction::AntitheticControlVariate);
    const bool control = (vr == VarianceReduction::ControlVariate ||
                          vr == VarianceReduction::AntitheticControlVariate);

    // Number of INDEPENDENT samples. With antithetics, each sample is the average of a
    // pair of paths (Z, -Z), so there are half as many samples as paths.
    const std::size_t n_samples = antithetic ? n_paths / 2 : n_paths;
    // The control variate estimates its coefficient from the samples, which uses up one
    // more degree of freedom, so it needs at least 3 samples.
    const std::size_t min_samples = control ? 3 : 2;
    if (n_samples < min_samples)
        throw std::invalid_argument("Not enough paths for the requested Monte Carlo method.");

    const double drift = (r - 0.5 * sigma * sigma) * T;
    const double vol_term = sigma * std::sqrt(T);
    const double discount_factor = std::exp(-r * T);

    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);

    // Running sums for y = discounted payoff and x = discounted terminal price (the control).
    double sum_y = 0.0, sum_yy = 0.0;
    double sum_x = 0.0, sum_xx = 0.0, sum_xy = 0.0;

    for (std::size_t i = 0; i < n_samples; ++i) {
        const double Z = normal(rng);

        const double spot = S * std::exp(drift + vol_term * Z);
        double y = discount_factor * payoff(type, spot, K);
        double x = discount_factor * spot;

        if (antithetic) {
            // Mirror path driven by -Z; the pair average is one sample.
            const double spot_mirror = S * std::exp(drift - vol_term * Z);
            y = 0.5 * (y + discount_factor * payoff(type, spot_mirror, K));
            x = 0.5 * (x + discount_factor * spot_mirror);
        }

        sum_y += y;
        sum_yy += y * y;
        if (control) {
            sum_x += x;
            sum_xx += x * x;
            sum_xy += x * y;
        }
    }

    const double n = static_cast<double>(n_samples);
    const double mean_y = sum_y / n;
    // Clamp at 0: rounding in sum_yy - n * mean_y^2 can make a tiny variance slightly negative.
    const double var_y = std::max((sum_yy - n * mean_y * mean_y) / (n - 1.0), 0.0);

    if (!control) {
        return {mean_y, std::sqrt(var_y / n)};
    }

    // Control variate. Under the risk-neutral measure, E[e^{-rT} S_T] = S exactly, so
    //   y_cv = y - b * (x - S)
    // has the same expectation as y for any b. The b that minimises its variance is
    //   b* = Cov(y, x) / Var(x),
    // estimated here from the same samples (the resulting bias is O(1/n), negligible).
    // The variance becomes Var(y) * (1 - rho^2), where rho = Corr(y, x).
    const double mean_x = sum_x / n;
    const double var_x = std::max((sum_xx - n * mean_x * mean_x) / (n - 1.0), 0.0);
    const double cov_xy = (sum_xy - n * mean_x * mean_y) / (n - 1.0);

    const double b = (var_x > 0.0) ? cov_xy / var_x : 0.0;
    const double price = mean_y - b * (mean_x - S);

    // Residual variance of y after regressing on x (n - 2 degrees of freedom: b and the mean).
    const double var_cv = std::max((var_y - b * cov_xy) * (n - 1.0) / (n - 2.0), 0.0);
    return {price, std::sqrt(var_cv / n)};
}

}  // namespace optpricer