// Unit tests for the Monte Carlo European pricer (src/monte_carlo.cpp).
//
// Monte Carlo results are random, so most checks are STATISTICAL: the closed-form
// Black-Scholes price is the ground truth, and the MC estimate must fall within a few
// standard errors of it. With a 4-standard-error band, a correct pricer fails a given
// check with probability ~6e-5; with fixed seeds the tests are deterministic anyway.
//
// Note: std::normal_distribution is not specified by the C++ standard, so the same seed
// gives different numbers on macOS (libc++) and Linux (libstdc++). That is why no test
// compares against a hard-coded MC number.
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <optpricer/black_scholes.hpp>
#include <optpricer/monte_carlo.hpp>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using optpricer::OptionType;
using optpricer::mc_european_price;

namespace {
constexpr std::size_t kPaths = 200000;
constexpr std::uint64_t kSeed = 20261219;
}  // namespace

// Convergence to the closed form: |MC - BS| < 4 standard errors, for calls and puts,
// in the money, at the money and out of the money.
TEST_CASE("MC price is within 4 standard errors of Black-Scholes", "[mc][convergence]") {
    const double r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double K = 100.0;
    const double sigma = GENERATE(0.15, 0.40);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, sigma, T);

    const auto call = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed);
    const auto put = mc_european_price(S, K, r, sigma, T, OptionType::Put, kPaths, kSeed + 1);
    const double bs_call = optpricer::bs_call_price(S, K, r, sigma, T);
    const double bs_put = optpricer::bs_put_price(S, K, r, sigma, T);
    CAPTURE(call.price, call.std_error, bs_call, put.price, put.std_error, bs_put);

    REQUIRE(std::abs(call.price - bs_call) < 4.0 * call.std_error);
    REQUIRE(std::abs(put.price - bs_put) < 4.0 * put.std_error);
}

// Hull's example with 10^6 paths: a quick end-to-end sanity check.
TEST_CASE("MC reproduces Hull's example", "[mc][reference]") {
    const auto res = mc_european_price(42.0, 40.0, 0.10, 0.20, 0.5, OptionType::Call, 1000000, kSeed);
    CAPTURE(res.price, res.std_error);
    REQUIRE(std::abs(res.price - 4.759422392871532) < 4.0 * res.std_error);
    REQUIRE(res.std_error < 0.01);
}

// The standard error must shrink like 1/sqrt(N): 4x more paths -> half the error.
// The SE is itself estimated, so allow 5% on the ratio (its relative noise at these N
// is well below 1%).
TEST_CASE("Standard error scales like 1/sqrt(N)", "[mc][convergence]") {
    const double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    const auto small = mc_european_price(S, K, r, sigma, T, OptionType::Call, 50000, kSeed);
    const auto big = mc_european_price(S, K, r, sigma, T, OptionType::Call, 200000, kSeed + 7);
    CAPTURE(small.std_error, big.std_error);
    REQUIRE_THAT(big.std_error / small.std_error, WithinAbs(0.5, 0.025));
}

// Reproducibility: same inputs and seed -> bit-identical result (on the same platform).
// Different seeds -> different estimates.
TEST_CASE("Same seed gives the same result; different seeds differ", "[mc][seed]") {
    const auto a = mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 10000, 1);
    const auto b = mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 10000, 1);
    const auto c = mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 10000, 2);
    REQUIRE(a.price == b.price);
    REQUIRE(a.std_error == b.std_error);
    REQUIRE(a.price != c.price);
}

// Put-call parity, pathwise: with the SAME seed, call and put see the same S_T on every
// path, and (S_T - K)^+ - (K - S_T)^+ = S_T - K exactly. So
//   C_mc - P_mc = e^{-rT} * (mean of S_T) - K e^{-rT},
// which estimates S - K e^{-rT} (because E[S_T] = S e^{rT} under the risk-neutral measure).
// Its standard error is e^{-rT} * sd(S_T) / sqrt(N), with sd(S_T) = S e^{rT} sqrt(e^{sigma^2 T} - 1).
TEST_CASE("MC call and put satisfy put-call parity within the error", "[mc][parity]") {
    const double r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double K = GENERATE(90.0, 110.0);
    const double sigma = 0.3, T = 1.0;
    CAPTURE(S, K);

    const auto call = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed);
    const auto put = mc_european_price(S, K, r, sigma, T, OptionType::Put, kPaths, kSeed);

    const double sd_ST = S * std::exp(r * T) * std::sqrt(std::exp(sigma * sigma * T) - 1.0);
    const double se_parity = std::exp(-r * T) * sd_ST / std::sqrt(static_cast<double>(kPaths));
    REQUIRE(std::abs((call.price - put.price) - (S - K * std::exp(-r * T))) < 4.0 * se_parity);
}

// Basic sanity: prices and errors are non-negative and finite, even far out of the money
// where almost every path pays zero.
TEST_CASE("MC output is finite and non-negative", "[mc][bounds]") {
    const auto otm = mc_european_price(100.0, 300.0, 0.05, 0.2, 0.25, OptionType::Call, 10000, kSeed);
    REQUIRE(std::isfinite(otm.price));
    REQUIRE(std::isfinite(otm.std_error));
    REQUIRE(otm.price >= 0.0);
    REQUIRE(otm.std_error >= 0.0);
}

TEST_CASE("MC rejects invalid inputs", "[mc][validation]") {
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, -0.2, 1.0, OptionType::Call, 1000, 1), std::invalid_argument);
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 0.0, OptionType::Call, 1000, 1), std::invalid_argument);
    REQUIRE_THROWS_AS(mc_european_price(-1.0, 100.0, 0.05, 0.2, 1.0, OptionType::Put, 1000, 1), std::invalid_argument);
    REQUIRE_THROWS_AS(mc_european_price(100.0, 0.0, 0.05, 0.2, 1.0, OptionType::Put, 1000, 1), std::invalid_argument);
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 1, 1), std::invalid_argument);
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 0, 1), std::invalid_argument);
}

// ---------------------------------------------------------------------------
// Antithetic variates
// ---------------------------------------------------------------------------
using optpricer::VarianceReduction;

// Still unbiased: within 4 (antithetic) standard errors of the closed form.
TEST_CASE("Antithetic MC price is within 4 standard errors of Black-Scholes", "[mc][antithetic][convergence]") {
    const double r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double K = 100.0;
    const double sigma = GENERATE(0.15, 0.40);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, sigma, T);

    const auto call = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, VarianceReduction::Antithetic);
    const auto put = mc_european_price(S, K, r, sigma, T, OptionType::Put, kPaths, kSeed + 1, VarianceReduction::Antithetic);
    CAPTURE(call.price, call.std_error, put.price, put.std_error);

    REQUIRE(std::abs(call.price - optpricer::bs_call_price(S, K, r, sigma, T)) < 4.0 * call.std_error);
    REQUIRE(std::abs(put.price - optpricer::bs_put_price(S, K, r, sigma, T)) < 4.0 * put.std_error);
}

// At the same cost (same number of payoff evaluations), antithetics must reduce the
// standard error for European calls and puts: their payoffs are monotone in Z, so
// Y(Z) and Y(-Z) are negatively correlated.
TEST_CASE("Antithetic variates reduce the standard error at equal cost", "[mc][antithetic][variance]") {
    const double r = 0.05, K = 100.0, T = 1.0;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double sigma = GENERATE(0.2, 0.4);
    CAPTURE(S, sigma);

    for (const auto type : {OptionType::Call, OptionType::Put}) {
        const auto plain = mc_european_price(S, K, r, sigma, T, type, kPaths, kSeed, VarianceReduction::None);
        const auto anti = mc_european_price(S, K, r, sigma, T, type, kPaths, kSeed, VarianceReduction::Antithetic);
        CAPTURE(plain.std_error, anti.std_error);
        REQUIRE(anti.std_error < plain.std_error);
    }
}

// The default argument keeps old call sites working: no 9th argument means plain MC.
TEST_CASE("Default variance reduction is None", "[mc][antithetic]") {
    const auto implicit = mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 10000, 3);
    const auto explicit_none = mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 10000, 3, VarianceReduction::None);
    REQUIRE(implicit.price == explicit_none.price);
    REQUIRE(implicit.std_error == explicit_none.std_error);
}

// Antithetic needs at least 2 pairs (4 paths) to estimate a variance.
TEST_CASE("Antithetic MC rejects too few paths", "[mc][antithetic][validation]") {
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 3, 1, VarianceReduction::Antithetic), std::invalid_argument);
    REQUIRE_NOTHROW(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 4, 1, VarianceReduction::Antithetic));
}

// ---------------------------------------------------------------------------
// Control variates (control = discounted terminal price, E = S exactly)
// ---------------------------------------------------------------------------

// Still unbiased (to within the O(1/n) bias of estimating b): within 4 SE of the closed form.
TEST_CASE("Control-variate MC prices are within 4 standard errors of Black-Scholes", "[mc][cv][convergence]") {
    const double r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double K = 100.0;
    const double sigma = GENERATE(0.15, 0.40);
    const double T = GENERATE(0.5, 2.0);
    const auto vr = GENERATE(VarianceReduction::ControlVariate, VarianceReduction::AntitheticControlVariate);
    CAPTURE(S, sigma, T, static_cast<int>(vr));

    const auto call = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, vr);
    const auto put = mc_european_price(S, K, r, sigma, T, OptionType::Put, kPaths, kSeed + 1, vr);
    CAPTURE(call.price, call.std_error, put.price, put.std_error);

    REQUIRE(std::abs(call.price - optpricer::bs_call_price(S, K, r, sigma, T)) < 4.0 * call.std_error);
    REQUIRE(std::abs(put.price - optpricer::bs_put_price(S, K, r, sigma, T)) < 4.0 * put.std_error);
}

// At equal cost, the control variate beats plain MC, and for calls in or at the money
// (where the payoff is strongly correlated with S_T) it also beats antithetics.
TEST_CASE("Control variate reduces the standard error", "[mc][cv][variance]") {
    const double r = 0.05, K = 100.0, T = 1.0, sigma = 0.25;
    const double S = GENERATE(100.0, 120.0);
    CAPTURE(S);

    const auto plain = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, VarianceReduction::None);
    const auto anti = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, VarianceReduction::Antithetic);
    const auto cv = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, VarianceReduction::ControlVariate);
    const auto both = mc_european_price(S, K, r, sigma, T, OptionType::Call, kPaths, kSeed, VarianceReduction::AntitheticControlVariate);
    CAPTURE(plain.std_error, anti.std_error, cv.std_error, both.std_error);

    REQUIRE(cv.std_error < plain.std_error);
    REQUIRE(cv.std_error < anti.std_error);
    REQUIRE(both.std_error < plain.std_error);
}

// The control-variate idea is visible in put-call parity: a call minus a put IS the control
// (minus a constant), so pricing the call with the control variate removes almost all the
// noise that put-call parity cancels. Deep in the money, the call is nearly linear in S_T,
// so the variance reduction factor (SE_plain / SE_cv)^2 is large.
TEST_CASE("Control variate gives a large gain deep in the money", "[mc][cv][variance]") {
    const auto plain = mc_european_price(150.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, kPaths, kSeed, VarianceReduction::None);
    const auto cv = mc_european_price(150.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, kPaths, kSeed, VarianceReduction::ControlVariate);
    const double factor = (plain.std_error / cv.std_error) * (plain.std_error / cv.std_error);
    CAPTURE(plain.std_error, cv.std_error, factor);
    REQUIRE(factor > 20.0);
}

TEST_CASE("Control variate rejects too few paths", "[mc][cv][validation]") {
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 2, 1, VarianceReduction::ControlVariate), std::invalid_argument);
    REQUIRE_NOTHROW(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 3, 1, VarianceReduction::ControlVariate));
    REQUIRE_THROWS_AS(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 5, 1, VarianceReduction::AntitheticControlVariate), std::invalid_argument);
    REQUIRE_NOTHROW(mc_european_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, 6, 1, VarianceReduction::AntitheticControlVariate));
}