// Unit tests for the finite-difference PDE pricer (src/finite_difference.cpp).
// For European options the closed form is the ground truth; for American options there is
// no closed form, so the tests check the properties any correct price must have.
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <optpricer/black_scholes.hpp>
#include <optpricer/finite_difference.hpp>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using optpricer::ExerciseStyle;
using optpricer::FdScheme;
using optpricer::OptionType;
using optpricer::fd_price;

// ---------------------------------------------------------------------------
// European options: compare with Black-Scholes
// ---------------------------------------------------------------------------

// Crank-Nicolson on a 400 x 400 grid: price within 0.005 (or 0.1% for large prices),
// delta within 5e-4 and gamma within 1e-4 of the closed form, for calls and puts in, at and
// out of the money. High volatility and long maturity need a wider price grid, so for the
// same number of nodes the spacing dS is coarser and the error larger: hence the relative
// tolerance. (At the money with sigma = 20%, T = 1 the measured error is ~1e-3.)
TEST_CASE("Crank-Nicolson matches Black-Scholes for European options", "[fd][european]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double sigma = GENERATE(0.2, 0.4);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, sigma, T);

    const auto call = fd_price(S, K, r, sigma, T, OptionType::Call, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);
    const auto put = fd_price(S, K, r, sigma, T, OptionType::Put, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);

    const double bs_call = optpricer::bs_call_price(S, K, r, sigma, T);
    const double bs_put = optpricer::bs_put_price(S, K, r, sigma, T);
    REQUIRE_THAT(call.price, WithinAbs(bs_call, 5e-3) || WithinRel(bs_call, 1e-3));
    REQUIRE_THAT(put.price, WithinAbs(bs_put, 5e-3) || WithinRel(bs_put, 1e-3));
    REQUIRE_THAT(call.delta, WithinAbs(optpricer::bs_call_delta(S, K, r, sigma, T), 5e-4));
    REQUIRE_THAT(put.delta, WithinAbs(optpricer::bs_put_delta(S, K, r, sigma, T), 5e-4));
    REQUIRE_THAT(call.gamma, WithinAbs(optpricer::bs_gamma(S, K, r, sigma, T), 1e-4));
    REQUIRE_THAT(put.gamma, WithinAbs(optpricer::bs_gamma(S, K, r, sigma, T), 1e-4));
}

// Hull's worked example through the PDE: the same 4.76 / 0.81 as the closed form.
TEST_CASE("Finite differences reproduce Hull's example", "[fd][reference]") {
    const auto call = fd_price(42.0, 40.0, 0.10, 0.20, 0.5, OptionType::Call, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);
    const auto put = fd_price(42.0, 40.0, 0.10, 0.20, 0.5, OptionType::Put, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);
    REQUIRE_THAT(call.price, WithinAbs(4.76, 0.005));
    REQUIRE_THAT(put.price, WithinAbs(0.81, 0.005));
}

// Order of convergence. Refining the grid by 2 in space and time:
//   Crank-Nicolson (second order) divides the error by ~4,
//   implicit (first order in time) divides it by noticeably less.
TEST_CASE("Crank-Nicolson converges at second order, implicit at a lower order", "[fd][convergence]") {
    const double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    const double exact = optpricer::bs_call_price(S, K, r, sigma, T);
    auto err = [&](FdScheme scheme, std::size_t n) {
        return std::abs(fd_price(S, K, r, sigma, T, OptionType::Call, ExerciseStyle::European, scheme, n, n).price - exact);
    };

    const double cn_ratio = err(FdScheme::CrankNicolson, 100) / err(FdScheme::CrankNicolson, 200);
    const double imp_ratio = err(FdScheme::Implicit, 100) / err(FdScheme::Implicit, 200);
    CAPTURE(cn_ratio, imp_ratio);
    REQUIRE(cn_ratio > 3.5);
    REQUIRE(cn_ratio < 4.5);
    REQUIRE(imp_ratio < cn_ratio);
    REQUIRE(err(FdScheme::CrankNicolson, 200) < err(FdScheme::Implicit, 200));
}

// The explicit scheme works when the time step respects the stability condition
// dt <= 1 / (sigma^2 M^2 + r) ...
TEST_CASE("Explicit scheme is accurate when stable", "[fd][explicit]") {
    const double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    const std::size_t M = 100;
    const std::size_t n_stable = optpricer::fd_explicit_min_time_steps(S, K, r, sigma, T, M);
    const auto res = fd_price(S, K, r, sigma, T, OptionType::Call, ExerciseStyle::European, FdScheme::Explicit, M, n_stable);
    REQUIRE_THAT(res.price, WithinAbs(optpricer::bs_call_price(S, K, r, sigma, T), 0.05));
}

// ... and blows up when the time step is too large: errors grow geometrically, step after
// step. Here half the required number of steps gives an absurd price.
TEST_CASE("Explicit scheme blows up when unstable", "[fd][explicit]") {
    const double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    const std::size_t M = 100;
    const std::size_t n_stable = optpricer::fd_explicit_min_time_steps(S, K, r, sigma, T, M);
    const auto res = fd_price(S, K, r, sigma, T, OptionType::Call, ExerciseStyle::European, FdScheme::Explicit, M, n_stable / 2);
    REQUIRE((!std::isfinite(res.price) || std::abs(res.price) > 1e6));
}

// Crank-Nicolson and implicit are unconditionally stable: even 5 time steps (where the
// explicit scheme would need hundreds) give a finite, sensible answer, just less accurate.
TEST_CASE("Implicit schemes are stable with few time steps", "[fd][stability]") {
    for (const auto scheme : {FdScheme::Implicit, FdScheme::CrankNicolson}) {
        const auto res = fd_price(100.0, 100.0, 0.05, 0.2, 1.0, OptionType::Call, ExerciseStyle::European, scheme, 200, 5);
        REQUIRE(std::isfinite(res.price));
        REQUIRE_THAT(res.price, WithinAbs(optpricer::bs_call_price(100.0, 100.0, 0.05, 0.2, 1.0), 0.5));
    }
}

// ---------------------------------------------------------------------------
// American options: no closed form, so test the properties
// ---------------------------------------------------------------------------

// Hull's American put example (S = K = 50, r = 10%, sigma = 40%, T = 5 months).
// The grid price converges as the grid is refined: successive refinements change it by
// less and less, and it settles near 4.28.
TEST_CASE("American put converges as the grid is refined", "[fd][american][convergence]") {
    auto price = [](std::size_t n) {
        return fd_price(50.0, 50.0, 0.10, 0.40, 5.0 / 12.0, OptionType::Put, ExerciseStyle::American, FdScheme::CrankNicolson, n, n).price;
    };
    const double p200 = price(200), p400 = price(400), p800 = price(800);
    CAPTURE(p200, p400, p800);
    REQUIRE(std::abs(p800 - p400) < std::abs(p400 - p200));
    REQUIRE_THAT(p800, WithinAbs(4.28, 0.01));
}

// An American option is worth at least its European counterpart (more rights) and at least
// its immediate exercise value. For a put the early-exercise premium is strictly positive.
TEST_CASE("American put is worth more than European and than its exercise value", "[fd][american]") {
    const double K = 100.0, r = 0.05, T = 1.0;
    const double S = GENERATE(70.0, 90.0, 100.0, 110.0, 130.0);
    const double sigma = GENERATE(0.2, 0.4);
    CAPTURE(S, sigma);

    const auto am = fd_price(S, K, r, sigma, T, OptionType::Put, ExerciseStyle::American, FdScheme::CrankNicolson, 400, 400);
    const auto eu = fd_price(S, K, r, sigma, T, OptionType::Put, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);
    REQUIRE(am.price > eu.price);
    REQUIRE(am.price >= std::max(K - S, 0.0) - 1e-12);
}

// Deep in the money, an American put should be exercised immediately: its value equals the
// payoff K - S, and its delta is -1.
TEST_CASE("Deep ITM American put equals its exercise value", "[fd][american]") {
    const auto am = fd_price(40.0, 100.0, 0.05, 0.2, 1.0, OptionType::Put, ExerciseStyle::American, FdScheme::CrankNicolson, 400, 400);
    REQUIRE_THAT(am.price, WithinAbs(60.0, 1e-9));
    REQUIRE_THAT(am.delta, WithinAbs(-1.0, 1e-9));
}

// Merton's result: without dividends it is never optimal to exercise a call early, so the
// American call equals the European call. On the same grid the two must agree.
TEST_CASE("American call equals European call without dividends", "[fd][american]") {
    const double S = GENERATE(80.0, 100.0, 120.0);
    const auto am = fd_price(S, 100.0, 0.05, 0.3, 1.0, OptionType::Call, ExerciseStyle::American, FdScheme::CrankNicolson, 400, 400);
    const auto eu = fd_price(S, 100.0, 0.05, 0.3, 1.0, OptionType::Call, ExerciseStyle::European, FdScheme::CrankNicolson, 400, 400);
    CAPTURE(S, am.price, eu.price);
    REQUIRE_THAT(am.price, WithinAbs(eu.price, 1e-9));
}

// American put delta lies in [-1, 0] and gamma is non-negative.
TEST_CASE("American put Greeks have the right signs", "[fd][american]") {
    const double S = GENERATE(80.0, 100.0, 120.0);
    const auto am = fd_price(S, 100.0, 0.05, 0.3, 1.0, OptionType::Put, ExerciseStyle::American, FdScheme::CrankNicolson, 400, 400);
    CAPTURE(S, am.delta, am.gamma);
    REQUIRE(am.delta <= 0.0);
    REQUIRE(am.delta >= -1.0);
    REQUIRE(am.gamma >= -1e-9);
}

// ---------------------------------------------------------------------------
// Input validation
// ---------------------------------------------------------------------------
TEST_CASE("FD rejects invalid inputs", "[fd][validation]") {
    auto call = [](double S, double K, double sigma, double T, std::size_t ns, std::size_t nt) {
        return fd_price(S, K, 0.05, sigma, T, OptionType::Call, ExerciseStyle::European, FdScheme::CrankNicolson, ns, nt);
    };
    REQUIRE_THROWS_AS(call(100.0, 100.0, -0.2, 1.0, 100, 100), std::invalid_argument);
    REQUIRE_THROWS_AS(call(100.0, 100.0, 0.2, 0.0, 100, 100), std::invalid_argument);
    REQUIRE_THROWS_AS(call(-1.0, 100.0, 0.2, 1.0, 100, 100), std::invalid_argument);
    REQUIRE_THROWS_AS(call(100.0, 0.0, 0.2, 1.0, 100, 100), std::invalid_argument);
    REQUIRE_THROWS_AS(call(100.0, 100.0, 0.2, 1.0, 2, 100), std::invalid_argument);
    REQUIRE_THROWS_AS(call(100.0, 100.0, 0.2, 1.0, 100, 0), std::invalid_argument);
}