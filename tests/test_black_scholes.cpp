// Unit tests for the Black-Scholes closed-form prices (src/black_scholes.cpp).
#include <algorithm>
#include <cmath>
#include <stdexcept>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <optpricer/black_scholes.hpp>

using Catch::Matchers::WithinAbs;

// Hull's worked example in the Black-Scholes-Merton chapter:
// S = 42, K = 40, r = 10%, sigma = 20%, T = 0.5 years -> call ~ 4.76, put ~ 0.81.
// Hull rounds to 2 decimals, so the true value is within +/- 0.005 of the printed one.
TEST_CASE("Black-Scholes matches Hull's worked example", "[black_scholes][reference]") {
    const double S = 42.0, K = 40.0, r = 0.10, sigma = 0.20, T = 0.5;
    REQUIRE_THAT(optpricer::bs_call_price(S, K, r, sigma, T), WithinAbs(4.76, 0.005));
    REQUIRE_THAT(optpricer::bs_put_price(S, K, r, sigma, T), WithinAbs(0.81, 0.005));
}

// Put-call parity: C - P = S - K e^{-rT}. It is an exact identity (model-free),
// so the only error left is floating-point rounding: tolerance 1e-10 on prices of
// order 100 leaves a wide margin above double precision (~1e-14 here).
// GENERATE runs the test for every combination: 3 x 3 x 2 x 3 = 54 cases.
TEST_CASE("Put-call parity holds across a grid of inputs", "[black_scholes][parity]") {
    const double r = 0.05;
    const double S = GENERATE(80.0, 100.0, 120.0);
    const double K = GENERATE(90.0, 100.0, 110.0);
    const double sigma = GENERATE(0.10, 0.30);
    const double T = GENERATE(0.25, 1.0, 2.0);
    CAPTURE(S, K, sigma, T);

    const double call = optpricer::bs_call_price(S, K, r, sigma, T);
    const double put = optpricer::bs_put_price(S, K, r, sigma, T);
    REQUIRE_THAT(call - put, WithinAbs(S - K * std::exp(-r * T), 1e-10));
}

// No-arbitrage bounds for a European call on a non-dividend stock:
//   max(S - K e^{-rT}, 0) <= C <= S
// and for a European put:
//   max(K e^{-rT} - S, 0) <= P <= K e^{-rT}.
// A price outside these bounds would allow a riskless profit.
TEST_CASE("Prices respect the no-arbitrage bounds", "[black_scholes][bounds]") {
    const double r = 0.05;
    const double S = GENERATE(50.0, 100.0, 150.0);
    const double K = 100.0;
    const double sigma = GENERATE(0.05, 0.25, 0.80);
    const double T = GENERATE(0.1, 1.0, 5.0);
    CAPTURE(S, sigma, T);

    const double discK = K * std::exp(-r * T);
    const double call = optpricer::bs_call_price(S, K, r, sigma, T);
    const double put = optpricer::bs_put_price(S, K, r, sigma, T);

    REQUIRE(call >= std::max(S - discK, 0.0) - 1e-12);
    REQUIRE(call <= S + 1e-12);
    REQUIRE(put >= std::max(discK - S, 0.0) - 1e-12);
    REQUIRE(put <= discK + 1e-12);
}

// Monotonicity: a call is worth more when S rises or sigma rises,
// and less when K rises (a put is the opposite for S and K).
TEST_CASE("Prices move in the right direction", "[black_scholes][monotonic]") {
    const double S = 100.0, K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    const double c = optpricer::bs_call_price(S, K, r, sigma, T);
    const double p = optpricer::bs_put_price(S, K, r, sigma, T);

    REQUIRE(optpricer::bs_call_price(S + 1.0, K, r, sigma, T) > c);
    REQUIRE(optpricer::bs_call_price(S, K + 1.0, r, sigma, T) < c);
    REQUIRE(optpricer::bs_call_price(S, K, r, sigma + 0.05, T) > c);
    REQUIRE(optpricer::bs_put_price(S + 1.0, K, r, sigma, T) < p);
    REQUIRE(optpricer::bs_put_price(S, K + 1.0, r, sigma, T) > p);
    REQUIRE(optpricer::bs_put_price(S, K, r, sigma + 0.05, T) > p);
}

// Invalid inputs must throw std::invalid_argument (see NOTES: Design decisions).
// Tagged [.] = hidden: it is skipped by default until input validation is implemented.
// Once it is, delete the "[.]" from the tag so it runs with the others.
TEST_CASE("Invalid inputs throw", "[black_scholes][validation]") {
    REQUIRE_THROWS_AS(optpricer::bs_call_price(100.0, 100.0, 0.05, -0.2, 1.0), std::invalid_argument); // sigma < 0
    REQUIRE_THROWS_AS(optpricer::bs_call_price(100.0, 100.0, 0.05, 0.0, 1.0), std::invalid_argument);  // sigma = 0
    REQUIRE_THROWS_AS(optpricer::bs_call_price(100.0, 100.0, 0.05, 0.2, -1.0), std::invalid_argument); // T < 0
    REQUIRE_THROWS_AS(optpricer::bs_call_price(-5.0, 100.0, 0.05, 0.2, 1.0), std::invalid_argument);   // S < 0
    REQUIRE_THROWS_AS(optpricer::bs_call_price(100.0, 0.0, 0.05, 0.2, 1.0), std::invalid_argument);    // K = 0
    REQUIRE_THROWS_AS(optpricer::bs_put_price(100.0, 100.0, 0.05, -0.2, 1.0), std::invalid_argument);  // put too
}