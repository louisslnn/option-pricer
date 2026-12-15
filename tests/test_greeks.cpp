// Unit tests for the Black-Scholes delta and gamma (src/black_scholes.cpp).
#include <cmath>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <optpricer/black_scholes.hpp>

using Catch::Matchers::WithinAbs;
using namespace optpricer;

// Hull's worked example in "The Greek Letters" chapter:
// S = 49, K = 50, r = 5%, sigma = 20%, T = 20 weeks (0.3846 years)
// -> call delta = 0.522, gamma = 0.066.
// Hull prints 3 decimals, so the tolerance is half the last digit: 0.0005.
TEST_CASE("Delta and gamma match Hull's Greeks example", "[greeks][reference]") {
    const double S = 49.0, K = 50.0, r = 0.05, sigma = 0.20, T = 0.3846;
    REQUIRE_THAT(bs_call_delta(S, K, r, sigma, T), WithinAbs(0.522, 0.0005));
    REQUIRE_THAT(bs_gamma(S, K, r, sigma, T), WithinAbs(0.066, 0.0005));
}

// Differentiating put-call parity (C - P = S - K e^{-rT}) with respect to S gives
// delta_call - delta_put = 1. Exact identity -> only rounding error, tight tolerance.
TEST_CASE("Call delta minus put delta equals 1", "[greeks][parity]") {
    const double r = 0.05;
    const double S = GENERATE(60.0, 100.0, 140.0);
    const double K = GENERATE(80.0, 100.0, 120.0);
    const double sigma = GENERATE(0.1, 0.4);
    const double T = GENERATE(0.1, 1.0, 3.0);
    CAPTURE(S, K, sigma, T);
    REQUIRE_THAT(bs_call_delta(S, K, r, sigma, T) - bs_put_delta(S, K, r, sigma, T),
                 WithinAbs(1.0, 1e-12));
}

// Finite-difference ("bump and reprice") checks: this is how a desk validates
// analytic Greeks. Reprice at S+h and S-h and use central differences:
//   delta ~ (V(S+h) - V(S-h)) / (2h)               error O(h^2)
//   gamma ~ (V(S+h) - 2V(S) + V(S-h)) / h^2         error O(h^2) + rounding ~ eps*V/h^2
// h is relative to S (h = 1e-4 * S) so the test works at any price level.
// The tolerances leave room for the O(h^2) truncation and floating-point rounding.
TEST_CASE("Delta matches a central finite difference of the price", "[greeks][bump]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(70.0, 95.0, 100.0, 105.0, 130.0);
    const double sigma = GENERATE(0.15, 0.35);
    const double T = GENERATE(0.25, 1.0, 2.0);
    CAPTURE(S, sigma, T);
    const double h = 1e-4 * S;

    const double fd_call = (bs_call_price(S + h, K, r, sigma, T) - bs_call_price(S - h, K, r, sigma, T)) / (2 * h);
    const double fd_put  = (bs_put_price(S + h, K, r, sigma, T)  - bs_put_price(S - h, K, r, sigma, T))  / (2 * h);

    REQUIRE_THAT(bs_call_delta(S, K, r, sigma, T), WithinAbs(fd_call, 1e-7));
    REQUIRE_THAT(bs_put_delta(S, K, r, sigma, T),  WithinAbs(fd_put, 1e-7));
}

TEST_CASE("Gamma matches finite differences of the price and of delta", "[greeks][bump]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(70.0, 95.0, 100.0, 105.0, 130.0);
    const double sigma = GENERATE(0.15, 0.35);
    const double T = GENERATE(0.25, 1.0, 2.0);
    CAPTURE(S, sigma, T);
    const double gamma = bs_gamma(S, K, r, sigma, T);

    // Second difference of the price: rounding error grows like eps*V/h^2, so h must not be
    // too small; truncation error grows like h^2, so it must not be too big. h = 1e-3 * S
    // balances the two (rounding ~1e-12, truncation ~1e-8 at worst on this grid).
    const double h2 = 1e-3 * S;
    const double fd_from_price = (bs_call_price(S + h2, K, r, sigma, T) - 2 * bs_call_price(S, K, r, sigma, T)
                                  + bs_call_price(S - h2, K, r, sigma, T)) / (h2 * h2);
    REQUIRE_THAT(gamma, WithinAbs(fd_from_price, 1e-6));

    // First difference of delta (gamma is the derivative of delta). Its O(h^2) error is
    // largest for short-dated, low-vol, at-the-money options, where gamma bends most
    // sharply (about 1e-8 here), so the tolerance is 1e-6.
    const double h1 = 1e-4 * S;
    const double fd_from_delta = (bs_call_delta(S + h1, K, r, sigma, T) - bs_call_delta(S - h1, K, r, sigma, T)) / (2 * h1);
    REQUIRE_THAT(gamma, WithinAbs(fd_from_delta, 1e-6));
}

// Shape properties every trader expects:
// - call delta in [0, 1], put delta in [-1, 0]
//   (closed intervals: deep ITM/OTM, delta is so close to 0 or 1 that it rounds to it in double)
// - gamma > 0 (an option's price is convex in S), identical for calls and puts
TEST_CASE("Delta is in range and gamma is positive", "[greeks][bounds]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(50.0, 100.0, 150.0);
    const double sigma = GENERATE(0.1, 0.5);
    const double T = GENERATE(0.1, 2.0);
    CAPTURE(S, sigma, T);
    const double dc = bs_call_delta(S, K, r, sigma, T);
    const double dp = bs_put_delta(S, K, r, sigma, T);
    REQUIRE(dc >= 0.0);
    REQUIRE(dc <= 1.0);
    REQUIRE(dp <= 0.0);
    REQUIRE(dp >= -1.0);
    REQUIRE(bs_gamma(S, K, r, sigma, T) > 0.0);
}

// Limits: deep in the money a call behaves like the stock (delta -> 1);
// deep out of the money it is worthless whatever S does (delta -> 0).
TEST_CASE("Delta goes to its limits deep in and out of the money", "[greeks][limits]") {
    const double K = 100.0, r = 0.05, sigma = 0.2, T = 1.0;
    REQUIRE_THAT(bs_call_delta(400.0, K, r, sigma, T), WithinAbs(1.0, 1e-9));  // deep ITM call
    REQUIRE_THAT(bs_call_delta(25.0, K, r, sigma, T), WithinAbs(0.0, 1e-9));   // deep OTM call
    REQUIRE_THAT(bs_put_delta(25.0, K, r, sigma, T), WithinAbs(-1.0, 1e-9));   // deep ITM put
    REQUIRE_THAT(bs_put_delta(400.0, K, r, sigma, T), WithinAbs(0.0, 1e-9));   // deep OTM put
}

// Why put delta is written as -N(-d1) and not N(d1) - 1:
// for a very deep OTM put (S = 1000, K = 100), N(d1) rounds to exactly 1.0 in double,
// so N(d1) - 1 would return exactly 0 and lose all information.
// -N(-d1) computes the tiny tail probability directly (via erfc) and stays strictly negative.
TEST_CASE("Put delta keeps precision deep out of the money", "[greeks][precision]") {
    const double dp = bs_put_delta(1000.0, 100.0, 0.05, 0.2, 1.0);
    REQUIRE(dp < 0.0);
    REQUIRE(dp > -1e-20);
}

// ---------------------------------------------------------------------------
// Vega
// ---------------------------------------------------------------------------

// Same Hull example as above: vega = 12.1 (per 1.00 change in sigma, i.e. per 100 vol
// points; about 0.121 per vol point). Hull prints 1 decimal -> tolerance 0.05.
TEST_CASE("Vega matches Hull's Greeks example", "[greeks][vega][reference]") {
    REQUIRE_THAT(bs_vega(49.0, 50.0, 0.05, 0.20, 0.3846), WithinAbs(12.1, 0.05));
}

// Bump-and-reprice in sigma: vega ~ (V(sigma+h) - V(sigma-h)) / (2h), with h = 1e-5
// (0.001 vol point). With h = 1e-4 the O(h^2) error reached ~1e-5 for low-vol, long-dated
// options (where vega curves most in sigma), so h is 10x smaller; rounding error is still
// only ~eps * price / h ~ 1e-9. Put-call parity does not depend on sigma, so the call and the put
// must have the same vega: both are checked against their own finite difference.
TEST_CASE("Vega matches a central finite difference in sigma", "[greeks][vega][bump]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(70.0, 100.0, 130.0);
    const double sigma = GENERATE(0.1, 0.25, 0.6);
    const double T = GENERATE(0.25, 1.0, 3.0);
    CAPTURE(S, sigma, T);
    const double h = 1e-5;
    const double vega = bs_vega(S, K, r, sigma, T);

    const double fd_call = (bs_call_price(S, K, r, sigma + h, T) - bs_call_price(S, K, r, sigma - h, T)) / (2 * h);
    const double fd_put  = (bs_put_price(S, K, r, sigma + h, T)  - bs_put_price(S, K, r, sigma - h, T))  / (2 * h);

    REQUIRE_THAT(vega, WithinAbs(fd_call, 1e-5));
    REQUIRE_THAT(vega, WithinAbs(fd_put, 1e-5));
    REQUIRE(vega > 0.0);
}

// Vega and gamma are linked in Black-Scholes: vega = gamma * S^2 * sigma * T.
// Both come from the same phi(d1), so this is an exact identity: relative tolerance 1e-12.
TEST_CASE("Vega equals gamma * S^2 * sigma * T", "[greeks][vega][identity]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(60.0, 100.0, 140.0);
    const double sigma = GENERATE(0.15, 0.4);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, sigma, T);
    const double expected = bs_gamma(S, K, r, sigma, T) * S * S * sigma * T;
    REQUIRE_THAT(bs_vega(S, K, r, sigma, T), Catch::Matchers::WithinRel(expected, 1e-12));
}

// ---------------------------------------------------------------------------
// Rho
// ---------------------------------------------------------------------------

// Same Hull example: call rho = 8.91 (per 1.00 change in r, i.e. per 100% of rate;
// about 0.089 per 1% move). Hull prints 2 decimals -> tolerance 0.005.
TEST_CASE("Call rho matches Hull's Greeks example", "[greeks][rho][reference]") {
    REQUIRE_THAT(bs_call_rho(49.0, 50.0, 0.05, 0.20, 0.3846), WithinAbs(8.91, 0.005));
}

// Bump-and-reprice in r with h = 1e-5 (0.1 basis point).
TEST_CASE("Rho matches a central finite difference in r", "[greeks][rho][bump]") {
    const double K = 100.0, sigma = 0.25;
    const double S = GENERATE(70.0, 100.0, 130.0);
    const double r = GENERATE(0.0, 0.03, 0.08);
    const double T = GENERATE(0.25, 1.0, 3.0);
    CAPTURE(S, r, T);
    const double h = 1e-5;
    const double fd_call = (bs_call_price(S, K, r + h, sigma, T) - bs_call_price(S, K, r - h, sigma, T)) / (2 * h);
    const double fd_put  = (bs_put_price(S, K, r + h, sigma, T)  - bs_put_price(S, K, r - h, sigma, T))  / (2 * h);
    REQUIRE_THAT(bs_call_rho(S, K, r, sigma, T), WithinAbs(fd_call, 1e-5));
    REQUIRE_THAT(bs_put_rho(S, K, r, sigma, T),  WithinAbs(fd_put, 1e-5));
}

// Differentiating put-call parity C - P = S - K e^{-rT} with respect to r:
//   rho_call - rho_put = K T e^{-rT}   (exact identity).
// Signs: higher rates help calls (rho > 0) and hurt puts (rho < 0).
TEST_CASE("Rho satisfies put-call parity and has the right signs", "[greeks][rho][parity]") {
    const double r = 0.05, sigma = 0.3;
    const double S = GENERATE(60.0, 100.0, 140.0);
    const double K = GENERATE(80.0, 120.0);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, K, T);
    const double rc = bs_call_rho(S, K, r, sigma, T);
    const double rp = bs_put_rho(S, K, r, sigma, T);
    REQUIRE_THAT(rc - rp, WithinAbs(K * T * std::exp(-r * T), 1e-10));
    REQUIRE(rc > 0.0);
    REQUIRE(rp < 0.0);
}

// ---------------------------------------------------------------------------
// Theta
// ---------------------------------------------------------------------------
// Convention: theta = dV/dt with t = calendar time. Our functions take T = time to
// maturity, which SHRINKS as t grows, so theta = -dV/dT. Units: per year (divide by 365
// for per calendar day, as most desks quote it).

// Same Hull example: call theta = -4.31 per year (about -0.0118 per calendar day).
TEST_CASE("Call theta matches Hull's Greeks example", "[greeks][theta][reference]") {
    REQUIRE_THAT(bs_call_theta(49.0, 50.0, 0.05, 0.20, 0.3846), WithinAbs(-4.31, 0.005));
}

// Bump-and-reprice in maturity: theta ~ -(V(T+h) - V(T-h)) / (2h), h = 1e-5 years (~5 minutes).
TEST_CASE("Theta matches a central finite difference in maturity", "[greeks][theta][bump]") {
    const double K = 100.0, r = 0.05;
    const double S = GENERATE(70.0, 100.0, 130.0);
    const double sigma = GENERATE(0.15, 0.4);
    const double T = GENERATE(0.25, 1.0, 3.0);
    CAPTURE(S, sigma, T);
    const double h = 1e-5;
    const double fd_call = -(bs_call_price(S, K, r, sigma, T + h) - bs_call_price(S, K, r, sigma, T - h)) / (2 * h);
    const double fd_put  = -(bs_put_price(S, K, r, sigma, T + h)  - bs_put_price(S, K, r, sigma, T - h))  / (2 * h);
    REQUIRE_THAT(bs_call_theta(S, K, r, sigma, T), WithinAbs(fd_call, 1e-5));
    REQUIRE_THAT(bs_put_theta(S, K, r, sigma, T),  WithinAbs(fd_put, 1e-5));
}

// Differentiating put-call parity with respect to calendar time:
//   theta_call - theta_put = -r K e^{-rT}   (exact identity).
// Without dividends, a European call always loses value with time (theta < 0).
TEST_CASE("Theta satisfies put-call parity; call theta is negative", "[greeks][theta][parity]") {
    const double r = 0.05, sigma = 0.3;
    const double S = GENERATE(60.0, 100.0, 140.0);
    const double K = GENERATE(80.0, 120.0);
    const double T = GENERATE(0.5, 2.0);
    CAPTURE(S, K, T);
    const double tc = bs_call_theta(S, K, r, sigma, T);
    const double tp = bs_put_theta(S, K, r, sigma, T);
    REQUIRE_THAT(tc - tp, WithinAbs(-r * K * std::exp(-r * T), 1e-10));
    REQUIRE(tc < 0.0);
}

// The strongest check of all: every Greek must satisfy the Black-Scholes PDE you derived,
//   theta + 0.5 sigma^2 S^2 gamma + r S delta - r V = 0,
// for both the call and the put. If any one of price, delta, gamma or theta is wrong,
// this fails. Exact identity -> tolerance 1e-10.
TEST_CASE("Price and Greeks satisfy the Black-Scholes PDE", "[greeks][pde]") {
    const double K = 100.0;
    const double S = GENERATE(60.0, 100.0, 140.0);
    const double r = GENERATE(0.01, 0.07);
    const double sigma = GENERATE(0.15, 0.45);
    const double T = GENERATE(0.25, 2.0);
    CAPTURE(S, r, sigma, T);
    const double g = bs_gamma(S, K, r, sigma, T);

    const double pde_call = bs_call_theta(S, K, r, sigma, T) + 0.5 * sigma * sigma * S * S * g
                          + r * S * bs_call_delta(S, K, r, sigma, T) - r * bs_call_price(S, K, r, sigma, T);
    const double pde_put  = bs_put_theta(S, K, r, sigma, T) + 0.5 * sigma * sigma * S * S * g
                          + r * S * bs_put_delta(S, K, r, sigma, T) - r * bs_put_price(S, K, r, sigma, T);

    REQUIRE_THAT(pde_call, WithinAbs(0.0, 1e-10));
    REQUIRE_THAT(pde_put, WithinAbs(0.0, 1e-10));
}