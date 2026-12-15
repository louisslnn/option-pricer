// Unit tests for the standard normal density and CDF (src/normal.cpp).
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <optpricer/normal.hpp>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

// Exact values at 0. Only floating-point rounding can cause a difference,
// so the tolerance is a few machine epsilons (double epsilon is about 2.2e-16).
TEST_CASE("norm_cdf(0) is exactly one half", "[normal]") {
    REQUIRE_THAT(optpricer::norm_cdf(0.0), WithinAbs(0.5, 1e-15));
}

TEST_CASE("norm_pdf(0) is 1/sqrt(2*pi)", "[normal]") {
    // 1/sqrt(2*pi) to 16 significant digits.
    REQUIRE_THAT(optpricer::norm_pdf(0.0), WithinAbs(0.3989422804014327, 1e-15));
}

// Symmetry of the standard normal: N(x) + N(-x) = 1.
// Includes large |x|, where a naive 1 + erf(x) formula would lose its digits.
TEST_CASE("norm_cdf is symmetric: N(x) + N(-x) = 1", "[normal]") {
    const double x = GENERATE(0.5, 1.0, 1.96, 3.0, 5.0, 8.0);
    CAPTURE(x);
    REQUIRE_THAT(optpricer::norm_cdf(x) + optpricer::norm_cdf(-x), WithinAbs(1.0, 1e-14));
}

// Classic table value: N(1.96) = 0.9750 to 4 decimals (Hull's N(x) table).
// The table is rounded to 4 decimals, so the tolerance is half the last digit: 5e-5.
TEST_CASE("norm_cdf(1.96) matches the 4-decimal table value", "[normal]") {
    REQUIRE_THAT(optpricer::norm_cdf(1.96), WithinAbs(0.9750, 5e-5));
}

// Far left tail: N(-8) is about 6.22e-16 (reference: scipy.stats.norm.cdf(-8)).
// An absolute tolerance would be meaningless for a number this small, so we check
// RELATIVE error. This is the test that justifies using erfc instead of 1 + erf.
TEST_CASE("norm_cdf is accurate in the far left tail", "[normal]") {
    REQUIRE_THAT(optpricer::norm_cdf(-8.0), WithinRel(6.22096057427174e-16, 1e-10));
}

// The density is even: phi(-x) = phi(x).
TEST_CASE("norm_pdf is symmetric", "[normal]") {
    const double x = GENERATE(0.3, 1.0, 2.5, 6.0);
    CAPTURE(x);
    REQUIRE_THAT(optpricer::norm_pdf(-x), WithinAbs(optpricer::norm_pdf(x), 1e-15));
}